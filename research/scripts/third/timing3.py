import numpy as np, json, os
from scipy.optimize import least_squares
ORD=2
def bgr(xs): return [xs**k for k in range(ORD+1)]
def load(tic,secs,key='sap'):
    out=[]
    for s in secs:
        f=f'lc/{tic}_{s}.npz'
        if not os.path.exists(f): continue
        z=np.load(f); t,y=z['t'],z[key].astype(float); g=np.isfinite(y)&(y>0)
        if g.sum()<2000: continue
        out.append((int(s),t[g],y[g]/np.median(y[g])))
    return out
def prof(x,d,G):
    u=np.clip(abs(x/d),0,20); return 1-(1-np.exp(1-np.cosh(u)))**G   # 1 at centre, 0 outside
def find(t,y,P,hw):
    """phases of the two eclipses from one sector; hw = half width in days"""
    ph=(t%P)/P; nb=max(100,int(P/hw*4)); b=np.array([np.median(y[(ph*nb).astype(int)==k]) if ((ph*nb).astype(int)==k).sum()>3 else np.nan for k in range(nb)])
    w=hw/P; c=(np.arange(nb)+.5)/nb
    def dep(k):
        d=abs((c-c[k]+.5)%1-.5); i=d<w*.35; o=(d>w*1.1)&(d<w*1.9)
        return np.nanmedian(b[o])-np.nanmedian(b[i]) if np.isfinite(b[i]).any() and np.isfinite(b[o]).any() else -1
    q=np.array([dep(k) for k in range(nb)]); i=np.nanargmax(q); d=abs((c-c[i]+.5)%1-.5); q2=np.where(d>max(2*w,.1),q,-1); j=np.nanargmax(q2)
    return c[i],c[j],q[i],q2[j]
def cuts(t,y,T0,P,W):
    """list of (cycle, dt array, flux)"""
    n=np.round((t-T0)/P).astype(int); x=t-T0-n*P; g=abs(x)<W; o=[]
    if not g.any(): return o
    for k in np.unique(n[g]):
        m=g&(n==k); o.append((k,x[m],y[m]))
    return o
def good(x,hw,cad):
    # need both wings, ingress/egress coverage
    a=np.sum(x<-hw); b=np.sum(x>hw); c=np.sum(abs(x)<=hw); e=2*hw/cad
    l=np.sum((x<0)&(x>=-hw)); r=np.sum((x>0)&(x<=hw)); return a>5 and b>5 and c>.85*e and min(l,r)>.42*e
def template(E,hw,x0=0.):
    """fit common symmetric profile; each eclipse gets own c0,c1,c2 (projected out)"""
    E=E[:40]
    def res(p):
        r=[]
        for _,x,y in E:
            f=prof(x-p[0],np.exp(p[1]),np.exp(p[2])); xs=x/hw
            A=np.stack(bgr(xs)+[-f],1); c,*_=np.linalg.lstsq(A,y,rcond=None); r.append(y-A@c)
        return np.concatenate(r)
    best=None
    for d0 in (.3,.6):
        q=least_squares(res,[x0,np.log(hw*d0),0.],loss='soft_l1',f_scale=3e-3,x_scale=[hw*.1,.3,.5],bounds=([x0-hw,np.log(hw*.03),-4],[x0+hw,np.log(hw*2),5]),max_nfev=40)
        if best is None or q.cost<best.cost: best=q
    return best.x
def times(E,p,hw):
    out=[]
    for k,x,y in E:
        c0=p[0]
        for _ in range(4):
            d,G=np.exp(p[1]),np.exp(p[2]); f=prof(x-c0,d,G); h=d*1e-3; df=(prof(x-c0-h,d,G)-prof(x-c0+h,d,G))/2/h; xs=x/hw
            A=np.stack(bgr(xs)+[-f,-df],1); c,*_=np.linalg.lstsq(A,y,rcond=None); r=y-A@c; s=1.4826*np.median(abs(r-np.median(r))); w=abs(r)<5*s
            if w.sum()<20: break
            c,*_=np.linalg.lstsq(A[w],y[w],rcond=None); st=np.clip(c[-1]/c[-2],-hw/4,hw/4) if c[-2]>0 else 0; c0+=st
        else:
            C=np.linalg.pinv(A[w].T@A[w])*s*s
            if c[-2]>0 and abs(c0-p[0])<hw: out.append((k,c0,np.sqrt(C[-1,-1])/c[-2],c[-2],s))
    return out
def measure(secdata,P,hw,cad=120/86400.,wmul=1.7):
    """returns dict with x (s), error, per-sector x"""
    s0=max(secdata,key=lambda z:len(z[1])); p1,p2,d1,d2=find(s0[1],s0[2],P,hw); W=hw*wmul; T=[p1*P,p2*P]
    # follow period sector by sector on the primary
    order=sorted(secdata,key=lambda z:abs(z[1][0]-s0[1][0])); tp=None; base=None; pts=[]; PP=P
    n0=np.round((s0[1][0]-T[0])/P); T=[T[0]+n0*P,T[1]+n0*P]
    for s,t,y in order:
        E=[e for e in cuts(t,y,T[0],PP,W) if good(e[1],hw*.8,cad)]
        if len(E)<1: continue
        if tp is None:
            if len(E)<2: return None
            tp=template(E,hw)
        z=times(E,tp,hw)
        pts+= [(k,T[0]+k*PP+c,e) for k,c,e,_,_ in z]
        if len(pts)>=2 and len({q[0] for q in pts})>1:
            a=np.array(pts); w=1/np.maximum(a[:,2],2e-5); c=np.polyfit(a[:,0],a[:,1],1,w=w)
            for _ in range(3):
                r=a[:,1]-np.polyval(c,a[:,0]); g=abs(r)<5*1.4826*np.median(abs(r))+2e-5
                if len(set(a[g,0]))>1: c=np.polyfit(a[g,0],a[g,1],1,w=w[g])
            dT=c[1]-T[0]; pts=[(k,v,e) for k,v,e in pts]; PP=c[0]
            tp=tp.copy(); tp[0]-=0; T=[c[1]-tp[0],T[1]+0]
    phi=((T[1]-(p1*P+n0*P))%P)/P   # secondary phase relative to primary, first guess
    Tpri=T[0]; Tsec=T[0]+tp[0]+phi*PP
    ALL={0:[],1:[]}
    for it in range(2):
        for w,T0 in ((0,Tpri),(1,Tsec)):
            E=[(s,[e for e in cuts(t,y,T0,PP,W) if good(e[1],hw*.8,cad)]) for s,t,y in secdata]; fl=[e for _,l in E for e in l]
            if len(fl)<2: return None
            st=max(1,len(fl)//25); q=template(fl[::st],hw)
            if it==0 and abs(q[0])>hw*.02:
                if w==0: Tpri+=q[0]
                else: Tsec+=q[0]
                continue
            if it==1: ALL[w]=[(s,k,T0+k*PP+c,e,dp,sg) for s,l in E for k,c,e,dp,sg in times(l,q,hw)]
    if min(len(ALL[0]),len(ALL[1]))<2: return None
    # per sector: x_s = weighted mean sec - pri - (phase offset), at fixed PP
    def dev(L,T0): return np.array([(s,(v-T0-k*PP)*86400,e*86400,dp) for s,k,v,e,dp,_ in L])
    A,B=dev(ALL[0],Tpri),dev(ALL[1],Tsec); base=(Tsec-Tpri-PP/2)*86400; Ps=PP*86400; base=(base+Ps/2)%Ps-Ps/2
    xs=[]
    for s in np.unique(A[:,0]):
        a=A[A[:,0]==s]; b=B[B[:,0]==s]
        if len(a)<1 or len(b)<1: continue
        def m(z):
            v=np.median(z[:,1]); g=abs(z[:,1]-v)<=max(5*1.4826*np.median(abs(z[:,1]-v)),5*np.median(z[:,2])); z=z[g]; e=np.median(z[:,2])
            return z[:,1].mean(),max(e,z[:,1].std() if len(z)>2 else e)/np.sqrt(len(z))
        (u,eu),(v,ev)=m(a),m(b); xs.append((s,base+v-u,np.hypot(eu,ev)))
    if not xs: return None
    xs=np.array(xs); med=np.median(xs[:,1]); sc=1.4826*np.median(abs(xs[:,1]-med)); e=np.hypot(xs[:,2],sc if len(xs)>2 else 0); w=1/e**2; g=abs(xs[:,1]-med)<=5*np.maximum(sc,xs[:,2])
    x=np.sum(xs[g,1]*w[g])/w[g].sum(); fe=np.sqrt(1/np.sum(1/xs[g,2]**2)); ne=np.sqrt(np.sum(w[g]*(xs[g,1]-x)**2)/w[g].sum()/max(g.sum()-1,1)) if g.sum()>2 else fe*2
    ep=[(float(q),float(np.median([T0+k*PP for ss,k,v_,e,_,_ in ALL[w] if ss==q])))+tuple(map(float,(lambda z:(np.median(z[:,1]),np.sqrt(np.median(z[:,2])**2+(1.4826*np.median(abs(z[:,1]-np.median(z[:,1]))))**2)/np.sqrt(len(z))))(dv[dv[:,0]==q])))+(w,) for w,T0,dv in((0,Tpri,A),(1,Tsec,B)) for q in np.unique(dv[:,0])]
    raw=[(float(ss),float(T0+k*PP),float((v-T0-k*PP)*86400),float(e*86400),w) for w,T0 in ((0,Tpri),(1,Tsec)) for ss,k,v,e,_,_ in ALL[w]]
    return dict(base=base,raw=raw,ep=ep,x=x,xe=max(fe,ne),fe=fe,ns=int(g.sum()),n1=len(A),n2=len(B),d1=np.median(A[:,3]),d2=np.median(B[:,3]),P=PP,scat=sc,xs=xs.tolist(),Tpri=Tpri,Tsec=Tsec,s1=np.median(A[:,2]),s2=np.median(B[:,2]))
