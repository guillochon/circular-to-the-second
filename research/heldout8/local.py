"""Secondary-eclipse offset measured inside each sector with that sector's own period, so outer-orbit motion cannot enter.
x = T_sec - midpoint of neighbouring primaries (s). Deeper eclipse is called primary."""
import sys,os,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/..'); from timing import find,cuts,good,template,times
def sector(t,y,P,hw,cad=120/86400.,wmul=1.7):
    p1,p2,d1,d2=find(t,y,P,hw)
    if d1<=0 or d2<=0: return None
    W=hw*wmul; n0=np.floor(t[0]/P); T=[(n0+p1)*P,(n0+p2)*P]; L=[]
    for w in(0,1):
        for it in(0,1):
            E=[e for e in cuts(t,y,T[w],P,W) if good(e[1],hw*.8,cad)]
            if not E: return None
            q=template(E,hw); 
            if it==0: T[w]+=q[0]
        L.append(np.array([(k,T[w]+k*P+c,e,dp) for k,c,e,dp,s in times(E,q,hw)]))
    a,b=L
    if min(len(a),len(b))<1 or len(a)+len(b)<4: return None
    # joint line: t = T0 + n*Ps + X*(is secondary)
    n=np.r_[a[:,0],b[:,0]]; v=np.r_[a[:,1],b[:,1]]; e=np.r_[a[:,2],b[:,2]]; z=np.r_[np.zeros(len(a)),np.ones(len(b))]
    A=np.stack([np.ones(len(n)),n,z],1); g=np.ones(len(n),bool); e=np.maximum(e,1e-6)
    if len(set(a[:,0]))<2 and len(set(b[:,0]))<2: return None
    for _ in range(4):
        w=1/e[g]; c,*_=np.linalg.lstsq(A[g]*w[:,None],v[g]*w,rcond=None); r=v-A@c; sc=1.4826*np.median(abs(r[g])); h=abs(r)<=5*np.maximum(sc,e)
        if (h&(z==0)).sum()<1 or (h&(z==1)).sum()<1 or h.sum()<4: break
        if (h==g).all(): break
        g=h
    C=np.linalg.inv((A[g]/e[g,None]**2).T@A[g]); dof=g.sum()-3; f=np.sqrt(max(1,np.sum((r[g]/e[g])**2)/max(dof,1))) if dof>0 else 1.
    if dof<2: f*=1.5
    Ps=c[1]; X=c[2]-Ps/2; X=(X+Ps/2)%Ps-Ps/2; D1,D2=np.median(a[:,3]),np.median(b[:,3])
    return dict(x=X*86400,xe=np.sqrt(C[2,2])*f*86400,P=Ps,d1=D1,d2=D2,n1=len(a),n2=len(b),e1=np.median(a[:,2])*86400,e2=np.median(b[:,2])*86400)
def star(sec,P,hw):
    R=[]
    for s,t,y in sec:
        try: r=sector(t,y,P,hw)
        except Exception: r=None
        if r: r['s']=s; R.append(r)
    if not R: return None
    d1=np.median([max(r['d1'],r['d2']) for r in R]); d2=np.median([min(r['d1'],r['d2']) for r in R]); X=np.array([r['x'] if r['d1']>=r['d2'] else -r['x'] for r in R]); 
    if d2/d1>.97: # which is deeper may flip between sectors: tie to the first sector's sign choice via |x| continuity
        X=np.where(abs(X-X[0])<=abs(-X-X[0]),X,-X)
    e=np.array([r['xe'] for r in R]); w=1/(e**2+1.); m=np.median(X); sc=1.4826*np.median(abs(X-m)); g=abs(X-m)<=5*np.hypot(sc,np.hypot(e,1)); x=np.sum(X[g]*w[g])/w[g].sum(); k=g.sum()
    fe=1/np.sqrt(np.sum(1/e[g]**2)); ne=np.sqrt(np.sum(w[g]*(X[g]-x)**2)/w[g].sum()/(k-1)) if k>1 else 0
    return dict(x=float(x),xe=float(max(fe,ne)),ns=int(k),d1=float(d1),d2=float(d2),P=float(np.median([r['P'] for r in R])),xs=[(r['s'],float(a),float(b)) for r,a,b in zip(R,X,e)])
