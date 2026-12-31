import json,sys,os,numpy as np,ellc,warnings,time
from scipy.optimize import least_squares
from multiprocessing import Pool
warnings.filterwarnings('ignore'); os.nice(10)
B='./'; K=json.load(open(B+'wsl/k8.json')); R=json.load(open(B+'resD_sap.json')); OOE=json.load(open(B+'wsl/ooe.json'))
def getdata(n,flux):
    k=K[n]; o=[]
    for s in k['secs']:
        if flux=='sap': z=np.load(f"{B}lc/{k['tic']}_{s}.npz"); y=z['sap']
        else: z=np.load(f"{B}px/{n.replace(' ','_')}_{s}.npz"); y=z[flux]
        g=np.isfinite(y)&(y>0); o.append((int(s),z['t'][g],y[g].astype(float)/np.median(y[g])))
    return o
def grid(w): 
    e=np.r_[np.linspace(-1.12*w,1.12*w,240),np.linspace(1.15*w,1.8*w,8),-np.linspace(1.15*w,1.8*w,8)]; return np.unique(np.r_[e,e+.5,.25,.75])
def model(p,k,ph,spot=None):
    r1,r2,J,ci,c1,c2,l3,h1,h2,es=p[:10]; inc=np.degrees(np.arccos(np.clip(ci,0,1))); fs=np.sign(es)*abs(es)/np.sqrt(abs(es)+1e-12)
    kw=dict(radius_1=r1,radius_2=r2,sbratio=J,incl=inc,light_3=l3,t_zero=0,period=1,a=None,q=k['q'],f_s=fs,f_c=0,ld_1='power-2',ldc_1=[c1,.6],ld_2='power-2',ldc_2=[c2,.6],gdc_1=.8 if k['T1']>7000 else .3,gdc_2=.8 if k['T2']>7000 else .3,heat_1=h1,heat_2=h2,shape_1='roche',shape_2='roche')
    if spot is not None: kw['spots_1']=[[spot[0]],[spot[1]],[abs(spot[2])],[spot[3]]]
    return ellc.lc(ph,**kw)
def LS(fun,p,lo,hi,H,nfev=25):
    free=(hi-lo)>1e-5*H/H.max()*0+1e-7
    f=np.flatnonzero((hi-lo)>3*H)
    def exp(u): v=p.copy(); v[f]=lo[f]+(hi[f]-lo[f])*(np.sin(u)+1)/2; return v
    u0=np.arcsin(np.clip(2*(p[f]-lo[f])/(hi[f]-lo[f])-1,-.98,.98))
    def F(u): return fun(exp(u))
    def J(u):
        v=exp(u); o=[]
        for i,k in enumerate(f):
            a=v.copy();b=v.copy(); a[k]=min(v[k]+H[k],hi[k]); b[k]=max(v[k]-H[k],lo[k]); o.append((fun(a)-fun(b))/(a[k]-b[k])*(hi[k]-lo[k])/2*np.cos(u[i]))
        return np.array(o).T
    z=least_squares(F,u0,jac=J,x_scale='jac',max_nfev=nfev); z.p=exp(z.x); return z
def norm(t,y,m,P,ph,w,od=1,oe=False):
    r=y/m; out=np.ones_like(y); ok=np.zeros(len(y),bool); cyc=np.floor((t-t[0])/P+ph[0]+.25)
    for c0,W in ((0.,0),(.5,1)):
        d=(ph-c0+.5)%1-.5; near=abs(d)<1.7*w; ev=np.round((t-t[0])/P-d+0*ph,0)
        for k in np.unique(ev[near]):
            a=np.flatnonzero(near&(ev==k)); u=d[a]/w; 
            if (u<-1).sum()<8 or (u>1).sum()<8: continue
            iL=((u<0)&(u>-1)).sum(); iR=((u>0)&(u<1)).sum(); full_=w*P*720
            if min(iL,iR)<.84*full_: continue
            base=(abs(u)>1.04) if oe else np.ones(len(a),bool); g=base.copy()
            for _ in range(4):
                c=np.polyfit(u[g],r[a][g],od); v=np.polyval(c,u); q=r[a]-v; sg=1.4826*np.median(abs(q[g])); g=base&(abs(q)<4.5*sg)
            if sg>0: out[a]=v; ok[a]=(abs(q)<4.5*sg)|(oe&(abs(u)<=1.04))
    return y/out,ok
def fit(a):
    n,flux,var=a; k=K[n]; r=R[n][0]; P=r['P']; T0=r['Tpri']; swap=r['d2']>r['d1']; d=getdata(n,flux); w=np.arcsin(k['r1']+k['r2'])/2/np.pi; g=grid(w)
    # sector ephemeris shift from primaries
    x0=r['x']/86400/P; J=min(1.,r['d2']/r['d1'])
    p=np.array([k['r1'],k['r2'],J,.6*(k['r1']+k['r2'])*.3,.5,.5,.02,.3,.3,0.,x0,0.,0.,0.]); lo=np.array([k['r1']*.6,k['r2']*.6,.01,0,0,0,0,0,0,-.05,x0-3e-3,-.02,-.02,-3e-3]); hi=np.array([k['r1']*1.5,k['r2']*1.6,1.6,.9*(k['r1']+k['r2']),1,1,.5,3,3,.05,x0+3e-3,.02,.02,3e-3]); 
    lo[11:13]=-1e-9;hi[11:13]=1e-9
    if var=='l3=0': hi[6]=1e-6;p[6]=5e-7
    if var=='noheat': hi[7:9]=1e-6;p[7:9]=5e-7
    if var=='nobeam': pass
    if var=='spot': p=np.r_[p,60.,20.,6.,.95]; lo=np.r_[lo,-180,-80,3,.3]; hi=np.r_[hi,180,80,40,1.6]
    def full(p,ph):  # ph relative to primary; secondary shifted by x
        sp=p[14:18] if len(p)>14 else None; f=model(p,k,g,sp); q=(ph-p[13]+.25)%1-.25; qs=np.where((q>.25)&(q<.75),q-p[10],q)%1
        gg=np.r_[g,g[0]+1]; ff=np.r_[f,f[0]]; qs=np.where(qs<g[0],qs+1,qs); qs=np.where(qs>gg[-1],qs-1,qs); return np.interp(qs,gg,ff)*(1+p[11]*np.sin(2*np.pi*ph)+p[12]*np.sin(4*np.pi*ph))
    am=np.hypot(50,np.hypot(OOE[n]['med'][0],OOE[n]['sd'][0]))*1e-6 if var=='spot' else 1
    def pen(v):
        q=np.array([.25,.75,1.75*w,1-1.75*w,.5-1.75*w,.5+1.75*w]); f=model(v,k,q,v[14:18]); f=f/f.mean(); return np.array([f[0]-f[1],f[2]-f[3],f[4]-f[5]])/2/am
    edges=np.unique(np.r_[np.linspace(-1.7*w,1.7*w,221),.5+np.linspace(-1.7*w,1.7*w,221)]); cen=.5*(edges[1:]+edges[:-1]); G=None
    per={}
    for it in range(5 if n=='V4089 Sgr' else 4):
        acc=[]
        for s,t,y in d:
            ph=((t-T0)/P)%1; sh=per.get(s,(0,0))[0] if per else 0
            m=full(p,ph-sh); yn,ok=norm(t,y,m,P,(ph-sh)%1,w,2 if var=='quad' else 1,it<2); q=(ph-sh+1.7*w)%1-1.7*w; acc.append((s,q[ok],yn[ok]))
        Q=np.concatenate([z[1] for z in acc]); Y=np.concatenate([z[2] for z in acc]); b=np.digitize(Q,edges)-1; c=np.bincount(b,minlength=len(cen))[:len(cen)]; mu=np.array([np.median(Y[b==i]) if c[i]>4 else np.nan for i in range(len(cen))]); sd=1.4826*np.median(abs(Y-mu[np.clip(b,0,len(cen)-1)])[np.isfinite(mu[np.clip(b,0,len(cen)-1)])]); xm=np.array([Q[b==i].mean() if c[i]>4 else np.nan for i in range(len(cen))]); e=1.25*sd/np.sqrt(np.maximum(c,1)); gd=np.isfinite(mu)
        e=np.hypot(e,2e-5); H=np.array([3e-4*k['r1'],3e-4*k['r2'],1e-3,2e-4,3e-3,3e-3,1e-3,1e-2,1e-2,1e-4,1e-5,1e-5,1e-5,1e-5]+[2.,2.,.5,.02])[:len(p)]; fn=(lambda v:np.r_[(mu[gd]-full(v,xm[gd]))/e[gd],pen(v)]) if var=='spot' else (lambda v:(mu[gd]-full(v,xm[gd]))/e[gd])
        if it==0:
            # coarse inclination scan
            best=None; l1,h1=lo.copy(),hi.copy()
            for j in (0,1): l1[j]=p[j]*.93; h1[j]=p[j]*1.07
            for f0 in (.05,.3,.55,.75):
                pp=p.copy(); pp[3]=f0*(k['r1']+k['r2']); 
                try: z=LS(fn,pp,l1,h1,H,10)
                except Exception as ex: continue
                if best is None or z.cost<best.cost: best=z
            p=best.p
        z=LS(fn,p,lo,hi,H,14); p=z.p
        chi=2*z.cost/(gd.sum()-len(p)); T0+=p[13]*P; p[13]=0
        # per sector offsets, shape fixed
        for s,q,y in acc:
            ie=np.ones(len(q),bool)
            def res(u):
                pv=p.copy(); pv[13]=u[0]; pv[10]=u[1]; return y[ie]-full(pv,q[ie])
            try:
                u=np.array([0,p[10]])
                for _ in range(3):
                    r0=res(u); h=2e-5; A=-np.stack([(res(u+[h,0])-res(u-[h,0]))/2/h,(res(u+[0,h])-res(u-[0,h]))/2/h],1); s1=1.4826*np.median(abs(r0-np.median(r0))); g1=abs(r0)<5*s1; u=u+np.linalg.lstsq(A[g1],r0[g1],rcond=None)[0]
                C=np.linalg.inv(A[g1].T@A[g1])*s1*s1; per[s]=(per.get(s,(0,0))[0]+u[0],u[1]*P*86400,C[1,1]**.5*P*86400)
            except Exception: pass
    X=np.array([(s,*v[1:]) for s,v in per.items()]); ww=1/X[:,2]**2; xm_=np.sum(X[:,1]*ww)/ww.sum(); c2=np.sum((X[:,1]-xm_)**2*ww)/max(len(X)-1,1)
    return dict(sys=n,flux=flux,var=var,x=p[10]*P*86400,xsec=xm_,fe=ww.sum()**-.5,chi2sec=c2,ns=len(X),redchi=chi,p=p.tolist(),per=X.tolist(),sd=sd,resid_rms=float(np.std((mu[gd]-full(p,xm[gd])))*1e6),plot=[xm[gd].tolist(),mu[gd].tolist(),full(p,xm[gd]).tolist()] if var=='base' else None)
def job(a):
    t=time.time()
    try: r=fit(a)
    except Exception as e: r=dict(sys=a[0],flux=a[1],var=a[2],err=repr(e)[:200])
    r['t']=time.time()-t; return r
if __name__=='__main__':
    V=sys.argv[1].split(','); J=[(n,'sap',v) for v in V for n in K]; out=[]
    with Pool(10) as p:
        for r in p.imap_unordered(job,J,chunksize=1):
            out.append(r); json.dump(out,open(B+f'wsl/lcfitc_{V[0]}.json','w'))
            print(r['sys'],r['var'],r.get('err') or 'x=%.2f xsec=%.2f+-%.2f chi2sec=%.1f n=%d redchi=%.1f rms=%.0fppm pred=%.1f l3=%.3f t=%.0f'%(r['x'],r['xsec'],r['fe'],r['chi2sec'],r['ns'],r['redchi'],r['resid_rms'],K[r['sys']]['pred'],r['p'][6],r['t']),flush=True)
