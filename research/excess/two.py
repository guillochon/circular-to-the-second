"""Scaled forcing against unscaled forcing plus leftover e. The leftover e ADDS to the forced e (random angle), its size distribution is log-normal, its share is constant or depends on the strength of the third star (or P3, tides)."""
import qfit as Q,numpy as np,pandas as pd,sys; from scipy.optimize import minimize
T=Q.T; r=T.Lrs.astype(float).fillna(T.rs).values; s=T.share.values; SE=np.hypot(Q.SE,2*np.load('dip.npy')*Q.c); E=Q.E; which=sys.argv[1]; k={'sep':(s<=.2)&(r<.4),'low':s<=.2,'all':s>-1}[which]; I=np.where(k)[0]; n=len(I); g=np.random.default_rng(2); nd=1500
F=Q.FA[I][:,:nd]; Lt=Q.LA[I][:,:nd]; e=E[I][:,None]; se=SE[I][:,None]; sg=np.where(g.random((n,nd))<.5,1,-1); u=g.normal(size=(n,nd)); cz=np.cos(g.uniform(0,2*np.pi,(n,nd)))
phi=lambda z,S:np.exp(-.5*(z/S)**2)/S/np.sqrt(2*np.pi)
def Lf(a): return phi(e-Lt-sg*a*F,np.sqrt(se**2+4e-10+(.15*a*F)**2)).mean(1)+1e-9
AG=np.r_[0,.5,1,1.5,2,3,4,6,8]; A=np.stack([Lf(a) for a in AG],1); MU=np.arange(-4,-.9,.25); SG=[.3,.6,1.,1.5]
f=np.log(np.median(Q.FA,1)[I]); fo=np.log((np.median(Q.FA,1)*(T.gx+T.g1).values)[I]); z=lambda v:(v-v.mean())/v.std(); cov={'constant':None,'forced size':z(f),'pull of third star':z(fo),'outer period':z(np.log(T.P3.values[I])),'tides':z(np.log(T.gx.values[I])),'inner period':z(np.log(T.P.values[I]))}
FR={(ia,m,w):None for ia in range(len(AG)) for m in MU for w in SG}
def free(ia,m,w):
    v=np.minimum(10**(m+w*u),.8)*cz; return phi(e-Lt-sg*AG[ia]*F-v,np.sqrt(se**2+4e-10+(.15*AG[ia]*F)**2+(.12*v)**2)).mean(1)
B=np.zeros((len(AG),len(MU),len(SG),n))
for ia in range(len(AG)):
    for i,m in enumerate(MU):
        for j,w in enumerate(SG): B[ia,i,j]=free(ia,m,w)
P0=np.arange(.02,.7,.02); S1=np.arange(-1,3.1,.25); res={}
for nm,x in cov.items():
    sl=[0.] if x is None else S1; best=np.full(len(AG),-1e9); arg=[None]*len(AG)
    for b in sl:
        for p in P0:
            l0=np.log(p/(1-p)); pr=np.full(n,p) if x is None else 1/(1+np.exp(-(l0+b*x)))
            t=np.log((1-pr)*A.T[:,None,None,:]+pr*B).sum(-1); m=t.reshape(len(AG),-1).max(1); up=m>best
            for ia in np.where(up)[0]: q=np.unravel_index(t[ia].argmax(),t[ia].shape); arg[ia]=(round(b,2),round(p,2),MU[q[0]],SG[q[1]])
            best=np.maximum(best,m)
    res[nm]=best; print('%-20s'%nm,'lnL at scale',dict(zip(AG,best.round(1))),'| scale 1 (slope,share,log size,width):',tuple(float(v) for v in arg[2]),'| slopes 0 at',[float(a[0]) for a in arg[:1]],flush=True)
