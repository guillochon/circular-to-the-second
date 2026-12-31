"""Signed test: x = LT + (+-) alpha*forced. LT>0 (deeper-eclipsed star heavier); LT either from the depth relation or, for a fitted share w, from a mass ratio uniform in 0.15-1."""
import sys,numpy as np,pandas as pd,psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
S='./four/'; T=pd.read_pickle(S+'T2.pkl'); Z=np.abs(np.load(S+'Z.npy'))
AG=np.r_[0,np.geomspace(.1,10,21)]; FG=np.arange(.05,1,.05); WG=np.r_[0,.1,.2,.35,.5,.7,1]; LO,HI=1e-5,.5; NORM=1/(np.log(HI/LO)+1)
c=(np.pi/2/T.P/86400).values; E=(T.x*c).values; SE=T.ee.values; f0=86400/np.pi/299792.458
def run(k,wfix=None,nperm=200,seed=1,free='sym'):
    g=np.random.default_rng(seed); I=np.where(k)[0]; n=len(I); nd=250; F=Z[I][:,g.integers(0,Z.shape[1],nd)]; u=T.iloc[I]; M=(u.m1*(1+u.q)).values
    A=np.abs((u['lt'].values[:,None]+u.slt.values[:,None]*g.normal(size=(n,nd)))); q=g.uniform(.15,1,(n,nd)); B=((u.P.values*f0*212.9*u.P.values**(-1/3)*M**(1/3))*c[I])[:,None]*(1-q)/(1+q)
    e=E[I]; se=SE[I]; W=WG if wfix is None else [wfix]; X=np.zeros((2,n,n,len(AG)),'f4')
    for h,L in enumerate((A,B)):
        for ia,a in enumerate(AG):
            f=a*F; 
            for i in range(n):
                s=np.sqrt(se[i]**2+(2e-5)**2+(.15*f)**2); X[h,i,:,ia]=sum(np.exp(-.5*((e[i]-L[i][None]-sg*f)/s)**2)/s for sg in(1,-1)).mean(1)/2/np.sqrt(2*np.pi)
    fr=.5*NORM/np.maximum(abs(e),LO)
    def L(j): t=X[:,np.arange(n),j]; return np.stack([np.log(FG[None,None]*((1-w)*t[0]+w*t[1])[:,:,None]+(1-FG)[None,None]*fr[:,None,None]).sum(0) for w in W])   # w,alpha,f
    q0=L(np.arange(n)); p=q0.max((0,2)); st=p.max()-p[0]; m=np.unravel_index(q0.argmax(),q0.shape); b=np.digitize(u.P.values,np.quantile(u.P,[1/3,2/3])); cnt=0
    for _ in range(nperm):
        j=np.arange(n)
        for z in range(3): j[b==z]=g.permutation(j[b==z])
        r=L(j).max((0,2)); cnt+=r.max()-r[0]>=st-1e-9
    w=np.exp(p[1:]-p[1:].max()); cd=np.cumsum(w)/w.sum(); lo,md,hi=np.exp(np.interp([.025,.5,.975],cd,np.log(AG[1:]))); return 'N=%d dlnL=%.1f p=%.4f alpha=%.2f (%.2f-%.2f) dlnL(alpha=1)=%.1f; unequal share %.2f circ %.2f lnL %.1f'%(n,st,(1+cnt)/(1+nperm),md,lo,hi,p[np.argmin(abs(AG-1))]-p[0],W[m[0]],FG[m[2]],q0.max())
s=T.share.values; r=np.maximum(T.Lrs.values.astype(float),0); K=[('all',s>-1),('third>20%',s>.2),('3-20%',(s>.03)&(s<=.2)),('<3%',s<=.03),('detached rsum<.4',r<.4),('detached <.3',r<.3)]
if __name__=='__main__':
    nm,k=K[int(sys.argv[1])]; w=None if sys.argv[2]=='free' else 0.; print(nm,'| LT mass ratios',sys.argv[2],'|',run(k,w,int(sys.argv[3])))
