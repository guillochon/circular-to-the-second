"""Extra scatter: does it follow spot activity or period? Width limit under different error models."""
import numpy as np,pandas as pd,sys,psutil
from multiprocessing import Pool
from scipy.stats import spearmanr
A=pd.read_csv('act.csv'); T=pd.read_csv('tabD_sap.csv').set_index('sys'); H=pd.read_csv('ho/tab.csv'); H.index='TIC '+H.TIC.astype(str)
A['xe']=[T.xe[s] if q=='D' else H.xe[s] for s,q in zip(A.sys,A.samp)]
A['a']=A.act/1000
def lnp(t,D,mode,ksig):
    ls,f,lb,lk,j=t.T; w=(2*D.P.values*86400/np.pi)[:,None]; k=np.exp(lk); d=(D.x-D.p).values[:,None]; pe=D.pe.values[:,None]
    e=D.xe.values[:,None] if mode.startswith('raw') else D.e.values[:,None]
    J=j[None]*(D.a.values[:,None] if 'act' in mode else D.P.values[:,None]/4 if 'per' in mode else 1.)
    if 'noj' in mode: J=0*J
    n=(k*e)**2+pe**2+J**2; s1=n+(w*np.exp(ls))**2; s2=n+(w*np.exp(lb))**2
    with np.errstate(all='ignore'): L=np.log(f*np.exp(-d*d/2/s1)/np.sqrt(s1)+(1-f)*np.exp(-d*d/2/s2)/np.sqrt(s2)+1e-300).sum(0)
    ok=(ls>np.log(1e-7))&(ls<np.log(1e-3))&(f>.02)&(f<.98)&(lb>np.log(2e-4))&(lb<np.log(.3))&(j>=0)&(j<30)&(abs(lk)<np.log(4))
    if ksig>0: L=L-.5*(lk/ksig)**2
    if ksig==0: ok&=abs(lk)<1e-9
    return np.where(ok,np.nan_to_num(L,nan=-1e9),-np.inf)
def go(a):
    nm,D,mode,ksig=a; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); g=np.random.default_rng(3); W=60; nd=5-(ksig==0)-('noj' in mode)
    X=np.stack([np.log(1e-5)+g.normal(0,.5,W),.7+g.normal(0,.05,W),np.log(.01)+g.normal(0,.3,W),g.normal(0,.05,W)*(ksig!=0),abs(g.normal(1,.5,W))],1); L=lnp(X,D,mode,ksig); o=[];best=-1e9
    for it in range(6000):
        for h in(0,1):
            i=np.arange(h,W,2);b=np.arange(1-h,W,2);z=(g.random(len(i))+1)**2/2;Y=X[g.choice(b,len(i))];N=Y+z[:,None]*(X[i]-Y);l=lnp(N,D,mode,ksig);ac=np.log(g.random(len(i)))<(nd-1)*np.log(z)+l-L[i];X[i[ac]]=N[ac];L[i[ac]]=l[ac]
        best=max(best,L.max())
        if it>1500 and it%3==0:o.append(X.copy())
    o=np.concatenate(o);s=np.exp(o[:,0]);j=np.percentile(o[:,4],[16,50,84]);k=np.percentile(np.exp(o[:,3]),[16,50,84])
    return f'{nm:34s} N={len(D):3d} s med {np.median(s)*1e5:.2f} 95%<{np.percentile(s,95)*1e5:.2f}e-5 f={np.median(o[:,1]):.2f} jit={j.round(2)} k={k.round(2)} max lnpost={best:.2f}'
if __name__=='__main__':
    c=A[(abs(A.ec)<4*A.ee)|(abs(A.ec)<1e-4)].copy(); c['z']=abs(c.x-c.p)/np.hypot(c.e,c.pe); c['r']=abs(c.x-c.p)
    for v in('act','asym','rms','P'): print('round systems, spearman of |z| and |residual s| with',v,[tuple(np.round(spearmanr(c[v],c[y]),3)) for y in('z','r')])
    md=A.act.median(); print('median activity ppm',md); lo=A[A.act<=md]; hi=A[A.act>md]; q=A[A.act<1000]
    for nm,u in(('quiet',c[c.act<=md]),('spotted',c[c.act>md])): print(nm,len(u),'rms z %.2f'%np.sqrt((u.z**2).mean()),'robust z %.2f'%(1.4826*u.z.median()),'med err %.1f'%u.e.median())
    J=[('baseline: const jitter, k 0.15',A,'',.15),('no jitter',A,'noj',.15),('jitter ~ activity',A,'act',.15),('jitter ~ period',A,'per',.15),('k=1 fixed, const jitter',A,'',0),('k=1 fixed, no jitter',A,'noj',0),('k free (flat 1/4-4), const jit',A,'',-1),('k free, no jitter',A,'noj',-1),('raw errors, const jitter k=1',A,'raw',0),('raw errors, no jitter k=1',A,'raw noj',0),('raw errors, jit~activity k=1',A,'raw act',0),
     ('quiet half',lo,'',.15),('spotted half',hi,'',.15),('act<1000 ppm',q,'',.15),('act>1000 ppm',A[A.act>1000],'',.15),('quiet half, no jitter',lo,'noj',.15),('spotted half, no jitter',hi,'noj',.15),('quiet half raw noj',lo,'raw noj',0)]
    with Pool(6) as p:
        for r in p.imap(go,J): print(r,flush=True)
