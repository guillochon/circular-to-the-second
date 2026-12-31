import numpy as np, pandas as pd, psutil, sys
from scipy.optimize import minimize
from multiprocessing import Pool
from mainK import nll, fitb0
R=pd.read_csv('resK.csv'); A=R[~(R.e>0.02)].reset_index(drop=True)
def qf(r):
    return min((minimize(nll,[b,l,1.],args=(r,),method='Nelder-Mead',options=dict(xatol=3e-3,fatol=3e-3,maxiter=300)) for b in (0,1,2) for l in np.log([3e-5,3e-4])),key=lambda q:q.fun)
def boot(k):
    g=np.random.default_rng(k); return qf(A.iloc[g.integers(0,len(A),len(A))].reset_index(drop=True)).x[0]
def perm(k):
    g=np.random.default_rng(10**6+k); B=A.copy(); j=g.permutation(len(A)); B['p']=A.p.values[j]; B['pe']=A.pe.values[j]
    return qf(B).fun
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    f0=qf(A)
    with Pool(8) as p:
        b=np.array(p.map(boot,range(300),chunksize=5)); q=np.array(p.map(perm,range(600),chunksize=5))
    print('beta',f0.x[0],'boot 2.5,16,50,84,97.5',np.percentile(b,[2.5,16,50,84,97.5]).round(2),'frac<=0',(b<=0).mean(),'frac<1',(b<1).mean())
    print('perm p',(1+(q<=f0.fun).sum())/(1+len(q)))
