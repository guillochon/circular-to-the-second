"""Is the link between scatter and activity better than for shuffled activity?"""
import numpy as np
from multiprocessing import Pool
from scat import *
from scipy.optimize import minimize
def mx(D,mode):
    b=-1e9
    for l in(1e-6,2e-5):
        for j in(.5,2.5):
            r=minimize(lambda q:-lnp(np.array([[q[0],1/(1+np.exp(-q[1])),q[2],q[3],abs(q[4])]]),D,mode,.15)[0] if np.isfinite(q).all() else 1e9,[np.log(l),1,np.log(.01),0,j],method='Nelder-Mead',options=dict(maxiter=700)); b=max(b,-r.fun)
    return b
def job(i):
    D=A.copy(); g=np.random.default_rng(i)
    if i: D['a']=g.permutation(D.a.values)
    return mx(D,'act')
if __name__=='__main__':
    base=mx(A,'')
    with Pool(6) as p: r=np.array(p.map(job,range(151)))
    print('const',base.round(2),'activity gain',(r[0]-base).round(2),'shuffled gain pct 50,95,max',(np.percentile(r[1:],[50,95,100])-base).round(2),'p',(1+(r[1:]>=r[0]).sum())/151)
