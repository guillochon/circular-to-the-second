"""POST HOC, after seeing held-out test 2: what would a true delay have given with these 23 stars? Which stars matter?"""
import sys; sys.path.insert(0,'.'); import numpy as np,pandas as pd,psutil
from gridstat import *; from multiprocessing import Pool
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
T=pd.read_csv('chen/tab2.csv'); U=T[~T.amb&(T.e<10)].copy(); i=np.arange(len(bg)); 
def stat(x,u,pe): L=cube(x,u.e,u.P,u.p,pe).sum(0); l=L.max((1,2)); o=l[bg>0].max()-l[abs(bg)<.06].max(); return bg[l.argmax()],o,l.max()-l[abs(bg-1).argmin()]
def sim(a):
    beta,sd=a; g=np.random.default_rng(sd); w=2*U.P.values*86400/np.pi; ec=np.where(g.random(len(U))<.8,g.normal(0,1.5e-5,len(U)),g.normal(0,.01,len(U)))
    return stat(beta*g.normal(U.p.values,U.pe.values/3)+w*ec+g.normal(0,U.e.values),U,U.pe)
if __name__=='__main__':
    ob=stat(U.x,U,U.pe); print('observed',ob)
    with Pool(6) as p: a=np.array(p.map(sim,[(1,k) for k in range(600)],chunksize=20)); z=np.array(p.map(sim,[(0,9000+k) for k in range(600)],chunksize=20))
    th=np.percentile(z[:,1],95); print('actual power %.2f'%(a[:,1]>th).mean(),'true delay: beta pct',np.percentile(a[:,0],[2.5,16,50,84,97.5]).round(2),'P(beta<=obs)=%.3f'%(a[:,0]<=ob[0]+1e-9).mean(),'P(dlnL(1)>=obs)=%.3f'%(a[:,2]>=ob[2]).mean(),'| no delay P(beta<=obs)=%.3f'%(z[:,0]<=ob[0]+1e-9).mean())
    print('pe x1/3',np.round(stat(U.x,U,U.pe/3),2)); V=U[U.pe<U.e]; print('pe<e only',len(V),np.round(stat(V.x,V,V.pe),2))
    for t in U.TIC: V=U[U.TIC!=t]; s=stat(V.x,V,V.pe); (abs(s[0]-ob[0])>.15 or abs(s[2]-ob[2])>.8) and print('  without',t,np.round(s,2))
    print('expected info: sum (p/sig)^2 =%.1f'%(U.p**2/(U.e**2+U.pe**2+(3e-5*2*U.P*86400/np.pi)**2))[abs(U.x-U.p)<60].sum(),' first test:',end=''); h=pd.read_csv('ho/tab.csv'); h=h[~h.amb&(h.e<10)]; print('%.1f'%(h.p**2/(h.e**2+h.pe**2+(3e-5*2*h.P*86400/np.pi)**2))[abs(h.x-h.p)<60].sum())
