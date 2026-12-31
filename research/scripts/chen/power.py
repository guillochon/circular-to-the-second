"""Power of a Chen+2026 held-out test with the loss rate and errors actually seen in the first held-out test."""
import sys,json; sys.path.insert(0,'.'); import numpy as np,pandas as pd,psutil; from gridstat import *; from multiprocessing import Pool
m=pd.read_csv('chen/c1.csv'); m['wid']=(m.R1+m.R2)/m.a
m['evol']=((m.R1>2.5)&(m.Teff1<5500))|((m.R2>2.5)&(m.Teff2<5500)); T=pd.read_csv('ho/tab.csv')
U=m[(m.nsec>0)&~m.evol&(m.q>.5)&(m.wid<.4)].copy()
if __name__=='__main__':
    print('usable list',len(U),'|p|>3',(abs(U.p)>3).sum(),'|p|>5',(abs(U.p)>5).sum(),'median pg',U.pg.median().round(2),'p range',U.p.min().round(1),U.p.max().round(1)); print('first test errors pct 10,25,50,75',np.percentile(T.e,[10,25,50,75]).round(1),'kept',(~T.amb&(T.e<10)).mean().round(2))
    E=T.e.values
def one(a):
    beta,sd=a; g=np.random.default_rng(sd); e=g.choice(T.e.values,len(U)); k=(e<10)&~((abs(U.p.values)>3)&(g.random(len(U))<.08)); u=U[k]; e=e[k]; w=2*u.P.values*86400/np.pi
    ec=np.where(g.random(len(u))<.8,g.normal(0,1.5e-5,len(u)),g.normal(0,.01,len(u))); x=beta*g.normal(u.p.values,u.pg.values)+w*ec+g.normal(0,e)+g.normal(0,2,len(u))
    L=cube(x,e,u.P.values,u.p.values,u.pg.values)[:,::2,::2,::2].sum(0); b=bg[::2]; l=L.max((1,2)); return l[b>0].max()-l[abs(b)<.06].max(),b[l.argmax()],k.sum()
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    with Pool(6) as p: n0=np.array(p.map(one,[(0,i) for i in range(400)],chunksize=10)); n1=np.array(p.map(one,[(1,1000+i) for i in range(400)],chunksize=10))
    th=np.percentile(n0[:,0],95); print('kept median',np.median(n1[:,2]),'power at p<0.05: %.2f'%(n1[:,0]>th).mean(),'beta spread if true',np.percentile(n1[:,1],[2.5,16,50,84,97.5]).round(2),'if zero',np.percentile(n0[:,1],[2.5,50,97.5]).round(2))
