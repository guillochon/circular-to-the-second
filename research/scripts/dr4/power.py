import sys; sys.path.insert(0,'.'); import numpy as np,pandas as pd,psutil; from gridstat import *; from multiprocessing import Pool
U=pd.read_csv('dr4/sample3.csv'); T=pd.read_csv('ho/tab.csv')
def one(a):
    beta,sd=a; g=np.random.default_rng(sd); e=g.choice(T.e.values,len(U)); has=g.random(len(U))<.85; k=has&(e<10)&~((U.p.values>3)&(g.random(len(U))<.15)); u=U[k]; e=e[k]; w=2*u.P.values*86400/np.pi
    ec=np.where(g.random(len(u))<.8,g.normal(0,1.5e-5,len(u)),g.normal(0,.01,len(u))); x=beta*g.normal(u.p.values,u.pe.values)+w*ec+g.normal(0,e)+g.normal(0,2,len(u))
    L=cube(x,e,u.P.values,u.p.values,u.pe.values)[:,::2,::2,::2].sum(0); b=bg[::2]; l=L.max((1,2)); return l[b>0].max()-l[abs(b)<.06].max(),b[l.argmax()],k.sum()
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    with Pool(6) as p: n0=np.array(p.map(one,[(0,i) for i in range(300)],chunksize=10)); n1=np.array(p.map(one,[(1,1000+i) for i in range(300)],chunksize=10))
    th=np.percentile(n0[:,0],95); print('kept median',np.median(n1[:,2]),'power %.2f'%(n1[:,0]>th).mean(),'beta if true',np.percentile(n1[:,1],[2.5,16,50,84,97.5]).round(2))
