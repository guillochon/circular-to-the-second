import numpy as np, pandas as pd, sys
from mainK import *
R=pd.read_csv('resK.csv'); 
def rep(n,r):
    b=fit(r);z=fitb0(r); print(f"{n}: N={len(r)} beta={b.x[0]:.3f} s={np.exp(b.x[1]):.2e} f={1/(1+np.exp(-b.x[2])):.2f} dlnL(beta=0)={z.fun-b.fun:.1f}",flush=True); return b
A=R[~(R.e>0.02)]
b=rep('main',A); rep('no 5738698',A[A.KIC!=5738698]); rep('q>0.3',A[(A.q>0.3)]); rep('q<0.3',A[A.q<0.3])
c=A[abs(A.p)<3]; print('controls',len(c),'mean',c.x.mean(),'median',c.x.median(),'MAD sd',1.4826*np.median(abs(c.x-c.x.median())))
h=A[A.p>10]; print('median x/p p>10',np.median(h.x/h.p),len(h))
