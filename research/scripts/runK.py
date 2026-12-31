import pandas as pd, numpy as np
from gridstat import run
R=pd.read_csv('resK.csv'); A=R[~(R.e>0.02)]
def r(n,a,**k): run(n,a.x,a.xe,a.P,a.p,a.pe,**k)
r('MAIN K',A,np_=600); r('no KIC5738698',A[A.KIC!=5738698],np_=50); r('q>=0.3',A[A.q>=.3],np_=200); r('q<0.3',A[A.q<.3],np_=200); r('POSTHOC xe<3s',A[A.xe<3],np_=600)
