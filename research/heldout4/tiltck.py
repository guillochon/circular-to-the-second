"""post hoc: does the scale alpha depend on how edge-on the outer orbit is? argument: edge | tilted"""
import sys,numpy as np,pandas as pd; from an4 import go
T=pd.read_csv('tab4.csv'); Z=np.load('Z4.npy'); k=abs(T.i3-90)<15; s=T.f50>1e-4; print(sys.argv[1],'strong detected',((T.e-T['lt']>3*np.hypot(T.ee,T.slt))&s&(k if sys.argv[1]=='edge' else ~k)).sum(),'of',(s&(k if sys.argv[1]=='edge' else ~k)).sum()); go(sys.argv[1],T,Z,k if sys.argv[1]=='edge' else ~k,500)
