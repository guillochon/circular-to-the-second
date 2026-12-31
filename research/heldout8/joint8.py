"""Joint fit of the 136 and the 188 triples (reported in protocol8.md), and free-eccentricity counts"""
import os,sys; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,pandas as pd; from ftest import *
A=pd.read_pickle('../four/T6_main.pkl'); ZA=np.load('../four/Z6_main.npz')['Z']; B=pd.read_csv('tab8.csv'); ZB=np.load('Z8.npz')['Z']; c=['TIC','P','e','ee','lt','slt','f50','det','share','P3']; T=pd.concat([A[c],B[c]],ignore_index=True); Z=np.r_[ZA,ZB]
s=T.f50>1e-4; print('all',len(T),'overlap TIC',T.TIC.duplicated().sum(),'above 1e-4 %d of %d; below %d of %d'%(T.det[s].sum(),s.sum(),T.det[~s].sum(),(~s).sum()))
print('new: |e cos w|>0.01:',(B.e>.01).sum(),'; detections >1e-4 inside 5-95%%: %d of %d; above by >3: %d'%(((B.e>=B.f05-3*B.ee)&(B.e<=B.f95+3*B.ee))[B.det&(B.f50>1e-4)].sum(),(B.det&(B.f50>1e-4)).sum(),(B.e>3*B.f50)[B.det&(B.f50>1e-4)].sum()))
r=test(T.e.values,T.ee.values,np.abs(Z),T['lt'].values,T.slt.values,T.P.values,np.random.default_rng(1),200); print('joint dlnL=%.1f p=%.4f scale=%.2f (%.2f-%.2f)'%(r['stat'],r['p'],r['med'],r['lo'],r['hi']))
