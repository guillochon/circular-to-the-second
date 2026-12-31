import sys; sys.path[:0]=['../trip']; import numpy as np,pandas as pd; from ftest import *
T=pd.read_pickle('T2.pkl'); K=np.load('koz.npz'); s=T.share.values; e3=(T.gx/T.g1).values; S=dict(hi=s>.2,mid=(s>.03)&(s<=.2),lo=s<=.03,cap=e3<3)
k=S[sys.argv[1]]; kind=sys.argv[2]; f=K['f0'].copy() if kind=='coplanar' else K['f'].copy()
if kind=='tilt<39': f=np.where(K['t']<39,f,np.nan); f=np.array([np.where(np.isfinite(r),r,np.random.default_rng(1).choice(r[np.isfinite(r)],len(r))) if np.isfinite(r).sum()>5 else c for r,c in zip(f,K['f0'])])
r=test(T.e.values[k],T.ee.values[k],f[k],T['lt'].values[k],T.slt.values[k],T.P.values[k],np.random.default_rng(1),1); i=np.argmin(abs(AG-1)); print(sys.argv[1:],'N',k.sum(),'dlnL at the predicted size %.1f, best %.1f, scale %.2f (%.2f-%.2f)'%(r['prof'][i1] if 0 else r['prof'][i],r['stat'],r['med'],r['lo'],r['hi']))
