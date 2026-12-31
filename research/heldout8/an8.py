"""Results of protocol8.md: python an8.py KEY (runs one row; rows can run side by side)"""
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,numpy as np,pandas as pd; from ftest import *; from scipy.stats import fisher_exact
T=pd.read_csv('tab8.csv',dtype={'src':str},keep_default_na=True); T['typ']=T.typ.fillna(''); z=np.load('Z8.npz'); Z=z['Z']; K={'PRIMARY':(T.P>0,2000),'share>.2':(T.share>.2,500),'share<=.2':(T.share<=.2,500),'chi<6':(T.chi<6,500),'e<.01':(T.e<.01,500),'velocities':(T.typ!='',500),'P3<1500':(T.P3<1500,500),'xe<10':(T.xe<10,500)}
k=sys.argv[1]
if k=='counts':
    a=(T.f50>1e-4).values; d=T.det.values; print('above 1e-4: detected %d of %d; below: %d of %d; Fisher p=%.1e'%(d[a].sum(),a.sum(),d[~a].sum(),(~a).sum(),fisher_exact([[d[a].sum(),(a&~d).sum()],[d[~a].sum(),(~a&~d).sum()]],alternative='greater')[1]))
    s=T[T.f16>5*T.ee]; print('strong predictions',len(s),'below 2.5%%: %d, above 97.5%%: %d'%((s.cdf<.025).sum(),(s.cdf>.975).sum())); print('rank corr %.2f'%T[['e','f50']].corr('spearman').iloc[0,1],'median error %.1f s'%T.xe.median(),'median G %.1f'%T.G.median())
    if len(sys.argv)>2: print(T[a|d].sort_values('f50',ascending=False)[['TIC','typ','P','P3','e3','q','share','chi','rs','d1','d2','xe','lt','e','ee','f05','f50','f95','cdf','det']].round(5).to_string())
else:
    m,n=K[k]; m=m.values; u=T[m]; r=test(u.e.values,u.ee.values,np.abs(Z[m]),u['lt'].values,u.slt.values,u.P.values,np.random.default_rng(1),n); i1=np.argmin(abs(AG-1)); print(f"{k:12s} N={r['n']} dlnL={r['stat']:.1f} p={r['p']:.4f} scale={r['med']:.2f} ({r['lo']:.2f}-{r['hi']:.2f}) best={r['alpha']:.2f} cost of 1: {r['prof'].max()-r['prof'][i1]:.1f} circular={r['f']:.2f}")
