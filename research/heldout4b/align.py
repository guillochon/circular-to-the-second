"""Aligned fraction of the outer orbits with the estimator of Tokovinin (2026, Sect. 3.5): fa=(N1-0.6 N2)/N, N1: |cos i|<0.3, N2: |cos i|>0.5"""
import os,numpy as np,pandas as pd
d=os.path.dirname(os.path.abspath(__file__)); S=pd.read_csv(d+'/../heldout4/sample4.csv'); T=pd.read_pickle(d+'/T6_main.pkl'); S['kept']=S.TIC.isin(T.TIC)
def row(n,u):
    c=np.abs(np.cos(np.radians(u.i3))); a,b,N=(c<.3).sum(),(c>.5).sum(),len(u); e=(abs(u.i3-90)<=15).sum()
    print(f'{n:28s} N={N:3d} fa={(a-.6*b)/N:.3f}+-{np.sqrt(a+.36*b)/N:.3f}  within 15 deg of edge-on {e} (random {N*np.sin(np.radians(15)):.1f})')
K=S[S.kept]; row('parent',S); row('timed',K); row('not kept',S[~S.kept]); row('timed, P3<1000 d',K[K.P3<1000]); row('timed, P3>1000 d',K[K.P3>=1000]); row('parent, eclipse depth known',S[S.dep.notna()]); row('parent, no depth',S[S.dep.isna()])
