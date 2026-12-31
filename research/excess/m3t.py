"""Third-star masses from the eclipse-timing amplitude (no photocenter dilution) against those used for the predictions; effect on the forced e"""
import numpy as np,pandas as pd,sys; sys.path[:0]=['../trip']; import predict as pr; ps=pr.ps
T=pd.read_pickle('T3.pkl'); W=pd.read_csv('wfit.csv',dtype={'src':str}); W=W[W.new==1].set_index('src'); T['src']=T.src.astype(str); T=T.drop(columns=['ns']).join(W[['ns','lr','Afit','eA','A0','chib','dof','amb']],on='src'); C=499.005; M=(T.m1*(1+T.q)).values; si=np.sin(np.radians(T.i3)).values; G=np.geomspace(.01,40,3000)
def m3of(A,M,P3,si): h=C*(P3/365.25)**(2/3)*si*G/(M+G)**(2/3); return np.interp(A,h,G)
T['Apred']=C*(T.P3/365.25)**(2/3)*si*T.m3/(M+T.m3)**(2/3)
T['m3t']=[m3of(a,m,p,s) for a,m,p,s in zip(abs(T.Afit),M,T.P3,si)]
b=pd.cut(T.share,[0,.03,.2,1]); sel={'loose: |lr|>3, amp S/N>5':(abs(T.lr)>3)&(abs(T.Afit)/T.eA>5),'strict: + chi2/dof<2, >=4 sectors, 1 cycle solution':(abs(T.lr)>3)&(abs(T.Afit)/T.eA>5)&(T.chib/T.dof<2)&(T.ns>=4)&(T.amb==1)}
T['f1']=[ps.ef(r.P,r.m1,r.m1*r.q,r.rs,r.m3,r.P3,r.e3) for r in T.itertuples()]; T['f2']=[ps.ef(r.P,r.m1,r.m1*r.q,r.rs,r.m3t,r.P3,r.e3) if np.isfinite(r.m3t) else np.nan for r in T.itertuples()]
for n,k in sel.items():
    print(n)
    for c,u in T[k].groupby(b[k],observed=True):
        r=u.m3t/u.m3; print('  share',c,'n',len(u),'| timing/used mass',np.percentile(r,[16,50,84]).round(2),'| amplitude ratio',np.percentile(abs(u.Afit)/u.Apred,[16,50,84]).round(2),'| forced e ratio',np.percentile(u.f2/u.f1,[16,50,84]).round(2))
s=sel['strict: + chi2/dof<2, >=4 sectors, 1 cycle solution']; T['det']=(T.e-T['lt'])>3*np.hypot(T.ee,T.slt); pd.set_option('display.width',220)
print(T[s&T.det][['TIC','P','P3','e3','m1','q','share','m3','m3t','eA','Afit','e','lt','f1','f2']].sort_values('share').round(6).to_string(index=False)); T.to_pickle('T4.pkl')
