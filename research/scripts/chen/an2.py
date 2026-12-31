"""Analysis of held-out test 2, as fixed in protocol2.md."""
import sys,json; sys.path.insert(0,'.'); import numpy as np,pandas as pd
from gridstat import run
H=pd.read_csv('chen/sample2.csv'); R=json.load(open('chen/res.json')); o=[]
for r in H.itertuples():
    m,st=R[str(r.TIC)]
    if not m: print('not measured',r.TIC,st); continue
    x,d1,d2=m['x'],m['d1'],m['d2']; fl=d2>d1
    if fl: x=-x; d1,d2=d2,d1
    o.append(dict(TIC=r.TIC,P=m['P'],Pc=r.P,q=r.q,M=max(r.M1,r.M2),m1=r.M1,m2=r.M2,p=r.p,pe=3*r.pg,x=x,xe=m['xe'],e=np.hypot(1.2*m['xe'],1.5),ns=m['ns'],d1=d1,d2=d2,amb=(d2/d1>.955)&(abs(r.p)>3),ec_chen=r.e))
T=pd.DataFrame(o); T['ec']=(T.x-T.p)*np.pi/2/T.P/86400; T['ee']=np.hypot(T.e,T.pe)*np.pi/2/T.P/86400; T.to_csv('chen/tab2.csv',index=False)
U=T[~T.amb&(T.e<10)]; print('measured',len(T),'amb',T.amb.sum(),'e>=10',(T.e>=10).sum(),'kept',len(U),'period mismatch',(abs(T.P/T.Pc-1)>.01).sum())
f=lambda n,u:run(n,u.x,u.e,u.P,u.p,u.pe)
f('PRIMARY held-out 2',U)
h=pd.read_csv('ho/tab.csv'); h=h[~h.amb&(h.e<10)]; f('held-out 1+2',pd.concat([h,U]))
pd.set_option('display.width',250); print(U.sort_values('p')[['TIC','P','M','q','p','pe','x','e','ns','d1','d2','ec_chen','ec','ee']].round(5).to_string())
def tail(p,k):
    d=np.array([1.]); 
    for q in p: d=np.convolve(d,[1-q,q])
    return d[k:].sum()
for nm,c,P0 in(('M<1.3 P>3',U[(U.M<1.3)&(U.P>3)],6),('M>=1.3 P>5',U[(U.M>=1.3)&(U.P>5)],10)):
    s=np.minimum(.4*(c.P/P0)**(31/6),.05); p=2/np.pi*np.arcsin(np.clip(1e-4/s,0,1)); L=abs(c.ec)+2*c.ee; k=(L<1e-4).sum(); print(nm,'N',len(c),'round',k,'allowed %.3f'%p.sum(),'chance %.1e'%tail(p.values,k)); print(c[L<1e-4][['TIC','P','M','ec','ee']].round(6).to_string())
