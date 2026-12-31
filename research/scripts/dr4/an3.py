"""Held-out test 3, as fixed in protocol3.md."""
import sys,json; sys.path.insert(0,'.'); import numpy as np,pandas as pd
from gridstat import run
def table(H,R,flag=None):
    o=[]
    for r in H.itertuples():
        m,st=R.get(str(r.TIC),(None,'nodata'))
        if not m: continue
        x,d1,d2=m['x'],m['d1'],m['d2']; fl=d2>d1
        if fl: x=-x;d1,d2=d2,d1
        o.append(dict(TIC=r.TIC,src=r.src,P=m['P'],Pc=r.P,Tmag=r.Tmag,q=r.q,K1=r.K1,K2=r.K2,p=r.p,pe=r.pe,x=x,xe=m['xe'],e=np.hypot(1.2*m['xe'],1.5),ns=m['ns'],d1=d1,d2=d2,flip=fl,stype=r.stype,w=r.w,amb=(d2/d1>.955)&(r.p>3)))
    T=pd.DataFrame(o); T['ec']=(T.x-T.p)*np.pi/2/T.P/86400; T['ee']=np.hypot(T.e,T.pe)*np.pi/2/T.P/86400; return T
f=lambda n,u:run(n,u.x,u.e,u.P,u.p,u.pe)
if __name__=='__main__':
    H=pd.read_csv('dr4/sample3.csv',dtype={'src':str}); T=table(H,json.load(open('dr4/res.json'))); T.to_csv('dr4/tab3.csv',index=False)
    U=T[~T.amb&(T.e<10)]; print('measured',len(T),'amb',T.amb.sum(),'e>=10',(T.e>=10).sum(),'both',(T.amb&(T.e>=10)).sum(),'kept',len(U),'period mismatch',(abs(T.P/T.Pc-1)>.01).sum())
    k=sys.argv[1]
    if k=='p': f('PRIMARY held-out 3',U); print(U.sort_values('p')[['TIC','P','q','p','pe','x','e','ns','d1','d2','stype','ec','ee']].round(5).to_string())
    if k=='s': f('e<5',U[U.e<5]); f('SB2 only',U[~U.stype.str.contains('Ecl')]); f('EclSB2 only',U[U.stype.str.contains('Ecl')])
