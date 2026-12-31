import sys,json; sys.path.insert(0,'.'); import numpy as np,pandas as pd
from gridstat import run
def table(f='ho/res.json',s='ho/heldout_sample.csv'):
    H=pd.read_csv(s); R=json.load(open(f)); o=[]
    for r in H.itertuples():
        m,st=R.get(str(r.TIC),(None,'nodata'))
        if not m: print('not measured',r.TIC,st); continue
        x,d1,d2=m['x'],m['d1'],m['d2']; fl=d2>d1
        if fl: x=-x;d1,d2=d2,d1
        o.append(dict(TIC=r.TIC,cat=r.cat,Tmag=r.Tmag,P=m['P'],q=r.q,p=r.p,pe=r.pe,x=x,xe=m['xe'],e=np.hypot(1.2*m['xe'],1.5),ns=m['ns'],d1=d1,d2=d2,flip=fl,cDp=r.Dp,cDs=r.Ds,amb=(d2/d1>.955)&(r.p>3)))
    T=pd.DataFrame(o); T['ec']=(T.x-T.p)*np.pi/2/T.P/86400; T['ece']=T.e*np.pi/2/T.P/86400; return T
if __name__=='__main__':
    T=table(); T.to_csv('ho/tab.csv',index=False); print(len(T),'amb',T.amb.sum(),'e>=10',(T.e>=10).sum()); U=T[~T.amb&(T.e<10)]
    f=lambda n,u:run(n,u.x,u.e,u.P,u.p,u.pe,nb=2000,np_=2000)
    f('PRIMARY held-out',U); f('e<5',U[U.e<5]); f('Gaia',U[U.cat!='sb9']); 
    if (U.cat=='sb9').sum()>5: f('SB9',U[U.cat=='sb9'])
    print(U.sort_values('p')[['TIC','cat','P','Tmag','q','p','pe','x','e','ns','d1','d2','flip','ec','ece']].round(5).to_string()); print(T[T.amb|(T.e>=10)][['TIC','P','p','x','e','d1','d2']].round(3).to_string())
