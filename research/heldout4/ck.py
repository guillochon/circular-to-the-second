import sys,numpy as np,pandas as pd; from an4 import go
T=pd.read_csv('tab4.csv'); Z=np.load('Z4.npy'); k=sys.argv[1]
if k=='a': go('P<3',T,Z,T.P<3,500); go('P3<1500',T,Z,T.P3<1500,500)
if k=='b': go('with Gaia eclipse',T,Z,T.cats.str.contains('veb'),500); go('no Gaia eclipse',T,Z,~T.cats.str.contains('veb'),500)
if k=='c': go('xe<10 s',T,Z,T.xe<10,500); go('d2>0.01',T,Z,T.d2>.01,500)
if k=='d':
    from scipy.stats import rankdata
    v=dict(e=T.e,f=T.f50,P=T.P,dr=T.dr,ee=T.ee,P3=T.P3,d2=T.d2,MG=T.MG,e3=T.e3); R=pd.DataFrame({a:rankdata(b) for a,b in v.items()}); print(R.corr().round(2).to_string())
    pc=lambda x,y,c:np.corrcoef(*[R[q]-np.c_[np.ones(len(R)),R[c]]@np.linalg.lstsq(np.c_[np.ones(len(R)),R[c]],R[q],rcond=None)[0] for q in(x,y)])[0,1]
    print('partial e~f given P,dr,ee,d2,MG',round(pc('e','f',['P','dr','ee','d2','MG']),3),' e~P3 given same',round(pc('e','P3',['P','dr','ee','d2','MG']),3)); s=T.e>3*T.ee; print('detected 3 sigma',s.sum(),'of',len(T)); T['r']=T.e/T.f50; print(T[s].groupby(pd.cut(T[s].f50,[0,1e-7,1e-6,1e-5,1e-4,1e-2])).e.describe()[['count','25%','50%','75%']]); print((~s).groupby(pd.cut(T.f50,[0,1e-7,1e-6,1e-5,1e-4,1e-2])).agg(['sum','count']))
    print(T[(T.TIC.isin([260161144,441602378,413878613]))].T.to_string())
