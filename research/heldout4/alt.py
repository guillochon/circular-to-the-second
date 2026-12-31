"""post hoc: does closeness alone do as well? prediction with mu and e3 of every star set to the sample medians; also detection against closeness"""
import numpy as np,pandas as pd; from an4 import go; from predict import draws
T=pd.read_csv('tab4.csv'); H=pd.read_csv('sample4.csv').set_index('TIC'); g=np.random.default_rng(4); Z=[]
for r in T.itertuples():
    h=H.loc[r.TIC]; rs=min(max(np.sin(np.pi*min(h.w,.2)) if np.isfinite(h.w) else .25,.08),.5); v,_,_=draws(dict(P=r.P,MG=r.MG,L=-np.log(T.dr.median()),rsum=rs,P3=h.P3,dP3=h.dP3,e3=T.e3.median(),de3=.15,a0=h.a0,plx=h.plx,w=h.om,dw=999,m3rv=r.m3),1000,g); Z.append(abs(v))
go('closeness only',T,np.array(Z),None,500); go('full',T,np.load('Z4.npy'),None,500)
c=(T.P/T.P3)*T.m3; T['c']=c; s=T[(T.f50<1e-4)]; k=c>c.median(); d=T.e>3*T.ee
for nm,q in(('close & unequal(dr<.8)',k&(T.dr<.8)),('close & equal',k&(T.dr>=.8)),('wide & unequal',~k&(T.dr<.8)),('wide & equal',~k&(T.dr>=.8)),('close e3>.35',k&(T.e3>.35)),('close e3<.35',k&(T.e3<=.35))): print(nm,'detected',(d&q).sum(),'of',q.sum(),'median e',f'{T.e[q].median():.1e}')
i=T.TIC.isin([260161144]); print(np.array(__import__("json").load(open("res4.json"))["260161144"][0]["xs"]).round(2).tolist())
