"""After the fact: what match rate should forced eccentricity give, and do the misses depend on tilt or depth ratio?"""
import sys; sys.path[:0]=['../trip','../ast']; import numpy as np,pandas as pd,os
from scipy.stats import beta
A=pd.read_pickle('sign5.pkl'); H=pd.read_csv('../trip/sample4.csv').set_index('TIC'); A['i3']=H.i3[A.index]; A['tilt']=abs(90-A.i3)
os.chdir('../trip'); import predict as pr, tilt as tl; g=np.random.default_rng(1); K=400; T=pd.read_pickle('../four/T2.pkl').set_index('TIC'); P=[];C=[]
for t,r in A.iterrows():
    u=T.loc[t]; L=max(-np.log(r.dr),.003); m1=u.m1*np.exp(g.normal(0,.12,K)); z=10**np.clip(pr.cA+pr.cB*np.log10(L)+g.normal(0,pr.cS,K),-4,np.log10(.6)); q=(1-z)/(1+z); m2=m1*q; w=g.normal(r.w,np.radians(min(H.dom[t],100)),K); gx=pr.ps.prec(r.P,m1,m2,u.rs)
    m3=np.full(K,r.m3); e3=np.full(K,min(r.e3,.85)); y=[]
    for lab,dO in(('any node',g.uniform(-np.pi,np.pi,K)),('within 40',None)):
        if dO is None: dO=np.radians(g.uniform(-60,60,K))
        v,e,tt=tl.forced(r.P,m1,m2,m3,r.P3,e3,w,np.radians(90),np.radians(r.i3),dO,gx); ok=(e<.02)&np.isfinite(v)&((tt<40) if lab!='any node' else True)
        y.append(np.mean(np.sign(v[ok])==np.sign(np.cos(r.w))) if ok.sum()>50 else np.nan)
    P.append(y[0]); C.append(y[1])
A['p_any']=P; A['p_40']=C
print(A[['P','P3','share','dr','i3','tilt','match','p_any','p_40']].round(2).to_string()); print('expected match share: any node %.2f; tilt<40 %.2f'%(A.p_any.mean(),A.p_40.mean()))
for f in(1,.8,.6): p=f*A.p_40.fillna(.5)+(1-f)*.5; print('if share %.1f of detections is forced, tilt<40: expected %.1f of 18'%(f,p.sum()))
n,k=len(A),int(A.match.sum()); print('95%% range of match rate %.2f-%.2f'%(beta.ppf(.025,k,n-k+1),beta.ppf(.975,k+1,n-k)))
for nm,q in(('tilt<20',A.tilt<20),('tilt>=20',A.tilt>=20),('dr<.8',A.dr<.8),('dr<.8 & tilt<30',(A.dr<.8)&(A.tilt<30)),('dr<.8 share>.2',(A.dr<.8)&(A.share>.2)),('P3/P>100',A.P3/A.P>100)): print(nm,A.match[q].sum(),'of',q.sum())
