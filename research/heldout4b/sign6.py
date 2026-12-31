"""Sign test with the new masses (rules of protocol5.md, heavier star from iso.py)"""
import numpy as np,pandas as pd; from sel import sel
S=sel(); T=pd.read_pickle('T6_main.pkl').set_index('TIC'); z=np.load('Z6_main.npz'); ix={t:i for i,t in enumerate(T.index)}; R=S[['lr','Afit','eA','A0','dir','pw','w']].join(T,how='inner'); R['ph']=np.maximum(R.pheavy,1-R.pheavy); g=np.random.default_rng(5)
B=R.det&(R.e<.01)&(R.f50>1e-5); print('detected e<.01 f50>1e-5:',B.sum(),'direction',(B&R.dir).sum(),'cos w sure',(B&R.dir&(R.pw>.9)).sum()); A=R[B&R.dir&(R.pw>.9)&(R.ph>.9)].copy(); c=np.pi/2/A.P/86400
A['pred']=np.sign(A.lr)*np.sign(np.cos(A.w))*np.where(A.pheavy>.5,1,-1); A['ecw']=A.x*c-A['lt']; A['meas']=np.sign(A.ecw); A['match']=A.pred==A.meas; A.to_pickle('sign6.pkl')
# expected share of matches if a tilted third star (<40 deg, any node allowed by the inclination) forces every one: taken per star from sign5 where available
def rep(n,k):
    u=A[k]; h=int(u.match.sum()); q=np.array([(g.permutation(u.pred.values)==u.meas.values).sum() for _ in range(20000)]); print(f'{n}: {h} of {len(u)}, permutation p={(1+(q>=h).sum())/20001:.4f}; positive measured {(u.meas>0).sum()}, predicted {(u.pred>0).sum()}')
rep('PRIMARY',A.P>0); rep('f50>1e-4',A.f50>1e-4); rep('share>.2',A.share>.2); rep('within factor 3 in size',(A.ecw.abs()/A.f50).between(1/3,3)); rep('predicted range includes it',(A.ecw.abs()>=.5*A.f05)&(A.ecw.abs()<=2*A.f95))
print(A[['P','P3','e3','i3','q','share','f05','f50','f95','ecw','ee','lr','pw','ph','match']].sort_values('f50').round(5).to_string())
