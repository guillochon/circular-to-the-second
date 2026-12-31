"""Ceiling on convective excitation for every system with a detected eccentricity: each star taken as convective throughout, density scale height, all eddies"""
import sys,os,numpy as np,pandas as pd; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import convection as c; R=H+'/../../paper/data/'
Tm=c.T; Z=pd.read_csv(R+'pop_dr4.csv'); Z=Z[Z.ec.abs()>4*Z.ee]; Z['det']=Z.ec.abs(); A=pd.concat([Z[['P','m1','m2','rsum','det']].assign(s='159')]+[pd.read_csv(R+f).query('det').assign(s=n,m2=lambda d:d.m1*d.q,rsum=lambda d:d.rs).drop(columns='det').rename(columns={'e':'det'})[['P','m1','m2','rsum','det','s']] for f,n in(('triples_measured.csv','136'),('triples_new.csv','188'))]); A[['m1','m2']]=np.sort(A[['m1','m2']].values,1)[:,::-1]
o=[]
for r in A.itertuples():
    a=4.2083*((r.m1+r.m2)*r.P**2)**(1/3); q=r.m2/r.m1; k=q**.8; b=0
    for m,x in((r.m1,1/(1+k)),(r.m2,k/(1+k))):
        Rr=r.rsum*a*x; Te=np.interp(m,Tm.M,Tm['T']); L=Rr**2*(Te/5772)**4; s=c.poly(m,Rr,L); b=max(b,c.ecc(c.E(s[0],s[1],s[2]*5/3,s[3]),r.P,r.m1,r.m2))
    o.append(b)
A['ceil']=o; A['ratio']=A.ceil/A.det; print(len(A),'m1',A.m1.min(),A.m1.max()); print('ceiling percentiles 50 95 100',np.percentile(A.ceil,[50,95,100])); k=A.det>1e-4; print('detections above 1e-4:',k.sum(),'ceiling above measured:',(A.ratio[k]>=1).sum(),'max ratio',A.ratio[k].max()); print(A[k].sort_values('ratio').tail(6).to_string())
for lo,hi in((0,1),(1,1.3),(1.3,2),(2,9)): u=A[(A.m1>=lo)&(A.m1<hi)]; print(lo,hi,len(u),'max ceiling %.1e'%u.ceil.max())
