import numpy as np,pandas as pd,re
src=open('pop.py').read(); i=src.index("    from multiprocessing.pool"); exec(src[:i],{'__name__':'__main__'},g:={}) if False else None
ns={'__name__':'__main__'}; exec(compile(src[:i],'p','exec'),ns); A=ns['A'];post=ns['post']
A['m']=A[['m1','m2']].max(axis=1); hot=A.m>=1.3
post(A[hot],'hot (M>=1.3)'); post(A[~hot],'cool (M<1.3)')
B=A.copy(); B['p']=0.; post(B,'no light-travel correction')
b=A[A.e<10]; c=(abs(A.ec)<4*A.ee)|(abs(A.ec)<1e-4); print('circ hot/cool',(c&hot).sum(),(c&~hot).sum(),'of',hot.sum(),(~hot).sum())
# simulated check of population limit: inject s=0 and s=3e-5
g=np.random.default_rng(5)
for st in (0,3e-5,6e-5):
    Z=A.copy(); w=2*Z.P*86400/np.pi; core=g.random(len(Z))<.7; Z['x']=Z.p+g.normal(0,Z.pe)+g.normal(0,Z.e)+w*np.where(core,g.normal(0,1,len(Z))*st,g.normal(0,.045,len(Z))); post(Z,'injected s=%g'%st)
O=pd.read_csv('tide.csv'); c=O[~O.ecc]; print('circ',len(c),'nfold<1',(c.nfold<1).sum(),'<8',(c.nfold<8).sum(),'hot',(~c.cool).sum(),'hot nfold<1',((~c.cool)&(c.nfold<1)).sum(),'cool nf<1',(c.cool&(c.nfold<1)).sum(),'r1a max of those',c[c.nfold<1].r1a.max())
