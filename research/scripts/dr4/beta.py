import sys; sys.path.insert(0,'.'); import numpy as np,pandas as pd
from gridstat import run
A=pd.read_csv('dr4/all_heldout.csv').drop(columns=['cat']); s=pd.read_csv('dr4/sign.csv').set_index('TIC').s; A['s']=A.TIC.map(s); A['ps']=np.where(A.s.notna(),A.s*A.pbest.abs(),A.pbest)
# with the sign known there is no need for the ambiguity cut
A['oks']=(A.e<10)&(A.s.notna()|~A.amb); A.to_csv('dr4/signed.csv',index=False)
f=lambda n_,u,nb=1500:run(n_,u.x,u.e,u.P,u.ps,u.pebest,nb=nb,np_=1000)
U=A[A.oks]; k=sys.argv[1]
if k=='0': f('H3, phase-signed stars only',U[(U.set=='H3')&U.s.notna()])
if k=='1': f('H1, phase-signed',U[(U.set=='H1')&U.s.notna()])
if k=='2': f('H3 all (signed where possible)',U[U.set=='H3'])
if k=='3': f('H1+H2+H3 phase-signed',U[U.s.notna()],1000)
if k=='4':
    f('H2, phase-signed',U[(U.set=='H2')&U.s.notna()]); z=U[U.s.notna()]; print(len(z),'kept, neg sign',(z.s<0).sum())
