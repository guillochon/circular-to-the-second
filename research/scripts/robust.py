import numpy as np,pandas as pd,json,sys
from gridstat import *
T=pd.read_csv('tabD_sap.csv'); U=T[~T.amb]; G=U[U.xe<5].reset_index(drop=True)
run('D xe<5, 5000 perm',G.x,G.xe,G.P,G.p,G.pe,np_=1500,nb=2000)
run('D xe<5, no EPIC/KIC dup, unequal masses only |p|>3',*[G[abs(G.p)>3][c] for c in('x','xe','P','p','pe')],np_=300)
C=cube(G.x,G.xe,G.P,G.p,G.pe); T0=C.sum(0); L=[(best(T0-C[i])[0],G.sys[i]) for i in range(len(G))]; L.sort(); print('leave-one-out beta range',L[:3],L[-3:])
# robustness to spherical-weight: post-hoc error floor 3 s added
run('D xe<5 + 3 s floor (post hoc)',G.x,np.hypot(G.xe,3),G.P,G.p,G.pe,np_=300)
# common constant offset allowed?
r=[]
for off in np.arange(-6,7,1.): c=cube(G.x-off,G.xe,G.P,G.p,G.pe).sum(0); b=best(c); r.append((off,round(b[0],2),round(b[3],1)))
print('constant offset scan (off,beta,lnL)',r)
H=G[abs(G.x)<.02*G.P*86400].sort_values('p'); H['ecos']=H.ec*1e5; H['e_ecos']=H.ece*1e5; pd.set_option("display.width",200)
print(H[['sys','P','V','q','rsum','p','x','xe','ns','ecos','e_ecos']].round(2).to_string())
