import numpy as np,pandas as pd
from pop import A
from gridstat import run,cube,best,bg
u=A
run('combined',u.x,u.e,u.P,u.p,u.pe,nb=2000,np_=300)
C=cube(u.x,u.e,u.P,u.p,u.pe); L=C.sum(0); from gridstat import sg,fg
for nm,b in (('with LT',1),('no LT',0)):
    i=abs(bg-b).argmin(); M=L[i]; j=np.unravel_index(M.argmax(),M.shape); pr=np.exp(M-M.max()).max(1); print(nm,'s=%.2e f=%.2f lnL=%.1f'%(sg[j[0]],fg[j[1]],M.max()),'s range dlnL<2:',sg[pr>np.exp(-2)][[0,-1]])
n=(abs(u.ec)<4*u.ee)|(abs(u.ec)<1e-4); print('circular group',n.sum(),'of',len(u)); d=u[n]; z=(d.x-d.p)/np.hypot(d.e,d.pe); print('rms pull',np.sqrt((z**2).mean()),'chi2/n',(z**2).sum(),len(d))
big=d[abs(d.p)>4]; print('p>4 circular N',len(big),'chi2 LT',(((big.x-big.p)/np.hypot(big.e,big.pe))**2).sum(),'none',((big.x/big.e)**2).sum()); w=1/np.hypot(big.e,big.pe)**2; print('ratio',(big.x*big.p*w).sum()/(big.p**2*w).sum(),(big.p**2*w).sum()**-.5)
b8=pd.read_csv('budget8.csv'); r=b8[b8.sys!='YZ Cas']; w=1/r.err**2; print('w/o YZ ratio',(r.x*r.pred*w).sum()/(r.pred**2*w).sum(),(r.pred**2*w).sum()**-.5,'chi2',((r.x-r.pred)**2*w).sum(),(r.x**2*w).sum())
h=A[A.samp=='H']; c=h[(abs(h.ec)<4*h.ee)|(abs(h.ec)<1e-4)]; c=c[c.p>3]; print('heldout p>3 circ',len(c),(c.x*c.p/c.e**2).sum()/(c.p**2/c.e**2).sum(),(c.p**2/c.e**2).sum()**-.5); print(c[['sys','p','x','e']])
# correction equivalent e
print('lt-equiv ecosw range',np.percentile(abs(A.p)*np.pi/2/A.P/86400,[50,84,100]))
