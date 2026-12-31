"""Stall test. Every binary in the range counts, eccentric or not; under locking e >= e_stall for all of them."""
import numpy as np,pandas as pd
A=pd.read_csv('pop.csv'); A['M']=A[['m1','m2']].max(axis=1); A['lim']=abs(A.ec)+2*A.ee
lock=lambda e,P0:P0*(e/.4)**(6/31)
print('P reach at e=.01, 3e-5: solar',lock(.01,6),lock(3e-5,6),' 2Msun',lock(.01,10),lock(3e-5,10),' saturated',3.6*(np.array([.01,3e-5])/.4)**(6/41))
f=np.log(1/.01),np.log(1/3e-5); print('linear: e-folds',f,'period ratio inertial P^-19/3:',(f[1]/f[0])**(-3/19),'eq tide P^-16/3',(f[1]/f[0])**(-3/16))
def tail(p,k):  # P(N>=k), Poisson-binomial
    d=np.array([1.]); 
    for q in p: d=np.convolve(d,[1-q,q])
    return d[k:].sum()
def test(nm,u,P0,g=1,thr=1e-4):
    es=np.minimum(.4*(u.P/P0)**(31/6),1)*g; p=2/np.pi*np.arcsin(np.clip(thr/es,0,1)); k=int((u.lim<thr).sum()); print(f'{nm}: N={len(u)} round(<{thr:g})={k} expected under stall <={p.sum():.2f} chance {tail(p.values,k):.1e}'); return
for thr in(1e-4,6e-5):
  for s,B in {'all':A,'DEBCat':A[A.samp=='D']}.items():
    c=B[(B.M<1.3)&(B.P>3)]; h=B[(B.M>=1.3)&(B.P>5)]; h3=B[(B.M>=1.3)&(B.P>3)]
    test(s+' M<1.3 P>3, 6 d',c,6,thr=thr); test(s+' M<1.3 P>3, 6 d, stall/10',c,6,.1,thr); test(s+' M<1.3 P>3, 10 d',c,10,thr=thr); test(s+' M>1.3 P>5, 10 d',h,10,thr=thr); test(s+' M>1.3 P>5, 10 d, stall/10',h,10,.1,thr); test(s+' M>1.3 P>3, 10 d',h3,10,thr=thr)
R=A[(A.lim<1e-4)&(((A.M<1.3)&(A.P>3))|((A.M>=1.3)&(A.P>5)))].copy(); R['stall']=np.where(R.M<1.3,.4*(R.P/6)**(31/6),.4*(R.P/10)**(31/6)); R['stall']=R.stall.clip(upper=1); R=R.merge(pd.read_csv('tide.csv')[['sys','nfold']],on='sys',how='left'); print(R.sort_values('P')[['samp','sys','P','M','ec','ee','lim','stall','nfold']].to_string()); R.to_csv('deep.csv',index=False)
# loophole: sensitivity of per-crossing damping for 2-2.5 Msun
for L in(10,20,40):
  for P in(5,5.5,8.5): w=2*np.pi/P/86400; g=L*3.828e33/(2*1.989e33*(2*6.957e10)**2*w**3)*300; print('L',L,'P',P,'dlne/crossing %.2g'%(np.pi*g/3/min(.4*(P/10)**(31/6),1)**2),end='; ')
