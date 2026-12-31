import numpy as np,pandas as pd
A=pd.read_csv('pop.csv'); T=pd.read_csv('tide.csv')
A=A.merge(T[['sys','nfold','r1a','cool']],on='sys',how='left')
A['circ']=~((abs(A.ec)>4*A.ee)&(abs(A.ec)>1e-4)); A['lim']=abs(A.ec)+2*A.ee
lock=lambda P,P0:0.4*(P/P0)**(31/6); sat=lambda P:0.4*(P/3.6)**(41/6)
A['e6']=lock(A.P,6); A['e10']=lock(A.P,10); A['e10g']=A.e10/np.sqrt(1000)   # 2 Msun scale; generous: t_evol 1e10 instead of 1e7 yr
C=A[A.circ]; print('N',len(A),'circular',len(C),'P>2.5',(C.P>2.5).sum(),'P>3',(C.P>3).sum())
rng=np.random.default_rng(1)
for nm in ('e6','e10','e10g'):
    print(nm,'circular with 95% limit below stall:',(C.lim<C[nm]).sum(),'by >10x',(C.lim<C[nm]/10).sum(),'by>100x',(C.lim<C[nm]/100).sum())
    for lo in (1,2.5,3): 
        c=C[C.P>lo]; r=np.clip(c.lim/np.minimum(c[nm],1),0,1); print('   P>',lo,'N',len(c),'median stall/lim',round(np.median(np.minimum(c[nm],1)/c.lim),1),'log10 prob if all e=stall, random w',round(np.log10(2/np.pi*np.arcsin(r)).sum(),1))
print('extra e-folds needed: median ln(stall/3e-5)',{n:np.round(np.percentile(np.log(np.minimum(C[C.P>2.5][n],1)/2.7e-5),[10,50,90]),1).tolist() for n in('e6','e10','e10g')})
print(C[C.lim<6e-5].sort_values('P')[['sys','P','p','ec','ee','lim','e6','e10','e10g','m1','nfold']].tail(28).round(6).to_string())
H=C[(C.m1>=1.3)&(C.P>2.5)]; print('hot DEBCat P>2.5 circular',len(H),'nfold< needed(e10):',(H.nfold<np.log(H.e10/2.7e-5)).sum(),'needed(generous):',(H.nfold<np.log(np.maximum(H.e10g/2.7e-5,1))).sum())
# convective noise, naive equipartition then calibrated on Phinney e=1.5e-5 at P=10 d
Ms,Rs,Ls,G=1.989e33,6.957e10,3.828e33,6.674e-8
def e_eq(me,R,L,m1,m2,P):
    v=(L*Ls*R*Rs/(me*Ms))**(1/3); a=(G*(m1+m2)*Ms*(P*86400/2/np.pi)**2)**(1/3); return np.sqrt(me*Ms*v*v*a/(G*m1*m2*Ms**2)),v
for f in(1,.5):
  a=(G*1.65*Ms*(10*86400/2/np.pi)**2)**(1/3)/Rs; R=.46*a*(.25/1.65)**(1/3)*f; L=R*R*(5000/5772)**4; e,v=e_eq(7e-3,R,L,.25,1.4,10); k=1.5e-5/e; print('giant R',round(R,1),'naive e',e,'calib',k)
  for nm,x in {'PMS sun 10Myr':(1,1.26,.4,1,1,4),'PMS 2Msun Hayashi R4 L10':(2,4,10,2,1.5,4),'PMS 2Msun thin env .01':(.01,3,12,2,1.5,4),'Sun now':(.02,1,1,1,1,4)}.items(): e,v=e_eq(*x); print('  ',nm,'naive',f'{e:.1e}','calibrated',f'{e*k:.1e}','v',f'{v:.0f}')
