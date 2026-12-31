"""all held-out stars with Gaia DR4 velocities"""
import sys,json; sys.path.insert(0,'.'); sys.path.insert(0,'dr4'); import numpy as np,pandas as pd
from gridstat import run
f0=86400/np.pi/299792.458
i=pd.read_csv('ast/ids4.csv',dtype=str).drop_duplicates('sys').set_index('sys')
g=pd.read_csv('ast/tap/a_o2.csv',dtype={'source_id':str}); s=g[g.semi_amplitude_secondary.notna()]; V={}
for z in s.itertuples(): V.setdefault(z.source_id,[]).append((z.period,z.semi_amplitude_primary,z.semi_amplitude_primary_error,z.semi_amplitude_secondary,z.semi_amplitude_secondary_error,z.solution_type))
for z in g[g.solution_type=='EclipsingSpectroSB2'].itertuples(): V.setdefault(z.source_id,[]).append((z.period,z.semi_amplitude_primary,0.,z.semi_amplitude_primary/z.mass_ratio,z.semi_amplitude_primary*z.mass_ratio_error/z.mass_ratio**2,z.solution_type))
m=pd.read_csv('ast/tap/a_om.csv',dtype={'source_id':str})
for z in m[m.solution_type=='SB2SB1'].itertuples(): V[z.source_id]=[(z.period,z.semi_amplitude_primary,z.semi_amplitude_primary_error,z.semi_amplitude_secondary,z.semi_amplitude_secondary_error,'SB2SB1')]
def vel(sys_,P):
    d=i.dr4.get(sys_); c=[v for v in V.get(d,[]) if abs(v[0]/P-1)<.01]
    return min(c,key=lambda v:np.hypot(v[2],v[4]) if v[2]>0 else 9+v[4]) if c else None
h=pd.read_csv('ho/tab.csv'); c=pd.read_csv('chen/tab2.csv'); n=pd.read_csv('dr4/tab3.csv')
K3=pd.read_csv('ho/heldout_sample.csv').set_index('TIC'); C3=pd.read_csv('chen/sample2.csv').set_index('TIC'); o=[]
for nm,T in(('H1',h),('H2',c),('H3',n)):
    for r in T.itertuples():
        v=vel('TIC %d'%r.TIC,r.P); d=dict(set=nm,TIC=r.TIC,P=r.P,x=r.x,xe=r.xe,e=r.e,d1=r.d1,d2=r.d2,p3=r.p,pe3=r.pe,cat=getattr(r,'cat',nm))
        if v:
            d.update(K1=v[1],K2=v[3],p=np.sign(r.p if nm=='H2' and abs(r.p)>0 else 1)*r.P*f0*abs(v[3]-v[1]),pe=r.P*f0*np.hypot(v[2],v[4]),q=min(v[1],v[3])/max(v[1],v[3]),st=v[5])
            if nm=='H2': # keep Chen's label of the deeper-eclipse star: signed DR3 difference sets the sign only where it is significant
                pass
        o.append(d)
A=pd.DataFrame(o); A['has4']=A.p.notna(); A['src']=np.where(A.has4,'DR4',np.where(A.cat=='sb9','SB9','DR3')); A['pbest']=A.p.fillna(A.p3); A['pebest']=A.pe.fillna(A.pe3); A['amb']=(A.d2/A.d1>.955)&(A.pbest.abs()>3); A['ok']=~A.amb&(A.e<10)
A.to_csv('dr4/all_heldout.csv',index=False)
f=lambda n_,u:run(n_,u.x,u.e,u.P,u.pbest,u.pebest)
if __name__=='__main__':
    U=A[A.ok]; a1=U[U.set=='H1']; k=sys.argv[1]
    if k=='0':
        print(A.groupby(['set','src','ok']).size()); b=A[A.has4&(A.set!='H3')]; print('DR4-DR3 prediction diff: median',(b.p.abs()-b.p3.abs()).median(),'rms/err',np.sqrt(np.mean(((b.p.abs()-b.p3.abs())/np.hypot(b.pe,b.pe3))**2)))
        D=pd.read_csv('tabD_sap.csv'); D=D[(D.q>.0)]; big=D[(abs(D.p)>3)&(D.dT.abs()>.002)]; hv=np.where(D.m1>=D.m2,1,-1); w=(hv*D.dT<0); print('DEBCat: heavier star cooler, all %d/%d; |p|>3 s: %d/%d; |p|>3 & depth unambiguous %d/%d'%(w[D.dT!=0].sum(),(D.dT!=0).sum(),w[big.index].sum(),len(big),(w&~D.amb)[big.index].sum(),(~D.amb)[big.index].sum()))
        kk=D.loc[big.index]; kk=kk[~kk.amb]; print('dilution weighted by p^2: ',1-2*(kk.p**2*w[kk.index]).sum()/(kk.p**2).sum())
    if k=='1': f('H1 DR4+SB9',a1[a1.src!='DR3']); f('H1 DR4 only',a1[a1.src=='DR4'])
    if k=='2': f('H1 DR4+SB9+DR3 where no DR4',a1); f('H2 DR4',U[(U.set=='H2')&U.has4])
    if k=='3': f('all held-out DR4',U[U.has4])
    if k=='4': f('all held-out, DR4 or SB9',U[U.src!='DR3'])
    if k=='5': f('H1+H2+H3 every star',U)
