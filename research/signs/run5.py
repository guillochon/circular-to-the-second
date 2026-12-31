import numpy as np,pandas as pd,json; from sel import sel; from scipy.stats import binomtest
R=sel(); A=R[R.det&(R.e<.01)&(R.f50>1e-5)&R.dir&(R.pw>.9)].copy(); c=np.pi/2/A.P/86400
A['pred']=np.sign(A.lr)*np.sign(np.cos(A.w)); A['meas']=np.sign(A.x*c-A['lt']); A['match']=A.pred==A.meas; A['ecw']=(A.x*c-A['lt'])*1e5; A.to_pickle('sign5.pkl'); g=np.random.default_rng(5)
def rep(n,k):
    u=A[k]; h=u.match.sum(); z=np.array([(g.permutation(u.pred.values)==u.meas.values).sum() for _ in range(20000)]); print(f'{n}: {h} of {len(u)} match; permutation p={(1+(z>=h).sum())/20001:.4f}, binomial p={binomtest(int(h),len(u),.5,alternative="greater").pvalue:.4f}; positive measured {(u.meas>0).sum()}, positive predicted {(u.pred>0).sum()}')
rep('PRIMARY',A.P>0); rep('third>20%',A.share>.2); rep('third<=20%',A.share<=.2); rep('f50>1e-4',A.f50>1e-4); rep('depth ratio<.9',A.dr<.9)
print(A[['P','P3','e3','share','dr','ns','lr','Afit','A0','pw','f50','ecw','ee','pred','meas','match']].round(5).to_string())
W=pd.read_csv('wfit.csv',dtype={'src':str}).set_index('sys'); o=pd.read_csv('../trip/tap/s2.csv',dtype={'source_id':str}); P=pd.read_csv('../ast/pred.csv').set_index('sys')
for s in W[W.new==0].index:
    r=W.loc[s]; q=P.loc[s]; w=o[(o.source_id==r.src)&(o.period>20)&o.solution_type.isin(['Orbital','AstroSpectroSB1','OrbitalAlternative'])].sort_values('significance').arg_periastron.iloc[-1]
    if abs(q.ec)>3*q.ee: print(s,'lr %.1f Afit %.0f+-%.0f A0 %.0f'%(r.lr,r.Afit,r.eA,r.A0),'pred sign',np.sign(r.lr)*np.sign(np.cos(np.radians(w))),'cos w %.2f'%np.cos(np.radians(w)),'measured %.0f+-%.0f'%(q.ec,q.ee),'pred size %.0f'%q.pc)
