"""DR4 population: DEBCat + every held-out star with a DR4 (or SB9) double-lined orbit, sign from the velocity phase where it exists; adds the out-of-eclipse variability"""
import sys,json,numpy as np,pandas as pd,psutil,importlib.util as u; sys.path.insert(0,'.'); import act; from multiprocessing import Pool
for f in('ho/res.json','chen/res.json','dr4/res.json'): act.RH.update({k:v for k,v in json.load(open(f)).items()})
def build():
    B=pd.read_csv('ast/all_timed.csv').set_index('sys'); A=pd.read_csv('dr4/signed.csv'); A['sys']='TIC '+A.TIC.astype(str); D=pd.read_csv('pop.csv'); D=D[D.samp=='D'].copy(); T=pd.read_csv('tabD_sap.csv').set_index('sys'); D['xe']=T.xe.loc[D.sys].values; D['src']='DEBCat'
    H=A[A.oks&(A.src!='DR3')&(A.P>1)].copy(); dup=H.sys.isin(D.sys); H=H[~dup]; H['samp']='H'; b=B.loc[H.sys]
    H=pd.DataFrame(dict(samp='H',sys=H.sys.values,P=H.P.values,q=(b[['m1','m2']].min(axis=1)/b[['m1','m2']].max(axis=1)).values,m1=b.m1.values,m2=b.m2.values,rsum=b.rsum.values,dT=np.nan,p=H.ps.values,pe=H.pebest.values,x=H.x.values,e=H.e.values,xe=H.xe.values,src=H.set.values+'/'+H.src.values,sgn=H.s.values))
    Z=pd.concat([D,H],ignore_index=True); f=np.pi/2/Z.P/86400; Z['ec']=(Z.x-Z.p)*f; Z['ee']=np.hypot(Z.e,Z.pe)*f; return Z
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); Z=build(); old=pd.read_csv('act.csv').set_index('sys'); todo=Z[~Z.sys.isin(old.index)]
    with Pool(8) as p: R=dict(p.map(act.job,[(r.sys,'H',r.P,r.rsum) for r in todo.itertuples()],chunksize=2))
    Z['asym']=[old.asym[s] if s in old.index else R[s][0] if R[s] else np.nan for s in Z.sys]; Z['rms']=[old.rms[s] if s in old.index else R[s][1] if R[s] else np.nan for s in Z.sys]; Z['act']=np.hypot(Z.asym,Z.rms); Z['a']=Z.act.fillna(Z.act.median())/1000; Z.to_csv('dr4/pop4.csv',index=False)
    print(len(Z),Z.src.value_counts().to_dict(),'no act',Z.act.isna().sum(),'med ee',Z.ee.median(),'4sig',(Z.ec.abs()>4*Z.ee).sum(),'P>=15',(Z.P>=15).sum(),'median |p| in ecosw',(Z.p.abs()*np.pi/2/Z.P/86400).median(),(Z.p.abs()*np.pi/2/Z.P/86400).max()); d=Z[Z.ec.abs()>4*Z.ee]; print(d[['sys','P','m1','m2','ec','ee']].sort_values('ec',key=abs).round(6).to_string())
