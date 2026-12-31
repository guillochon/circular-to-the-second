"""which star is behind at the deeper eclipse, from the phase of the Gaia DR4 velocity orbit (never uses the measured offset)"""
import sys,json; sys.path.insert(0,'.'); import numpy as np,pandas as pd,glob,re
i=pd.read_csv('ast/ids4.csv',dtype=str).drop_duplicates('sys').set_index('sys'); cl=dict(source_id=str)
o=pd.read_csv('ast/tap/a_o2.csv',dtype=cl); o=o[o.semi_amplitude_secondary.notna()]; m=pd.read_csv('ast/tap/a_om.csv',dtype=cl); m=m[m.solution_type=='SB2SB1']; V={z.source_id:z for z in o.itertuples()}; V.update({z.source_id:z for z in m.itertuples()})
REF=2457936.875-2457000   # J2017.5 in BTJD
def tconj(z,P):           # time when star 1 is behind: omega+nu=90 deg
    e=z.eccentricity; nu=np.pi/2-np.radians(z.arg_periastron); E=2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(nu/2)); return REF+z.t_periastron+(E-e*np.sin(E))*P/2/np.pi
def fold(files,P,t0s):
    ph=[];y=[]
    for f in files:
        d=np.load(f); g=np.isfinite(d['sap'])&(d['sap']>0); t=d['t'][g]; s=d['sap'][g]/np.median(d['sap'][g]); ph.append(t); y.append(s)
    return np.concatenate(ph),np.concatenate(y)
def go(sys_,tic,P,w,Pe):
    z=V.get(i.dr4.get(sys_)); 
    if z is None: return None
    fs=sorted(glob.glob(f'lc/{tic}_*.npz'),key=lambda f:int(re.findall(r'_(\d+)\.',f)[0]))[:2]
    if not fs: return None
    t,y=fold(fs,P,0); Tc=tconj(z,P); ph=((t-Tc)/P+.5)%1-.5      # phase 0: star 1 behind; +-0.5: star 2 behind
    b=np.array([np.median(y[(ph>=a)&(ph<a+.005)]) if ((ph>=a)&(ph<a+.005)).sum()>2 else np.nan for a in np.arange(-.5,.5,.005)]); c=np.arange(-.5,.5,.005)+.0025
    dep=np.nanmedian(b)-b; near=abs(c)<.25; k1=np.nanargmax(np.where(near,dep,-9)); k2=np.nanargmax(np.where(~near,dep,-9)); n=(np.median(t)-Tc)/P
    return dict(sys=sys_,off=c[k1],sep=(c[k2]-c[k1])%1,D1=dep[k1],D2=dep[k2],K1=z.semi_amplitude_primary,K2=z.semi_amplitude_secondary,dph=abs(n)*z.period_error/P,ncyc=n)
if __name__=='__main__':
    A=pd.read_csv('dr4/all_heldout.csv'); R=[go('TIC %d'%r.TIC,r.TIC,r.P,0,0) for r in A.itertuples()]; R=pd.DataFrame([r for r in R if r]); R['TIC']=R.sys.str[4:].astype(int); R=R.merge(A[['TIC','set','d1','d2','p','x','e','ok','amb']],on='TIC')
    # star behind at deeper eclipse; heavier star has the smaller K
    b1=R.D1>R.D2; R['heavy_behind']=np.where(b1,R.K1<R.K2,R.K2<R.K1); R['good']=(R.off.abs()+2*R.dph<.12)&(abs(R.sep-.5)<.05); R['s']=np.where(R.heavy_behind,1,-1); R.to_csv('dr4/sign.csv',index=False)
    pd.set_option('display.width',220); print('checked',len(R),'phase good',R.good.sum(),'heavier star NOT behind at deeper eclipse',(R.good&(R.s<0)).sum(),'of which p>3',(R.good&(R.s<0)&(R.p>3)).sum(),'of',(R.good&(R.p>3)).sum()); print(R[(R.s<0)|~R.good|R.TIC.isin([63192395])][['TIC','set','off','dph','sep','D1','D2','d1','d2','K1','K2','p','ok','good','s']].round(3).to_string()); print('offset spread of good',R[R.good].off.abs().describe())
