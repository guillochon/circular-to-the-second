"""DR4 version of the held-out selection (same cuts as heldout_protocol.md), and DR4 velocities for stars already used"""
import pandas as pd,numpy as np,json,io,contextlib,os
from scipy.spatial import cKDTree
def rd(f):
    L=[l for l in open(f,encoding='utf8') if l[0]!='#' and l.strip()]; h=L[0].rstrip('\n').split('\t'); return pd.DataFrame([l.rstrip('\n').split('\t') for l in L[3:]],columns=h)
G=pd.read_csv('tap/sb2.csv',dtype={'source_id':str}).drop(columns=['ra','dec','pmra','pmdec','parallax','parallax_error']).merge(pd.read_csv('tap/sb2pos.csv',dtype={'source_id':str}).drop_duplicates('source_id'),on='source_id',how='left'); H='../ho/'
G=G.rename(columns=dict(period='Per',eccentricity='ecc',eccentricity_error='e_ecc',semi_amplitude_primary='K1',semi_amplitude_primary_error='e_K1',semi_amplitude_secondary='K2',semi_amplitude_secondary_error='e_K2'))
E=rd(H+'tebs.tsv')[['TIC','RAJ2000','DEJ2000','Tmag','Per','Wp-pf','Dp-pf','Ds-pf']].apply(pd.to_numeric,errors='coerce'); E.columns=['TIC','ra','de','Tmag','Pe','Wp','Dp','Ds']
I=rd(H+'ijs.tsv'); I=I.loc[:,~I.columns.duplicated()]
xyz=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
G[["pmra","pmdec"]]=G[["pmra","pmdec"]].fillna(0); print("no position",G.ra.isna().sum()); G=G[G.ra.notna()].reset_index(drop=True); e2=pd.read_csv('tap/esb2.csv',dtype={'source_id':str}); e2=e2.drop(columns=['ra','dec','pmra','pmdec','parallax']).rename(columns=dict(gra='ra',gdec='dec',gpmra='pmra',gpmdec='pmdec',gplx='parallax',period='Per',eccentricity='ecc',eccentricity_error='e_ecc',semi_amplitude_primary='K1',semi_amplitude_primary_error='e_K1'))
e2['K2']=e2.K1/e2.mass_ratio; e2['e_K2']=e2.K1*e2.mass_ratio_error/e2.mass_ratio**2; e2['e_K1']=0.
print('EclipsingSpectroSB2: q>1',(e2.mass_ratio>1).sum(),'of',len(e2)); G=pd.concat([G,e2[[c for c in G.columns if c in e2]]],ignore_index=True).reset_index(drop=True); G[['pmra','pmdec']]=G[['pmra','pmdec']].fillna(0); G=G[G.ra.notna()].reset_index(drop=True)
yr=17.5; r0=G.ra-G.pmra/3.6e6*yr/np.cos(np.radians(G.dec)); d0=G.dec-G.pmdec/3.6e6*yr   # J2000 positions
rows=[]; n0=[]
for cat,T,cr,cd in (('gaia',E,'ra','de'),('gaia-ijs',I,'RAJ2000','DEJ2000')):
    d,i=cKDTree(xyz(T[cr].astype(float),T[cd].astype(float))).query(xyz(r0,d0)); d=np.degrees(d)*3600; n0.append((d<4).sum())
    for k in np.where(d<4)[0]:
        g=G.iloc[k]; e=T.iloc[i[k]]
        if any(z['src']==g.source_id for z in rows): continue
        if cat=='gaia': hit=[(e.Pe*h,h) for h in(1,2,.5) if abs(e.Pe*h/g.Per-1)<.01]; x=dict(Tmag=e.Tmag,Wp=e.Wp,Dp=e.Dp,Ds=e.Ds)
        else:
            v=pd.to_numeric(e[[c for c in I.columns if c.startswith('Per')]],errors='coerce').dropna().values; hit=[(p*h,h) for h in(1,2) for p in v if abs(p*h/g.Per-1)<.01]; x=dict(Tmag=float(e.Tmag),Wp=np.nan,Dp=np.nan,Ds=np.nan)
        if hit: rows.append(dict(TIC=int(e.TIC),src=g.source_id,cat=cat,P=hit[0][0],half=hit[0][1],K1=g.K1,e1=g.e_K1,K2=g.K2,e2=g.e_K2,ecc=g.ecc,ee=g.e_ecc,plx=g.parallax,ra=g.ra,de=g.dec,stype=g.solution_type,G=g.phot_g_mean_mag,bprp=g.bp_rp,**x))
R=pd.DataFrame(rows).drop_duplicates('TIC'); f=86400/np.pi/299792.458; R['p']=R.P*f*abs(R.K2-R.K1); R['pe']=R.P*f*np.hypot(R.e1,R.e2); R['q']=np.minimum(R.K1,R.K2)/np.maximum(R.K1,R.K2); R['w']=R.Wp/R.half
ids=json.load(open('../ids.json')); seenD={v[2] for v in ids.values() if v and v[2]}|{339570153}
h1=pd.read_csv(H+'heldout_sample.csv'); h2=pd.read_csv('../chen/sample2.csv'); R['used']=np.where(R.TIC.isin(seenD),'D',np.where(R.TIC.isin(h1.TIC),'H1',np.where(R.TIC.isin(h2.TIC),'H2','')))
R.to_csv('sb2_eb.csv',index=False); print('DR4 SB2',len(G),'position matches',n0,'with matching period',len(R)); print(R.used.value_counts())
R['MG']=R.G+5*np.log10(R.plx/100); R['evol']=(R.bprp>.75)&(R.MG<3.3); R.to_csv('sb2_eb.csv',index=False)
C=R[~R.evol&(R.P>1)&(R.P<15)&(R.ecc<.05)&(R.pe<3)&(R.Tmag<12)&(R.q>.5)&~(R.w>.14)&~(R.Dp<.01)]; print('pass cuts before giant cut',C.used.value_counts().to_dict())
N=C[C.used=='']; N.to_csv('new_cand.csv',index=False); print('new: p>3',(N.p>3).sum(),'p>5',(N.p>5).sum(),'p>10',(N.p>10).sum()); print(N.p.describe())
a=h1[h1.cat!='sb9'].merge(R[['TIC','P','K1','e1','K2','e2','ecc','p','pe','stype','evol']].rename(columns={'ecc':'ecc4'}),on='TIC',how='left',suffixes=('','4')); print('H1 gaia stars',len(a),'with DR4 SB2',a.K14.notna().sum()); print(a[['TIC','P','p','pe','p4','pe4','K1','K2','K14','K24','ecc4','stype','evol4' if 'evol4' in a else 'evol']].round(3).to_string())
