"""candidate triples: eclipsing binary (Gaia DR4 or TESS catalogs) + DR4 outer orbit + two-minute TESS data; predicted forced e cos w and expected timing error"""
import pandas as pd,numpy as np,glob,re,psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
from scipy.spatial import cKDTree
from predict import *
T=pd.read_pickle('t2.pkl'); n=lambda s:pd.to_numeric(s.astype(str).str.strip(),errors='coerce'); rd=lambda p:pd.concat([pd.read_csv(f,dtype={'source_id':str}) for f in glob.glob(p)])
O=rd('tap/n[0-3].csv'); G=rd('tap/g[0-3].csv').drop_duplicates('source_id').set_index('source_id'); Mu=rd('tap/m[0-3].csv')
x=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
E=pd.read_pickle('tebs.pkl'); I=pd.read_pickle('ijs.pkl'); V=pd.read_pickle('veb2.pkl').drop_duplicates('source_id')
inn={}
for r in V.itertuples(): inn.setdefault(r.source_id,{})['veb']=dict(P=r.Pin,w=r.derived_primary_ecl_duration,d1=r.derived_primary_ecl_depth,d2=r.derived_secondary_ecl_depth,TIC=int(r.TIC))
et=pd.DataFrame(dict(TIC=n(E.TIC),ra=n(E.RAJ2000),de=n(E.DEJ2000),P=n(E.Per),w=n(E['Wp-pf']),d1=n(E['Dp-pf']),d2=n(E['Ds-pf']),w2=n(E['Wp-2g']),d12=n(E['Dp-2g']),d22=n(E['Ds-2g']))).dropna(subset=['TIC','P']); et['w']=et.w.fillna(et.w2); et['d1']=et.d1.fillna(et.d12); et['d2']=et.d2.fillna(et.d22)
pc=[c for c in I.columns if c.startswith('Per')]; PI=I[pc].apply(n); it=pd.DataFrame(dict(TIC=n(I.TIC),ra=n(I.RAJ2000),de=n(I.DEJ2000),P=PI.median(axis=1))).dropna(); it['w']=it['d1']=it['d2']=np.nan
R=G[G.index.isin(set(O.source_id))].copy()
for nm,c in(('tebs',et),('ijs',it)):
    c=c[c.TIC.isin(T.index)]; d,i=cKDTree(x(c.ra,c.de)).query(x(R.ra,R.dec)); d=np.degrees(d)*3600
    for k in np.where(d<4)[0]: r=c.iloc[i[k]]; inn.setdefault(R.index[k],{})[nm]=dict(P=r.P,w=r.w,d1=r.d1,d2=r.d2,TIC=int(r.TIC))
sb=O[O.semi_amplitude_secondary.notna()|((O.solution_type=='EclipsingSpectroSB2')&O.mass_ratio.notna())]; K={}
for r in sb.itertuples():
    k2=r.semi_amplitude_secondary if np.isfinite(r.semi_amplitude_secondary) else r.semi_amplitude_primary/r.mass_ratio; e2=r.semi_amplitude_secondary_error if np.isfinite(r.semi_amplitude_secondary_error) else k2*r.mass_ratio_error/r.mass_ratio; K.setdefault(r.source_id,[]).append((r.period,r.semi_amplitude_primary,r.semi_amplitude_primary_error if np.isfinite(r.semi_amplitude_primary_error) else 0,k2,e2))
for r in Mu[Mu.solution_type=='SB2SB1'].itertuples(): K[r.source_id]=[(r.period,r.semi_amplitude_primary,r.semi_amplitude_primary_error,r.semi_amplitude_secondary,r.semi_amplitude_secondary_error)]
o=O[O.solution_type.isin(['Orbital','AstroSpectroSB1','OrbitalAlternative'])&(O.period>20)&(O.significance>10)&(O.semi_major_axis>0)].sort_values('significance').drop_duplicates('source_id',keep='last')
old=pd.read_csv('../ast/all_timed.csv'); ids=pd.read_csv('../ast/ids4.csv',dtype=str); used=set(ids.dr4.dropna())
out=[]
for r in o.itertuples():
    if r.source_id not in inn: continue
    s=inn[r.source_id]; g=G.loc[r.source_id]; b=s.get('tebs') or s.get('veb') or s['ijs']; P=b['P']; L=[v for v in(s.get('tebs'),s.get('veb')) if v and v['d1']>0 and v['d2']>0]
    dr=min(max(v['d1'],v['d2'])and min(v['d1'],v['d2'])/max(v['d1'],v['d2']) for v in L[:1]) if L else np.nan; w=next((v['w'] for v in s.values() if v['w'] and v['w']>0),np.nan); dep=next((max(v['d1'],v['d2'] if v['d2']>0 else 0) for v in s.values() if v['d1']>0),np.nan)
    kk=[k for k in K.get(r.source_id,[]) if abs(k[0]/P-1)<.01]; q=sq=np.nan
    if kk: a,b_=sorted([kk[0][1],kk[0][3]]); q=a/b_; sq=np.hypot(kk[0][2],kk[0][4])/b_
    MG=g.phot_g_mean_mag+5*np.log10(max(r.parallax,.01)/100); t=T.loc[b['TIC']]
    out.append(dict(src=r.source_id,TIC=b['TIC'],P=P,cats='+'.join(s),w=w,dep=dep,dr=dr,q=q,sq=sq,P3=r.period,dP3=r.period_error,e3=r.eccentricity,de3=r.eccentricity_error,i3=r.inclination,a0=r.semi_major_axis,sig=r.significance,om=r.arg_periastron,dom=r.arg_periastron_error,flags=r.flags,plx=r.parallax,MG=MG,bprp=g.bp_rp,G=g.phot_g_mean_mag,ruwe=g.ruwe,Tmag=t.Tmag,nsec=len(t.sec),stype=r.solution_type,used=r.source_id in used))
D=pd.DataFrame(out); print('triples with 2-min data',len(D),'used before',D.used.sum(),'P 1-15',D.P.between(1,15).sum())
D=D[D.P.between(1,15)].reset_index(drop=True); g=np.random.default_rng(1); Z=np.zeros((len(D),1000)); pl=np.zeros((len(D),1000))
for j,r in enumerate(D.itertuples()):
    rs=np.sin(np.pi*min(r.w,.2)) if np.isfinite(r.w) else .25; L=-np.log(r.dr) if np.isfinite(r.dr) else .15
    v,p,m3=draws(dict(P=r.P,MG=r.MG,L=L,rsum=min(max(rs,.08),.5),P3=r.P3,dP3=r.dP3,e3=r.e3,de3=r.de3,a0=r.a0,plx=r.plx,w=r.om,dw=r.dom,q=r.q,sq=r.sq),1000,g); Z[j]=v; pl[j]=p; D.loc[j,['pc','p16','p84','p','pe','m3']]=[np.median(abs(v)),*np.percentile(abs(v),[16,84]),np.median(p),p.std(),m3]
np.save('Z.npy',Z); np.save('pl.npy',pl); D.to_csv('cand.csv',index=False); U=D[~D.used]
for t in(1e-5,3e-5,1e-4,3e-4): print('new with median predicted >',t,(U.pc>t).sum(),'Tmag<12',((U.pc>t)&(U.Tmag<12)).sum())
print(U.sort_values('pc',ascending=False)[['TIC','P','P3','e3','i3','sig','Tmag','nsec','q','dr','w','dep','pc','p16','p84','p','m3','cats','flags']].head(45).round(5).to_string())
