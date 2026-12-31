import sys; sys.path.insert(0,'ho'); import io,contextlib,os
os.chdir('ho')
with contextlib.redirect_stdout(io.StringIO()): exec(open('cand.py').read())
os.chdir('..')
import json,urllib.request,urllib.parse
rows=[]
for _,r in X.iterrows():
    for h in (1,2,.5):
        if abs(r.Pe*h/r.Per-1)<.01: rows.append(dict(TIC=int(r.TIC),src=r.Source,cat='gaia',P=r.Pe*h,Tmag=r.Tmag,K1=r.K1,e1=r.e_K1,K2=r.K2,e2=r.e_K2,ecc=r.ecc,ee=r.e_ecc if r.NSSmodel.strip()=='SB2' else np.nan,Dp=r.Dp,Ds=r.Ds,Wp=r.Wp,Ws=r.Ws,ra=r.RA_ICRS,de=r.DE_ICRS,half=h)); break
pc=[c for c in I.columns if c.startswith('Per')]
I2=I.iloc[i[m2]].reset_index(drop=True); G2=G[m2].reset_index(drop=True)
for k in range(len(G2)):
    g=G2.iloc[k]; J=I2.iloc[k]
    if int(J.TIC) in [z['TIC'] for z in rows]: continue
    v=pd.to_numeric(J[pc],errors='coerce').dropna().values; hit=[(p*h,h) for h in (1,2) for p in v if abs(p*h/g.Per-1)<.01]
    if hit: rows.append(dict(TIC=int(J.TIC),src=g.Source,cat='gaia-ijs',P=hit[0][0],Tmag=float(J.Tmag),K1=g.K1,e1=g.e_K1,K2=g.K2,e2=g.e_K2,ecc=g.ecc,ee=g.e_ecc if g.NSSmodel.strip()=='SB2' else np.nan,Dp=np.nan,Ds=np.nan,Wp=np.nan,Ws=np.nan,ra=g.RA_ICRS,de=g.DE_ICRS,half=hit[0][1]))
# SB9
o=rd('ho/sb9o.tsv'); m=rd('ho/sb9.tsv')
from astropy.coordinates import SkyCoord
import astropy.units as u
m=m[m.RAJ2000.str.strip()!='']; sc=SkyCoord(m.RAJ2000.values,m.DEJ2000.values,unit=(u.hourangle,u.deg)); m['ra']=sc.ra.deg;m['de']=sc.dec.deg
for c in ('Per','K1','K2','e_K1','e_K2','e','e_e','Grade'): o[c]=pd.to_numeric(o[c],errors='coerce')
o['Seq']=o.Seq.str.strip(); m['Seq']=m.Seq.str.strip(); o=o[(o.K1>0)&(o.K2>0)&(o.e_K1>0)&(o.e_K2>0)].merge(m[['Seq','ra','de','Name']],on='Seq'); o['ek']=np.hypot(o.e_K1,o.e_K2); o=o.sort_values('ek').drop_duplicates('Seq')
d,j=cKDTree(xyz(E.ra,E.de)).query(xyz(o.ra,o.de)); d=np.degrees(d)*3600
for k in np.where(d<15)[0]:
    r=o.iloc[k]; e=E.iloc[j[k]]
    for h in (1,2,.5):
        if abs(e.Pe*h/r.Per-1)<.01 and int(e.TIC) not in [z['TIC'] for z in rows]: rows.append(dict(TIC=int(e.TIC),src=r.Name.strip(),cat='sb9',P=e.Pe*h,Tmag=e.Tmag,K1=r.K1,e1=r.e_K1,K2=r.K2,e2=r.e_K2,ecc=r.e,ee=r.e_e,Dp=e.Dp,Ds=e.Ds,Wp=e.Wp,Ws=e.Ws,ra=r.ra,de=r.de,half=h)); break
R=pd.DataFrame(rows).drop_duplicates('TIC'); ids=json.load(open('ids.json')); seen={v[2] for v in ids.values() if v and v[2]}|{339570153}
R['seen']=R.TIC.isin(seen); f=86400/np.pi/299792.458
R['p']=R.P*f*abs(R.K2-R.K1); R['pe']=R.P*f*np.hypot(R.e1,R.e2); print(R.groupby(['cat','seen']).size())
R=R[~R.seen]; R.to_csv('ho/all.csv',index=False)
H=R[(R.P>1)&(R.P<15)&(R.ecc<.05+0*R.P)&(R.pe<3)&(R.Tmag<12)]; print('P,e,pe,Tmag cuts',len(H),'p>3',(H.p>3).sum(),'p>5',(H.p>5).sum(),'p>10',(H.p>10).sum())
H.to_csv('ho/H0.csv',index=False); print(H[H.p>3].sort_values('p').round(3).drop(columns=['src','ra','de']).to_string())
