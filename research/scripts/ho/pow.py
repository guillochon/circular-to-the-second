import pandas as pd,numpy as np,json,urllib.request,sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,'.'); from gridstat import *
H=pd.read_csv('ho/H0.csv')
def gq(r):
    for _ in range(3):
        try:
            t=urllib.request.urlopen(f'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/355/gaiadr3&-c={r.ra}{r.de:+}&-c.rs=8&-out=Source,Gmag,BP-RP,Plx,RUWE,_r&-out.max=20',timeout=30).read().decode()
            L=[l.split('\t') for l in t.splitlines() if l and l[0]!='#'][3:]; L=[[float(v) if v.strip() else np.nan for v in l] for l in L]
            L=[l for l in L if np.isfinite(l[1])]; return min(L,key=lambda z:z[1])[1:5]
        except Exception as e: pass
    return [np.nan]*4
with ThreadPoolExecutor(8) as ex: H[['G','bprp','plx','ruwe']]=list(ex.map(gq,H.itertuples()))
H['MG']=H.G+5*np.log10(H.plx/100); H['q']=np.minimum(H.K1,H.K2)/np.maximum(H.K1,H.K2)
W=H.Wp/H.half; H['w']=W
H['evol']=(H.bprp>.75)&(H.MG<3.3)
H['main']=(H.q>.5)&~(W>.14)&~H.evol&~(H.Dp<.01)
print('no gaia',H.G.isna().sum(),'evolved',H.evol.sum(),'q<.5',(H.q<=.5).sum(),'wide',(W>.14).sum(),'main',H.main.sum(),'p>5',(H.main&(H.p>5)).sum(),'p>10',(H.main&(H.p>10)).sum())
H.to_csv('ho/H1.csv',index=False)
# width calibration on old sample
E=pd.read_csv('ho/tebs.tsv',sep='\t',comment='#',dtype=str,skiprows=0); E=E.iloc[2:]; E['TIC']=E.TIC.astype(int); E=E.set_index('TIC')
ids=json.load(open('ids.json')); T=pd.read_csv('tabD_sap.csv'); a=[]
for _,r in T.iterrows():
    t=ids[r.sys][2]
    if t in E.index:
        e=E.loc[t]
        try: h=round(r.P/float(e.Per)*2)/2; a.append((np.arcsin(r.rsum)/np.pi/(float(e['Wp-pf'])/max(h,1))))
        except Exception: pass
a=np.array(a); a=a[np.isfinite(a)]; print('true full width / Wp: n',len(a),np.percentile(a,[5,25,50,75,95]).round(2))
# power
A=T[(~T.amb)&(T.xe<5)]; C=cube(A.x,A.xe,A.P,A.p,A.pe); bf=best(C); print('old fit',bf)
g=np.random.default_rng(1); m=H[H.main]; m=pd.concat([m]); 
def sim(beta,n):
    o=[]
    for _ in range(n):
        xe=np.hypot(1.2*g.choice(T.xe.values,len(m)),1.5); k=(m.p>3)&(g.random(len(m))<.15); u=m[~k]; xe=xe[~k]; w=2*u.P.values*86400/np.pi
        core=g.random(len(u))<bf[2]; ec=np.where(core,g.normal(0,bf[1],len(u)),g.normal(0,.02,len(u)))
        x=beta*(u.p.values+g.normal(0,u.pe.values))+w*ec+g.normal(0,xe); keep=xe<10
        L=cube(x[keep],xe[keep],u.P.values[keep],u.p.values[keep],u.pe.values[keep])[:,::2,::2,::2].sum(0); b=bg[::2]; lb=L.max((1,2)); o.append((lb[b>0].max()-lb[abs(b)<.06].max(),b[lb.argmax()]))
    return np.array(o)
n0=sim(0,300); n1=sim(1,300); th=np.percentile(n0[:,0],95); print('threshold',th.round(2),'power',(n1[:,0]>th).mean(),'beta spread',np.percentile(n1[:,1],[2.5,16,50,84,97.5]).round(2))
