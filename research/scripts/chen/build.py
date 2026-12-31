import sys; sys.path.insert(0,'.'); import pandas as pd,numpy as np,json,re,http.client,threading
from concurrent.futures import ThreadPoolExecutor
m=pd.read_csv('chen/cand.csv',dtype={'Gaia_DR3':str})
def rd(f):
    L=[l for l in open(f,encoding='utf8') if l[0]!='#' and l.strip()]; h=L[0].rstrip('\n').split('\t'); return pd.DataFrame([l.rstrip('\n').split('\t') for l in L[3:]],columns=h)
G=pd.concat([rd('ho/sb2.tsv'),rd('ho/sb2c.tsv')])[['Source','K1','e_K1','K2','e_K2']]; G['Source']=G.Source.str.strip()
for c in('K1','e_K1','K2','e_K2'): G[c]=pd.to_numeric(G[c],errors='coerce')
m=m.merge(G.drop_duplicates('Source'),left_on='Gaia_DR3',right_on='Source',how='left')
# Chen star 1 is eclipsed at the deeper minimum: delay = P (K_1 - K_2)... star1 behind at primary; x = P (K1s-K2s)/pi c with s = star eclipsed first having K1s; heavier star1 -> K1s<K2s -> x>0
sw=m.need_swap.astype(str).str.lower().isin(['true','1','1.0']); k1=np.where(sw,m.K2,m.K1); k2=np.where(sw,m.K1,m.K2); f=m.P*86400/np.pi/299792.458
m['p']=f*(k2-k1); m['pg']=f*np.hypot(m.e_K1,m.e_K2); print('check vs masses: corr',np.corrcoef(m.p.fillna(0),m.pred)[0,1],'nan',m.p.isna().sum(),'max diff',np.nanmax(abs(m.p-m.pred)))
loc=threading.local()
def ls(a):
    t,s=a; z='%016d'%t
    for _ in range(4):
        try:
            if not hasattr(loc,'c'): loc.c=http.client.HTTPSConnection('stpubdata.s3.amazonaws.com',timeout=30)
            loc.c.request('GET',f"/?list-type=2&prefix=tess/public/tid/s{s:04d}/{'/'.join(z[i:i+4] for i in range(0,16,4))}/"); r=loc.c.getresponse(); b=r.read()
            if r.status==200: return t,s,[k for k in re.findall('<Key>([^<]+)</Key>',b.decode()) if k.endswith('s_lc.fits')]
        except Exception:
            try: del loc.c
            except Exception: pass
    return t,s,None
with ThreadPoolExecutor(48) as ex: r=list(ex.map(ls,[(int(t),s) for t in m.TIC for s in range(1,106)]))
F={}
for t,s,k in r:
    if k: F.setdefault(str(t),{})[s]=k[0]
json.dump(F,open('chen/files.json','w')); m['nsec']=[len(F.get(str(t),{})) for t in m.TIC]; m.to_csv('chen/c1.csv',index=False); print('fails',sum(x[2] is None for x in r),'with 2-min',(m.nsec>0).sum(),'of',len(m))
