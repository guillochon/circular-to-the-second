import json,io,http.client,threading,os,re,numpy as np,warnings,pandas as pd,time
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
warnings.filterwarnings('ignore'); H=pd.read_csv('ho/heldout_sample.csv'); loc=threading.local()
def g(path):
    for _ in range(4):
        try:
            if not hasattr(loc,'c'): loc.c=http.client.HTTPSConnection('stpubdata.s3.amazonaws.com',timeout=30)
            loc.c.request('GET',path); r=loc.c.getresponse(); b=r.read()
            if r.status==200: return b
        except Exception:
            try: del loc.c
            except Exception: pass
    return None
def ls(a):
    t,s=a; z='%016d'%t; x=g(f"/?list-type=2&prefix=tess/public/tid/s{s:04d}/{'/'.join(z[i:i+4] for i in range(0,16,4))}/"); 
    return t,s,None if x is None else [k for k in re.findall('<Key>([^<]+)</Key>',x.decode()) if k.endswith('s_lc.fits')]
def dl(a):
    t,s,k=a; o=f'lc/{t}_{s}.npz'
    if os.path.exists(o): return 1
    b=g('/'+k)
    if b is None: return 0
    with fits.open(io.BytesIO(b)) as h:
        d=h[1].data; q=(d['QUALITY']==0)&np.isfinite(d['TIME']); np.savez_compressed(o,t=d['TIME'][q].astype('f8'),sap=d['SAP_FLUX'][q].astype('f4'),pdc=d['PDCSAP_FLUX'][q].astype('f4'),crowd=h[1].header.get('CROWDSAP') or np.nan)
    return 1
t0=time.time()
with ThreadPoolExecutor(48) as ex: r=list(ex.map(ls,[(int(t),s) for t in H.TIC for s in range(1,106)]))
F={}
for t,s,k in r:
    if k: F.setdefault(str(t),{})[s]=k[0]
print('list fail',sum(x[2] is None for x in r),'stars',len(F),'files',sum(map(len,F.values())),round(time.time()-t0)); 
# same 10-sector rule needs lengths; take all but cap at 14 evenly spaced to save bytes only if >14? no: fetch all
json.dump(F,open('ho/files.json','w'))
with ThreadPoolExecutor(20) as ex: q=list(ex.map(dl,[(t,s,k) for t,v in F.items() for s,k in v.items()]))
print(len(q),sum(q),round(time.time()-t0))
