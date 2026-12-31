import json,io,http.client,threading,os,re,sys,time,numpy as np,warnings,pandas as pd
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
warnings.filterwarnings('ignore'); H=pd.read_csv('sample7.csv'); T=pd.read_pickle('../trip/t2.pkl'); loc=threading.local(); os.makedirs('lc',exist_ok=True); t0=time.time()
def g(path):
    for _ in range(4):
        try:
            if not hasattr(loc,'c'): loc.c=http.client.HTTPSConnection('stpubdata.s3.amazonaws.com',timeout=30)
            loc.c.request('GET',path); r=loc.c.getresponse(); b=r.read()
            if r.status==200: return b
        except Exception:
            try: del loc.c
            except Exception: pass
def one(a):
    t,s=a; o=f'lc/{t}_{s}.npz'
    if os.path.exists(o): return 1
    if time.time()-t0>140: return 3
    z='%016d'%t; x=g(f"/?list-type=2&prefix=tess/public/tid/s{s:04d}/{'/'.join(z[i:i+4] for i in range(0,16,4))}/")
    if x is None: return 0
    k=[k for k in re.findall('<Key>([^<]+)</Key>',x.decode()) if k.endswith('s_lc.fits')]
    if not k: return 2
    b=g('/'+k[0])
    if b is None: return 0
    with fits.open(io.BytesIO(b)) as h: d=h[1].data; q=(d['QUALITY']==0)&np.isfinite(d['TIME']); np.savez_compressed(o,t=d['TIME'][q].astype('f8'),sap=d['SAP_FLUX'][q].astype('f4'),pdc=d['PDCSAP_FLUX'][q].astype('f4'))
    return 1
J=[]
for t in H.TIC:
    s=sorted(T.sec[t]); J+=[(int(t),s[i]) for i in sorted(set(np.linspace(0,len(s)-1,min(5,len(s))).astype(int)))]
with ThreadPoolExecutor(24) as ex: R=list(ex.map(one,J))
print(len(J),'ok',R.count(1),'net fail',R.count(0),'no file',R.count(2),'left',R.count(3),round(time.time()-t0))
