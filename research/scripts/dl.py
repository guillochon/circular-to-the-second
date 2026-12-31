import json,io,http.client,threading,os,numpy as np,warnings,psutil,time,sys
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
warnings.filterwarnings('ignore'); psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
F=json.load(open('files.json')); I=json.load(open('ids.json')); loc=threading.local()
def one(a):
    n,s,k=a; o='lc/%d_%s.npz'%(I[n][2],s)
    if os.path.exists(o): return 1
    for _ in range(3):
        try:
            if not hasattr(loc,'c'): loc.c=http.client.HTTPSConnection('stpubdata.s3.amazonaws.com',timeout=40)
            loc.c.request('GET','/'+k); r=loc.c.getresponse(); b=r.read()
            with fits.open(io.BytesIO(b)) as h:
                d=h[1].data; g=(d['QUALITY']&0b1000000010111111==0)&np.isfinite(d['TIME']) if False else (d['QUALITY']==0)&np.isfinite(d['TIME'])
                np.savez_compressed(o,t=d['TIME'][g].astype('f8'),sap=d['SAP_FLUX'][g].astype('f4'),pdc=d['PDCSAP_FLUX'][g].astype('f4'),crowd=h[1].header.get('CROWDSAP') or np.nan)
            return 1
        except Exception as e:
            try: del loc.c
            except Exception: pass
    return 0
J=[(n,s,k) for n,v in F.items() for s,k in v.items()]; t=time.time()
with ThreadPoolExecutor(24) as ex: r=list(ex.map(one,J))
print(len(J),sum(r),round(time.time()-t))
