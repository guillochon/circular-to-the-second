# own aperture photometry from target pixel files: SPOC aperture, grown by 1 px, shrunk core, halo-free background re-estimate
import json,io,os,sys,time,http.client,threading,warnings,numpy as np,psutil
from concurrent.futures import ThreadPoolExecutor
from scipy.ndimage import binary_dilation,binary_erosion
from astropy.io import fits
warnings.filterwarnings('ignore'); psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
F=json.load(open('files.json')); K8=['YZ Cas','V4089 Sgr','TV Nor','V2154 Cyg','V396 Cas','V788 Cen','V1229 Tau','HD 60637']; loc=threading.local()
def one(a):
    n,s=a; o=f"px/{n.replace(' ','_')}_{s}.npz"
    if os.path.exists(o): return n,s,'have'
    for _ in range(3):
        try:
            c=http.client.HTTPSConnection('stpubdata.s3.amazonaws.com',timeout=60); c.request('GET','/'+F[n][s].replace('s_lc.fits','s_tp.fits')); r=c.getresponse(); b=r.read()
            if r.status!=200: return n,s,f'http {r.status}'
            with fits.open(io.BytesIO(b)) as h:
                d=h[1].data; g=(d['QUALITY']==0)&np.isfinite(d['TIME']); f=d['FLUX'][g].astype('f4'); fb=d['FLUX_BKG'][g].astype('f4'); t=d['TIME'][g]; ap=(h[2].data&2)>0; ok=np.isfinite(np.nanmedian(f[:200],0))
                raw=f+fb; med=np.nanmedian(f,0); sky=ok&~binary_dilation(ap,iterations=1)&(med<np.nanpercentile(med[ok],30))
                b2=np.nanmedian(raw[:,sky],1)
                big=binary_dilation(ap)&ok; core=ap&(med>np.nanpercentile(med[ap],50))
                np.savez_compressed(o,t=t.astype('f8'),spoc=np.nansum(f[:,ap],1),big=np.nansum(f[:,big],1),core=np.nansum(f[:,core],1),own=np.nansum(raw[:,ap],1)-b2*ap.sum(),ownbig=np.nansum(raw[:,big],1)-b2*big.sum(),nap=ap.sum())
            return n,s,'ok'
        except Exception as e: err=repr(e)[:80]
    return n,s,err
if __name__=='__main__':
    J=[(n,s) for n in K8 for s in F[n]]; print({n:len(F[n]) for n in K8}); t=time.time()
    with ThreadPoolExecutor(5) as ex:
        for r in ex.map(one,J):
            if r[2] not in('ok','have'): print(r)
    print('done',round(time.time()-t))
