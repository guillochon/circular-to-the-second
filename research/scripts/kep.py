import urllib.request,re,io,os,json,numpy as np,warnings,psutil
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
from multiprocessing import Pool
import timing; from timing import *; import pandas as pd
warnings.filterwarnings('ignore')
Ks=[4848423,3327980,10191056,5738698,10156064,8262223,10661783,8823397,5513861,4665989,9402652,10858720]
def g(u): return urllib.request.urlopen(u,timeout=60).read()
def dl(k):
    o=f'kep/{k}.npz'
    if os.path.exists(o): return
    z='%09d'%k; x=g(f'https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=kepler/public/lightcurves/{z[:4]}/{z}/').decode(); T=[];Y=[];Q=[]
    for f in re.findall('<Key>([^<]+_llc.fits)</Key>',x):
        with fits.open(io.BytesIO(g('https://stpubdata.s3.amazonaws.com/'+f))) as h:
            d=h[1].data; m=(d['SAP_QUALITY']&0b1101111)==0; m&=np.isfinite(d['TIME'])&np.isfinite(d['SAP_FLUX']); T.append(d['TIME'][m].astype('f8')+2454833-2457000);Y.append(d['SAP_FLUX'][m].astype(float));Q.append(np.full(m.sum(),h[0].header['QUARTER']))
    np.savez_compressed(o,t=np.concatenate(T),y=np.concatenate(Y),q=np.concatenate(Q))
K=pd.read_csv('resK.csv').set_index('KIC'); RT=json.load(open('resD_sap.json'))
def ms(k):
    z=np.load(f'kep/{k}.npz'); P=K.P[k]; tm=RT.get(f'KIC {k}',[None])[0]; best=None
    for hf in (.14,.1,.2):   # half width in units of P/(pi)
        hw=P*hf/2/np.pi*2.2
        d=[(int(q),z['t'][z['q']==q],z['y'][z['q']==q]/np.median(z['y'][z['q']==q])) for q in np.unique(z['q']) if (z['q']==q).sum()>500]
        try: r=measure(d,P,hw,cad=.0204336)
        except Exception as e: r=None
        if r and (best is None or r['xe']<best['xe']): best=r; best['hw']=hf
    return k,best,tm
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    with ThreadPoolExecutor(12) as ex: list(ex.map(dl,Ks))
    out={}
    with Pool(6) as p:
        for k,r,tm in p.imap(ms,Ks):
            if not r: print(k,'fail'); continue
            sg=-1 if r['d2']>r['d1'] else 1; out[k]=r; pr=K.p[k]
            print(k,'P %.3f pred %.1f | Gies %.1f+-%.1f | my Kepler %.1f+-%.1f (n%d, d %.3f %.3f)'%(K.P[k],pr,K.x[k],K.xe[k],sg*r['x'],r['xe'],r['ns'],r['d1'],r['d2']),'| TESS %s'%(('%.1f+-%.1f'%(tm['x']*(-1 if tm['d2']>tm['d1'] else 1),tm['xe'])) if tm else '-'))
            print('    quarters',[(int(a),round(sg*b,1)) for a,b,c in r['xs']]); 
            if tm: print('    sectors ',[(int(a),round((-1 if tm['d2']>tm['d1'] else 1)*b,1),round(c,1)) for a,b,c in tm['xs']])
    json.dump({str(k):v for k,v in out.items()},open('kepmine.json','w'),default=float)
