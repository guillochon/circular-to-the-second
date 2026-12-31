import sys,os; sys.path[:0]=['four','.']; import numpy as np,json,urllib.request,re,io
from concurrent.futures import ThreadPoolExecutor; from astropy.io import fits
k=5039441; o=f'kep/{k}.npz'; g=lambda u:urllib.request.urlopen(u,timeout=60).read()
if not os.path.exists(o):
    z='%09d'%k; x=g(f'https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=kepler/public/lightcurves/{z[:4]}/{z}/').decode(); F=re.findall('<Key>([^<]+_llc.fits)</Key>',x)
    with ThreadPoolExecutor(4) as ex: R=list(ex.map(lambda f:g('https://stpubdata.s3.amazonaws.com/'+f),F))
    T,Y,Q,C=[],[],[],[]
    for b in R:
        with fits.open(io.BytesIO(b)) as h:
            d=h[1].data; m=(d['SAP_QUALITY']&0b1101111)==0; m&=np.isfinite(d['TIME'])&np.isfinite(d['SAP_FLUX']); T.append(d['TIME'][m].astype('f8')+2454833-2457000); Y.append(d['SAP_FLUX'][m].astype(float)); q=h[0].header['QUARTER']; Q.append(np.full(m.sum(),q)); C.append((int(q),h[1].header.get('CROWDSAP')))
    np.savez_compressed(o,t=np.concatenate(T),y=np.concatenate(Y),q=np.concatenate(Q)); print('crowding',C)
z=np.load(o); t,y,q=z['t'],z['y'],z['q']; y=y.copy()
for a in np.unique(q): y[q==a]/=np.median(y[q==a])
P=2.1513832; print(len(t),'points',np.unique(q)); import lcg
from timing import find
# phase per quarter with its own linear trend, corrected later for the outer light-travel motion by centring each quarter on its primary
ph=[];yy=[];xq=[]
for a in np.unique(q):
    m=q==a
    if m.sum()<800: continue
    tt,v=t[m],y[m]; v=v/np.polyval(np.polyfit(tt-tt.mean(),v,1),tt-tt.mean()); r=find(tt,v,P,P*.034); p1,p2=(r[0],r[1]) if r[2]>=r[3] else (r[1],r[0]); s=lcg.fit(tt,v,P,p1%1,p2%1,.21) if a in(3,6,9,12,15) else None
    if s: print('quarter',a,{c:round(s[c],4) for c in('rs','ers','k','ek','ci','J','l3','el3','u','x','rms')})
    xq.append((a,((p2-p1+.0)%1-.5)*P*86400))
print('rough offsets by quarter',[(int(a),round(b)) for a,b in xq])
