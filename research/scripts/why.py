import json,numpy as np
from astropy.io import fits
import urllib.request,io
F=json.load(open('files.json')); I=json.load(open('ids.json'))
for n in ('YZ Cas','V4089 Sgr'):
    R=json.load(open('resD_sap.json'))[n][0]; P=R['P']
    for s in list(F[n])[:4]:
        b=urllib.request.urlopen('https://stpubdata.s3.amazonaws.com/'+F[n][s],timeout=60).read()
        with fits.open(io.BytesIO(b)) as h:
            d=h[1].data; g=(d['QUALITY']==0)&np.isfinite(d['PDCSAP_FLUX']); t=d['TIME'][g]; r=d['PDCSAP_FLUX'][g]/d['SAP_FLUX'][g]; r/=np.median(r); H=h[1].header
            q=lambda T:(t-T+P/2)%P-P/2
            hw=P*.037; res=[]
            for lab,T in (('pri',R['Tpri']),('sec',R['Tsec'])):
                x=q(T); k=abs(x)<1.7*hw; c=np.round((t-T)/P)
                sl=[np.polyfit(x[k&(c==j)],r[k&(c==j)],1)[0]*2*hw*1e6 for j in np.unique(c[k]) if (k&(c==j)).sum()>50]
                hf=[1.4826*np.median(abs(np.diff(r[k&(c==j)])))*1e6 for j in np.unique(c[k]) if (k&(c==j)).sum()>50]
                w=[(np.ptp(np.convolve(r[k&(c==j)],np.ones(15)/15,'valid'))*1e6) for j in np.unique(c[k]) if (k&(c==j)).sum()>50]
                res.append((lab,'slope ppm/eclipse',np.round(sl),'wiggle ppm',np.round(w)))
            print(n,s,'PDCVAR',H.get('PDCVAR'),'PDCMETHD',H.get('PDCMETHD'),'CROWD',round(H['CROWDSAP'],4),'NUMBAND',H.get('NUMBAND'),'goodness: tot',H.get('PDC_TOT'),'noise',H.get('PDC_NOI'),'corr',H.get('PDC_COR'),'var',H.get('PDC_VAR'),'maxdiff',H.get('CDPP0_5'))
            for z in res: print('  ',*z)
