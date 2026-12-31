"""Synthetic symmetric eclipses with ZERO true offset, observed at the real Kepler time stamps, then timed Gies-style:
phase-binned template (optionally smoothed), re-centred by a parabola through the lowest 20 per cent. What offset comes out?"""
import numpy as np,json
from scipy.ndimage import gaussian_filter1d
from timing import prof
C=.0204336; r0=json.load(open('kepmine.json'))
import pandas as pd; K=pd.read_csv('resK.csv').set_index('KIC')
SH={4848423:(.0596,.69),4665989:(.0519,.99),5738698:(.0705,.95),10156064:(.0505,1.22)}
g=np.random.default_rng(5)
for k,(d,lG) in SH.items():
    m=r0.get(str(k)); P=m['P'] if m else K.P[k]; T0=m['Tpri'] if m else None
    t=np.load(f'kep/{k}.npz')['t']
    if T0 is None: T0=t[0]+1
    off=(np.arange(9)+.5)/9-.5; R=[]
    for shift in ([0] if m else [0,.3]):
      for nb in (.002,.003,.004,.006,.008):          # template bin, days
        for sm in (0,1,2):
          o=[]
          for h in (0,.5):
            x=(t-T0-shift*C-h*P+P/2)%P-P/2; a=abs(x)<.2; x=x[a]; f=1-.4*np.mean([prof(x+C*q,d,lG) for q in off],0)+g.normal(0,3e-4,len(x))
            b=np.arange(-.2,.2,nb); i=np.digitize(x,b); u=[j for j in range(1,len(b)) if (i==j).sum()>2]; bx=np.array([x[i==j].mean() for j in u]); bf=np.array([f[i==j].mean() for j in u])
            gx=np.arange(-.19,.19,.001); gf=np.interp(gx,bx,bf); gf=gaussian_filter1d(gf,sm*nb/.001) if sm else gf
            q=gf<gf.min()+.2*(1-gf.min()); c=np.polyfit(gx[q],gf[q],2); o.append(-c[1]/2/c[0]*86400)
          R.append(o[1]-o[0])
    x=(t-T0+P/2)%P-P/2; ph=np.unique(np.floor(((x[abs(x)<.03])%C)/C*20)); 
    print(k,'P/cad %.4f'%(P/C),'phase bins of 20 filled:',len(ph),'| false offset s: min %.1f median %.1f max %.1f'%(min(R),np.median(R),max(R)))
