# synthetic check, no real data: noisy eclipses with a known offset, period error, spot wave
import numpy as np
from timing import *
g=np.random.default_rng(3)
for P,hw,off,d2 in ((4.4672,.12,11.,.3),(2.5,.1,-40.,.05),(9.1,.15,700.,.4),(1.7,.13,20.,.1)):
    D=[]; T0=1000.3; Pt=P+g.uniform(-4e-4,4e-4)
    for s,t0 in ((1,1325),(2,1354),(28,2061),(60,2940),(87,3660)):
        t=np.arange(t0,t0+26,120/86400); t=t[(t<t0+12.5)|(t>t0+13.8)]
        f=lambda T,d:d*prof((t-T-np.round((t-T)/Pt)*Pt),hw*.45,1.2)
        y=1-f(T0,.4)-f(T0+Pt/2+off/86400,d2)+.01*np.sin(2*np.pi*t/(Pt*1.03))+g.normal(0,1e-3,len(t)); D.append((s,t,y))
    r=measure(D,round(P,3),hw); print(P,off,r and {k:(round(v,3) if not isinstance(v,list) else '') for k,v in r.items()})
