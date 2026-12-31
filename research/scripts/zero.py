"""Zero point of a Gies-style template (phase-binned, parabola through the lowest 20 per cent) against a full symmetric fit."""
import numpy as np,pandas as pd,json
from gonogo import tsv
T=tsv('cat/gies2.tsv')
for c in T: T[c]=pd.to_numeric(T[c],errors='coerce')
for k in (4848423,4665989,5738698,10156064):
    z=np.load(f'kep/{k}.npz'); t,y,qn=z['t'],z['y'].copy(),z['q']
    for q in np.unique(qn): y[qn==q]/=np.median(y[qn==q])
    print(k)
    for typ in(1,2):
        te=np.sort(T[(T.KIC==k)&(T.Type==typ)].TE.values)-2457000; X=[];Y=[]
        W=.14
        for u in te:
            i=np.searchsorted(t,[u-W*1.5,u+W*1.5]); x=t[i[0]:i[1]]-u; f=y[i[0]:i[1]]; o=abs(x)>W*1.0
            if o.sum()<4 or len(x)<8: continue
            f=f/np.polyval(np.polyfit(x[o],f[o],1),x); X.append(x);Y.append(f)
        x=np.concatenate(X);f=np.concatenate(Y)
        b=np.arange(-W,W,.004); i=np.digitize(x,b); bx=np.array([x[i==j].mean() for j in range(1,len(b)) if (i==j).sum()>3]); bf=np.array([np.median(f[i==j]) for j in range(1,len(b)) if (i==j).sum()>3])
        r=[]
        for fr in(.1,.2,.4,.6): lo=bf.min();d=1-lo; m=bf<lo+fr*d; c=np.polyfit(bx[m],bf[m],2); r.append(round(-c[1]/2/c[0]*86400,1))
        # bisectors at several depths
        bs=[]
        for lv in(.3,.5,.7):
            v=1-d*lv; j=bf.argmin(); L=np.interp(-v,-bf[:j+1],bx[:j+1]); R=np.interp(v,bf[j:],bx[j:]); bs.append(round((L+R)/2*86400,1))
        print('  type',typ,'n',len(X),'parabola minimum for lowest 10,20,40,60%:',r,'bisector at 30,50,70% depth:',bs,'(s, relative to published times) flat-bottom frac',round((bf<1-.97*d).mean()*2*W/.12,2))
