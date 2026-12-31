"""Gies-style timing of the real flux: binned, smoothed template, parabola re-centring, then template fits. Offset with and without re-centring."""
import numpy as np,json
from scipy.ndimage import gaussian_filter1d
R=json.load(open('kepmine.json'))
for k in (4848423,4665989,5738698,10156064):
    m=R.get(str(k)); 
    if not m: print(k,'no ephemeris'); continue
    P,T0=m['P'],m['Tpri']; z=np.load(f'kep/{k}.npz'); t,y,q=z['t'],z['y'].copy(),z['q']
    for s in np.unique(q): y[q==s]/=np.median(y[q==s])
    W=.2; res=[]
    for nb in(.003,.005,.008):
      for sm in(1,2,4):
        o=[]
        for h in(0,.5):
            n=np.round((t-T0)/P-h).astype(int); x=t-T0-(n+h)*P; a=abs(x)<W*1.3; X=[];F=[]
            for c in np.unique(n[a]):
                j=a&(n==c); w=j&(abs(x)>W*.95)
                if w.sum()<6 or j.sum()<20: continue
                X.append(x[j]);F.append(y[j]/np.polyval(np.polyfit(x[w],y[w],1),x[j]))
            xx=np.concatenate(X);ff=np.concatenate(F); b=np.arange(-W,W,nb); i=np.digitize(xx,b); u=[j for j in range(1,len(b)) if (i==j).sum()>2]; bx=np.array([xx[i==j].mean() for j in u]);bf=np.array([np.median(ff[i==j]) for j in u])
            gx=np.arange(-W+.005,W-.005,.0005); gf=gaussian_filter1d(np.interp(gx,bx,bf),sm*nb/.0005); v=gf<gf.min()+.2*(1-gf.min()); v&=abs(gx)<.08; p=np.polyfit(gx[v],gf[v],2); par=-p[1]/2/p[0]*86400
            mir=min(np.arange(-.004,.004,.00002),key=lambda s:np.sum((np.interp(s+gx[abs(gx)<.12],gx,gf)-np.interp(s-gx[abs(gx)<.12],gx,gf))**2))*86400
            o.append((par,mir))
        res.append((nb,sm,round(o[1][0]-o[0][0],1),round(o[1][1]-o[0][1],1)))
    r=np.array(res); print(k,'my fit',round(m['x'],1),'| parabola re-centred: median %.1f range %.1f..%.1f'%(np.median(r[:,2]),r[:,2].min(),r[:,2].max()),'| mirror symmetry of same template: median %.1f range %.1f..%.1f'%(np.median(r[:,3]),r[:,3].min(),r[:,3].max()))
