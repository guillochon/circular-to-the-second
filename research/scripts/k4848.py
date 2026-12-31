"""KIC 4848423, 4665989 and controls: fit every Kepler long-cadence eclipse with a TESS-shaped template smeared over the
29.4-min exposure; compare one by one with the published times (Gies+2015)."""
import numpy as np,pandas as pd,json,glob,re,sys
from gonogo import tsv
from timing import cuts
T=tsv('cat/gies2.tsv')
for c in T: T[c]=pd.to_numeric(T[c],errors='coerce')
K=pd.read_csv('resK.csv').set_index('KIC'); C=.0204336; RT=json.load(open('resD_sap.json')); from scipy.optimize import least_squares
from timing import prof
def smear(x,d,G,n=9): o=(np.arange(n)+.5)/n-.5; return np.mean([prof(x+C*q,d,G) for q in o],0)
for k in map(int,sys.argv[1:]):
    P0=K.P[k]; z=np.load(f'kep/{k}.npz'); t,y,qn=z['t'],z['y'].copy(),z['q']
    for q in np.unique(qn): y[qn==q]/=np.median(y[qn==q])
    G=T[T.KIC==k]; out={}
    w=.045*P0+.03
    for typ in(1,2):
        te=np.sort(G[G.Type==typ].TE.values)-2457000; E=[]
        for u in te:
            i=np.searchsorted(t,[u-w*1.6,u+w*1.6]); x=t[i[0]:i[1]]-u; 
            if len(x)<.85*3.2*w/C: continue
            E.append((u,x,y[i[0]:i[1]]))
        def res(p,EE): 
            r=[]
            for u,x,f in EE:
                m=smear(x-p[0],np.exp(p[1]),np.exp(p[2])); A=np.stack([np.ones_like(x),x,x*x,-m],1); c=np.linalg.lstsq(A,f,rcond=None)[0]; r.append(f-A@c)
            return np.concatenate(r)
        b=None
        for d0 in(.3,.6):
            r=least_squares(res,[0,np.log(w*d0),0.],args=(E[::max(1,len(E)//30)],),loss='soft_l1',f_scale=2e-3,x_scale=[.002,.3,.5],bounds=([-.03,np.log(w*.05),-4],[.03,np.log(w*2),5]))
            if b is None or r.cost<b.cost: b=r
        p=b.x; D=[]
        for u,x,f in E:
            q=least_squares(lambda s:res([s[0],p[1],p[2]],[(u,x,f)]),[p[0]],x_scale=.001,loss='soft_l1',f_scale=2e-3); D.append((u,q.x[0]*86400,np.sqrt(np.mean(q.fun**2))*1e6))
        out[typ]=np.array(D); d=out[typ][:,1]; print(k,'type',typ,'n',len(d),'mine - published: median %.1f s, scatter %.1f, rms resid %.0f ppm; template d %.4f G %.2f'%(np.median(d),1.48*np.median(abs(d-np.median(d))),np.median(out[typ][:,2]),np.exp(p[1]),np.exp(p[2])))
    mt={j:out[j][:,0]+out[j][:,1]/86400 for j in(1,2)}; pub={j:out[j][:,0] for j in(1,2)}
    for nm,M in(('published',pub),('mine',mt)):
        p1=M[1]; d=[]
        for u in M[2]:
            j=np.searchsorted(p1,u)
            if 0<j<len(p1) and p1[j]-p1[j-1]<1.5*P0: d.append((u-.5*(p1[j]+p1[j-1]))*86400)
        d=np.array(d); print('   ',nm,'offset sec-pri-P/2 = %.1f +- %.1f (n %d)'%(np.median(d),1.25*1.48*np.median(abs(d-np.median(d)))/len(d)**.5,len(d)),'by thirds',[round(np.median(a),1) for a in np.array_split(d,3)])
    r=RT.get(f'KIC {k}',[None])[0]
    if r: print('    TESS x (sec-pri, deeper first) %.1f  depths %.4f %.4f'%(r['x'],r['d1'],r['d2']))
