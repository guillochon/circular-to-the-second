# inject eclipses with known offsets into each star's own real out-of-eclipse light (eclipses placed at quadrature, real ones masked) and re-measure
import json,numpy as np,pandas as pd,psutil,warnings
from multiprocessing import Pool
warnings.filterwarnings('ignore')
from timing import *
I=json.load(open('ids.json')); F=json.load(open('files.json')); R=json.load(open('resD_sap.json'))
def job(a):
    n,rs,k=a; r=R[n][0]; g=np.random.default_rng(k); P=r['P']; hw=P*np.arcsin(rs)/2/np.pi; off=g.uniform(-60,60)
    d=load(I[n][2],F[n].keys()); d=sorted(d,key=lambda z:-len(z[1]))
    if len(d)>10: d=[d[i] for i in np.linspace(0,len(d)-1,10).astype(int)]
    o=[]; tq=r['Tpri']+P*.25
    f=lambda t,T,dp:dp*prof(t-T-np.round((t-T)/P)*P,hw*.45,1.)
    for s,t,y in d:
        m=np.ones(len(t),bool)
        for T in (r['Tpri'],r['Tsec']): m&=abs(t-T-np.round((t-T)/P)*P)>hw*1.05
        t,y=t[m],y[m]
        o.append((s,t,y*(1-f(t,tq,max(r['d1'],r['d2'])))*(1-f(t,tq+P/2+off/86400,min(r['d1'],r['d2'])))))
    try: q=measure(o,P,hw,wmul=1.5)
    except Exception: q=None
    if not q: return n,off,None,None,None
    x=q['x']; x=x if abs(x-off)<abs(-x-off) or q['d1']>=q['d2'] else -x
    return n,off,x,q['xe'],rs
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); T=pd.read_csv('tabD_sap.csv'); U=T[(T.xe<8)&(T.rsum<.3)&(abs(T.x)<.02*T.P*86400)]
    with Pool(3) as p: q=p.map(job,[(a,b,k) for k,(a,b) in enumerate(zip(U.sys,U.rsum))],chunksize=1)
    Q=pd.DataFrame(q,columns=['sys','off','x','xe','rs']); Q.to_csv('inj.csv',index=False); print(len(Q),'measured',Q.x.notna().sum()); Q=Q.dropna(); z=(Q.x-Q.off); pull=z/Q.xe
    print('median diff',z.median().round(2),'MAD sd',(1.4826*abs(z-z.median()).median()).round(2),'pull MAD sd',(1.4826*abs(pull-pull.median()).median()).round(2),'|pull|>4:',(abs(pull)>4).sum(), 'slope',np.polyfit(Q.off[abs(z)<30],Q.x[abs(z)<30],1).round(3))
    print(Q[abs(pull)>4].round(2).to_string())
