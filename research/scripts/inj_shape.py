"""Injection test with eclipse shapes that are NOT the fitted template: two limb-darkened discs of unequal size (total, annular or partial), scaled to each star's own depths,
put into its real out-of-eclipse light. Second run: the discs also carry a brightness gradient, as large spots would give (1000 ppm rms in light outside eclipse)."""
import json,sys,numpy as np,pandas as pd,psutil,warnings
from multiprocessing import Pool
warnings.filterwarnings('ignore')
from timing import *
I=json.load(open('ids.json')); F=json.load(open('files.json')); R=json.load(open('resD_sap.json'))
g1=(np.arange(80)+.5)/40-1; X,Y=np.meshgrid(g1,g1); IN=X**2+Y**2<1; MU=np.sqrt(np.clip(1-X**2-Y**2,0,1))
def prof2(ph,rb,rf,ci,u,s):   # share of light lost from disc rb (gradient s along the orbit) behind disc rf
    B=np.where(IN,(1-u*(1-MU))*(1+s*X),0); B=B/B.sum(); xx=np.sin(2*np.pi*ph); yy=ci*np.cos(2*np.pi*ph); b=B[IN]; px,py=rb*X[IN],rb*Y[IN]
    return np.array([b[(px-a)**2+(py-c)**2<rf*rf].sum() for a,c in zip(xx,yy)])
def job(a):
    n,rs,k,sp=a; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); r=R[n][0]; g=np.random.default_rng(1000+k); P=r['P']; hw=P*np.arcsin(rs)/2/np.pi; off=g.uniform(-60,60)
    q=g.uniform(.45,1.); r1,r2=rs/(1+q),rs*q/(1+q); ci=g.uniform(0,.75)*rs; u1,u2=g.uniform(.2,.6,2); s1,s2=(g.normal(0,1.5e-3,2) if sp else (0,0)); ph=np.linspace(-1.1,1.1,301)*np.arcsin(rs)/2/np.pi
    A,B=prof2(ph,r1,r2,ci,u1,s1),prof2(ph,r2,r1,ci,u2,s2); A,B=A/A.max(),B/B.max(); T=ph*P; kind='total' if ci<r1-r2 else 'partial'
    d=load(I[n][2],F[n].keys()); d=sorted(d,key=lambda z:-len(z[1])); d=[d[i] for i in np.unique(np.linspace(0,len(d)-1,min(6,len(d))).astype(int))]; o=[]; tq=r['Tpri']+P*.25
    f=lambda t,T0,dp,S:dp*np.interp(t-T0-np.round((t-T0)/P)*P,T,S,left=0,right=0)
    for s,t,y in d:
        m=np.ones(len(t),bool)
        for T0 in (r['Tpri'],r['Tsec']): m&=abs(t-T0-np.round((t-T0)/P)*P)>hw*1.05
        t,y=t[m],y[m]; o.append((s,t,y*(1-f(t,tq,max(r['d1'],r['d2']),A))*(1-f(t,tq+P/2+off/86400,min(r['d1'],r['d2']),B))))
    try: z=measure(o,P,hw,wmul=1.5)
    except Exception: z=None
    if not z: return n,sp,kind,q,ci/rs,off,None,None
    x=z['x']; x=x if abs(x-off)<abs(-x-off) or z['d1']>=z['d2'] else -x; return n,sp,kind,q,ci/rs,off,x,z['xe']
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); T=pd.read_csv('tabD_sap.csv'); U=T[(T.xe<8)&(T.rsum<.3)&(abs(T.x)<.02*T.P*86400)]
    with Pool(6) as p: q=p.map(job,[(a,b,k,sp) for sp in(0,1) for k,(a,b) in enumerate(zip(U.sys,U.rsum))],chunksize=1)
    Q=pd.DataFrame(q,columns='sys grad kind k cirs off x xe'.split()); Q.to_csv('inj_shape.csv',index=False)
    for sp in(0,1):
        a=Q[Q.grad==sp]; b=a.dropna(); z=b.x-b.off; E=np.hypot(1.2*b.xe,1.5); print('gradient' if sp else 'shape only',len(a),'measured',len(b),'median diff %.2f'%z.median(),'MAD sd %.2f'%(1.4826*abs(z-z.median()).median()),'within 1 sigma of final error %.2f'%(abs(z)<E).mean(),'2 sigma %.2f'%(abs(z)<2*E).mean(),'>3 sigma',(abs(z)>3*E).sum(),'| pull raw MAD sd %.2f'%(1.4826*abs(z/b.xe).median()),'slope %.3f'%np.polyfit(b.off[abs(z)<30],b.x[abs(z)<30],1)[0],'kinds',b.kind.value_counts().to_dict()); print(b[abs(z)>3*E].round(2).to_string())
