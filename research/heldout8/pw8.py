"""Power of test 8 from catalog predictions only: 100 of the 275 stars, 7 s errors, circular share 0.6"""
import sys,numpy as np,pandas as pd,multiprocessing as mp; sys.path[:0]=['../trip']
from ftest import *
def one(a):
    al,s=a; import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); d=np.load('pw8.npz'); Z,lt,P=d['Z'],d['lt'],d['P']; c=np.pi/2/P/86400; g=np.random.default_rng(100+s); n=100; j=g.choice(len(P),n,replace=False); ee=7*c[j]; F=Z[j,g.integers(0,Z.shape[1],n)]; circ=g.random(n)<.6; fr=np.exp(g.uniform(np.log(1e-5),np.log(.1),n))*np.cos(g.uniform(0,6.28,n))
    e=np.abs(np.where(circ,al*F+lt[j]*c[j]*g.choice([1,-1],n)+2e-5*g.normal(size=n),fr)+ee*g.normal(size=n)); r=test(e,ee,np.abs(Z[j]),lt[j]*c[j],.1*lt[j]*c[j],P[j],g,200); return al,r['p'],r['lo'],r['med'],r['hi']
if __name__=='__main__':
    from predict import draws; H=pd.read_csv('sample8.csv'); g=np.random.default_rng(1); Z=[];L=[]
    for r in H.itertuples():
        rs=np.sin(np.pi*min(r.w,.2)) if np.isfinite(r.w) else .25; v,p,m=draws(dict(P=r.P,MG=r.MG,L=-np.log(max(r.dr,.01)) if np.isfinite(r.dr) else .15,rsum=min(max(rs,.08),.5),P3=r.P3,dP3=r.dP3,e3=r.e3,de3=r.de3,a0=r.a0,plx=r.plx,w=r.om,dw=r.dom,q=np.nan,sq=np.nan),400,g); Z.append(v); L.append(np.median(p))
    Z=np.array(Z); np.savez('pw8.npz',Z=Z,lt=np.abs(L),P=H.P.values); f=np.median(abs(Z),1); print('predicted median above 1e-4:',(f>1e-4).sum(),'above 3e-5:',(f>3e-5).sum(),'of',len(f))
    with mp.Pool(10) as p: o=pd.DataFrame(p.map(one,[(a,s) for a in(1,.84,3.2,0) for s in range(8)],chunksize=1),columns='a p lo med hi'.split())
    for a,u in o.groupby('a'): print('alpha',a,'p<.01: %.2f'%(u.p<.01).mean(),'range',u[['lo','med','hi']].median().round(2).tolist(),'overlaps .64-.99: %.2f'%((u.lo<=.99)&(u.hi>=.64)).mean(),'excludes 3.2: %.2f'%(u.hi<3.2).mean())
