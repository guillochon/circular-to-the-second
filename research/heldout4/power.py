import sys,numpy as np,pandas as pd,psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
from multiprocessing import Pool
from ftest import *
D=pd.read_csv('cand.csv'); Z=np.load('Z.npy'); pl=np.load('pl.npy')
def one(a):
    k,share,al,ff,PM=a; g=np.random.default_rng(100+k); u=np.where((~D.used)&(D.P<PM)&(D.P3/D.P>10))[0]; u=u[g.random(len(u))<share]; n=len(u); P=D.P.values[u]; c=np.pi/2/P/86400
    F=Z[u]; t=F[np.arange(n),g.integers(0,F.shape[1],n)]; l=pl[u][np.arange(n),g.integers(0,1000,n)]*c; se=np.exp(g.normal(np.log(8),.9,n))*c; circ=g.random(n)<ff
    y=al*t+g.choice([1,-1],n)*l*0+l*np.where(g.random(n)<.82,1,-1)+g.normal(0,1.5e-5,n)+np.where(circ,0,np.exp(g.uniform(np.log(1e-5),np.log(.3),n))*g.choice([1,-1],n))
    r=test(np.abs(y+g.normal(size=n)*se),se,F,np.median(pl[u],1)*c,pl[u].std(1)*c,P,g,200); return n,r['p'],r['alpha'],r['lo'],r['hi']
if __name__=='__main__':
    J=[(a,b,c) for a,b,c in((1,.7,5),(1,.4,5),(0,.7,5),(1,.7,3))]
    with Pool(8) as p:
        for al,ff,PM in J:
            R=np.array(p.map(one,[(k,.6,al,ff,PM) for k in range(16)])); print(f'alpha {al} circular share {ff} P<{PM}: n~{R[:,0].mean():.0f}  p<.01 {np.mean(R[:,1]<.01):.2f}  p<.05 {np.mean(R[:,1]<.05):.2f}  alpha med {np.median(R[:,2]):.2f}  range has 1 {np.mean((R[:,3]<1)&(R[:,4]>1)):.2f} hi/lo {np.median(R[:,4]/R[:,3]):.1f}',flush=True)
