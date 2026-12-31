"""post hoc: keep every inner binary, swap the outer orbits among stars (within 3 period groups)"""
import sys,numpy as np,pandas as pd,psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
from predict import draws; from ftest import *
T=pd.read_csv('tab4.csv'); H=pd.read_csv('sample4.csv').set_index('TIC'); sel=sys.argv[1]
K=T.x>-1e9; T=T[K].reset_index(drop=True); n=len(T); g=np.random.default_rng(3); M=200; b=np.digitize(T.P,np.quantile(T.P,[1/3,2/3])); fr=free(T.e.values); c=np.pi/2/T.P.values/86400
L=np.zeros((n,n,len(AG)),'f4')
for i in range(n):
    r=T.iloc[i]; h=H.loc[r.TIC]; rs=min(max(np.sin(np.pi*min(h.w,.2)) if np.isfinite(h.w) else .25,.08),.5); lt=r['lt']+r.slt*g.normal(size=M)
    for j in np.where(b==b[i])[0]:
        o=H.loc[T.TIC[j]]; v,_,_=draws(dict(P=r.P,MG=r.MG,L=-np.log(T.dr[j] if sel=='mass' else r.dr),rsum=rs,P3=h.P3,dP3=h.dP3,e3=o.e3 if sel=='ecc' else h.e3,de3=o.de3 if sel=='ecc' else h.de3,a0=h.a0,plx=h.plx,w=h.om,dw=h.dom,q=h.q if sel!='mass' else np.nan,sq=h.sq,m3rv=r.m3),M,g); F=abs(v)[None,:]*AG[:,None]; s=np.sqrt(r.ee**2+4e-10+(.15*F)**2); d=0
        for sg in(1,-1): m=abs(F+sg*lt); d=d+np.exp(-.5*((r.e-m)/s)**2)/s+np.exp(-.5*((r.e+m)/s)**2)/s
        L[i,j]=d.mean(1)/2/np.sqrt(2*np.pi)
def st(j): q=lnl(L[np.arange(n),j],fr); return q.max()-q[0].max(),AG[np.unravel_index(q.argmax(),q.shape)[0]]
o,a=st(np.arange(n)); ps=[]
for _ in range(2000):
    j=np.arange(n)
    for k in range(3): w=np.where(b==k)[0]; j[w]=g.permutation(w)
    ps.append(st(j)[0])
ps=np.array(ps); print('swap only',f'{sel}: N={n} real values dlnL={o:.1f} alpha={a:.2f}; swapped median {np.median(ps):.1f} 97.5% {np.percentile(ps,97.5):.1f}; p={(1+(ps>=o).sum())/2001:.4f}')
