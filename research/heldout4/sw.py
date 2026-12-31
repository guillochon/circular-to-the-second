"""post hoc: keep every inner binary, swap the outer orbits among stars (within 3 period groups)"""
import sys,numpy as np,pandas as pd,psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
from predict import draws; from ftest import *
T=pd.read_csv('tab4.csv'); H=pd.read_csv('sample4.csv').set_index('TIC'); sel=sys.argv[1]
K=dict(all=T.x>-1e9,deep=T.d2>.01,xe10=T.xe<10,dr=T.dr<.9)[sel]; T=T[K].reset_index(drop=True); n=len(T); g=np.random.default_rng(3); M=200; b=np.digitize(T.P,np.quantile(T.P,[1/3,2/3])); fr=free(T.e.values); c=np.pi/2/T.P.values/86400
L=np.zeros((n,n,len(AG)),'f4')
for i in range(n):
    r=T.iloc[i]; h=H.loc[r.TIC]; rs=min(max(np.sin(np.pi*min(h.w,.2)) if np.isfinite(h.w) else .25,.08),.5); lt=r['lt']+r.slt*g.normal(size=M)
    for j in np.where(b==b[i])[0]:
        o=H.loc[T.TIC[j]]; v,_,_=draws(dict(P=r.P,MG=r.MG,L=-np.log(r.dr),rsum=rs,P3=o.P3,dP3=o.dP3,e3=o.e3,de3=o.de3,a0=o.a0,plx=o.plx,w=o.om,dw=o.dom,q=h.q,sq=h.sq,m3rv=T.m3[j]),M,g); F=abs(v)[None,:]*AG[:,None]; s=np.sqrt(r.ee**2+4e-10+(.15*F)**2); d=0
        for sg in(1,-1): m=abs(F+sg*lt); d=d+np.exp(-.5*((r.e-m)/s)**2)/s+np.exp(-.5*((r.e+m)/s)**2)/s
        L[i,j]=d.mean(1)/2/np.sqrt(2*np.pi)
def st(j): q=lnl(L[np.arange(n),j],fr); return q.max()-q[0].max(),AG[np.unravel_index(q.argmax(),q.shape)[0]]
o,a=st(np.arange(n)); ps=[]
for _ in range(2000):
    j=np.arange(n)
    for k in range(3): w=np.where(b==k)[0]; j[w]=g.permutation(w)
    ps.append(st(j)[0])
ps=np.array(ps); print(f'{sel}: N={n} real outer orbits dlnL={o:.1f} alpha={a:.2f}; swapped median {np.median(ps):.1f} 97.5% {np.percentile(ps,97.5):.1f}; p={(1+(ps>=o).sum())/2001:.4f}')
