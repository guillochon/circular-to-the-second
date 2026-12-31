import sys; sys.path.insert(0,'third'); sys.path.insert(0,'.')
from popsim import *; A['sys']=A.sys.astype(str); B=A.set_index('sys')
def one(n,m3,P3,e3,w=None):
    r=B.loc[n]; v=[ef(r.P,r.m1,r.m2,r.rsum,m3,P3,e3,k) for k in(1,.5,2)]; print(f'{n}: forced e {v[0]:.2e} (k/2,2k: {v[1]:.1e},{v[2]:.1e})',f'|e cos w| {abs(v[0]*np.cos(np.radians(w))):.1e}' if w is not None else '',f'measured {r.ec:.1e} +- {r.ee:.1e}')
print('dm/M KIC6525196',(1.0351-.9712)/2.006); one('KIC 6525196',.777,418.9,.30,92); one('KIC 6525196',.777,418.9,.30,96)
one('V1061 Cyg',.925,5770,.47); one('V818 Tau',.5,3079,.4); one('CM Dra',.002,1000,.3)
# population: how many of the 101 should fall in each band from third stars alone, and for how many of the detected ones is a third star plausible
X=[draw(r.P,r.m1,r.m2,r.rsum) for r in A.itertuples()]; E=np.abs(np.stack([z[0] for z in X])); ob=A.ec.abs().values; det=(ob>np.maximum(2.7e-5,3*A.ee.values)); dt=np.maximum(2.7e-5,3*A.ee.values)
for lo,hi in((0,1e-4),(1e-4,1e-3),(1e-3,1e-2),(1e-2,1)):
    c=((E>dt[:,None])&(E>=lo)&(E<hi)).sum(0); print(f'{lo:.0e}-{hi:.0e}: observed detected {np.sum(det&(ob>=lo)&(ob<hi))}, third stars predict {c.mean():.1f} (95% {np.percentile(c,2.5):.0f}-{np.percentile(c,97.5):.0f})')
c=(E>dt[:,None]).sum(0); print('all detectable',c.mean().round(1),np.percentile(c,[2.5,97.5]),'observed',det.sum())
# needed companion for each detected star under 6e-3
print('longest outer period (d) that reaches the measured e cos w with m3=max(m1,m2), e3=0.6, cos=1:')
for r in A[det&(ob<6e-3)].itertuples():
    G=np.geomspace(15*r.P,1e6,5000); v=np.abs(ef(r.P,r.m1,r.m2,r.rsum,max(r.m1,r.m2),G,.6)); k=v>abs(r.ec); print(f'  {r.sys:32s} P={r.P:.2f} dm/M={(r.m1-r.m2)/(r.m1+r.m2):+.3f} ec={r.ec:+.1e} P3<{G[k].max() if k.any() else 0:.0f}')
