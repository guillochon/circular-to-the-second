"""forced e cos w that realistic tertiaries give the 101 binaries (secular octupole, tides + GR + rotation), compared with the data"""
import numpy as np,pandas as pd
from scipy.stats import norm
A=pd.read_csv('pop.csv'); g=np.random.default_rng(1); N=4000
def kaps(m): return 10**np.interp(np.log10(m),np.log10([.2,.5,.8,1.,1.2,1.4,1.7,2.,2.5,3.5]),[-.85,-1.1,-1.45,-1.85,-2.2,-2.35,-2.42,-2.45,-2.45,-2.5])
def R(m): return np.where(m<1,m**.9,m**.75)*1.15
def prec(P,m1,m2,rs,kf=1.):          # precession rates in units of n
    M=m1+m2; a=4.2083*(M*P**2)**(1/3); r1,r2=R(m1),R(m2); s=rs*a/(r1+r2); r1,r2=r1*s/a,r2*s/a; gr=3*4.925e-6*M/(a*2.3208)
    t=15*kf*(kaps(m1)*r1**5*m2/m1+kaps(m2)*r2**5*m1/m2); ro=kf*(kaps(m1)*r1**5*(1+m2/m1)+kaps(m2)*r2**5*(1+m1/m2)); return gr+t+ro
def ef(P,m1,m2,rs,m3,P3,e3,kf=1.):
    M=m1+m2; al=((P/P3)**2*M/(M+m3))**(1/3); f=1-e3**2
    g1=.75*m3/M*al**3*f**-1.5; g3=.75*P/P3*m1*m2/M**2*al**2/f**2; oc=15/16*m3/M*(m1-m2)/M*al**4*e3*f**-2.5
    return oc/np.abs(g1-g3+prec(P,m1,m2,rs,kf))
def fT(P): return np.interp(np.log10(P),np.log10([3,6,12,30]),[.96,.75,.4,.34])   # Tokovinin et al. 2006
def draw(P,m1,m2,rs,mu=5.03,sg=2.28,scale=1.,kf=1.,n=N):
    M=m1+m2; e3=g.uniform(0,.8,n); q=g.uniform(.1,1,n); m3=q*max(m1,m2)
    lo=np.log10(P*4.7*(1+m3/M)**.4*(1+e3)**.6/(1-e3)**1.8*1.5); u=g.uniform(norm.cdf((lo-mu)/sg),1); P3=10**np.minimum(mu+sg*norm.ppf(np.minimum(u,1-1e-12)),12)
    has=g.random(n)<fT(P)*scale; e=ef(P,m1,m2,rs,m3,P3,e3,kf)*np.cos(g.uniform(0,2*np.pi,n)); return np.where(has,e,0),P3,has,m3,e3
if __name__=='__main__':
    print('P3 (d) giving forced e = 2.7e-5 for e3=0.4, m3=0.6: ')
    for nm,P,m1,m2,rs in (('2 d 1.2+1.0',2,1.2,1.0,.32),('4 d 1.5+1.2',4,1.5,1.2,.25),('4 d 1.3+1.25',4,1.3,1.25,.22),('8.5 d TV Nor',8.52,2.05,1.67,.13)):
        G=np.geomspace(20*P,1e6,4000); v=ef(P,m1,m2,rs,.6,G,.4); print(f'  {nm}: prec {prec(P,m1,m2,rs):.1e} n; P3<{G[v>2.7e-5].max() if (v>2.7e-5).any() else 0:.0f} d; e at 1 yr {np.interp(365,G,v):.1e}, 3 yr {np.interp(1096,G,v):.1e}, 10 yr {np.interp(3650,G,v):.1e}')
    for lab,k in (('standard',{}),('k x0.5',dict(kf=.5)),('k x2',dict(kf=2.)),('all have thirds',dict(scale=9)),('P3 peak 1e4',dict(mu=4.)),):
        Z=[draw(r.P,r.m1,r.m2,r.rsum,**k) for r in A.itertuples()]; E=np.abs(np.stack([z[0] for z in Z])); P3=np.stack([z[1] for z in Z]); h=np.stack([z[2] for z in Z])
        print(f'{lab:16s} share >1e-6 {np.mean(E>1e-6):.3f}  >1e-5 {np.mean(E>1e-5):.3f}  >2.7e-5 {np.mean(E>2.7e-5):.3f}  >1e-4 {np.mean(E>1e-4):.3f}  >1e-3 {np.mean(E>1e-3):.3f}; share of stars with P3<1000 d {np.mean(h&(P3<1000)):.3f}, <3000 d {np.mean(h&(P3<3000)):.3f}; median P3 of those >2.7e-5: {np.median(P3[h&(E>2.7e-5)]):.0f} d')
