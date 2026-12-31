"""Monte Carlo draws of the forced e cos(omega) for one binary, from a DR4 outer orbit, inner period, eclipse width and depth ratio (or velocities)"""
import sys,importlib.util as u,numpy as np,pandas as pd,os
S=os.path.dirname(os.path.abspath(__file__))+'/..'; c=os.getcwd(); os.chdir(S); sp=u.spec_from_file_location('ps','third/popsim.py'); ps=u.module_from_spec(sp); sp.loader.exec_module(ps); os.chdir(c)
f0=86400/np.pi/299792.458; lum=lambda x:np.where(x<.43,.23*x**2.3,np.where(x<2,x**4,1.4*x**3.5)); GR=np.linspace(.01,4,1500)
C=pd.read_csv(S+'/trip/calD.csv'); C=C[(C.L<3)&(C.L>.003)]; X=np.log10(C.L); Y=np.log10(C.mu.clip(lower=1e-3)); cB,cA=np.polyfit(X,Y,1); cS=1.4826*np.median(abs(Y-cA-cB*X))
def mass(MG):   # single main-sequence star, absolute G (Pecaut & Mamajek style, coarse)
    return np.interp(MG,[-1.5,.5,1.1,1.9,2.7,3.2,4.0,4.7,5.6,6.6,8,10],[5.5,2.7,2.2,1.8,1.5,1.35,1.15,1.0,.86,.74,.62,.45])
def draws(o,n=1500,g=None,mu=None):
    """o: dict P,MG,L (=-ln depth ratio),rsum,P3,dP3,e3,de3,a0 (mas),da0,plx,w (deg),dw, q,sq (optional, velocities), rv (optional outer K1)"""
    g=g or np.random.default_rng(0); t=lambda a,s:g.normal(a,s if np.isfinite(s) else 0,n)
    m1=mass(o['MG']+.6)*np.exp(g.normal(0,.12,n))
    if np.isfinite(o.get('q',np.nan)): q=t(o['q'],o['sq']); q=np.minimum(q,1/np.clip(q,.05,None))
    else: z=10**np.clip(cA+cB*np.log10(max(o['L'],.003))+g.normal(0,cS,n),-4,np.log10(.6)); q=(1-z)/(1+z)
    m2=m1*q; M=m1+m2; e3=np.clip(t(o['e3'],o['de3']),0,.95); s3=(o['P3']/365.25)**(2/3)*o['plx']; Mm=np.median(M); Lb=lum(np.median(m1))+lum(np.median(m2))
    aa=(Mm+GR)**(1/3)*s3*(GR/(Mm+GR)-lum(GR)/(Lb+lum(GR))); i=np.where((aa[1:]>=o['a0'])&(aa[:-1]<o['a0']))[0]; dk=np.interp(o['a0'],(Mm+GR)**(1/3)*s3*GR/(Mm+GR),GR); hi=GR[i[0]+1] if len(i) else min(max(np.median(m1),dk),1.7*dk)
    m3=g.uniform(dk,max(min(hi,1.7*dk),dk*1.001),n)
    if np.isfinite(o.get('m3rv',np.nan)): m3=np.clip(t(o['m3rv'],.12*o['m3rv']),.05,None)
    ef=ps.ef(o['P'],m1,m2,o['rsum'],m3,o['P3'],e3); w=np.radians(t(o['w'],min(o['dw'],100) if np.isfinite(o['dw']) else 100)); p=o['P']*f0*212.9*o['P']**(-1/3)*M**(1/3)*(1-q)/(1+q)
    return ef*np.cos(w),p,np.median(m3)
if __name__=='__main__': print('mu = 10^(%.2f + %.2f log L), scatter %.2f dex, N=%d'%(cA,cB,cS,len(C)))
