"""Stall test with everything the star does AFTER a lock fails. Floor on e: g e_stall exp(-N D/g^2): D = damping per passage at e_stall, N = effective passages
(per-passage damping scales as M_env/n [ZW21 eqs for I and xi], so n=10..400 sums to N = 10 ln 40 = 37)."""
import numpy as np,pandas as pd
A=pd.read_csv('pop124.csv'); A['M']=A[['m1','m2']].max(axis=1); A['lim']=abs(A.ec)+2*A.ee
def floor(u,N,g,interp=True,P0f=1.,cap=True,q1=1.):
    f=np.clip(np.log(u.M)/np.log(2),0,1.3) if interp else (u.M>=1.3)*1.
    P0=6*(10/6)**f*P0f; L=.4*(50.)**f; R=1.26*(2/1.26)**f; w=2*np.pi/(u.P*86400); gw=L*3.828e33/(u.M*1.989e33*(R*6.957e10)**2*w**3)*300
    es=np.minimum(.4*(u.P/P0)**(31/6),1)*g; D=np.pi*gw/(3*es**2); e=es*np.exp(-np.minimum(N*D,200)); return (np.where(u.samp!='D',np.minimum(e,.05),e) if cap else e),D
def tail(p,k):
    d=np.array([1.])
    for q in p: d=np.convolve(d,[1-q,q])
    return min(1,d[k:].sum())
T=1e-4
def show(nm,u,**k):
    e,D=floor(u,**k); p=2/np.pi*np.arcsin(np.clip(T/np.maximum(e,1e-12),0,1)); r=u.lim<T; print(f'  {nm:42s} N={len(u):2d} round={r.sum()} allowed={p.sum():.2f} chance={tail(p,r.sum()):.1e}')
for s,B in {'101':A[A.samp!='C'],'DEBCat':A[A.samp=='D'],'124':A}.items():
    print(s)
    for nm,c in {'M<1.3,P>3':(B.M<1.3)&(B.P>3),'M<1.3,P>4':(B.M<1.3)&(B.P>4),'M>=1.3,P>5':(B.M>=1.3)&(B.P>5),'M>=1.3,P>6':(B.M>=1.3)&(B.P>6),'all M, P>4 / >6':((B.M<1.3)&(B.P>4))|((B.M>=1.3)&(B.P>6))}.items():
        u=B[c]; print(' ',nm)
        for v,k in {'as in draft (no passages, step P0)':dict(N=0,g=1,interp=False),'interp P0, N=40':dict(N=40,g=1),'N=100':dict(N=100,g=1),'e_stall/3, N=40':dict(N=40,g=1/3),'e_stall/10, N=0':dict(N=0,g=.1),'e_stall/10, N=40':dict(N=40,g=.1)}.items(): show(v,u,**k)
R=A[(A.lim<T)&(A.P>3)].copy(); e,D=floor(R,40,1); R['estall'],_=floor(R,0,1,cap=False); R['D']=D; R['floor40']=e; e3,_=floor(R,40,1/3); R['floor40_g3']=e3; print(R.sort_values('P')[['samp','sys','P','M','lim','estall','D','floor40','floor40_g3']].to_string(float_format=lambda v:'%.2g'%v))
