"""Width of the circular group among weakly damped hot binaries, chosen by calculated damping and NOT by measured eccentricity.
Mixture of two zero-centred Gaussians in e cos w (width s, share f; broad width b), extra scatter t (s), error scale (log-normal, 0.15)."""
import os,numpy as np,pandas as pd; from scipy.special import logsumexp
R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../paper/data/'); Z=pd.read_csv(R+'pop_dr4.csv'); T=pd.read_csv(R+'tide_tracks.csv')
sg=np.geomspace(1e-7,3e-4,70); F=np.linspace(.02,.98,33); BB=np.geomspace(1e-3,.3,14); TT=np.linspace(0,15,31); Q=np.array([-1.5,-.75,0,.75,1.5])
def post(z):
    e=z.ec.values; c=np.pi/2/z.P.values/86400; out=np.full((len(sg),len(F),len(TT),len(Q),len(BB)),-np.inf)
    N=lambda v:-.5*(e**2/v+np.log(2*np.pi*v))
    for i,t in enumerate(TT):
        for j,q in enumerate(Q):
            n=(z.ee.values*np.exp(.15*q))**2+(t*c)**2; B=np.exp(N(BB[:,None]**2+n))   # broad: b x star
            A=np.exp(N(sg[:,None]**2+n))
            for k,f in enumerate(F): out[:,k,i,j,:]=np.log(f*A[:,None,:]+(1-f)*B[None]+1e-300).sum(-1)-.5*q*q
    return out
def rep(nm,z,w=None):
    L=post(z)
    if w is not None: L=L+w[None,None,:,None,None]
    p=np.exp(logsumexp(L,axis=(1,2,3,4))-logsumexp(L)); lim=np.exp(np.interp(.95,np.cumsum(p),np.log(sg))); pf=np.exp(logsumexp(L,axis=(0,2,3,4))-logsumexp(L)); m=(pf*F).sum(); d=p*sg; d/=d.sum()
    print(f'{nm:52s} N={len(z):3d} s<{lim*1e5:.2f}e-5 (flat in s: {np.interp(.95,np.cumsum(d),sg)*1e5:.2f}) f={m:.2f}+-{np.sqrt((pf*(F-m)**2).sum()):.2f}',flush=True); return logsumexp(L,axis=(0,1,3,4))-logsumexp(L)
hot=T[(T.m1>=1.3)&(T.n<1)]; h=Z[Z.sys.isin(hot.sys)&(Z.samp=='D')]; print('hot, below one e-folding:',len(hot),'circular',(~hot.ecc.astype(bool)).sum(),'matched',len(h))
wt=rep("rest: all without the weakly damped hot",Z[~Z.index.isin(h.index)])
rep('weakly damped hot, scatter free',h); rep('weakly damped hot, scatter from the others',h,wt); rep('same, best fit tracks only (chi2<9)',h[h.sys.isin(hot[hot.chi2<9].sys)],wt)
