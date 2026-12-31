import numpy as np
bg=np.linspace(-3,6,91); sg=np.exp(np.linspace(np.log(5e-6),np.log(3e-3),28)); fg=np.array([.3,.5,.6,.7,.8,.9,.95,.99])
def cube(x,xe,P,p,pe):
    """loglik[i,b,s,f] for each system"""
    x,xe,P,p,pe=[np.asarray(a,float)[:,None,None] for a in (x,xe,P,p,pe)]
    w=2*P*86400/np.pi; b=bg[None,:,None]; s=np.sqrt(xe**2+(b*pe)**2+(w*sg[None,None,:])**2); S=np.hypot(w*.02,xe); d=x-b*p
    N=np.exp(-d*d/2/s**2)/s; W=np.exp(-d*d/2/S**2)/S*np.ones_like(N)
    return np.log(fg*N[...,None]+(1-fg)*W[...,None]+1e-300)
def best(C):
    L=C.sum(0) if C.ndim==4 else C; j=np.unravel_index(L.argmax(),L.shape); return bg[j[0]],sg[j[1]],fg[j[2]],L.max()
def run(name,x,xe,P,p,pe,nb=2000,np_=2000,seed=0):
    g=np.random.default_rng(seed); C=cube(x,xe,P,p,pe).astype('f4'); n=len(C); F=C.reshape(n,-1); b,s,f,l=best(C); i0=abs(bg).argmin(); i1=abs(bg-1).argmin()
    T=C.sum(0); 
    W=np.stack([np.bincount(g.integers(0,n,n),minlength=n) for _ in range(nb)]).astype('f4')
    B=bg[np.concatenate([(W[k:k+50]@F).argmax(1) for k in range(0,nb,50)])//(len(sg)*len(fg))]
    x,xe,P,p,pe=map(np.asarray,(x,xe,P,p,pe)); q=[]
    for k in range(np_):
        j=g.permutation(n); 
        if k==0: M=np.stack([cube(x,xe,P,np.full(n,p[m]),np.full(n,pe[m]))[:,::2,::2,::2].astype('f4') for m in range(n)],1) if n<60 else None
        c=M[np.arange(n),j] if M is not None else cube(x,xe,P,p[j],pe[j])[:,::2,::2,::2]
        t=c.sum(0); q.append(t[bg[::2]>0].max()-t[abs(bg[::2])<.06].max())
    t=C[:,::2,::2,::2].sum(0); obs=t[bg[::2]>0].max()-t[abs(bg[::2])<.06].max()
    pc=np.percentile(B,[2.5,16,50,84,97.5]).round(2)
    print(f'{name}: N={n} beta={b:.2f} s={s:.1e} f={f:.2f} lnL(best)-lnL(0)={l-T[i0].max():.1f} lnL(best)-lnL(1)={l-T[i1].max():.1f} boot={pc} P(b<=0)={np.mean(B<=0.01):.4f} perm p={(1+np.sum(np.array(q)>=obs))/(1+np_):.4f}',flush=True)
