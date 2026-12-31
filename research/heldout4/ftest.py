"""Test of forced eccentricity. e_obs = |x| pi/(2P) is compared with |a*F +- light travel| + free part.
F: draws of the forced e cos w (n stars x draws); lt: light-travel delay in e units. Mixture: share f circular apart from forcing, share 1-f free (log-uniform)."""
import numpy as np
AG=np.r_[0,np.geomspace(.1,10,21)]; FG=np.arange(.05,1,.05); LO,HI=1e-5,.5; NORM=1/(np.log(HI/LO)+1)
def free(e): return NORM/np.maximum(np.abs(e),LO)
def tables(e,se,F,lt,sl,g,nd=250):
    """lik[i,j,a]: star i's data under star j's forced prediction"""
    n=len(e); F=np.abs(F[:,g.integers(0,F.shape[1],nd)]); T=np.zeros((n,n,len(AG)),'f4'); LT=lt[:,None]+sl[:,None]*g.normal(size=(n,nd))
    for ia,a in enumerate(AG):
        for i in range(n):
            f=a*F; s=np.sqrt(se[i]**2+(2e-5)**2+(.15*f)**2); d=0
            for sg in(1,-1): m=np.abs(f+sg*LT[i][None,:]); d=d+np.exp(-.5*((e[i]-m)/s)**2)/s+np.exp(-.5*((e[i]+m)/s)**2)/s
            T[i,:,ia]=d.mean(1)/2/np.sqrt(2*np.pi)
    return T
def lnl(L,fr): return np.log(FG[None,None,:]*L[:,:,None]+(1-FG[None,None,:])*fr[:,None,None]).sum(0)
def test(e,se,F,lt,sl,P,g,nperm=2000,nboot=0):
    n=len(e); T=tables(e,se,F,lt,sl,g); fr=free(e); L0=T[np.arange(n),np.arange(n)]; q=lnl(L0,fr); base=q[0].max(); prof=q.max(1); i=np.unravel_index(q.argmax(),q.shape); stat=prof.max()-base
    b=np.digitize(P,np.quantile(P,[1/3,2/3])); G=[np.where(b==k)[0] for k in range(3)]; c=0; ps=[]
    for _ in range(nperm):
        j=np.arange(n)
        for k in G: j[k]=g.permutation(k)
        r=lnl(T[np.arange(n),j],fr); ps.append(r.max()-r[0].max())
    p=(1+np.sum(np.array(ps)>=stat-1e-9))/(1+nperm); W=np.exp(prof[1:]-prof[1:].max()); cd=np.cumsum(W)/W.sum(); A=AG[1:]; lo,md,hi=[np.exp(np.interp(z,cd,np.log(A))) for z in(.025,.5,.975)]
    return dict(n=n,stat=stat,p=p,alpha=AG[i[0]],f=FG[i[1]],lo=lo,med=md,hi=hi,prof=prof-base,L0=L0,perm50=np.median(ps))
