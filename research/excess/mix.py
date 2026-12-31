"""Common factor or a few systems? Free eccentricities get a fitted log-normal instead of the fixed log-flat curve; same for mass ratios any/depth."""
from qfit import *
from itertools import product
s=T.share.values; r=T.Lrs.astype(float).values; y=np.abs(E); g=np.random.default_rng(5); u=g.normal(size=3000); cz=np.abs(np.cos(g.uniform(0,2*np.pi,3000)))
MU=np.log(10)*np.arange(-4,-.9,.25); SG=[.5,1,1.7,2.5,3.5]; fl={}
for m,sg in product(MU,SG):
    v=np.minimum(np.exp(m+sg*u),.8)*cz; z=np.sqrt(SE[:,None]**2+4e-10+(.12*v)**2); fl[m,sg]=.5*(np.exp(-.5*((y[:,None]-v)/z)**2)+np.exp(-.5*((y[:,None]+v)/z)**2)).mean(1)/z.mean(1)*0+ (.5*(np.exp(-.5*((y[:,None]-v)/z)**2)/z+np.exp(-.5*((y[:,None]+v)/z)**2)/z)).mean(1)/np.sqrt(2*np.pi)
FN=np.arange(0,.6,.03)
def best(k,wset):
    R=np.full(len(AG),-1e9); par=[None]*len(AG)
    for w in wset:
        X=(1-w)*A[k]+w*Bb[k]
        for key,f in fl.items():
            for nf in FN:
                t=np.log((1-nf)*X+nf*f[k][:,None]).sum(0); b=t>R; R[b]=t[b]
                for i in np.where(b)[0]: par[i]=(w,round(key[0]/np.log(10),2),key[1],round(nf,2))
    p=np.exp(R[1:]-R[1:].max()); cd=np.cumsum(p)/p.sum(); lo,md,hi=np.exp(np.interp([.025,.5,.975],cd,np.log(AG[1:]))); i1=np.argmin(abs(AG-1)); return 'alpha %.2f (%.2f-%.2f); lnL lost at alpha=1: %.1f, at alpha=0: %.1f; at alpha=1: wrong-q share %s, free e: log mean %s, width %s, share %s | best %s'%(md,lo,hi,R.max()-R[i1],R.max()-R[0],*par[i1],par[R.argmax()])
nm,k=[('<=20%',s<=.2),('<=20% sep',(s<=.2)&(r<.4)),('<=20% close',(s<=.2)&(r>=.4)),('>20%',s>.2),('all',s>-1)][int(sys.argv[1])]
for lab,w in(('depth ratios',[0]),('some wrong ratios',list(WG))): print(nm,k.sum(),lab,'|',best(k,w))
