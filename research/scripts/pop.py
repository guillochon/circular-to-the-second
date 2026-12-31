import numpy as np,pandas as pd,sys
from scipy.optimize import minimize
T=pd.read_csv('tabD_sap.csv'); T=T[~T.amb].copy(); T['e']=np.hypot(1.2*T.xe,1.5); T['samp']='D'
h=pd.read_csv('ho/tab.csv'); h=h[~h.amb].copy(); H=pd.read_csv('ho/H1.csv').set_index('TIC'); h['samp']='H'; h['sys']='TIC '+h.TIC.astype(str)
g=H.loc[h.TIC]; K=(g.K1+g.K2).values; hi=np.minimum(g.K1,g.K2).values; lo=np.maximum(g.K1,g.K2).values
h['m1']=1.0361e-7*K**2*lo*h.P.values; h['m2']=1.0361e-7*K**2*hi*h.P.values; h['rsum']=np.sin(np.pi*1.34*g.w.values)
A=pd.concat([T,h],ignore_index=True)[['samp','sys','P','q','m1','m2','rsum','dT','p','pe','x','e']]
A['ec']=(A.x-A.p)*np.pi/2/A.P/86400; A['ee']=np.hypot(A.e,A.pe)*np.pi/2/A.P/86400
A=A[(A.e<10)&(A.P>1)]; A.to_csv('pop.csv',index=False)
if __name__=='__main__':
    k=A[(A.samp=='D')&(A.p.abs()>9)&(A.e<6.5)]; print('ALL D systems p>9,e<6.5 (selection check):'); print(k.sort_values('p')[['sys','P','p','x','e','ec']].round(5).to_string())
    print('N',len(A),A.samp.value_counts().to_dict(),'median ee',A.ee.median())
    def ll(ls,f,lb,k,j,D,beta=1):
        w=2*D.P.values*86400/np.pi; n2=(k*D.e.values)**2+D.pe.values**2+j**2; d=D.x.values-beta*D.p.values
        s1=n2+(w*np.exp(ls))**2; s2=n2+(w*np.exp(lb))**2
        return np.log(f*np.exp(-d*d/2/s1)/np.sqrt(s1)+(1-f)*np.exp(-d*d/2/s2)/np.sqrt(s2)+1e-300).sum()
    def post(D,nm,jit=True,n=9000,seed=1):
        g=np.random.default_rng(seed); 
        def lp(t):
            ls,f,lb,lk,j=t
            if not(np.log(1e-7)<ls<np.log(1e-3) and .02<f<.98 and np.log(2e-4)<lb<np.log(.3) and 0<=j<15): return -np.inf
            if not jit and j>1e-3: return -np.inf
            return ll(ls,f,lb,np.exp(lk),j,D)-.5*(lk/.15)**2
        # affine-invariant ensemble
        W=24; X=np.stack([np.log(1e-5)+g.normal(0,.5,W),.7+g.normal(0,.05,W),np.log(.01)+g.normal(0,.3,W),g.normal(0,.05,W),(abs(g.normal(1,.5,W)) if jit else np.zeros(W))],1); L=np.array([lp(x) for x in X]); out=[]
        for it in range(n//4):
            for h_ in (0,1):
                a=np.arange(h_,W,2); b=np.arange(1-h_,W,2); z=(g.random(len(a))+1)**2/2; Y=X[g.choice(b,len(a))]; N=Y+z[:,None]*(X[a]-Y); 
                if not jit: N[:,4]=0
                l=np.array([lp(x) for x in N]); ac=np.log(g.random(len(a)))<(4 if jit else 3)*0+((5 if jit else 4)-1)*np.log(z)+l-L[a]; X[a[ac]]=N[ac]; L[a[ac]]=l[ac]
            if it>n//12: out.append(X.copy())
        o=np.concatenate(out); s=np.exp(o[:,0]); pr=lambda v:np.percentile(v,[2.5,16,50,84,97.5])
        ps=1/s; # reweight log prior -> uniform-in-s prior
        w=s/s.sum(); i=np.argsort(s); u95=s[i][np.searchsorted(np.cumsum(w[i]),.95)]
        print(f'{nm:28s} N={len(D):3d} s(1e-5)={pr(s*1e5).round(2)} 95%<{np.percentile(s,95)*1e5:.2f} (flat-s prior <{u95*1e5:.2f}) f={pr(o[:,1]).round(2)} broad={pr(np.exp(o[:,2])).round(4)} k={pr(np.exp(o[:,3]))[[1,2,3]].round(2)} jit={pr(o[:,4])[[1,2,3]].round(1)}',flush=True)
        # evidence of nonzero s: lnL profile
    from multiprocessing.pool import ThreadPool
    for a in [(A,'all'),(A,'all, no jitter',False),(A[A.samp=='D'],'sample D'),(A[A.samp=='H'],'held-out'),(A[A.e<4],'e<4 s'),(A[A.P<3],'P<3'),(A[(A.P>=3)&(A.P<6)],'3<P<6'),(A[A.P>=6],'P>6')]: post(*a)
    # profile
    def prof(D,ls): 
        b=min((minimize(lambda t:-ll(ls,1/(1+np.exp(-t[0])),t[1],np.exp(t[2]),abs(t[3]),D)+.5*(t[2]/.15)**2,[1,np.log(.01),0,j0],method='Nelder-Mead',options=dict(maxiter=600)) for j0 in(.1,3)),key=lambda z:z.fun); return -b.fun
    sg=[1e-7,3e-6,6e-6,1e-5,1.4e-5,2e-5,3e-5,4e-5]; v=np.array([prof(A,np.log(s)) for s in sg]); print('profile lnL vs s',dict(zip(sg,(v-v.max()).round(2))))
