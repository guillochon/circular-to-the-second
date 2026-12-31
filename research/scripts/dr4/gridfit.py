"""Width s and fraction f of the circular group by direct integration over (s, f, broad width, error scale, extra scatter); same model and priors as scat.py"""
import os,sys; os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2'); import numpy as np,pandas as pd,psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
LS=np.linspace(np.log(1e-7),np.log(1e-3),60); LB=np.linspace(np.log(2e-4),np.log(.3),16); F=np.linspace(.03,.97,32)
def fit(nm,D,mode='',ks=.15,jmax=30.):
    w=(2*D.P.values*86400/np.pi); d=(D.x-D.p).values; pe=D.pe.values; e=D.xe.values if 'raw' in mode else D.e.values
    K=np.linspace(-2.4*ks,2.4*ks,7) if ks>0 else np.array([0.]) if ks==0 else np.linspace(-np.log(4),np.log(4),13); jm=60 if 'act' in mode else jmax; J=np.array([0.]) if 'noj' in mode else np.r_[np.arange(0,6,.5),np.arange(6,jm,2.)]+0.; wj=np.gradient(J) if len(J)>1 else np.ones(1)
    sc=D.a.values if 'act' in mode else D.P.values/4 if 'per' in mode else np.ones(len(D)); post=np.zeros((len(LS),len(F))); Z=[]; M=[];jk=[]
    for lk in K:
        for j,q in zip(J,wj):
            n=(np.exp(lk)*e)**2+pe**2+(j*sc)**2; g=lambda W:np.exp(-d*d/2/(n+(w*np.exp(W)[:,None])**2))/np.sqrt(n+(w*np.exp(W)[:,None])**2)
            A=g(LS)+1e-300; B=g(LB)+1e-300; L=np.zeros((len(LS),len(LB),len(F)))
            for i in range(len(d)): L+=np.log(A[:,i][:,None,None]*F+B[:,i][None,:,None]*(1-F))
            lp=(-.5*(lk/ks)**2 if ks>0 else 0); M.append(L.max()+lp); jk.append((j,lk)); Z.append((L+lp,q))
    m=max(M); pj=[]
    for (L,q) in Z: t=np.exp(L-m).sum(1)*q; post+=t; pj.append(t.sum())
    ps=post.sum(1); c=np.cumsum(ps)/ps.sum(); Q=lambda p:np.exp(np.interp(p,c,LS+.5*(LS[1]-LS[0])))*1e5; pf=np.cumsum(post.sum(0))/post.sum(); q=np.interp([.16,.5,.84],pf,F); flat=ps*np.exp(LS); cf=np.cumsum(flat)/flat.sum(); jj=np.array(jk)[:,0]; pj=np.array(pj)/sum(pj)
    print(f'{nm:30s} N={len(D):3d} s med {Q(.5):.2f} [{Q(.16):.2f},{Q(.84):.2f}] 95%<{Q(.95):.2f}e-5 (flat in s <{np.exp(np.interp(.95,cf,LS))*1e5:.2f}) f={q[1]:.2f} -{q[1]-q[0]:.2f}+{q[2]-q[1]:.2f} jit mean {(jj*pj).sum():.1f} max lnpost={m:.2f}; s->0 cost {m-max(z[0][0].max() for z in Z):.2f}',flush=True)
def sets():
    Z=pd.read_csv('dr4/pop4.csv'); O=pd.read_csv('act.csv'); T=pd.read_csv('tabD_sap.csv').set_index('sys'); H=pd.read_csv('ho/tab.csv'); H.index='TIC '+H.TIC.astype(str); O['xe']=[T.xe[s] if q=='D' else H.xe[s] for s,q in zip(O.sys,O.samp)]; O['a']=O.act/1000
    N=Z[(Z.samp=='D')|Z.src.str.startswith('H1')]; f=lambda D:D[['m1','m2']].max(axis=1); md=Z.act.median(); U=Z.assign(p=0.)
    return {'old101':(O,),'old101 raw noj':(O,'raw noj',0),'old no corr':(O.assign(p=0.),),'new H1 only':(N,),'all':(Z,),'jit~act':(Z,'act'),'no jitter':(Z,'noj'),'k=1':(Z,'',0),'k free':(Z,'',-1),'raw k=1':(Z,'raw',0),'jit~period':(Z,'per'),'quiet half':(Z[Z.act<=md],),'active half':(Z[Z.act>md],),'no light-travel correction':(U,),
     'DEBCat':(Z[Z.samp=='D'],),'held-out':(Z[Z.samp=='H'],),'P<3':(Z[Z.P<3],),'3-6':(Z[(Z.P>=3)&(Z.P<6)],),'P>=6':(Z[Z.P>=6],'',.15,15.),'M>=1.3':(Z[f(Z)>=1.3],),'M<1.3':(Z[f(Z)<1.3],)}
if __name__=='__main__':
    S=sets()
    for k in (sys.argv[1:] or list(S)): fit(k,*S[k])
