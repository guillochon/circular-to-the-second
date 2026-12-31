"""Kozai-Lidov: circular inner orbit unstable if 5 sin^2(tilt) > 2 + gx/g1 (g1 = coplanar precession from the third star, gx = tides+rotation+GR). Needs g1 share > 25%."""
import os,sys; os.environ['OPENBLAS_NUM_THREADS']='1'; sys.path[:0]=['../trip','../ast']
import numpy as np,pandas as pd,tilt as tl
T=pd.read_pickle('T2.pkl'); H=pd.read_csv('../trip/sample4.csv').set_index('TIC'); T['w']=np.radians(H.om[T.TIC].values); N=300
def job(ix):
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); g=np.random.default_rng(ix[0]); u=T.iloc[ix]; n=len(u); r=lambda c:np.repeat(np.asarray(c,float)[:,None],N,1)
    dO=g.uniform(-np.pi,np.pi,(n,N)); m1=r(u.m1)
    # same random factors as the coplanar draws: scatter of the mass difference and of m3
    z=(1-r(u.q))/(1+r(u.q)); z=np.minimum(z*10**g.normal(0,.43,(n,N)),.6); q=(1-z)/(1+z); m3=r(u.m3)*g.uniform(.8,1.25,(n,N)); w=g.uniform(0,2*np.pi,(n,N))*0+r(u.w)+np.pi*g.integers(0,2,(n,N))
    a=(r(u.P),m1,m1*q,m3,r(u.P3),np.minimum(r(u.e3),.85),w,np.full((n,N),np.pi/2),r(np.radians(u.i3)))
    v,e,t=tl.forced(*a,dO,r(u.gx),turns=10,steps=30); v0,e0,_=tl.forced(*a[:8],np.full((n,N),np.pi/2),0*dO,r(u.gx),turns=10,steps=30); return v,e,t,v0
if __name__=='__main__':
    from multiprocessing import Pool; I=np.array_split(np.arange(len(T)),18)
    with Pool(9) as p: R=p.map(job,[i for i in I])
    v,e,t,v0=[np.concatenate([x[k] for x in R]) for k in range(4)]; eps=(T.gx/T.g1).values; th=np.radians(t); un=5*np.sin(th)**2>2+eps[:,None]; T['pun']=un.mean(1); s=T.share.values
    c=np.pi/2/T.P/86400; net=(abs(T.x*c)-T['lt']); T['det']=(T.e-T['lt'])>3*np.hypot(T.ee,T.slt)
    print('can be unstable at some tilt (share>25%%): %d of %d'%((eps<3).sum(),len(T)),'| allowed by the measured inclination: %d'%(T.pun>0).sum(),'| expected number if nodes are random: %.1f'%T.pun.sum()); print('numerical check: e>0.02 where unstable %.2f, where stable %.3f'%((e[un]>.02).mean(),(e[~un]>.02).mean()))
    D=T.det.values; print('detected:',D.sum(),'of which can be unstable',(D&(eps<3)).sum(),'| e>0.01:',[(int(a),round(b,4),round(c_,3),round(p_,2)) for a,b,c_,p_ in zip(T.TIC,T.e,T.share,T.pun) if b>.01])
    f=np.where(np.isfinite(e)&(e<.02),abs(v),.02); np.savez('koz.npz',f=f,f0=abs(v0),un=un,t=t)
    for n,k in (('third>20%',s>.2),('3-20%',(s>.03)&(s<=.2)),('<3%',s<=.03)):
        o=~un[k]; a=np.median(f[k],1)/np.median(abs(v0[k]),1); rm=np.sqrt(np.nanmean(np.minimum(f[k],.02)**2,1))/np.sqrt(np.mean(v0[k]**2,1)); print(n,'N',k.sum(),'tilted/coplanar size: median %.2f (16-84%% of stars %.2f-%.2f); 84th percentile of the ratio over nodes %.2f; unstable share of nodes %.2f; detected %d'%(np.median(a),*np.percentile(a,[16,84]),np.median(np.percentile(f[k],84,1)/np.percentile(abs(v0[k]),84,1)),un[k].mean(),D[k].sum()))
