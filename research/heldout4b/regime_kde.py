"""Densities of the detected and undetected triples on both maps of Figure `regime`. Every system enters as ND draws from its errors
(masses, radii, outer orbit, third-star mass; pred6.py), each smoothed with a Gaussian kernel (Scott's rule for the number of systems, covariance of the medians). Output: density divided so that levels are enclosed fractions."""
import sys,numpy as np,pandas as pd; sys.path[:0]=['../trip','..']; import pred6 as p6,k2
R='../../paper/data/'; ND=200; g=np.random.default_rng(7); D=pd.read_csv(R+'regime_points.csv'); T=pd.read_pickle('T6_main.pkl'); A=pd.read_csv('../ast/pred20.csv').set_index('sys'); B=pd.read_csv('../ast/all_timed.csv').drop_duplicates('sys').set_index('sys')
i=pd.read_csv('../ast/ids4.csv',dtype=str).drop_duplicates('dr4').set_index('dr4').sys; o=pd.read_csv('../ast/tap/a_o2.csv',dtype={'source_id':str}); o['sys']=o.source_id.map(i); o=o[(o.solution_type=='Orbital')].sort_values('significance').drop_duplicates('sys',keep='last').set_index('sys')
a=[];b=[]
for j,r in enumerate(D.itertuples()):
    if r.sample!='first 20':
        d=p6.one(j,n=ND,raw=True); ef,s=p6.forced(d['P'],d['m1'],d['m1']*d['q'],d['r1'],d['r2'],d['k1'],d['k2'],d['m3'],d['P3'],d['e3']); x=s/(1-s); h=p6.H.loc[int(r.sys[4:])]; dp=h.dP3/h.P3
    else:
        u=A.loc[r.sys]; M=u.m1+u.m2; q=np.abs(g.normal(u.q,u.sq,ND)); m1,m2=M/(1+q),M*q/(1+q); e3=np.clip(g.normal(u.e3,u.e3e,ND),.005,.95); m3=u.m3*np.exp(g.normal(0,.15,ND)); gx=k2.gx(u.P,u.m1,u.m2,B.rsum[r.sys])*np.exp(g.normal(0,.12,ND)); al=((u.P/u.P3)**2*M/(M+m3))**(1/3); f=1-e3**2; g1=.75*m3/M*al**3*f**-1.5; g3=.75*u.P/u.P3*m1*m2/M**2*al**2/f**2; ef=15/16*m3/M*abs(m1-m2)/M*al**4*e3*f**-2.5/abs(g1-g3+gx); x=g1/gx; dp=o.period_error.get(r.sys,np.nan)/u.P3
    y=np.abs(ef)*(1+1/x); dp=min(dp,.3) if np.isfinite(dp) else .03; a.append(np.stack([np.full(ND,np.log10(r.P)),np.log10(r.P3)+g.normal(0,dp/2.3026,ND)])); b.append(np.stack([np.log10(x),np.log10(np.maximum(y,1e-7))]))
a,b=np.array(a),np.array(b); md=lambda z:np.median(z,2); print('median spread (dex): P3 %.3f, x %.3f, y %.3f'%tuple(np.median(z.std(1)) for z in(a[:,1],b[:,0],b[:,1]))); print('check medians: x %.3f y %.3f dex from the plotted points'%tuple(np.median(abs(md(b)-np.log10(D[['x','y']].values)),0)))
GA=(np.linspace(0,1.05,110),np.linspace(.9,4.5,120)); GB=(np.linspace(-5,3,120),np.linspace(-6,-.5,120)); out={}
def dens(z,G,f=1.):   # the sample stops at P=1 d: mirror the draws there so that no density leaks past the limit
    m=md(z); n=len(m); z=np.concatenate([z,z*np.array([-1,1])[None,:,None]]) if G is GA else z; K=np.cov(m.T)*(f*n**(-1/6))**2; W=np.linalg.inv(np.linalg.cholesky(K)); X,Y=np.meshgrid(*G); p=W@np.stack([X.ravel(),Y.ravel()]); t=W@z.transpose(1,0,2).reshape(2,-1); r=np.zeros(p.shape[1])
    for c in np.array_split(t,60,axis=1): r+=np.exp(-.5*((p[0][:,None]-c[0])**2+(p[1][:,None]-c[1])**2)).sum(1)
    r/=r.sum(); k=np.argsort(-r); c=np.empty_like(r); c[k]=np.cumsum(r[k]); return c.reshape(X.shape),r.reshape(X.shape)
det=D.det.values.astype(bool)
for nm,z,G in(('a',a,GA),('b',b,GB)):
    out[nm+'x'],out[nm+'y']=10**G[0],10**G[1]; c1,r1=dens(z[det],G); c0,r0=dens(z[~det],G); out[nm+'1'],out[nm+'0']=c1,c0
    ov=np.minimum(r1,r0).sum(); F=[]
    for _ in range(12): q=g.permutation(det); F.append(np.minimum(dens(z[q][:,:,:15],G)[1],dens(z[~q][:,:,:15],G)[1]).sum())
    print('panel',nm,'overlap of the two densities %.2f; with shuffled labels %.2f (min %.2f)'%(ov,np.mean(F),min(F)))
np.savez_compressed(R+'regime_kde.npz',**out)
