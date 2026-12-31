import numpy as np,pandas as pd; from scipy.stats import fisher_exact,rankdata
T=pd.read_pickle('T7.pkl'); T['gxn']=T.gxn_z02*(T.rs*0+1); sN=(T.g1/(T.g1+T.gxn)); mu=T.mu3/T.m3; g1t=T.g1*mu; sT=g1t/(g1t+T.gxn); big=T.e>5e-3; sep=T.r<.4; tl=T.mt>30; k=sep&tl
print('tilted (>30 deg) separated pairs:',k.sum(),'sorted by share'); print(T[k].assign(sN=sN,sT=sT,big=big).sort_values('share')[['TIC','P','P3','r','share','sN','sT','mt','e','e3','big']].astype(float).round(4).to_string(index=False))
lo=1/(1+ (5-2)); 
for nm,s in(('old k2',T.share),('evolved k2',sN),('evolved k2+timing mass',sT)):
    for a,b in((.15,.35),(.12,.4)): z=s.between(a,b); t=[[(k&big&z).sum(),(k&big&~z).sum()],[(k&~big&z).sum(),(k&~big&~z).sum()]]; print(nm,'share %.2f-%.2f: large e %d/%d, others %d/%d p=%.4f'%(a,b,t[0][0],sum(t[0]),t[1][0],sum(t[1]),fisher_exact(t,alternative='greater')[1]))
z=T.share.between(.15,.35); u=~tl&sep; print('flat pairs (<=30) near the edge: large e %d of %d'%((u&z&big).sum(),(u&z).sum()))
# share error from radii (3%) and k2 (0.1 dex), m3 (20%)
g=np.random.default_rng(0)
for t in(417728778,412878613,24972851): r=T[T.TIC==t].iloc[0]; x=r.g1/r.gx*np.exp(g.normal(0,.2,5000)-g.normal(0,.15,5000)-g.normal(0,.23,5000)); print(t,'share',np.percentile(x/(1+x),[16,50,84]).round(2))
sm=T.TIC.isin([441224398,427240420,116417661,170740143]); I=sep&(T.share<=.2)&~big; rk=rankdata(-(T.f[I]*(T.gx+T.g1)[I])); print('pull rank of the four outliers among',I.sum(),':',sorted(rk[sm[I]])); rk=rankdata(-T.f[I]); print('forced-size rank',sorted(rk[sm[I]]))
