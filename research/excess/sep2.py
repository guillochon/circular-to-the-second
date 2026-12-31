import qfit as Q,numpy as np,pandas as pd; from scipy.stats import spearmanr,mannwhitneyu as mw,rankdata
T=Q.T; r=T.Lrs.astype(float).fillna(T.rs).values; s=T.share.values; d=np.load('dip.npy'); Q.SE=np.hypot(Q.SE,2*d*Q.c); Q.A=Q.lik(Q.LA,Q.FA); Q.Bb=Q.lik(Q.LB,Q.FB)
k=(s<=.2)&(r<.4); T['tp']=np.log10(T.gxn_z02); T['fm']=np.median(Q.FA,1); e=np.maximum(T.e.values-T['lt'].values,1e-6); det=e>3*np.hypot(Q.SE,T.slt)
print('separated low share N',k.sum(),'detections',det[k].sum(),T.TIC[k&det].tolist())
for n,v in(('forced size',np.log(T.fm)),('forcing only (no tides)',np.log(T.fm*T.gx)),('tidal+GR precession',T.tp),('rsum',pd.Series(r)),('P',T.P),('m1',T.m1),('P3',T.P3),('e3',T.e3),('m3',T.m3)): v=np.asarray(v,float); print('  %-24s rank corr with e %.2f p=%.3f | det vs not p=%.3f medians %.3g %.3g'%(n,*spearmanr(v[k],e[k]),mw(v[k&det],v[k&~det]).pvalue,np.median(v[k&det]),np.median(v[k&~det])))
# permutation: swap outer orbits (forcing) among separated low-share pairs, keep each pair's own tides
g=np.random.default_rng(0); I=np.where(k)[0]; force=(np.median(Q.FA,1)*(T.gx+T.g1).values); base=Q.FA*(T.gx+T.g1).values[:,None]
def stat(j): F=base[I][j]/(T.gx+T.g1).values[I][:,None]; f=np.zeros_like(Q.FA); f[I]=F; 
import types
def L(F,Ix,L_,SE,E,AG):
    o=np.zeros((len(Ix),len(AG)))
    for ia,a in enumerate(AG): z=np.sqrt(SE[Ix][:,None]**2+4e-10+(.15*a*F)**2); o[:,ia]=sum(np.exp(-.5*((E[Ix][:,None]-L_[Ix][:,:F.shape[1]]-q*a*F)/z)**2)/z for q in(1,-1)).mean(1)/2/np.sqrt(2*np.pi)
    return o+1e-9
AG2=np.r_[0,np.geomspace(.3,10,10)]; FG=np.arange(.3,1,.05)
def gain(j): X=L((base[I][j]/(T.gx+T.g1).values[I][:,None])[:,:300],I,Q.LA,Q.SE,Q.E,AG2); t=np.log(FG[None,None]*X[:,:,None]+(1-FG)[None,None]*Q.fr[I][:,None,None]).sum(0).max(1); return t.max()-t[0]
o=gain(np.arange(len(I))); p=[gain(g.permutation(len(I))) for _ in range(400)]; print('gain with own third star %.1f; with exchanged outer orbits median %.1f, p=%.3f'%(o,np.median(p),(1+sum(np.array(p)>=o))/401))
