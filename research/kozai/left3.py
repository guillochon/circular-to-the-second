"""Leftover eccentricity after a past Kozai phase in the 99 triples with share<=20%: e = E0 exp(-N), N = (time since) / (present damping time), N = 10^n0 (rs/0.35)^p, time uniform in (0.05,1) of the age, scatter 0.5 dex.
Compared with a population without such a phase: forced (size 1) + light travel + circular + free e independent of the stellar radius."""
import numpy as np,pandas as pd,sys
from scipy.stats import spearmanr,mannwhitneyu as mw
T=pd.read_pickle('T2.pkl'); K=np.load('koz.npz'); s=T.share.values; low=(s<=.2)&(np.where(T.Lrs.astype(float)>0,T.Lrs.astype(float),T.rs)<.4); T['det']=(T.e-T['lt'])>3*np.hypot(T.ee,T.slt); dd=np.load('dip.npy')*2*(np.pi/2/T.P/86400); T['ee']=np.hypot(T.ee,dd); T['det']=(T.e-T['lt'])>3*np.hypot(T.ee,T.slt); T['rr']=np.where(T.Lrs.astype(float)<.75,T.Lrs.astype(float),T.rs)
A=np.load('evo.npy'); A=A[np.isfinite(A[:,10])&(A[:,8]>.1)&(A[:,2]/A[:,6]>1.03)&(A[:,9]==0)]; print('trajectories',len(A),'final ratio range',np.percentile(A[:,11],[5,50,95]).round(1))
U=T[low].reset_index(drop=True); g=np.random.default_rng(1); D=U[U.det]; print('low-share detections',len(D),'e<.01:',(D.e<.01).sum(),'>.01:',(D.e>=.01).sum())
for n,k in(('all',U.e>0),('separated',U.Lrs.astype(float)<.4)):
    a=U[k]; print(n,'N',len(a),'fraction det by radius tercile',[ '%d/%d'%(x.det.sum(),len(x)) for _,x in a.groupby(pd.qcut(a.rr,3))],'radius det vs not p=%.2f'%mw(a.rr[a.det],a.rr[~a.det]).pvalue,'| median rr det %.2f not %.2f'%(a.rr[a.det].median(),a.rr[~a.det].median()))
eps=(U.gx/U.g1).values; M=400; W=[]
E0=np.array([g.choice(A[:,10],M,p=(lambda w:w/w.sum())(np.exp(-.5*((np.log(A[:,11])-np.log(np.clip(x,3,A[:,11].max())))/.5)**2)))for x in eps]); cw=abs(np.cos(g.uniform(0,2*np.pi,(len(U),M)))); tm=g.uniform(.05,1,(len(U),M))*10**g.normal(0,.5,(len(U),M))
ck=np.pi/2/U.P/86400; e=U.e.values; se=np.hypot(U.ee,2e-5).values; lt=np.abs(U['lt'].values[:,None]+U.slt.values[:,None]*g.normal(size=(len(U),M))); F=np.load('koz.npz')['f0'][low][:,g.integers(0,300,M)]
def L(m,w=.15): sg=np.hypot(se[:,None],w*m); return sum((np.exp(-.5*((e[:,None]-abs(m+q*lt))/sg)**2)+np.exp(-.5*((e[:,None]+abs(m+q*lt))/sg)**2))/sg for q in(1,-1)).mean(1)/2/np.sqrt(2*np.pi)
FL=1e-6; circ=L(F)+FL; LO,HI=1e-5,.5; free=1/(np.log(HI/LO)+1)/np.maximum(e,LO)
fg=np.linspace(.01,.99,50); b0=max((np.log((1-f)*circ+f*free).sum(),f) for f in fg); no=b0[0]; print('reference = free e of any size, share %.2f'%b0[1]); best=[]
for p in(0,5,8,10.5):
    for n0 in np.arange(-3,4,.25):
        N=10**n0*(U.rr.values[:,None]/.35)**p*tm; m=E0*np.exp(-np.minimum(N,60))*cw; TC=pd.qcut(U.rr,3,labels=False).values; wt=[((m>1e-4)&(m<.5)&(m>4*se[:,None]))[TC==j].mean() for j in range(3)]; Q=L(m,.35)+FL; x=max((np.log((1-f)*circ+f*Q).sum(),f) for f in fg); fr=[(m>1e-2).mean(),((m>1e-4)&(m<1e-2)).mean(),(m<1e-4).mean(),*wt]; best.append((x[0]-no,p,n0,x[1],*fr))
B=pd.DataFrame(best,columns=['dlnL','p','n0','share','big','window','small','w0','w1','w2'])
for p,b in B.groupby('p'): r=b.loc[b.dlnL.idxmax()]; print('leftover model, damping ~ (R/a)^%.1f: best dlnL +%.1f, share with past phase %.2f, log N at R/a sum .35 %.2f; of these e>1e-2 %.2f, 1e-4..1e-2 %.2f, below %.2f -> expected in window %.1f, big %.1f of 99'%(p,r.dlnL,r.share,r.n0,r.big,r.window,r.small,99*r.share*r.window,99*r.share*r.big),'| detections by radius tercile, small to large stars: %.1f %.1f %.1f'%tuple(33*r.share*r[c] for c in('w0','w1','w2')))
O=U.e-U['lt']; print('observed: window with size above 3x forced',((U.det)&(U.e<.01)&(U.e>1e-4)).sum(),'big',(U.e>.01).sum())
Fm=np.median(F,1); print('correlation of the leftover-capable size with forced: within low share, det (e<.01) vs prediction rank corr',spearmanr(Fm[U.e<.01],(U.e/1)[U.e<.01])[0].round(2)); b1=[]
for a_ in(1,2,3,4,6): c2=(L(a_*F)+FL); b1.append((a_,max(np.log((1-f)*c2+f*free).sum() for f in fg)-no))
print('forced scaled by x + free e of any size:',[(a,round(v,1)) for a,v in b1])
r=B.loc[B.dlnL.idxmax()]; N=10**r.n0*(U.rr.values[:,None]/.35)**r.p*tm; Q=L(E0*np.exp(-np.minimum(N,60))*cw,.35)+FL
print('leftover + forced scaled:',[(a_,round(max(np.log((1-f)*(L(a_*F)+FL)+f*Q).sum() for f in fg)-no,1)) for a_ in(1,2,3,4,6)])
print('--- damping slope 8 fixed to give the observed number of small values:')
for p in(5,8,10.5):
    b=B[(B.p==p)]; b=b[b.window>0]; q=b.assign(ratio=b.window/(b.big+1e-9)); 
    for r in q[(q.n0>=0)].iloc[::3].itertuples(): print('p',p,'log N',r.n0,'window per large one %.2f'%r.ratio,'needed: 15 small per 4 large; share of triples with a past phase needed for 15: %.2f'%(15/99/r.window),'dlnL %.1f'%r.dlnL)
