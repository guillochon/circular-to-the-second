"""One mass ratio sets both the light-travel offset and the forced e. Mixture: a share w of pairs has q uniform in (.1,1) [any ratio], the rest q from the depth relation.
x = LT(q) +- alpha*F(q). mode both: q changes LT and F; mode lt: q changes LT only (as in signed.py)."""
import sys,numpy as np,pandas as pd,psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); sys.path[:0]=['../trip']; import predict as pr; ps=pr.ps
T=pd.read_pickle('T4.pkl'); o=pd.read_csv('../trip/tap/s2.csv',dtype={'source_id':str}).drop_duplicates('source_id',keep='last').set_index('source_id'); Z=np.abs(np.load('Z.npy')); ND=1500
c=(np.pi/2/T.P/86400).values; E=(T.x*c).values; SE=T.ee.values; f0=86400/np.pi/299792.458; g=np.random.default_rng(3); n=len(T); g_=T.gxn_z02.values/T.gx.values
def dr(col): return T[col].values[:,None]
q0=np.abs(T['lt'].values[:,None]+T.slt.values[:,None]*g.normal(size=(n,ND))); K=(T.P.values*f0*212.9*T.P.values**(-1/3)*(T.m1*(1+T.q)).values**(1/3))*c; y=np.clip(q0/K[:,None],0,.8); qA=(1-y)/(1+y); qB=g.uniform(.1,1,(n,ND))
def F(q,kf):
    o_=np.stack([ps.ef(r.P,r.m1*(1+r.q)/(1+q[i]),r.m1*(1+r.q)*q[i]/(1+q[i]),r.rs,r.m3*mm[i],r.P3,e3[i],kf=kf) for i,r in enumerate(T.itertuples())]); return o_*cw
mm=np.exp(g.normal(0,.2,(n,ND))); e3=np.clip(T.e3.values[:,None]+g.normal(0,.05,(n,ND)),0,.93); w=np.radians(o.arg_periastron.reindex(T.src).fillna(0).values); cw=np.abs(np.cos(w[:,None]+g.normal(0,.35,(n,ND))))
LTf=lambda q:K[:,None]*(1-q)/(1+q)
FA=F(qA,1.); FB=F(qB,1.); LA,LB=LTf(qA),LTf(qB); AG=np.r_[0,np.geomspace(.1,10,31)]; FG=np.arange(.02,1,.04); WG=np.r_[0,.05,.1,.2,.35,.5,.7,1]; LO,HI=1e-5,.5; NORM=1/(np.log(HI/LO)+1); fr=.5*NORM/np.maximum(abs(E),LO)
def lik(L,f): 
    out=np.zeros((n,len(AG)))
    for ia,a in enumerate(AG): s=np.sqrt(SE[:,None]**2+(2e-5)**2+(.15*a*f)**2); out[:,ia]=sum(np.exp(-.5*((E[:,None]-L-sg*a*f)/s)**2)/s for sg in(1,-1)).mean(1)/2/np.sqrt(2*np.pi)
    return out+1e-9
A=lik(LA,FA); Bb=lik(LB,FB); Bl=lik(LB,FA)
def fit(k,B,WG=WG):
    t=np.stack([np.log(FG[None,None]*((1-w)*A[k]+w*B[k])[:,:,None]+(1-FG)[None,None]*fr[k][:,None,None]).sum(0) for w in WG]); p=t.max((0,2)); u=np.exp(p[1:]-p[1:].max()); cd=np.cumsum(u)/u.sum(); lo,md,hi=np.exp(np.interp([.025,.5,.975],cd,np.log(AG[1:]))); m=np.unravel_index(t.argmax(),t.shape); i1=np.argmin(abs(AG-1)); return dict(lnL=round(t.max()-0,1),dl_none=round(p.max()-p[0],1),alpha='%.2f (%.2f-%.2f)'%(md,lo,hi),cost_of_1=round(p.max()-p[i1],1),any_q_share=WG[m[0]],noise_share=round(1-FG[m[2]],2))
if __name__=='__main__':
    s=T.share.values; r=T.Lrs.astype(float).values
    for nm,k in(('all',s>-1),('>20%',s>.2),('<=20%',s<=.2),('3-20%',(s>.03)&(s<=.2)),('<3%',s<=.03),('<=20% rsum<.4',(s<=.2)&(r<.4)),('<=20% rsum>.4',(s<=.2)&(r>=.4))):
        print(nm,k.sum()); print('   depth q only ',fit(k,Bb,[0])); print('   any q, LT only',fit(k,Bl)); print('   any q, both   ',fit(k,Bb))
