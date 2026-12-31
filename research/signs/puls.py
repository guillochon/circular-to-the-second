"""Pulsation check: light outside eclipse at orbital harmonics (tidally driven, phase-locked) and away from them (free pulsation), 136 triples"""
import os,glob; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,pandas as pd
B=os.path.dirname(os.path.abspath(__file__))+'/../trip/'
def job(a):
    t,P,rs,x=a; import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); out=[]
    for f in sorted(glob.glob(B+f'lc/{t}_*.npz'))[:3]:
        z=np.load(f); q=z['t']; y=z['sap'].astype(float); g=np.isfinite(y)&(y>0); q,y=q[g],y[g]/np.median(y[g]); ph=(q/P)%1; nb=200; b=np.array([np.median(y[(ph*nb).astype(int)==k]) if ((ph*nb).astype(int)==k).any() else 1 for k in range(nb)]); p0=(np.argmin(b)+.5)/nb
        ph=(q/P-p0+.25)%1-.25; w=1.25*np.arcsin(min(rs,.9))/2/np.pi; k=(abs(ph)>w)&(abs(ph-.5)>w); q,y,ph=q[k],y[k],ph[k]
        n=len(q)//5*5; q,y,ph=[v[:n].reshape(-1,5).mean(1) if v is not ph else v[:n:5] for v in(q,y,ph)]
        if len(q)<800: continue
        seg=np.cumsum(np.r_[0,np.diff(q)>1.]); u=(q-q.mean())/13; C=[]
        for s in range(seg.max()+1): m=(seg==s)*1.; C+=[m,m*u,m*u*u,m*u**3]
        K=12; th=2*np.pi*ph; H=[g_(j*th) for j in range(1,K+1) for g_ in(np.cos,np.sin)]; A=np.stack(C+H,1); A=A[:,abs(A).sum(0)>0]
        good=np.ones(len(q),bool)
        for _ in range(3): c=np.linalg.lstsq(A[good],y[good],rcond=None)[0]; r=y-A@c; good=abs(r)<4*1.4826*np.median(abs(r[good]))
        h=c[-2*K:]; hi=np.hypot(h[4::2],h[5::2]); anti=h[5::2]    # harmonics 3-12
        fr=np.arange(.3,40,.02); X=r[good]-r[good].mean(); tt=q[good]; F=np.array([abs(np.exp(-2j*np.pi*v*tt)@X)*2/len(X) for v in fr]); i=F.argmax(); med=np.median(F[(fr>fr[i]-4)&(fr<fr[i]+4)])
        d=abs(fr[i]*P-np.round(fr[i]*P)); out.append((hi.max()*1e6,np.sqrt((anti**2).sum())*1e6,fr[i],F[i]*1e6,F[i]/med,d))
    return (t,)+(tuple(np.median(np.array(out),0)) if out else (np.nan,)*6)
if __name__=='__main__':
    from multiprocessing import Pool; from scipy.stats import mannwhitneyu as mw,spearmanr as sp
    T=pd.read_pickle('T2.pkl'); J=[(int(r.TIC),r.P,max(r.rs,min(r.Lrs,.7)),r.x) for r in T.itertuples()]
    with Pool(9) as p: R=pd.DataFrame(p.map(job,J,chunksize=3),columns=['TIC','harm','anti','f','A','snr','d'])
    T=T.merge(R,on='TIC'); T.to_pickle('puls.pkl'); T=T[T.harm.notna()]; T['det']=(T.e-T['lt'])>3*np.hypot(T.ee,T.slt); T['strong']=T.f50>1e-4; T['pul']=(T.snr>8)&(T.f>.3); T['es']=abs(T.x)-T['lt']/(np.pi/2/T.P/86400); T['need']=T.es/10*1000
    print('N',len(T)); print(T.groupby(['strong','det'])[['harm','anti','A','need']].median().round(0)); print('clear free pulsator (peak/noise>8): ',T.groupby('strong').pul.agg(['sum','count']).to_dict())
    sm=T.Lrs.astype(float)<.4
    for n in('harm','anti','A'):
        print(n,'strong vs weak p=%.2f; separated pairs only p=%.2f; rank corr with prediction %.2f (separated %.2f)'%(mw(T[n][T.strong],T[n][~T.strong]).pvalue,mw(T[n][T.strong&sm],T[n][~T.strong&sm]).pvalue,sp(T[n],T.f50)[0],sp(T[n][sm],T.f50[sm])[0]), '| within strong: det vs not p=%.2f'%mw(T[n][T.strong&T.det],T[n][T.strong&~T.det]).pvalue)
    D=T[T.det&T.strong]; print('phase-locked light large enough for offset at 16 s/1000 ppm:',(D.anti*16/1000>D.es).sum(),'of',len(D)); D=D[sm]; print('separated:',(D.anti*16/1000>D.es).sum(),'of',len(D)); 
    print('detected with no such light: rate if stars whose locked light could cause >1/2 of the offset are dropped'); k=T.anti*16/1000<.5*T.es.clip(lower=0); 
    q=T.pul; print('drop free pulsators: strong %d/%d, weak %d/%d'%((T.det&T.strong&~q).sum(),(T.strong&~q).sum(),(T.det&~T.strong&~q).sum(),(~T.strong&~q).sum()))
    # drive estimate
    m2=T.m1*T.q; eq=(T.q*T.rs.clip(upper=.5)**3/8); a3=4.2083*((T.m1+m2+T.m3)*T.P3**2)**(1/3); a=4.2083*((T.m1+m2)*T.P**2)**(1/3); R1=T.rs*a/2; dirc=T.m3/T.m1*(R1/a3)**3
    st=T.strong; print('strong systems, median: direct tide of third star %.1e; tide of companion %.1e; part varying because of forced e %.1e'%(dirc[st].median(),eq[st].median(),(3*eq*T.f50)[st].median())); print('outer/inner forcing period: third star min',T.P3.min(),'d')
    print(T[T.pul].sort_values('A',ascending=False)[['TIC','P','m1','f','A','snr','strong','det']].head(12).round(3).to_string())
