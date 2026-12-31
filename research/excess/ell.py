"""Out-of-eclipse harmonics of the 136 triples; cos(2 phi) amplitude against that expected for the depth-relation mass ratio and for an Algol (q=0.2)"""
import numpy as np,pandas as pd,glob,os,sys; from multiprocessing import Pool
def one(a):
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    t,P,rs,sig=a; out=[]
    for f in sorted(glob.glob(f'../trip/lc/{t}_*.npz')+glob.glob(f'../trip/lcx/{t}_*.npz'))[:4]:
        z=np.load(f); q,y=z['t'],z['sap'].astype(float); g=np.isfinite(y)&(y>0); q,y=q[g],y[g]
        if len(q)<2000: continue
        y=y/np.median(y); ph=q/P%1; b=np.median(np.stack([0*ph]),0); nb=100; k=(ph*nb).astype(int); m=np.array([np.median(y[k==j]) if (k==j).sum()>5 else np.nan for j in range(nb)]); j0=np.nanargmin(m); w=np.abs(((ph-(j0+.5)/nb)+.5)%1-.5)<.04
        c=np.median(q[w][y[w]<np.nanmin(m)+.25*(1-np.nanmin(m))]%P/P) if 0 else (j0+.5)/nb
        # refine the centre as the depth-weighted mean within the half width
        hw=max(np.arcsin(min(rs,.9))/2/np.pi,.03); d=((ph-c+.5)%1)-.5
        for _ in range(3): s=np.abs(d)<hw; wt=np.clip(1-y[s],0,None); d=((d-np.average(d[s],weights=wt)+.5)%1)-.5
        o=(np.abs(d)>hw*1.12)&(np.abs(d)<.5-hw*1.12); 
        if o.sum()<500: continue
        th=2*np.pi*d[o]; seg=np.floor(q[o]/(3*P)).astype(int); u=np.unique(seg); X=[np.cos(th),np.sin(th),np.cos(2*th),np.sin(2*th)]+[(seg==v).astype(float) for v in u]; X=np.stack(X,1); yy=y[o]; ok=np.ones(len(yy),bool)
        for _ in range(3): c_=np.linalg.lstsq(X[ok],yy[ok],rcond=None)[0]; r=yy-X@c_; ok=np.abs(r)<4*1.4826*np.median(np.abs(r[ok]))
        out.append(c_[:4])
    return (t,)+tuple(np.median(out,0) if out else [np.nan]*4)
if __name__=='__main__':
    T=pd.read_pickle('T4.pkl'); T['r']=T.Lrs.astype(float).fillna(T.rs)
    with Pool(8) as p: R=np.array(p.map(one,[(int(r.TIC),r.P,r.r,0) for r in T.itertuples()],chunksize=4),float)
    T[['c1','s1','c2','s2']]=R[:,1:]; T.to_pickle('T5.pkl'); A=-T.c2; print('have',A.notna().sum())
    def pred(q,rs,l2,k): r1=rs/(1+k); r2=rs-r1; return 1.35*(q*r1**3*(1-l2)+r2**3/q*l2)
    dr=T.dr.astype(float).clip(.02,1); kms=T.q**.8; ms=pred(T.q,T.r,dr*kms**2/(1+dr*kms**2),kms); al=pred(.2,T.r,dr*1.2**2/(1+dr*1.2**2),1.2); al5=pred(.4,T.r,dr/(1+dr),1.); T['Rm']=A/ms; T['Ra']=A/al
    f0=86400/np.pi/299792.458; K=T.P*f0*212.9*T.P**(-1/3)*(T.m1*(1+T.q))**(1/3); T['y']=T.x/K; T['det']=(T.e-T['lt'])>3*np.hypot(T.ee,T.slt); ok=T.xe/K<.35
    g={'close, low share, det LT-like (0.25<x/max<1.6)':T.det&(T.share<.2)&T.y.between(.25,1.6),'close, low share, consistent with the ms offset':~T.det&(T.share<.2)&(T.r>.4)&ok,'>20% share':T.share>.2,'separated low share':(T.share<.2)&(T.r<.4)}
    for n,k in g.items(): u=T[k&A.notna()]; print('%-50s n=%d observed/expected for depth-relation q %s; for q=0.2 %s; median rsum %.2f'%(n,len(u),np.percentile(u.Rm,[16,50,84]).round(2),np.percentile(u.Ra,[16,50,84]).round(2),u.r.median()))
    T['Aell']=A
    from scipy.stats import mannwhitneyu as mw; a,b=[T[k&A.notna()] for k in list(g.values())[:2]]; print('p(det more bulged than not)=%.4f'%mw(a.Rm,b.Rm,alternative='greater').pvalue)
    print(a[['TIC','P','share','r','dr','q','y','Aell','Rm','Ra']].astype(float).round(3).to_string(index=False)); c=T[(T.share<.2)&(T.r>.4)&A.notna()&ok]; from scipy.stats import spearmanr; print('close low share: rank corr of LT fraction x/max with bulge ratio',spearmanr(c.y,c.Rm),len(c)); T.to_pickle('T5.pkl')
