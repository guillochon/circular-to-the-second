"""All 136: mass of star 2 from its radius (main sequence) and, where DR4 gives it, from K1. Everything else measured as in meas.py."""
import meas as Mz,numpy as np,pandas as pd,sys; import multiprocessing as mp
T=Mz.T; J=Mz.I.assign(ok=Mz.I.semi_amplitude_primary/Mz.I.semi_amplitude_primary_error).sort_values('ok').drop_duplicates('source_id',keep='last').set_index('source_id')
def one(t):
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    g=Mz.G.get(int(t.TIC)); 
    if g is None or not np.isfinite(Mz.A0.get(t.src,np.nan)): return None
    q=.6
    for _ in range(8):   # radius of star 2 -> mass -> q
        z=Mz.solve(t,g,0,0,n=25,q_fix=q); m=np.nanmedian(z,0); R2=m[5]; m2=np.interp(R2,[.15,.2,.3,.4,.5,.6,.7,.8,.9,1.,1.2,1.5,1.9,2.5,3.5],[.13,.17,.29,.4,.51,.6,.7,.82,.92,1.,1.15,1.4,1.7,2.4,4.2]); qn=min(m2/m[0],1.); q=.5*q+.5*qn
    zR=Mz.solve(t,g,0,0,n=250,q_fix=q); a=np.nanmedian(zR,0); d=dict(TIC=int(t.TIC),qR=q,fR=a[9],loR=np.nanpercentile(zR[:,9],5),hiR=np.nanpercentile(zR[:,9],95),ltR=a[10],shareR=a[7],m1=a[0],m3=a[3],R1=a[4],R2=a[5],rs=g['rs'],k=g['k'],J=g['J'],lrms=g['rms'])
    if t.src in J.index and Mz.J_ok(t.src,J):
        zK=Mz.solve(t,g,J.semi_amplitude_primary[t.src],J.semi_amplitude_primary_error[t.src],n=250); b=np.nanmedian(zK,0); d.update(qK=b[1],fK=b[9],loK=np.nanpercentile(zK[:,9],5),hiK=np.nanpercentile(zK[:,9],95),ltK=b[10])
    return d
Mz.J_ok=lambda s,J:True
def byi(i): return one(next(T.iloc[[i]].itertuples()))
if __name__=='__main__':
    with mp.Pool(9) as p: R=[r for r in p.map(byi,range(len(T)),chunksize=4) if r]
    U=pd.DataFrame(R); U.to_pickle('uni.pkl'); print(len(U)); print(U[U.TIC.isin([441224398,427240420,116417661,170740143])].round(5).to_string())
