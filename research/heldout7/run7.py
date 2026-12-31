"""stages: time -> res7.json; fit -> lcg7.json; test. Same code as tests 4 and 6; nothing tuned here."""
import sys,os,glob,json,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); os.environ['OMP_NUM_THREADS']='1'
B=os.path.dirname(os.path.abspath(__file__)); H=pd.read_csv(B+'/sample7.csv',dtype={'src':str})
def nice(): import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
def tjob(a):
    t,P,w=a; os.chdir(B); sys.path.insert(0,B); nice()
    try:
        from timing import load; import local
        F=sorted(int(f.split('_')[-1][:-4]) for f in glob.glob(f'lc/{t}_*.npz')); d=load(t,F,'sap')
        if not d: return t,None,'nodata'
        r=local.star(d,P,P*1.34*w/2 if np.isfinite(w) else P*np.arcsin(.3)/2/np.pi); return t,r,'ok' if r else 'fail'
    except Exception as e: return t,None,repr(e)[:80]
def keep():
    R=json.load(open(B+'/res7.json')); o=[]; C={}
    for r in H.itertuples():
        m,s=R[str(r.TIC)]; why='ok'
        if not m: why='not measured'
        elif min(m['d1'],m['d2'])<.001: why='shallow'
        elif abs(m['P']/r.P-1)>.01: why='period'
        elif m['xe']>30: why='error>30s'
        C[why]=C.get(why,0)+1
        if why!='ok': continue
        c=np.pi/2/r.P/86400; o.append(dict(TIC=r.TIC,src=r.src,P=r.P,P3=r.P3,e3=r.e3,i3=r.i3,sig=r.sig,Tmag=r.Tmag,w=r.w,MG=r.MG,d1=m['d1'],d2=m['d2'],x=m['x'],xe=m['xe'],ns=m['ns'],e=abs(m['x'])*c,ee=m['xe']*c))
    return pd.DataFrame(o),C
def fjob(a):
    t,P,w=a; nice(); sys.path[:0]=[B+'/../four',B]; os.chdir(B)
    try:
        from timing import find; import lcg; F=sorted(glob.glob(f'lc/{t}_*.npz')); z=np.load(F[0]); tt,y=z['t'],z['sap'].astype(float); g=np.isfinite(y)&(y>0); tt,y=tt[g],y[g]/np.median(y[g]); hw=P*1.34*w/2 if np.isfinite(w) else P*np.arcsin(.3)/2/np.pi
        r=find(tt,y,P,hw); p1,p2=(r[0],r[1]) if r[2]>=r[3] else (r[1],r[0]); rs0=float(np.clip(np.sin(np.pi*w) if np.isfinite(w) else .25,.05,.6)); return t,lcg.fit(tt,y,P,p1%1,p2%1,rs0)
    except Exception as e: return t,repr(e)[:120]
if __name__=='__main__':
    from multiprocessing import Pool; nice(); st=sys.argv[1]
    if st=='time':
        with Pool(8) as p: out={t:(r,s) for t,r,s in p.imap_unordered(tjob,[(int(r.TIC),r.P,r.w) for r in H.itertuples()])}
        json.dump(out,open(B+'/res7.json','w'),default=float); print(pd.Series([s for r,s in out.values()]).value_counts().to_dict(),keep()[1])
    if st=='fit':
        T,_=keep()
        with Pool(8) as p: o=dict(p.imap_unordered(fjob,[(int(r.TIC),r.P,r.w) for r in T.itertuples()]))
        json.dump(o,open(B+'/lcg7.json','w')); print(len(o),[ (k,v) for k,v in o.items() if not isinstance(v,dict)])
    if st=='test':
        T,C=keep(); print(C); L={int(k):v for k,v in json.load(open(B+'/lcg7.json')).items() if isinstance(v,dict)}; T=T[T.TIC.isin(L)].reset_index(drop=True)
        os.chdir(B+'/../four'); sys.path[:0]=[B+'/../four',B+'/../trip',B+'/..']; import pred6 as p6; from ftest import test
        p6.T4=T; p6.H=H.set_index('TIC'); p6.L=L; I=pd.read_csv(B+'/inner7.csv',dtype={'source_id':str}); I['s']=I.semi_amplitude_primary/I.semi_amplitude_primary_error; p6.I=I.sort_values('s').drop_duplicates('source_id',keep='last').set_index('source_id')
        X=[p6.one(i) for i in range(len(T))]; D=pd.DataFrame([a[0] for a in X]); Z=np.array([a[1] for a in X]); LT=np.array([a[2] for a in X]); T=T.merge(D,on='TIC'); T['det']=(T.e-T['lt'].abs())>3*np.hypot(T.ee,T.slt); g=np.random.default_rng(2); N=Z.shape[1]
        T['cdf']=[np.mean(abs(abs(Z[i])*g.choice([1,-1],N)+LT[i]+g.normal(0,r.ee,N))<=r.e) for i,r in enumerate(T.itertuples())]; T.to_pickle(B+'/T7new.pkl'); T.to_csv(B+'/tab7.csv',index=False); np.savez(B+'/Z7.npz',Z=Z,LT=LT)
        def go(nm,k,n=2000):
            u=T[k]; r=test(u.e.values,u.ee.values,np.abs(Z[k]),u['lt'].values,u.slt.values,u.P.values,np.random.default_rng(1),n); print(f"{nm}: N={r['n']} dlnL={r['stat']:.1f} p={r['p']:.4f} best={r['alpha']:.2f} med={r['med']:.2f} ({r['lo']:.2f}-{r['hi']:.2f}) circular={r['f']:.2f}",flush=True)
        go('PRIMARY',np.ones(len(T),bool)); k=(T.f50>1e-4).values; print('above 1e-4: detected %d of %d; below: %d of %d'%(T.det[k].sum(),k.sum(),T.det[~k].sum(),(~k).sum()))
        s=T[T.f16>5*T.ee]; print('strong',len(s),'below 2.5%%: %d above 97.5%%: %d'%((s.cdf<.025).sum(),(s.cdf>.975).sum()))
        for nm,q in(('share>.2',(T.share>.2).values),('share<=.2',(T.share<=.2).values),('chi<6',(T.chi<6).values),('e<.01',(T.e<.01).values)):
            if q.sum()>8: go(nm,q,300)
        pd.set_option('display.width',250); print(T.sort_values('f50')[['TIC','typ','P','P3','e3','q','share','chi','rs','d1','d2','xe','lt','e','ee','f05','f50','f95','cdf','det']].round(5).to_string())
