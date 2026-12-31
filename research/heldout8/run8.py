"""Held-out test 8: stages time / fit / test. The code of tests 4 and 6 (local.py, timing.py, lcg.py, iso.py, pred6.py, ftest.py) unchanged; the only setting changed is the exposure time, 200 s for 120 s."""
import sys,os,glob,json,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); os.environ['OMP_NUM_THREADS']='1'
B=os.path.dirname(os.path.abspath(__file__)); NP=10
def nice(): import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
def HW(P,w): return P*1.34*w/2 if np.isfinite(w) else P*np.arcsin(.3)/2/np.pi
def tjob(a):
    t,P,w,D=a; os.chdir(B); sys.path.insert(0,B); nice()
    try:
        from timing import load; import timing,local; local.sector.__defaults__=(200/86400.,1.7)
        if not os.path.exists('lc') : return t,None,'nolc'
        F=sorted(int(f.split('_')[-1][:-4]) for f in glob.glob(f'{D}/{t}_*.npz')); os.makedirs(f'w_{D}',exist_ok=True); os.chdir(f'w_{D}')
        d=load(t,F,'sap'); r=local.star(d,P,HW(P,w)) if d else None; return t,r,'ok' if r else ('fail' if d else 'nodata')
    except Exception as e: return t,None,repr(e)[:80]
def timeall(H,D,out):
    from multiprocessing import Pool
    with Pool(NP) as p: o={t:(r,s) for t,r,s in p.imap_unordered(tjob,[(int(r.TIC),r.P,r.w,D) for r in H.itertuples()])}
    json.dump(o,open(B+'/'+out,'w'),default=float); return o
def keep(H,f):
    R=json.load(open(B+'/'+f)); o=[]; C={}
    for r in H.itertuples():
        m,s=R[str(r.TIC)]; why='ok'
        if not m: why='not measured'
        elif min(m['d1'],m['d2'])<.001: why='shallow'
        elif abs(m['P']/r.P-1)>.01: why='period'
        elif m['xe']>30: why='error>30s'
        C[why]=C.get(why,0)+1
        if why!='ok': continue
        c=np.pi/2/r.P/86400; o.append(dict(TIC=r.TIC,src=r.src,P=r.P,P3=r.P3,e3=r.e3,sig=r.sig,G=r.G,w=r.w,d1=m['d1'],d2=m['d2'],x=m['x'],xe=m['xe'],ns=m['ns'],e=abs(m['x'])*c,ee=m['xe']*c))
    return pd.DataFrame(o),C
def fjob(a):
    t,P,w=a; nice(); sys.path[:0]=[B+'/../four',B]; os.chdir(B)
    try:
        from timing import find; import lcg; z=np.load(sorted(glob.glob(f'lc/{t}_*.npz'))[0]); tt,y=z['t'],z['sap'].astype(float); g=np.isfinite(y)&(y>0); tt,y=tt[g],y[g]/np.median(y[g])
        r=find(tt,y,P,HW(P,w)); p1,p2=(r[0],r[1]) if r[2]>=r[3] else (r[1],r[0]); return t,lcg.fit(tt,y,P,p1%1,p2%1,float(np.clip(np.sin(np.pi*w) if np.isfinite(w) else .25,.05,.6)))
    except Exception as e: return t,repr(e)[:120]
def pjob(a):
    i,T,Hd,L,If=a; nice(); os.chdir(B+'/../four'); sys.path[:0]=[B+'/../four',B+'/../trip',B+'/..']; import pred6 as p6
    p6.T4=T; p6.H=Hd; p6.L=L; p6.I=If; return p6.one(i)
if __name__=='__main__':
    from multiprocessing import Pool; nice(); st=sys.argv[1]; H=pd.read_csv(B+('/val8b.csv' if st=='val' else '/sample8.csv'),dtype={'src':str})
    if st=='val': timeall(H,'lcval','resval.json')
    if st=='time': o=timeall(H,'lc','res8.json'); print(pd.Series([s for r,s in o.values()]).value_counts().to_dict(),keep(H,'res8.json')[1])
    if st=='fit':
        T,_=keep(H,'res8.json')
        with Pool(NP) as p: o=dict(p.imap_unordered(fjob,[(int(r.TIC),r.P,r.w) for r in T.itertuples()]))
        json.dump(o,open(B+'/lcg8.json','w')); print(len(o),'failed',[(k,v) for k,v in o.items() if not isinstance(v,dict)])
    if st=='test':
        T,C=keep(H,'res8.json'); print(C); L={int(k):v for k,v in json.load(open(B+'/lcg8.json')).items() if isinstance(v,dict)}; T=T[T.TIC.isin(L)].reset_index(drop=True)
        I=pd.read_csv(B+'/tap/inner8.csv',dtype={'source_id':str}); I=I.merge(H[['src','P']],left_on='source_id',right_on='src'); I=I[abs(I.period/I.P-1)<.01]; I['s']=I.semi_amplitude_primary/I.semi_amplitude_primary_error; I=I.sort_values('s').drop_duplicates('source_id',keep='last')
        for r in I[I.semi_amplitude_secondary.notna()].itertuples():
            a,b=sorted([r.semi_amplitude_primary,r.semi_amplitude_secondary]); H.loc[H.src==r.source_id,['q','sq']]=(a/b,np.hypot(r.semi_amplitude_primary_error,r.semi_amplitude_secondary_error)/b)
        I=I.set_index('source_id'); Hd=H.set_index('TIC'); sys.path[:0]=[B]; from ftest import test
        with Pool(NP) as p: X=p.map(pjob,[(i,T,Hd,L,I) for i in range(len(T))])
        D=pd.DataFrame([a[0] for a in X]); Z=np.array([a[1] for a in X]); LT=np.array([a[2] for a in X]); T=T.merge(D,on='TIC',validate='1:1'); T['det']=(T.e-T['lt'].abs())>3*np.hypot(T.ee,T.slt); g=np.random.default_rng(2); N=Z.shape[1]
        T['cdf']=[np.mean(abs(abs(Z[i])*g.choice([1,-1],N)+LT[i]+g.normal(0,r.ee,N))<=r.e) for i,r in enumerate(T.itertuples())]; T.to_csv(B+'/tab8.csv',index=False); np.savez(B+'/Z8.npz',Z=Z,LT=LT); print('predicted',len(T),T.typ.value_counts().to_dict())
