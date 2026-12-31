"""Forced e cos w and light travel of the 136 triples from measured masses and radii (protocol6.md)"""
import json,sys,numpy as np,pandas as pd,multiprocessing as mp; sys.path[:0]=['../trip']; import iso,predict as pr; lum=pr.lum; GR=pr.GR; N=1000
H=pd.read_csv('../trip/sample4.csv',dtype={'src':str}).set_index('TIC'); T4=pd.read_csv('../trip/tab4.csv',dtype={'src':str}); L={}
for f in('lcg_k1.json','lcg_rest.json'): L.update({int(k):v for k,v in json.load(open(f)).items() if isinstance(v,dict)})
I=pd.read_csv('inner_k1.csv',dtype={'source_id':str}); I['s']=I.semi_amplitude_primary/I.semi_amplitude_primary_error; I=I.sort_values('s').drop_duplicates('source_id',keep='last').set_index('source_id'); I2=I[I.semi_amplitude_secondary.notna()]
def forced(P,m1,m2,r1,r2,k1,k2,m3,P3,e3):
    M=m1+m2; a=4.2083*(M*P*P)**(1/3); gr=3*4.925e-6*M/(a*2.3208); gx=gr+15*(k1*r1**5*m2/m1+k2*r2**5*m1/m2)+k1*r1**5*(1+m2/m1)+k2*r2**5*(1+m1/m2); al=((P/P3)**2*M/(M+m3))**(1/3); f=1-e3**2
    g1=.75*m3/M*al**3*f**-1.5; g3=.75*P/P3*m1*m2/M**2*al**2/f**2; return 15/16*m3/M*(m1-m2)/M*al**4*e3*f**-2.5/abs(g1-g3+gx),g1/(g1+gx)
def one(i,z='z02',useK=True,seed=6,n=N,raw=False):
    r=T4.iloc[i]; h=H.loc[r.TIC]; f=L[int(r.TIC)]; g=np.random.default_rng([seed,i]); G=GRID.setdefault(z,iso.grid(z)); K=I.loc[r.src] if useK and r.src in I.index else None; typ=''
    if K is not None and np.isfinite(h.q): typ='SB2'
    elif K is not None: typ='SB1'
    l3=float(np.clip(f['l3'],0,.6)); kw=dict(P=r.P,r1=f['r1'],e1=f['er1'],r2=f['r2'],e2=f['er2'],J=f['J'],MG=h.MG,l3=l3,G=G,ci=f['ci'],ek=f['ek']/f['k'],seed=int(g.integers(1e9)))
    p=iso.post(**kw,n=n if typ!='SB2' else 40*n,**(dict(K1=K.semi_amplitude_primary,eK=K.semi_amplitude_primary_error) if typ=='SB1' else {}))
    if typ=='SB2':   # both velocities: mass ratio to its error plus 2%
        w=np.exp(-.5*((np.minimum(p['q'],1/p['q'])-h.q)/np.hypot(h.sq,.02))**2)+1e-12; j=g.choice(len(w),n,p=w/w.sum()); p={k:(v[j] if np.ndim(v) else v) for k,v in p.items()}
    m1,q=p['m1'],p['q']; m2=m1*q; M=m1+m2; k=p['R2']/p['R1']; rs=f['rs']*np.exp(g.normal(0,np.hypot(f['ers'],.01),n)); r1=rs/(1+k); r2=rs-r1; k1=10**(p['k1']+g.normal(0,.06,n)); k2=10**(p['k2']+g.normal(0,.06,n))
    t=lambda a,s:g.normal(a,s if np.isfinite(s) else 0,n); e3=np.clip(t(h.e3,h.de3),0,.95); s3=(h.P3/365.25)**(2/3)*h.plx; Mm=np.median(M); Lb=lum(np.median(m1))+lum(np.median(m2)); aa=(Mm+GR)**(1/3)*s3*(GR/(Mm+GR)-lum(GR)/(Lb+lum(GR))); c=np.where((aa[1:]>=h.a0)&(aa[:-1]<h.a0))[0]; dk=np.interp(h.a0,(Mm+GR)**(1/3)*s3*GR/(Mm+GR),GR); hi=GR[c[0]+1] if len(c) else min(max(np.median(m1),dk),1.7*dk); m3=g.uniform(dk,max(min(hi,1.7*dk),dk*1.001),n)
    ef,sh=forced(r.P,m1,m2,r1,r2,k1,k2,m3,h.P3,e3); w=np.radians(t(h.om,min(h.dom,100) if np.isfinite(h.dom) else 100)); lt=r.P*pr.f0*212.9*r.P**(-1/3)*M**(1/3)*(1-q)/(1+q); C=np.pi/2/r.P/86400; v=ef*np.cos(w)
    a=np.abs(v)
    if raw: return dict(P=r.P,m1=m1,q=q,r1=r1,r2=r2,k1=k1,k2=k2,m3=m3,P3=h.P3,e3=e3,w=w,lt=lt*C)
    return dict(TIC=int(r.TIC),typ=typ,m1=np.median(m1),q=np.median(q),qlo=np.quantile(q,.16),qhi=np.quantile(q,.84),pheavy=np.mean(q<1),m3=np.median(m3),rs=f['rs'],k=np.median(k),chi=p['chi'],rms=f['rms'],R1=np.median(p['R1']),age=np.median(p['age']),share=np.median(sh),ef=np.median(abs(ef)),f05=np.quantile(a,.05),f16=np.quantile(a,.16),f50=np.median(a),f84=np.quantile(a,.84),f95=np.quantile(a,.95),lt=np.median(lt)*C,slt=lt.std()*C),v,lt*C
GRID={}
def run(a): 
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); return one(*a)
def allp(z='z02',useK=True,pool=None): R=pool.map(run,[(i,z,useK) for i in range(len(T4))]); D=pd.DataFrame([r[0] for r in R]); return D,np.array([r[1] for r in R]),np.array([r[2] for r in R])
def table(D):
    T=T4.drop(columns=['f16','f50','f84','lt','slt','m3','cdf']).merge(D,on='TIC',how='left',validate='1:1'); assert (T.TIC==T4.TIC).all(); T['f50old']=T4.f50.values; T['ltold']=T4['lt'].values; T['share_old']=pd.read_pickle('T7.pkl').set_index('TIC').share.reindex(T.TIC).values; T['dip2']=2*np.load('dip.npy')*np.pi/2/T.P/86400; T['det']=(T.e-T['lt'].abs())>3*np.hypot(T.ee,T.slt); return T
if __name__=='__main__':
    with mp.Pool(8) as p:
        for nm,z,k in(('main','z02',True),('noK','z02',False),('z01','z01',True),('z04','z04',True)): D,Z,LT=allp(z,k,p); T=table(D); T.to_pickle(f'T6_{nm}.pkl'); np.savez(f'Z6_{nm}.npz',Z=Z,LT=LT); print(nm,len(T),T.typ.value_counts().to_dict(),'chi>6:',(T.chi>6).sum(),'share>.2:',(T.share>.2).sum(),'f50>1e-4:',(T.f50>1e-4).sum(),'finite',np.isfinite(T.f50).sum())
    T=pd.read_pickle('T6_main.pkl'); print('new/old prediction',np.percentile((T.f50/T.f50old),[5,16,50,84,95]).round(2),'q',np.percentile(T.q,[5,16,50,84,95]).round(2)); print(T[T.TIC.isin([441224398,427240420,116417661,170740143,260161144,441602378])][['TIC','typ','m1','q','qlo','qhi','m3','rs','k','chi','share','f50old','f05','f50','f95','e','ee','lt','slt','det']].round(5).to_string())
