"""Exchange one input among the pairs (same period third) and refit: what does the correlation depend on? (nperm exchanges, 250 draws)"""
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,numpy as np,pandas as pd,multiprocessing as mp; sys.path[:0]=['../trip']; import pred6 as p6; from ftest import *
T=pd.read_pickle('T6_main.pkl'); n=len(T); ND=250
def raws(): 
    R=[p6.one(i,n=ND,raw=True) for i in range(n)]; return {k:np.stack([np.broadcast_to(r[k],(ND,)) for r in R]) for k in R[0]}
def stat(D,o=None,ie=None,iq=None):
    o=np.arange(n) if o is None else o; ie=o if ie is None else ie; iq=np.arange(n) if iq is None else iq; q=D['q'][iq]; m1=D['m1']*(1+D['q'])/(1+q); m2=m1*q; ef,_=p6.forced(D['P'],m1,m2,D['r1'],D['r2'],D['k1'],D['k2'],D['m3'][o],D['P3'][o],D['e3'][ie]); F=np.abs(ef*np.cos(D['w'][o])); bad=D['P3'][o]/D['P']<8; F=np.where(bad,np.nan,F); F=np.nan_to_num(F,nan=0)
    e,se=T.e.values,T.ee.values; g=np.random.default_rng(1); LT=T['lt'].values[:,None]+T.slt.values[:,None]*g.normal(size=(n,ND)); L=np.zeros((n,len(AG)))
    for ia,a in enumerate(AG):
        f=a*F; s=np.sqrt(se[:,None]**2+(2e-5)**2+(.15*f)**2); d=0
        for sg in(1,-1): m=np.abs(f+sg*LT); d=d+np.exp(-.5*((e[:,None]-m)/s)**2)/s+np.exp(-.5*((e[:,None]+m)/s)**2)/s
        L[:,ia]=d.mean(1)/2/np.sqrt(2*np.pi)
    qq=lnl(L,free(e)); return qq.max()-qq[0].max()
D=None
def init(): 
    global D; import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); D=raws()
def job(a):
    kind,sd=a; g=np.random.default_rng(sd); b=np.digitize(T.P,np.quantile(T.P,[1/3,2/3])); j=np.arange(n)
    for k in range(3): i=np.where(b==k)[0]; j[i]=g.permutation(i)
    I=np.arange(n)
    if kind=='none': return kind,stat(D)
    if kind=='orbit': return kind,stat(D,o=j)
    if kind=='e3': return kind,stat(D,ie=j)
    if kind=='q': return kind,stat(D,iq=j)
    if kind=='close':   # only the third star's distance and mass: every e3, omega and mass ratio at the median
        d=dict(D); d['e3']=np.full_like(D['e3'],T.e3.median()); d['q']=np.full_like(D['q'],T.q.median()); d['m1']=D['m1']*(1+D['q'])/(1+d['q']); d['w']=np.broadcast_to(g.uniform(0,2*np.pi,ND),(n,ND)); keep=dict(D); globals()['D']=d; s=stat(d); globals()['D']=keep; return kind,s
if __name__=='__main__':
    J=[('none',0),('close',0)]+[(k,s) for k in('orbit','e3','q') for s in range(1000)]
    with mp.Pool(9,initializer=init) as p: R=pd.DataFrame(p.map(job,J,chunksize=20),columns=['k','s'])
    f=R.s[R.k=='none'].iloc[0]; print('full %.1f, closeness only %.1f'%(f,R.s[R.k=='close'].iloc[0]))
    for k in('orbit','e3','q'): v=R.s[R.k==k]; print('exchange %-6s median %.1f, 95%% point %.1f, max %.1f, p=%.4f'%(k,v.median(),v.quantile(.95),v.max(),(1+(v>=f).sum())/(1+len(v))))
