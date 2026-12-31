"""Which end of the outer orbit is nearer: outer light-travel delay A*(r/a)sin(v+w) fitted to eclipse times, Gaia elements drawn from their errors.
delay>0 when the pair is farther. s=+1: the pair's own argument of periastron (velocity convention) is Gaia's value; s=-1: Gaia's value + 180 deg."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import json,numpy as np,pandas as pd,os,sys
B=os.path.dirname(os.path.abspath(__file__))+'/'; T0G=936.875; C=499.005
def load():
    o=pd.read_csv(B+'../trip/tap/s2.csv',dtype={'source_id':str}); o=o[o.solution_type.isin(['Orbital','AstroSpectroSB1','OrbitalAlternative'])&(o.period>20)&(o.significance>10)].sort_values('significance').drop_duplicates('source_id',keep='last').set_index('source_id')
    if 'semi_major_axis' not in o: raise SystemExit('no a0')
    T=pd.read_pickle(B+'T2.pkl'); F=pd.read_csv(B+'first20.csv',dtype={'src':str}); G=pd.read_csv(B+'../ast/pred.csv').set_index('sys')
    R=[dict(sys='TIC %d'%r.TIC,TIC=int(r.TIC),src=str(r.src),P=r.P,M=r.m1*(1+r.q),m3=r.m3,new=1) for r in T.itertuples()]+[dict(sys=r.sys,TIC=int(r.TIC),src=r.src,P=G.P[r.sys],M=G.m1[r.sys]+G.m2[r.sys],m3=G.m3[r.sys],new=0) for r in F.itertuples()]
    return pd.DataFrame(R),o,json.load(open(B+'etv.json'))
def kep(M,e):
    M=(M+np.pi)%(2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(30): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def geom(t,P3,tp,e,w):
    M=2*np.pi*(t-T0G-tp)/P3; E=kep(M,e); X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); v=np.arctan2(Y,X); m=(M+np.pi)%(2*np.pi)-np.pi; return X*np.sin(w)+Y*np.cos(w),((v-m+np.pi)%(2*np.pi)-np.pi)+e*np.sin(v)
def fit(r,o,ev,n=300,seed=0,sj=5.,inject=None):
    g=np.random.default_rng(seed); q=o.loc[r.src]; E=[x for x in ev]; s=np.array([x[0] for x in E]); t=np.array([x[1] for x in E]); er=np.array([x[2] for x in E])*86400; ns=len(set(s))
    if ns<2 or len(t)<6: return dict(ns=ns)
    N=lambda c,sd,lo=-1e9,hi=1e9:np.clip(g.normal(q[c],q[sd] if np.isfinite(q[sd]) else 0,n),lo,hi)
    P3=N('period','period_error',20); tp=N('t_periastron','t_periastron_error'); e=N('eccentricity','eccentricity_error',0,.93); wi=np.radians(N('arg_periastron','arg_periastron_error')) if q.eccentricity>0 else 0*P3
    # keep the well-measured phase w+M when e is small: tp and w errors are anticorrelated
    dw=wi-np.radians(q.arg_periastron); tp=np.where(abs(q.t_periastron_error)>0,q.t_periastron+dw/2/np.pi*P3+g.normal(0,.03*P3,n)*0+ (tp-q.t_periastron)*.15,tp)
    A0=C*q.semi_major_axis/q.parallax*np.sin(np.radians(q.inclination)); D0=86400*r.P**2/(2*np.pi*P3)*r.m3/(r.M+r.m3)*(1-e*e)**-1.5
    H=r.P/2; tm=t.mean(); S=(s[:,None]==s[None]); 
    sol={}   # half-cycle counts allowed by a period within 3e-4 of the catalog value
    span=t.max()-t.min(); i0=np.argmin(abs(t-tm)); 
    for f in np.arange(-3e-4,3e-4,min(1e-4,.05*H/span)): 
        k=np.round((t-t[i0])/(H*(1+f))).astype(int); sol.setdefault(k.tobytes(),k)
    best=[]; cand=[]
    for k in sol.values():
        X=np.stack([np.ones(len(t)),k-k.mean(),(k%2).astype(float)],1); c=np.linalg.lstsq(X,t,rcond=None)[0]; rr=(t-X@c)*86400; cand.append((np.std(rr),k))
    cand=[k for z,k in sorted(cand,key=lambda a:a[0])[:4]]
    a=A0*np.exp(g.normal(.15,.25,n)); lp=[[],[]]; Af=[]
    G_=[geom(t,P3[j],tp[j],e[j],wi[j]) for j in range(n)]; Z=np.array([x[0] for x in G_]).T; DY=np.array([x[1] for x in G_]).T*D0[None]
    V=np.diag(er**2)+S*(sj**2+(.08*A0)**2+(.3*np.median(D0))**2); W=np.linalg.inv(V)
    for k in cand:
        X=np.stack([np.ones(len(t)),k-k.mean(),(k%2).astype(float)],1); XW=X.T@W; R_=W-XW.T@np.linalg.inv(XW@X)@XW; y=((t-t[i0])*86400-(k-k[i0])*H*86400)[:,None]-DY
        Ry=R_@y; Rz=R_@Z; yy=(y*Ry).sum(0); yz=(y*Rz).sum(0); zz=(Z*Rz).sum(0)
        for h,sg in enumerate((1,-1)): lp[h]+=list(-.5*(yy-2*sg*a*yz+a**2*zz))
        Af+=list(zip(-.5*(yy-yz**2/zz),yz/zz,zz**-.5))
    L=[np.logaddexp.reduce(x)-np.log(n) for x in lp]; b=max(Af); return dict(ns=ns,lr=L[0]-L[1],chi=-2*max(max(lp[0]),max(lp[1])),dof=len(t)-3,A0=A0,Afit=b[1],eA=b[2],chib=-2*b[0],amb=len(sol))
def job(a): 
    import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    i,kw=a; D,o,ev=load(); r=D.iloc[i]; f=fit(r,o,ev[str(r.TIC)],**kw); f.update(sys=r.sys,src=r.src,new=r.new); return f
if __name__=='__main__':
    os.environ['OMP_NUM_THREADS']='1'; from multiprocessing import Pool; D,o,ev=load()
    with Pool(9) as p: R=pd.DataFrame(p.map(job,[(i,{}) for i in range(len(D))],chunksize=4))
    R.to_csv(B+'wfit.csv',index=False); u=R[R.lr.notna()]; print('fitted',len(u),'|lr|>3:',(abs(u.lr)>3).sum()); d=u[abs(u.lr)>3]; q=abs(d.Afit)/d.A0; print('fitted/predicted amplitude',np.percentile(q,[5,16,50,84,95]).round(2)); print('chi2/dof',np.percentile(d.chi/d.dof,[5,16,50,84,95]).round(2),'cycle solutions',u.amb.describe().round(1).to_dict())
    # known directions: velocities
    m=pd.read_csv(B+'../trip/tap/sm.csv',dtype={'source_id':str}); K={k.source_id:k.arg_periastron2 for k in m[m.solution_type.isin(['SB2SB1','SB1SB1'])].itertuples() if np.isfinite(k.arg_periastron2)}
    a2=pd.read_csv(B+'../trip/tap/s2.csv',dtype={'source_id':str}); a2=a2[(a2.period>20)&a2.solution_type.isin(['AstroSpectroSB1','SB1','SB1ScanAngleK1'])]
    for r in u.itertuples():
        w=o.arg_periastron[r.src]; v=[(z.solution_type,round(z.period),round(np.cos(np.radians(w-z.arg_periastron)),2)) for z in a2[a2.source_id==r.src].itertuples()]
        if r.src in K: v.append(('mult',round(np.cos(np.radians(w-K[r.src])),2)))
        if v: print(r.sys,'P3 %.0f lr %.1f Afit %.0f+-%.0f A0 %.0f'%(o.period[r.src],r.lr,r.Afit,r.eA,r.A0),v,'<- timing says',np.sign(r.lr))
