"""Relative radii again: no prior on the radius ratio, free limb darkening of the brighter star, wide third-light prior, fine bins in eclipse, eccentric offset left free."""
import sys,os,glob,json,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); from scipy.optimize import least_squares
B_=os.path.dirname(os.path.abspath(__file__)); NR=40; rr=(np.arange(NR)+.5)/NR; mu=np.sqrt(1-rr**2)
def occ(z,rb,rf,u): I=(1-u*(1-mu))*rr; I=I/I.sum(); x=rb*rr[None]; z=np.maximum(z[:,None],1e-9); c=(z*z+x*x-rf*rf)/(2*z*x); return (np.arccos(np.clip(c,-1,1))/np.pi)@I
def model(p,x,sub):   # p: ln rs, ln k, cosi, ln J, l3, u, dphi2, dphi1
    rs,k,ci,J,l3,u=np.exp(p[0]),np.exp(p[1]),p[2],np.exp(p[3]),p[4],p[5]; r1,r2=rs/(1+k),rs*k/(1+k); L2=J*k*k; out=0
    for s in sub:
        q=x+s; pr=q<.25; th=2*np.pi*np.where(pr,q-p[7],q-p[6]); z=np.sqrt(np.sin(th)**2+(ci*np.cos(th))**2); f=np.ones(len(th)); f[pr]-=occ(z[pr],r1,r2,u)/(1+L2); f[~pr]-=L2*occ(z[~pr],r2,r1,.5)/(1+L2); out=out+f
    return out/len(sub)*(1-l3)+l3
def fit(t,y,P,p1,p2,rs0,l30=None):
    ph=(t/P-p1+.25)%1-.25; d=(p2-p1)%1; w=np.arcsin(min(rs0,.9))/2/np.pi*1.35; near=(abs(ph)<w)|(abs(ph-d)<w); fb,cb=.0012,.01; key=np.where(near,np.floor(ph/fb),1e6+np.floor(ph/cb)); u,iv=np.unique(key,return_inverse=True); nn=np.bincount(iv); ok=nn>4
    o=np.argsort(iv); sp=np.split(o,np.cumsum(nn)[:-1]); X=np.array([(ph[s].mean(),np.median(y[s]),1.25*np.std(y[s])/np.sqrt(len(s))) for s,k in zip(sp,ok) if k]); x,v,e=X.T; e=np.hypot(e,1.5e-4+.004*np.ptp(v)); sub=(-fb/3,0,fb/3)
    Bm=np.stack([np.ones_like(x)]+[f(j*2*np.pi*x) for j in(1,2,3) for f in(np.cos,np.sin)],1); l0,sl=(.15,.3) if l30 is None else l30
    def res(p,full=0): A=Bm*model(p,x,sub)[:,None]/e[:,None]; c,*_=np.linalg.lstsq(A,v/e,rcond=None); r=v/e-A@c; return (r,c) if full else np.r_[r,(p[4]-l0)/sl,(p[5]-.4)/.15]
    S=[]
    for k in(.3,.6,1.):
        for ci in(.02,.45*rs0,.8*rs0):
            try: S.append(least_squares(res,[np.log(rs0),np.log(k),ci,-.5,.1,.4,d,0],bounds=([np.log(.03),-2.5,0,-6,0,0,d-.02,-.02],[np.log(.85),.9,.9,1.5,.9,.95,d+.02,.02]),x_scale=[.1,.2,.05,.3,.1,.1,.002,.002],max_nfev=80))
            except Exception: pass
    q=min(S,key=lambda a:a.cost); p=q.x; r=res(p,1)[0]; f=max(1,(r**2).mean()); C=np.linalg.pinv(q.jac.T@q.jac)*f; s=np.sqrt(np.diag(C)); alt=[(round(float(np.exp(a.x[0])),3),round(float(np.exp(a.x[1])),2),round(2*(a.cost-q.cost)/f,1)) for a in sorted(S,key=lambda a:a.cost)[1:6]]
    k=np.exp(p[1]); g=np.random.default_rng(0); Z=g.multivariate_normal(p[:2],C[:2,:2],2000); R1=np.exp(Z[:,0])/(1+np.exp(Z[:,1])); R2=np.exp(Z[:,0])-R1
    return dict(rs=float(np.exp(p[0])),ers=float(s[0]),k=float(k),ek=float(s[1]*k),r1=float(np.exp(p[0])/(1+k)),er1=float(R1.std()),r2=float(np.exp(p[0])*k/(1+k)),er2=float(R2.std()),ci=float(p[2]),J=float(np.exp(p[3])),l3=float(p[4]),el3=float(s[4]),u=float(p[5]),x=float((p[6]-p[7]-.5)*P*86400),chi=float(f),rms=float(np.std(r*e)),alt=alt)
def job(a):
    t,P,hw,rs0=a; import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    try:
        sys.path.insert(0,B_+'/..'); os.chdir(B_+'/../trip'); from timing import load,find; F=sorted(set(glob.glob(f'lc/{t}_*.npz')+glob.glob(f'lcx/{t}_*.npz'))); D,s=os.path.split(F[0]); 
        z=np.load(F[0]); tt,y=z['t'],z['sap'].astype(float); g=np.isfinite(y)&(y>0); tt,y=tt[g],y[g]/np.median(y[g]); r=find(tt,y,P,hw); p1,p2=(r[0],r[1]) if r[2]>=r[3] else (r[1],r[0]); dd=(p2-p1)%1; return t,fit(tt,y,P,p1%1,p2%1,rs0)
    except Exception as e: return t,repr(e)[:120]
if __name__=='__main__':
    os.environ['OMP_NUM_THREADS']='1'; from multiprocessing import Pool; T=pd.read_pickle(B_+'/T7.pkl'); I=pd.read_csv(B_+'/inner_k1.csv',dtype={'source_id':str}); K=set(I.source_id); w=sys.argv[1]; four=[441224398,427240420,116417661,170740143]
    T=T[T.TIC.isin(four)] if w=='four' else (T[T.src.isin(K)] if w=='k1' else T[~T.src.isin(K)]); J=[(int(r.TIC),r.P,r.P*np.arcsin(min(r.r,.9))/2/np.pi,float(r.r)) for r in T.itertuples()]
    with Pool(9) as p: o=dict(p.imap_unordered(job,J)); 
    json.dump(o,open(B_+f'/lcg_{w}.json','w')); print(len(o),[v for v in o.values() if not isinstance(v,dict)][:3]); 
    if w=='four': [print(t,{a:(round(b,4) if isinstance(b,float) else b) for a,b in o[t].items()}) for t in four]
