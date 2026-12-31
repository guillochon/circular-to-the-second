"""Relative radii from TESS light curves: two limb-darkened spheres, third light, harmonics for the baseline"""
import sys,os,glob,json,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from scipy.optimize import least_squares
NR=30; rr=(np.arange(NR)+.5)/NR; U=.45; I0=(1-U*(1-np.sqrt(1-rr**2)))*rr; I0/=I0.sum()
def occ(z,rb,rf):   # fraction of the back star (radius rb) hidden by the front star
    x=rb*rr[None]; z=np.maximum(z[:,None],1e-9); c=(z*z+x*x-rf*rf)/(2*z*x); return (np.arccos(np.clip(c,-1,1))/np.pi)@I0
def model(p,th):
    rs,k,b,J,l3=np.exp(p[0]),np.exp(p[1]),p[2],np.exp(p[3]),p[4]; r1,r2=rs/(1+k),rs*k/(1+k); ci=min(b*rs,.99); z=np.sqrt(np.sin(th)**2+(ci*np.cos(th))**2); L2=J*k*k; f=np.ones(len(th)); m=np.cos(th)>0
    f[m]-=occ(z[m],r1,r2)/(1+L2); f[~m]-=L2*occ(z[~m],r2,r1)/(1+L2); return f*(1-l3)+l3
def fit(t,y,P,p1,p2):
    ph=(t/P-p1+.25)%1-.25; d=p2-p1; d=d-np.round(d-.5)
    n=500; b=((ph+.25)*n).astype(int); X=np.array([(np.median(ph[b==i]),np.median(y[b==i]),1.25*np.std(y[b==i])/np.sqrt((b==i).sum())) for i in range(n) if (b==i).sum()>5]); x,v,e=X.T
    th=2*np.pi*np.where(x<.25,x,x-d+.5); e=np.hypot(e,2e-4+.01*(np.ptp(v)))
    B=np.stack([np.ones_like(x)]+[f(j*2*np.pi*x) for j in(1,2) for f in(np.cos,np.sin)],1)
    def res(p,full=0):
        A=B*model(p,th)[:,None]/e[:,None]; c,*_=np.linalg.lstsq(A,v/e,rcond=None); r=v/e-A@c; return (r,c) if full else np.r_[r,(p[4]-.05)/.15,p[1]/.35]
    best=None
    for rs in(.12,.25,.45):
        for bb in(.2,.65):
            for l3 in(.05,):
                try: q=least_squares(res,[np.log(rs),-.1,bb,-.2,l3],bounds=([np.log(.03),-1.5,0,-6,0],[np.log(.8),.7,1,1.5,.9]),x_scale=[.1,.2,.1,.3,.1],max_nfev=60)
                except Exception: continue
                if best is None or q.cost<best.cost: best=q
    p=best.x; C=np.linalg.pinv(best.jac.T@best.jac); return dict(rs=float(np.exp(p[0])),ers=float(np.sqrt(C[0,0])),k=float(np.exp(p[1])),b=float(p[2]),J=float(np.exp(p[3])),l3=float(p[4]),chi=float(2*best.cost/len(x)),rms=float(np.std(res(p,1)[0]*e)))
def job(a):
    t,P,hw,D=a; import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); os.chdir(D)
    try:
        from timing import load,find
        F=sorted(int(f.split('_')[-1][:-4]) for f in glob.glob(f'lc/{t}_*.npz'))[:1]; s,tt,y=load(t,F,'sap')[0]; r=find(tt,y,P,hw); p1,p2=(r[0],r[1]) if r[2]>=r[3] else (r[1],r[0]); return t,fit(tt,y,P,p1,p2)
    except Exception as e: return t,repr(e)[:90]
if __name__=='__main__':
    from multiprocessing import Pool; B=os.path.dirname(os.path.abspath(__file__))+'/..'; sys.path.insert(0,B); os.environ['OMP_NUM_THREADS']='1'
    if sys.argv[1]=='cal':
        A=pd.read_csv(B+'/pop.csv'); A=A[A.tic.notna()] if 'tic' in A else A; J=[(int(r.tic),r.P,r.P*np.arcsin(min(r.rsum,.9))/2/np.pi,B) for r in A.itertuples()]
    else: T=pd.read_pickle(B+'/four/T.pkl'); J=[(int(r.TIC),r.P,r.P*np.arcsin(r.rs)/2/np.pi,B+'/trip') for r in T.itertuples()]
    with Pool(8) as p: o=dict(p.imap_unordered(job,J)); 
    json.dump(o,open(B+'/four/lcf_%s.json'%sys.argv[1],'w')); g=[v for v in o.values() if isinstance(v,dict)]; print(len(o),'fitted',len(g),[v for v in o.values() if not isinstance(v,dict)][:3])
