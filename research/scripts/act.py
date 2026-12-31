"""Out-of-eclipse variability that is not symmetric about the eclipses, ppm, for every star in pop.csv."""
import numpy as np,pandas as pd,json,glob,re,psutil,warnings; warnings.filterwarnings('ignore')
from multiprocessing import Pool
A=pd.read_csv('pop.csv'); ids=json.load(open('ids.json')); RD=json.load(open('resD_sap.json')); RH=json.load(open('ho/res.json'))
def job(a):
    s,samp,P,rs=a; tic=int(s[4:]) if samp=='H' else int(ids[s][2]); r=(RH.get(str(tic)) if samp=='H' else RD.get(s))
    if not r or not r[0]: return s,None
    r=r[0]; P=r['P']; w=np.arcsin(min(rs,.9))/2/np.pi; o=[]; F=[(f,int(re.findall(r'_(\d+)\.npz',f)[0])) for f in glob.glob(f'lc/{tic}_*.npz')]; use={int(x[0]) for x in r['xs']}
    for f,n in F:
        if n not in use: continue
        z=np.load(f); t=z['t'];y=z['sap'].astype(float);g=np.isfinite(y)&(y>0);t,y=t[g],y[g]/np.median(y[g]); ph=((t-r['Tpri'])/P)%1; ds=(r['Tsec']-r['Tpri'])/P%1
        m=(abs((ph+.5)%1-.5)>1.15*w)&(abs((ph-ds+.5)%1-.5)>1.15*w); t,y,ph=t[m],y[m],ph[m]
        if m.sum()<500: continue
        # 1-h bins
        b=np.floor(t*24).astype(int); u,i=np.unique(b,return_inverse=True); c=np.bincount(i); k=c>8; bt=(np.bincount(i,t)/c)[k]; by=(np.bincount(i,y)/c)[k]; bp=((bt-r['Tpri'])/P)%1
        seg=np.searchsorted(bt[np.flatnonzero(np.diff(bt)>1)],bt,side='left'); C=[]
        for q in np.unique(seg):
            j=seg==q
            if j.sum()>10: v=np.zeros(len(bt)); v[j]=2*(bt[j]-bt[j].min())/np.ptp(bt[j])-1; C+=[j*v**d for d in range(3)]
        M=np.stack(C+[np.cos(2*np.pi*h*bp) for h in(1,2,3)]+[np.sin(2*np.pi*h*bp) for h in(1,2)],1); g=np.ones(len(bt),bool)
        for _ in range(4):
            c_=np.linalg.lstsq(M[g],by[g],rcond=None)[0]; q=by-M@c_; g=abs(q)<5*1.4826*np.median(abs(q[g]))+1e-9
        o.append((np.hypot(*c_[-2:])*1e6,1.4826*np.median(abs(q[g]))*1e6))
    if not o: return s,None
    o=np.array(o); return s,(np.median(o[:,0]),np.median(o[:,1]),len(o))
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    with Pool(6) as p: R=dict(p.map(job,[(r.sys,r.samp,r.P,r.rsum) for r in A.itertuples()],chunksize=4))
    A['asym']=[R[s][0] if R[s] else np.nan for s in A.sys]; A['rms']=[R[s][1] if R[s] else np.nan for s in A.sys]; A['act']=np.hypot(A.asym,A.rms); A.to_csv('act.csv',index=False); print(len(A),A.act.isna().sum(),A[['asym','rms','act']].describe().round(0).to_string())
