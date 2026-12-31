import sys,json,numpy as np,pandas as pd,psutil,warnings,time; sys.path.insert(0,'.')
from multiprocessing import Pool
warnings.filterwarnings('ignore'); from timing import *
H=pd.read_csv('chen/sample2.csv'); F=json.load(open('chen/files.json'))
WID=dict(zip(H.TIC.astype(int),H.wid))
def job(a):
    t,P,w=a
    try:
        d=load(t,F.get(str(t),{}).keys(),'sap')
        if not d: return t,None,'nodata'
        d=sorted(d,key=lambda z:-len(z[1]))
        if len(d)>10: d=[d[i] for i in np.linspace(0,len(d)-1,10).astype(int)]
        r=measure(d,P,P*1.34*w/2 if np.isfinite(w) else P*np.arcsin(min(WID[t],.9))/2/np.pi); return t,r,'ok' if r else 'fail'
    except Exception as e: return t,None,repr(e)[:80]
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); t0=time.time(); out={}
    with Pool(6) as p:
        for t,r,s in p.imap_unordered(job,[(int(r.TIC),r.P,r.w) for r in H.assign(w=np.nan).itertuples()]): out[t]=(r,s); json.dump(out,open('chen/res.json','w'),default=float)
    print(pd.Series([s for r,s in out.values()]).value_counts().to_dict(),round(time.time()-t0))
