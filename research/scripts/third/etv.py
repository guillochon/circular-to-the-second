import sys,json,numpy as np,pandas as pd,psutil,warnings,time
from multiprocessing import Pool
warnings.filterwarnings('ignore'); from timing3 import *
def job(a):
    n,t,secs,P,hw=a
    try:
        d=load(t,secs,'sap'); d=sorted(d,key=lambda z:-len(z[1]))
        if len(d)>10: d=[d[i] for i in np.linspace(0,len(d)-1,10).astype(int)]
        return n,measure(d,P,hw)
    except Exception as e: return n,repr(e)[:90]
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); t0=time.time()
    from debcat import D
    A=pd.read_csv('pop.csv'); I=json.load(open('ids.json')); F=json.load(open('files.json')); J=[]; Dn=D.assign(n=D.System.str.replace('_',' ')).drop_duplicates('n').set_index('n')
    H=pd.read_csv('ho/heldout_sample.csv').set_index('TIC'); FH=json.load(open('ho/files.json'))
    for r in A.itertuples():
        if r.samp=='D': J.append((r.sys,I[r.sys][2],list(F[r.sys]),Dn.Pday[r.sys],Dn.Pday[r.sys]*np.arcsin(min(Dn.rsum[r.sys],.99))/2/np.pi))
        else:
            t=int(r.sys[4:]); h=H.loc[t]; J.append((r.sys,t,list(FH[str(t)]),h.P,h.P*1.34*h.w/2 if np.isfinite(h.w) else h.P*np.arcsin(.3)/2/np.pi))
    H2=pd.read_csv('chen/sample2.csv'); F2=json.load(open('chen/files.json')); T2=pd.read_csv('pop124.csv'); keep=set(T2.sys.astype(str))-set(A.sys)
    for r in H2.itertuples():
        if any(str(int(r.TIC)) in k for k in keep): J.append(('TIC %d'%r.TIC,int(r.TIC),list(F2[str(int(r.TIC))]),r.P,r.P*np.arcsin(min(r.wid,.9))/2/np.pi))
    out={}
    with Pool(8) as p:
        for n,r in p.imap_unordered(job,J): out[n]=r; json.dump(out,open('etv.json','w'),default=float)
    print(len(J),'bad',[(k,v) for k,v in out.items() if not isinstance(v,dict)],round(time.time()-t0))
