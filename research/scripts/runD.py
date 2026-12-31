import json,numpy as np,pandas as pd,sys,psutil,warnings,time
from multiprocessing import Pool
warnings.filterwarnings('ignore')
from timing import *
from debcat import D
from gonogo import M
I=json.load(open('ids.json')); F=json.load(open('files.json'))
KEY=sys.argv[1] if len(sys.argv)>1 else 'sap'
def job(a):
    n,P,hw=a
    try:
        d=load(I[n][2],F[n].keys(),KEY)
        if not d: return n,None,'nodata'
        d=sorted(d,key=lambda z:-len(z[1]))
        if len(d)>10: d=[d[i] for i in np.linspace(0,len(d)-1,10).astype(int)]
        r=measure(d,P,hw); return n,r,'ok' if r else 'fail'
    except Exception as e: return n,None,repr(e)[:80]
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); J=[]
    for _,r in D.iterrows():
        n=r.System.replace('_',' ')
        if n in F and n in I and not n.startswith('KIC '+'x'): J.append((n,r.Pday,r.Pday*np.arcsin(min(r.rsum,.99))/2/np.pi))
    names={j[0] for j in J}
    for _,m in M[M['dt'].notna()].iterrows():
        n='KIC %d'%int(m.KIC)
        if n in F and n not in names: J.append((n,m.Per,m.Per*np.arcsin(.4)/2/np.pi))
    t=time.time(); out={}
    with Pool(3) as p:
        for n,r,s in p.imap_unordered(job,J): out[n]=(r,s)
    json.dump(out,open(f'resD_{KEY}.json','w'),default=float); print(len(J),pd.Series([s for r,s in out.values()]).value_counts().to_dict(),round(time.time()-t))
