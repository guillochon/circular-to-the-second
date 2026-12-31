import json,pandas as pd,numpy as np,psutil,sys
import runD; from multiprocessing import Pool
from debcat import D
def job(a): return runD.job(a)
def init(): runD.KEY='pdc'; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
if __name__=='__main__':
    T=pd.read_csv('tabD_sap.csv'); U=T[~T.amb&(T.xe<5)].sort_values('p',ascending=False); dd={r.System.replace('_',' '):r for _,r in D.iterrows()}
    J=[(n,dd[n].Pday,dd[n].Pday*np.arcsin(dd[n].rsum)/2/np.pi) for n in U.sys]; out={}
    with Pool(4,init) as p:
        for n,r,s in p.imap(job,J):
            out[n]=(r,s); json.dump(out,open('resD_pdc.json','w'),default=float)
    print('done',len(out),flush=True)
