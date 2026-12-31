"""lcg.py light-curve fits of the DEBCat binaries: the same procedure as for the triples, on stars with known radii"""
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,json,glob; B=os.path.dirname(os.path.abspath(__file__))+'/..'; sys.path[:0]=[B+'/four',B]
import lcg,pandas as pd,numpy as np
def job(a):
    t,P,rs=a; import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); os.chdir(B)
    try:
        from timing import load,find
        F=sorted(int(f.split('_')[-1][:-4]) for f in glob.glob(f'lc/{t}_*.npz'))[:1]; s,tt,y=load(t,F,'sap')[0]; r=find(tt,y,P,P*np.arcsin(min(rs,.9))/2/np.pi); p1,p2=(r[0],r[1]) if r[2]>=r[3] else (r[1],r[0]); return t,dict(lcg.fit(tt,y/np.median(y),P,p1%1,p2%1,rs),d1=float(max(r[2],r[3])),d2=float(min(r[2],r[3])))
    except Exception as e: return t,repr(e)[:120]
if __name__=='__main__':
    from multiprocessing import Pool
    A=pd.read_csv(B+'/pop.csv'); A=A[A.samp=='D'].copy(); I=json.load(open(B+'/ids.json')); f=lambda s:I.get(s,I.get(s.replace(' ','_'))); A['t']=[f(s) for s in A.sys]; A=A[A.t.notna()&(A.P<8)]; A['t']=[int(x[2]) for x in A.t]
    with Pool(8) as p: o=dict(p.imap_unordered(job,[(t,P,r) for t,P,r in zip(A.t,A.P,A.rsum)]))
    A[['sys','t','P','m1','m2','rsum']].to_csv('caldeb.csv',index=False); json.dump(o,open('caldeb.json','w')); print(len(o),[v for v in o.values() if not isinstance(v,dict)][:4])
