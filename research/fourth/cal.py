import sys,os,json; B=os.path.dirname(os.path.abspath(__file__))+'/..'; sys.path[:0]=[B+'/four',B]
import lcf,pandas as pd,numpy as np
if __name__=='__main__':
    from multiprocessing import Pool
    A=pd.read_csv(B+'/pop.csv'); A=A[A.samp=='D'].copy(); I=json.load(open(B+'/ids.json')); f=lambda s:I.get(s,I.get(s.replace(' ','_'))); A['t']=[f(s) for s in A.sys]; A=A[A.t.notna()]; A['t']=[int(x[2]) for x in A.t]
    with Pool(6) as p: o=dict(p.imap_unordered(lcf.job,[(t,P,P*np.arcsin(min(r,.9))/2/np.pi,B) for t,P,r in zip(A.t,A.P,A.rsum)]))
    A['fit']=[o[t]['rs'] if isinstance(o[t],dict) else np.nan for t in A.t]; r=(A.fit/A.rsum).dropna(); print('DEBCat check: N=%d fitted/true rsum'%len(r),np.percentile(r,[5,16,50,84,95]).round(3)); w=A.rsum>.25; print(' rsum>.25:',np.percentile((A.fit/A.rsum)[w].dropna(),[16,50,84]).round(3),w.sum())
