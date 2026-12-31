import sys,os,glob,json,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
B=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[B,B+'/..']
def job(a):
    t,P,w=a; os.chdir(B)
    try:
        from timing import load; import local
        F=sorted(int(f.split('_')[-1][:-4]) for f in glob.glob(f'lc/{t}_*.npz')); d=load(t,F,'sap')
        if not d: return t,None,'nodata'
        r=local.star(d,P,P*1.34*w/2 if np.isfinite(w) else P*np.arcsin(.3)/2/np.pi); return t,r,'ok' if r else 'fail'
    except Exception as e: return t,None,repr(e)[:80]
if __name__=='__main__':
    import psutil; from multiprocessing import Pool; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); H=pd.read_csv('sample4.csv'); out={}
    with Pool(8) as p:
        for t,r,s in p.imap_unordered(job,[(int(r.TIC),r.P,r.w) for r in H.itertuples()]): out[t]=(r,s); json.dump(out,open('res4.json','w'),default=float)
    print(pd.Series([s for r,s in out.values()]).value_counts().to_dict())
