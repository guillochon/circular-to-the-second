"""Individual eclipse times of all sectors for the 136 + 20 triples -> etv.json"""
import sys,os,glob,json,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
B=os.path.dirname(os.path.abspath(__file__)); S=B+'/..'; sys.path[:0]=[S]
def job(a):
    t,P,hw,dirs=a; import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    from timing import load,find,cuts,good,template,times; out=[]
    for D in dirs:
        os.chdir(D[0]); F=sorted(int(f.replace('\\','/').split('_')[-1][:-4]) for f in glob.glob(f'{D[1]}/{t}_*.npz'))
        L=[]
        for s in F:
            z=np.load(f'{D[1]}/{t}_{s}.npz'); q,y=z['t'],z['sap'].astype(float); g=np.isfinite(y)&(y>0)
            if g.sum()>2000: L.append((s,q[g],y[g]/np.median(y[g])))
        for s,q,y in L:
            try:
                p1,p2,d1,d2=find(q,y,P,hw); W=hw*1.7; n0=np.floor(q[0]/P)
                if d1<=0 or d2<=0: continue
                for p in(p1,p2):
                    T=(n0+p)*P; E=[e for e in cuts(q,y,T,P,W) if good(e[1],hw*.8,120/86400.)]
                    if len(E)<2: continue
                    c=template(E,hw); T+=c[0]; E=[e for e in cuts(q,y,T,P,W) if good(e[1],hw*.8,120/86400.)]
                    if len(E)<2: continue
                    R=np.array([(T+k*P+dt,max(e,1e-6),dp) for k,dt,e,dp,_ in times(E,template(E,hw),hw)]); k=np.round((R[:,0]-R[0,0])/P); A=np.stack([np.ones(len(k)),k],1); g=np.ones(len(k),bool)
                    for _ in range(4):
                        c_=np.linalg.lstsq(A[g],R[g,0],rcond=None)[0]; r=R[:,0]-A@c_; sc=1.4826*np.median(abs(r[g]))+2e-5; g=abs(r)<5*sc
                    f=max(1,np.std(r[g])/np.sqrt(np.mean(R[g,1]**2))) if g.sum()>4 else 1.5
                    out+=[(int(s),float(a),float(b*f),float(d)) for a,b,d in R[g]]
            except Exception: continue
    return str(t),out
if __name__=='__main__':
    from multiprocessing import Pool; import psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    T=pd.read_pickle('T2.pkl'); H=pd.read_csv('../trip/sample4.csv').set_index('TIC'); J=[]
    for r in T.itertuples(): w=H.loc[r.TIC,'w']; J.append((int(r.TIC),r.P,r.P*1.34*w/2 if np.isfinite(w) else r.P*np.arcsin(.3)/2/np.pi,[(S+'/trip','lc'),(S+'/trip','lcx')]))
    F=pd.read_csv('first20.csv'); Q=pd.read_csv('../pop124.csv').set_index('sys'); G=pd.read_csv('../ast/pred.csv').set_index('sys'); A=pd.read_csv('../ast/all_timed.csv').set_index('sys')
    for r in F.itertuples():
        rs=float(A.rsum.get(r.sys,.25)); P=G.P[r.sys]; J.append((int(r.TIC),P,P*np.arcsin(min(rs,.9))/2/np.pi,[(S,'lc'),(S+'/ho','lc'),(S+'/chen','lc'),(S+'/dr4','lc')]))
    J.sort(key=lambda a:-sum(len(glob.glob(f'{d[0]}/{d[1]}/{a[0]}_*.npz')) for d in a[3]))
    with Pool(9) as p: o=dict(p.imap_unordered(job,J)); 
    json.dump(o,open('etv.json','w')); n=[len(set(x[0] for x in v)) for v in o.values()]; print(len(o),'stars; none:',n.count(0),'one sector:',n.count(1),'median sectors',np.median(n)); print('first20',[(r.sys,len(set(x[0] for x in o[str(r.TIC)]))) for r in F.itertuples()])
