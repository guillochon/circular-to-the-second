"""TESS-SPOC full-frame target lists (200 s sectors, 56 on) from the public MAST bucket -> stars near the unused DR4 triples"""
import subprocess,io,numpy as np,pandas as pd,psutil,re; from concurrent.futures import ThreadPoolExecutor; from scipy.spatial import cKDTree
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); B='https://stpubdata.s3.amazonaws.com/'
g=lambda u:subprocess.run(['curl','-s','-f','-m','100','--retry','3',u],capture_output=True).stdout
k=g(B+'?list-type=2&prefix=mast/hlsp/tess-spoc/target_lists/').decode(); L=[a for a in re.findall(r'<Key>([^<]*s(\d{4})\.csv)<',k) if int(a[1])>=56 and '-s00' not in a[0]]; print(len(L),'sectors',L[0][1],L[-1][1])
x=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
V=pd.read_pickle('../trip/V.pkl'); V['source_id']=V.source_id.astype(str); t=17.5/3.6e6; X=x(V.ra-V.pmra.fillna(0)*t/np.cos(np.radians(V.dec)),V.dec-V.pmdec.fillna(0)*t)
def one(a):
    d=pd.read_csv(io.BytesIO(g(B+a[0]))); d.columns=['TIC','ra','de']; q,i=cKDTree(x(d.ra,d.de)).query(X); q=np.degrees(q)*3600; m=q<4; return pd.DataFrame(dict(source_id=V.source_id.values[m],TIC=d.TIC.values[i[m]],sep=q[m],s=int(a[1])))
with ThreadPoolExecutor(6) as p: M=pd.concat(list(p.map(one,L)))
M.to_pickle('ffi.pkl'); print(len(M),M.source_id.nunique(),'more than one TIC',(M.groupby('source_id').TIC.nunique()>1).sum(),M.sep.describe().round(2).to_dict())
