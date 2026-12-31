import json,glob,numpy as np,pandas as pd,psutil,warnings; warnings.filterwarnings('ignore')
import timing; from timing import *; from multiprocessing import Pool; from debcat import D
from pix import K8,F
dd={r.System.replace('_',' '):r for _,r in D.iterrows()}
def job(a):
    n,ap,wm,od=a; r=dd[n]; timing.ORD=od; hw=r.Pday*np.arcsin(r.rsum)/2/np.pi; d=[]
    for s in F[n]:
        if ap in('sap','pdcsap'):
            z=np.load(f"lc/{I[n][2]}_{s}.npz"); y=z['sap' if ap=='sap' else 'pdc']
        else: z=np.load(f"px/{n.replace(' ','_')}_{s}.npz"); y=z[ap]
        t=z['t']; y=y.astype(float); g=np.isfinite(y)&(y>0); d.append((int(s),t[g],y[g]/np.median(y[g])))
    try: q=measure(d,r.Pday,hw,wmul=wm); return n,ap,wm,od,q['x'],q['xe'],q['fe']
    except Exception as e: return n,ap,wm,od,np.nan,np.nan,np.nan
I=json.load(open('ids.json'))
if __name__=='__main__':
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    J=[(n,a,1.7,2) for n in K8 for a in('sap','spoc','own','big','ownbig','core')]+[(n,'sap',w,o) for n in K8 for w,o in((1.4,2),(2.1,2),(1.7,1),(1.7,3))]
    with Pool(6) as p: q=p.map(job,J,chunksize=1)
    T=pd.DataFrame(q,columns='sys ap wm ord x xe fe'.split()); T.to_csv('px8.csv',index=False)
    T['lab']=T.ap+'_'+T.wm.astype(str)+'_'+T.ord.astype(str); pv=T.pivot(index='sys',columns='lab',values='x')[list(dict.fromkeys(T.lab))]; pe=T.pivot(index='sys',columns='lab',values='xe')
    pv.insert(0,'pred',[dd[n]['dt'] for n in pv.index]); pd.set_option('display.width',250); print(pv.round(1).to_string()); print(pe[pv.columns[1:]].round(1).to_string())
