import numpy as np, pandas as pd
from gonogo import tsv,M
from scipy.optimize import minimize
T=tsv('cat/gies2.tsv')
for c in T: T[c]=pd.to_numeric(T[c],errors='coerce')
def offsets(verbose=False):
    out=[]
    for _,m in M[M.dt.notna()].iterrows():
        k=int(m.KIC); t=T[T.KIC==k]; P=m.Per
        p=t[t.Type==1].sort_values('TE'); s=t[t.Type==2].sort_values('TE')
        if len(p)<10 or len(s)<10: print('few',k,len(p),len(s)); continue
        pt=p.TE.values
        # refine period, ephemeris
        n=np.round((pt-pt[0])/P); c=np.polyfit(n,pt,1); P=c[0]
        d=[]
        for ts in s.TE.values:
            j=np.searchsorted(pt,ts)
            if 0<j<len(pt) and pt[j]-pt[j-1]<1.5*P: d.append((ts-0.5*(pt[j]+pt[j-1]))*86400)
        d=np.array(d); med=np.median(d); sc=1.4826*np.median(abs(d-med)); g=abs(d-med)<5*sc+1e-9
        # block error: 10 time blocks
        bl=[np.median(b) for b in np.array_split(d[g],10)]
        out.append(dict(KIC=k,P=P,q=m['M2/M1'],e=m.e,p=m['dt'],pe=m.dte,x=np.mean(d[g]),xe=np.std(bl,ddof=1)/np.sqrt(10),scat=sc,n=g.sum(),a=m.a,i=m.i,mag=m.Kpmag))
    return pd.DataFrame(out)
def nll(t,r):
    b,ls,lf=t; f=1/(1+np.exp(-lf)); w=2*r.P*86400/np.pi
    s=np.sqrt(r.xe**2+(b*r.pe)**2+(w*np.exp(ls))**2);S=w*0.02;d=r.x-b*r.p
    return -np.log(f*np.exp(-d*d/2/s**2)/s+(1-f)*np.exp(-d*d/2/S**2)/S+1e-300).sum()+0.5*(lf/3)**2
def fit(r,full=False):
    best=None
    for b in (-1,0,.5,1,1.5,2.5):
        for l in np.log([1e-5,5e-5,3e-4]):
            q=minimize(nll,[b,l,1.],args=(r,),method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-3))
            if best is None or q.fun<best.fun: best=q
    return best
def fitb0(r):
    return min((minimize(lambda t:nll([0,*t],r),[l,1.],method='Nelder-Mead') for l in np.log([1e-5,1e-4,1e-3])),key=lambda q:q.fun)
if __name__=='__main__':
    R=offsets(); R['resid']=R.x-R.p; R['ecosw_raw']=R.x*np.pi/2/R.P/86400; R['ecosw_cor']=R.resid*np.pi/2/R.P/86400
    R.to_csv('resK.csv',index=False)
    pd.set_option('display.width',220); print(R.sort_values('p').round(6).to_string())
