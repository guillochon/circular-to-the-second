import numpy as np
from scipy.optimize import minimize
from debcat import D
import pandas as pd
def tsv(f):
    L=[l for l in open(f,encoding='utf8') if l.strip() and l[0]!='#']
    h=L[0].rstrip('\n').split('\t'); return pd.DataFrame([l.rstrip('\n').split('\t') for l in L[3:]],columns=h)
M=tsv('cat/matson.tsv')
for c in ['Per','K1','e_K1','K2','e_K2','M2/M1','i','e','Kpmag','a']: M[c]=pd.to_numeric(M[c],errors='coerce')
M['dt']=M.Per*86400*(M.K2-M.K1)/np.pi/2.998e5
M['dte']=M.Per*86400*np.hypot(M.e_K1,M.e_K2)/np.pi/2.998e5
if __name__=='__main__':
    print(M[['KIC','Per','K1','K2','M2/M1','e','n_e','i','Kpmag','dt','dte']].round(2).to_string())
    sel=D[(D.Vmag<13)&(D.Pday>1)&(D.Pday<15)&(D.rsum<0.45)&(D.logg1>3)&(D.logg2>3)]
    print('DEBCat eligible',len(sel),'|dt|>5:',(abs(sel.dt)>5).sum(),'>10:',(abs(sel.dt)>10).sum(),'|dt|<2:',(abs(sel.dt)<2).sum())
    rng=np.random.default_rng(1)
    for name,p,P in (('Matson',M.dt.dropna().values,M.Per[M.dt.notna()].values),('DEBCat',sel.dt.values,sel.Pday.values)):
      for se in (1e-5,3e-5,1e-4,3e-4):
        w=2*P*86400/np.pi
        for ts in (2.,10.):
          b=[]
          for k in range(60):
            ecc=rng.random(len(p))<0.3
            x=p+rng.normal(0,ts,len(p))+w*np.where(ecc,rng.normal(0,0.02,len(p)),rng.normal(0,se,len(p)))
            def nll(t):
                s=np.hypot(ts,w*np.exp(t[1]));S=w*0.02;r=x-t[0]*p
                f=0.7
                return -np.log(f*np.exp(-r*r/2/s**2)/s+(1-f)*np.exp(-r*r/2/S**2)/S+1e-300).sum()
            g=min(((nll((bb,l)),bb,l) for bb in np.linspace(-2,4,13) for l in np.log([1e-5,1e-4,1e-3])))
            b.append(minimize(nll,g[1:],method='Nelder-Mead').x[0])
          print(name,len(p),'sig_ecosw',se,'timing',ts,'-> beta %.2f +- %.2f'%(np.median(b),1.4826*np.median(abs(b-np.median(b)))))
