import json,numpy as np,pandas as pd
K=json.load(open('wsl/k8.json')); L=json.load(open('wsl/lcfit_base.json'))+json.load(open('wsl/lcfit_l3=0.json')); C={r['sys']:r for r in json.load(open('wsl/lcfitc_spot.json'))}; X=pd.read_csv('px8.csv')
bm={'YZ Cas':.46,'V4089 Sgr':1.22,'TV Nor':.07,'V396 Cas':.36,'V2154 Cyg':.36,'HD 60637':.64,'V788 Cen':.6,'V1229 Tau':.6}
o=[]
for n,k in K.items():
    b=[r for r in L if r['sys']==n and r['var']=='base'][0]; v=[r['xsec'] for r in L if r['sys']==n and r['var'] in('base','l3=0','quad','noheat')]+[C[n]['xsec']]
    f=X[X.sys==n].x; t=f.iloc[0]; stat=1.2*b['fe']*max(1,b['chi2sec']**.5); ef=(f.max()-f.min())/2; em=(max(v)-min(v))/2; et=abs(b['xsec']-t)/2; e=np.sqrt(stat**2+ef**2+em**2+et**2+bm[n]**2)
    o.append(dict(sys=n,pred=k['pred'],x=(b['xsec']+t)/2,template=t,model=b['xsec'],spot=C[n]['xsec'],stat=stat,flux=ef,mod=em,meth=et,beam=bm[n],err=e))
T=pd.DataFrame(o); T['pull']=(T.x-T.pred)/T.err; print(T.round(2).to_string()); w=1/T.err**2
print('chi2 LT %.1f, none %.1f (8 dof)'%(((T.x-T.pred)**2*w).sum(),(T.x**2*w).sum()),'ratio %.3f+-%.3f'%((T.x*T.pred*w).sum()/(T.pred**2*w).sum(),(T.pred**2*w).sum()**-.5)); T.to_csv('budget8.csv',index=False)
