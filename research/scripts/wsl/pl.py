import json,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt,numpy as np
R=json.load(open('wsl/lcfit_base.json')); f,a=plt.subplots(len(R),2,figsize=(12,2.1*len(R)))
for i,r in enumerate(R):
    x,m,p=map(np.array,r['plot']); 
    for j,c in enumerate((0,.5)):
        k=abs(x-c)<.2; a[i,j].plot(x[k]-c,(m-p)[k]*1e6,'.',ms=3); a[i,j].twinx().plot(x[k]-c,m[k],'r-',lw=.5); a[i,j].set_title(f"{r['sys']} {'pri' if j==0 else 'sec'}",fontsize=8)
plt.tight_layout(); plt.savefig('lcres.png',dpi=70)
