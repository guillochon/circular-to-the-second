import numpy as np,pandas as pd,glob,json; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
T=pd.read_pickle('T7.pkl').set_index('TIC'); L=[441224398,427240420,116417661,170740143]; fig,ax=plt.subplots(4,3,figsize=(17,15))
for a,t in zip(ax,L):
    r=T.loc[t]; F=sorted(set(glob.glob(f'../trip/lc/{t}_*.npz')+glob.glob(f'../trip/lcx/{t}_*.npz'))); print(t,r.src,'P',r.P,'files',[f.split('_')[-1][:-4] for f in F],'keys',np.load(F[0]).files)
    for i,f in enumerate(F[:4]):
        z=np.load(f); q,y=z['t'],z['sap'].astype(float); g=np.isfinite(y)&(y>0); q,y=q[g],y[g]; y=y/np.median(y); ph=q/r.P%1; b=np.array([np.median(y[(ph*200).astype(int)==j]) if ((ph*200).astype(int)==j).any() else 1 for j in range(200)]); c=(b.argmin()+.5)/200
        d=((q/r.P-c+.25)%1)-.25; s=abs(d)<.04; w=np.clip(1-y[s]-.3*(1-b.min()),0,None); d-=np.average(d[s],weights=w)
        a[0].plot(d,y+.0*i,'.',ms=1); k=abs(d)<.07; a[1].plot(d[k]*r.P*24,y[k],'.',ms=1.5); k=abs(d-.5)<.07; a[2].plot((d[k]-.5)*r.P*24,y[k],'.',ms=1.5)
        print('  ',f.split('_')[-1],len(q),'cadence s',round(np.median(np.diff(q))*86400),'scatter',round(np.median(abs(np.diff(y)))*1e6))
    a[0].set_title(f'{t} P={r.P:.4f} x={r.x:.0f}s e={r.e:.4f} rs={r.r:.2f}'); a[2].axvline(0,c='k',lw=.5); a[2].axvline(r.x/3600,c='r',lw=.5); a[2].axvline(-r.x/3600,c='b',lw=.5)
plt.tight_layout(); plt.savefig('four.png',dpi=65)
J=json.load(open('lcf_trip.json')); [print(t,J[str(t)]) for t in L]
