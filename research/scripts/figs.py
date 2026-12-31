import numpy as np,pandas as pd,json,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from debcat import D
T=pd.read_csv('tabD_sap.csv'); U=T[~T.amb&(T.xe<5)&(abs(T.x)<150)]; K=pd.read_csv('resK.csv'); K=K[(K.e<=.02)&(K.xe<5)&(abs(K.x)<170)]
fig,ax=plt.subplots(1,2,figsize=(11,4.6)); a=ax[0]
a.plot([-6,45],[-6,45],'k-',lw=1,label='light travel, no eccentricity'); a.axhline(0,color='.7',lw=.8)
a.errorbar(U.p,U.x,U.xe,fmt='o',ms=5,color='#1f77b4',label='TESS, this work (error < 5 s)'); a.errorbar(K.p,K.x,K.xe,fmt='s',ms=5,mfc='w',color='#d95f02',label='Kepler, published times (error < 5 s)')
for n,dx,dy in (('YZ Cas',6,-14),('V4089 Sgr',-22,-24),('TV Nor',5,5)):
    r=U[U.sys==n].iloc[0]; a.annotate(n,(r.p,r.x),(dx,dy),textcoords='offset points',fontsize=8)
a.set(xlabel='Predicted secondary-eclipse delay (s)',ylabel='Measured delay from half a period (s)',xlim=(-6,36),ylim=(-35,62)); a.legend(fontsize=8,loc='lower right')
b=ax[1]; V=T[~T.amb&(T.xe<5)]; b.errorbar(V.P,np.maximum(abs(V.ec),1e-7),V.ece,fmt='o',ms=5,color='#1f77b4'); b.set(yscale='log',ylim=(1e-7,.1),xlabel='Orbital period (days)',ylabel='|e cos ω| after subtracting light travel'); b.axhspan(1e-7,2e-5,color='.9',zorder=0)
b.set_yscale('symlog',linthresh=2e-5); b.set_ylim(0,.1)
plt.tight_layout(); plt.savefig('fig.png',dpi=150)
R=json.load(open('resD_sap.json')); S=D[(abs(D['dt'])>10)&(D.Vmag<14)&(D.Pday<30)&(D.logg1>3)&(D.logg2>3)].sort_values('dt',key=abs,ascending=False); F=json.load(open('files.json')); I=json.load(open('ids.json'))
for _,r in S.iterrows():
    n=r.System.replace('_',' '); m=R.get(n,[None])[0]; print(f"{n:32s} P={r.Pday:7.3f} V={r.Vmag:5.2f} q={r.q:.2f} rs={r.rsum:.2f} pred={r['dt']:6.1f} files={len(F.get(n,{})):3d} "+(f"x={m['x']:.1f}+-{m['xe']:.1f} d={m['d1']:.3f},{m['d2']:.4f}" if m else '-'))
