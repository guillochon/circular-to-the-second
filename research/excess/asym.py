import numpy as np,pandas as pd; from scipy.stats import spearmanr
T=pd.read_pickle('T5.pkl'); r=T.Lrs.astype(float).fillna(T.rs); s=T.share; f0=86400/np.pi/299792.458; K=T.P*f0*212.9*T.P**(-1/3)*(T.m1*(1+T.q))**(1/3)
T['det']=(T.e-T['lt'])>3*np.hypot(T.ee,T.slt); sm=T.x.abs()<800; g={'low share close':(s<.2)&(r>.4)&sm,'low share sep':(s<.2)&(r<=.4)&sm,'>20%':(s>.2)&sm}
print('median |sin| terms: close',T.s1.abs()[g['low share close']].median(),'sep',T.s1.abs()[g['low share sep']].median())
for n,k in g.items(): u=T[k]; print(n,len(u),'x vs s1',[round(float(v),3) for v in spearmanr(u.x,u.s1)],'x vs s2',[round(float(v),3) for v in spearmanr(u.x,u.s2)],'|x| vs |s1|',[round(float(v),3) for v in spearmanr(u.x.abs(),u.s1.abs())])
u=T[T.det&(s<.2)].sort_values('share'); print((u[['TIC','P','share','x','xe']].astype(float).round(2)).assign(LTmax=(u.x/K).round(2),r=r[u.index].round(2),s1ppm=(u.s1*1e6).round(0),s2ppm=(u.s2*1e6).round(0),c1ppm=(u.c1*1e6).round(0),c2ppm=(u.c2*1e6).round(0),depth=None).to_string(index=False))
