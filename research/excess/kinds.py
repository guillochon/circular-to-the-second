import qfit as Q,numpy as np,pandas as pd; from scipy.stats import fisher_exact,mannwhitneyu as mw
T=pd.read_pickle('T7.pkl'); r=T.r.values; s=T.share.values; mt=T.mt.values; Q.SE=np.hypot(Q.SE,2*np.load('dip.npy')*Q.c); Q.A=Q.lik(Q.LA,Q.FA); Q.Bb=Q.lik(Q.LB,Q.FB); big=(T.e>5e-3).values; small=(T.det&~big&((T.e-T.lt_)>2.5*T.f)).values; sep=r<.4
for n,k in (('all pairs',s>-1),('separated',sep),('share>20%',s>.2)):
    for c in(20,30,39): a=[[(k&big&(mt>c)).sum(),(k&big&(mt<=c)).sum()],[(k&~big&(mt>c)).sum(),(k&~big&(mt<=c)).sum()]]; print(n,'tilt >%d: large e %d/%d, others %d/%d, p=%.4f'%(c,a[0][0],sum(a[0]),a[1][0],sum(a[1]),fisher_exact(a,alternative='greater')[1]))
print('large-e:',T[big][['TIC','P','P3','share','r','i3','mt','e']].astype(float).round(3).to_string(index=False))
for n,k in(('separated',sep),('separated share<20%',sep&(s<=.2))): a=[[(k&small&(mt<=c)).sum() for c in(6,)][0],(k&small&(mt>6)).sum()],[(k&~small&~big&(mt<=6)).sum(),(k&~small&~big&(mt>6)).sum()]; print(n,'small excess within 6 deg of edge-on %d/%d; rest %d/%d; p=%.4f'%(a[0][0],sum(a[0]),a[1][0],sum(a[1]),fisher_exact(a,alternative='greater')[1]))
print('scale, large e left out:')
for n,k in(('share<=20% sep, tilt limit<=10',(s<=.2)&sep&(mt<=10)),('share<=20% sep, >10',(s<=.2)&sep&(mt>10)),('share>20%, <=10',(s>.2)&(mt<=10)),('share>20%, >10',(s>.2)&(mt>10)),('all <=10',mt<=10),('all >10',mt>10),('all >30',mt>30)):
    k=k&~big; f=Q.fit(k,Q.Bb,[0]); f2=Q.fit(k,Q.Bb,[1]); print('  %-32s N=%d'%(n,k.sum()),f['alpha'],'gain %.1f cost1 %.1f'%(f['dl_none'],f['cost_of_1']),'| any mass ratio:',f2['alpha'],'cost1 %.1f'%f2['cost_of_1'])
# timing precision allows what extra companion? residual scatter of outliers after the known orbit
W=pd.read_csv('wfit.csv'); print(W[W.sys.isin(['TIC %d'%t for t in(427240420,170740143,116417661,141122198)])][['sys','ns','chib','dof','Afit','eA']].round(1).to_string(index=False))
