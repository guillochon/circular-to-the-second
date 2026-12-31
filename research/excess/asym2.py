"""Lopsided surface brightness: a dipole I=1+g sin(longitude) gives an out-of-eclipse sin term s1=(2/3)g*(light share) and moves the light centre of the disc by gR/4, i.e. an eclipse delay (3/8)(s1/share)(R/v). Calibrate the factor on the data outside the forced-e model, then refit."""
import qfit as Q,numpy as np,sys,pandas as pd; from scipy.stats import spearmanr
T=Q.T; Z5=pd.read_pickle('T5.pkl'); T['s1']=Z5.s1.values; r=T.Lrs.astype(float).fillna(T.rs).values; s=T.share.values; s1=np.nan_to_num(T.s1.values)
d=.375*np.abs(s1)/.5*(r/2)*T.P.values*86400/2/np.pi; T['dip']=d; x=T.x.values.astype(float); k=(s<.2)&(r>.4)&(np.abs(x)<800)
print('dipole delay (s) close pairs: percentiles',np.percentile(d[k],[16,50,84,95]).round(1),'| rank corr |x| vs delay',[round(float(v),4) for v in spearmanr(np.abs(x[k]),d[k])],'signed',[round(float(v),4) for v in spearmanr(x[k],np.sign(s1[k])*d[k])])
ks=(s<.2)&(r<=.4)&(np.abs(x)<800); print('separated: delay percentiles',np.percentile(d[ks],[16,50,84,95]).round(1),'corr',[round(float(v),3) for v in spearmanr(np.abs(x[ks]),d[ks])])
# partial: control for rsum and period inside the close group
from scipy.stats import rankdata
R=np.column_stack([rankdata(v[k]) for v in(r,T.P.values,T.MG.values,T.xe.values)]+[np.ones(k.sum())]); re=lambda v:(lambda z:z-R@np.linalg.lstsq(R,z,rcond=None)[0])(rankdata(v)); print('partial corr, controlling size, period, brightness, error: |x| vs |s1| %.2f p=%.4f'%(lambda a:(a[0],a[1]))(spearmanr(re(np.abs(x[k])),re(np.abs(s1[k])))))
SE0=Q.SE.copy(); c=Q.c
for kap in(0,1,2,4):
    Q.SE=np.hypot(SE0,kap*d*c); Q.A=Q.lik(Q.LA,Q.FA); Q.Bb=Q.lik(Q.LB,Q.FB); out=[]
    for nm,kk in(('<=20%',s<=.2),('<3%',s<=.03),('<=20% close',(s<=.2)&(r>=.4)),('<=20% sep',(s<=.2)&(r<.4)),('3-20%',(s>.03)&(s<=.2)),('>20%',s>.2),('all',s>-1)):
        a=Q.fit(kk,Q.Bb,[0]); out.append('%s: %s lnL %.1f cost1 %.1f'%(nm,a['alpha'],a['lnL'],a['cost_of_1']))
    print('extra error = %d x dipole delay |'%kap,' | '.join(out))
np.save('dip.npy',d)
u=T[(s<.2)&(((T.e-T['lt'])>3*np.hypot(T.ee,T.slt)))&(np.abs(x)<800)]; print(u.assign(sg=np.sign(u.s1))[['TIC','share','x','dip','sg']].round(2).to_string(index=False))
