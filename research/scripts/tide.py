import numpy as np,pandas as pd
from debcat import D
A=pd.read_csv('pop.csv'); D=D.copy(); D['sys']=D.System.str.replace('_',' '); D=D.drop_duplicates('sys').set_index('sys')
G,Ms,Rs,Ls,yr=6.674e-8,1.989e33,6.957e10,3.828e33,3.156e7
def rate_star(m,r,T,q,aR):   # 1/t_circ from tides in this star; q=m_other/m, aR=a/r
    if m>1.3:  # radiative envelope, Zahn 1977, E2 of Hurley+2002
        return 10.5*np.sqrt(G*m*Ms/(r*Rs)**3)*q*(1+q)**(11/6)*1.592e-9*m**2.84*aR**-10.5
    L=r*r*(T/5772)**4*Ls; me=.35*((1.25-m)/.9)**2 if m>.35 else m; me=max(me,1e-3)*Ms; ren=.3*r*Rs   # Hurley+2002 eq 30-33 (envelope mass, depth assumed 0.3R)
    tc=(me*ren*(r*Rs-ren/2)/3/L)**(1/3)   # s
    return 10.5*(2/21)*(me/(m*Ms))/tc*q*(1+q)*aR**-8
o=[]
for r in A[A.samp=='D'].itertuples():
    if r.sys not in D.index: continue
    d=D.loc[r.sys]; T1=10**d.logT1 if d.logT1>0 else 5772*d.m1**.6; T2=10**d.logT2 if d.logT2>0 else 5772*d.m2**.6
    R=rate_star(d.m1,d.r1,T1,d.q,d.a/d.r1)+rate_star(d.m2,d.r2,T2,1/d.q,d.a/d.r2); tc=1/R/yr
    # crude age ceiling: main-sequence lifetime of primary
    tms=min(1e10*d.m1**-2.5,1e10); o.append((r.sys,r.P,d.m1,d.m2,d.r1/d.a,d.rsum,tc,tms,tms/tc,r.ec,r.ee,max(d.m1,d.m2)<1.3))
O=pd.DataFrame(o,columns='sys P m1 m2 r1a rsum tcirc tms nfold ec ee cool'.split()); O['ecc']=(abs(O.ec)>4*O.ee)&(abs(O.ec)>1e-4); O.to_csv('tide.csv',index=False)
f=lambda u:f'{u.ecc.sum()}/{len(u)} eccentric'
for nm,c in (('P',[1,2,3,5,8,15]),('rsum',[0,.1,.15,.2,.25,.3,.45]),('nfold',[0,.01,.1,1,10,100,1e9])): print(nm,[(c[i],c[i+1],f(O[(O[nm]>=c[i])&(O[nm]<c[i+1])])) for i in range(len(c)-1)])
print('hot',f(O[~O.cool]),'cool',f(O[O.cool])); c=O[~O.ecc]
print('circular but nfold<1:',(c.nfold<1).sum(),'of',len(c)); print(c[c.nfold<3].sort_values('nfold').head(25).round(6).to_string()); print('eccentric but nfold>3'); print(O[O.ecc&(O.nfold>3)].round(6).to_string())
from scipy.stats import spearmanr,mannwhitneyu
for k in ('P','rsum','nfold','m1'): print(k,'KS/MW p circ vs ecc',mannwhitneyu(O[O.ecc][k],c[k]).pvalue)
B=A.copy(); s=abs(B.ec)>4*B.ee; print('significant |ecosw| per dex, all',np.histogram(np.log10(abs(B[s].ec)),[-5,-4.5,-4,-3.5,-3,-2.5,-2,-1.5,-1,0])); print('sensitive N(4ee<1e-4)',(4*B.ee<1e-4).sum()); print(B[s&(abs(B.ec)<3e-3)][['sys','P','p','x','e','ec','ee']].round(6).to_string())
