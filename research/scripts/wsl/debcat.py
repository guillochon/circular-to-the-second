import numpy as np, pandas as pd
L=open('cat/debs_wb.dat').read().splitlines()
cols=L[0].lstrip('# ').split(); R=[l.split() for l in L[1:] if l.strip()]
D=pd.DataFrame([r for r in R if len(r)==len(cols)],columns=cols)
for c in cols[3:]: D[c]=D[c].astype(float)
G,Ms,c,Rs=6.674e-8,1.989e33,2.998e10,6.957e10
D['m1']=10**D.logM1;D['m2']=10**D.logM2;D['r1']=10**D.logR1;D['r2']=10**D.logR2
a=(G*(D.m1+D.m2)*Ms*(D.Pday*86400)**2/4/np.pi**2)**(1/3);D['a']=a/Rs
D['q']=D.m2/D.m1;D['dt']=2*a/c*(1-D.q)/(1+D.q)
eq=np.hypot(D.logM1e,D.logM2e)*2.3026
D['dte']=2*a/c*2*D.q/(1+D.q)**2*eq
D['rsum']=(D.r1+D.r2)/D.a
if __name__=='__main__':
    print(len(R),len(D),'maxP',D.Pday.max())
    for lo in (3,5,10,20,30): print(lo,(abs(D.dt)>lo).sum())
    x=D[(abs(D.dt)>8)&(D.rsum<0.45)&(D.r1<12)].sort_values('Pday')
    pd.set_option('display.width',200,'display.max_rows',300)
    print(len(x));print(x[['System','SpT1','SpT2','Pday','Vmag','m1','m2','q','rsum','dt','dte']].round(3).to_string())
