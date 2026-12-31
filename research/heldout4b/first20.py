"""First 20 triples: precession with track radii and apsidal constants (k2.gx) instead of mass-only values"""
import sys,numpy as np,pandas as pd; sys.path[:0]=['../trip','..']; import k2; ps=k2.ps
A=pd.read_csv('../ast/pred20.csv').set_index('sys'); B=pd.read_csv('../ast/all_timed.csv').drop_duplicates('sys').set_index('sys'); rows=[]
for s,r in A.sort_values('pc',ascending=False).iterrows():
    b=B.loc[s]; old=ps.prec(r.P,r.m1,r.m2,b.rsum); new=k2.gx(r.P,r.m1,r.m2,b.rsum); M=r.m1+r.m2; f=1-r.e3**2; al=((r.P/r.P3)**2*M/(M+r.m3))**(1/3); g1=.75*r.m3/M*al**3*f**-1.5; g3=.75*r.P/r.P3*r.m1*r.m2/M**2*al**2/f**2; k=abs(g1-g3+old)/abs(g1-g3+new); rows.append((s,k*r.lo,k*r.pc,k*r.hi)); print('%-34s P=%.2f q=%.4f+-%.4f share old %.2f new %.2f factor %.2f pred %.1f (%.1f-%.1f) -> %.1f (%.1f-%.1f) meas %.0f+-%.0f'%(s,r.P,min(r.q,1/r.q),r.sq,g1/(g1+old),g1/(g1+new),k,r.pc,r.lo,r.hi,k*r.pc,k*r.lo,k*r.hi,r.ec,r.ee))
pd.DataFrame(rows,columns='sys lo pc hi'.split()).to_csv('first20_new.csv',index=False)
