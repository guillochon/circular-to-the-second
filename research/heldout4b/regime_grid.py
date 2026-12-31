"""Data for the regime map: forced e of a reference triple over (P, P3), and every measured triple in the two numbers that set it.
x = g1/gx (precession from the third star over tides, rotation and GR); y = e_f (1 + gx/g1) = forced e if the third star alone set the precession; e_f = y x/(1+x)."""
import sys,os,numpy as np,pandas as pd; sys.path[:0]=['../trip','..']; import pred6 as p6,iso,k2
R='../../paper/data/'
P=np.geomspace(1,10,91); P3=np.geomspace(10,2e4,161); PP,Q3=np.meshgrid(P,P3); M1,M3=1.3,.8
def ref(q,e3,m3=M3,m1=M1):
    age=.5*min(float(iso.star(m1,1e8)[3]),1.38e10); lr1,_,k1,_=iso.star(m1,age); lr2,_,kk,_=iso.star(m1*q,age); a=4.2083*(m1*(1+q)*PP**2)**(1/3); f,s=p6.forced(PP,m1,m1*q,10**float(lr1)/a,10**float(lr2)/a,10**float(k1),10**float(kk),m3,Q3,e3); return f,s
out=dict(P=P,P3=P3)
for n,(q,e) in dict(ref=(.75,.4),q95=(.95,.4),q50=(.5,.4),e10=(.75,.1),e70=(.75,.7)).items(): out[n],s=ref(q,e); out['share' if n=='ref' else 's_'+n]=s
np.savez_compressed(R+'regime_grid.npz',**{k:v for k,v in out.items() if k[:2]!='s_'})
for n in('ref','q95','q50','e10','e70'): print(n,'largest P3 (d) with e_f above 2.1e-5, 1e-4, 1e-3 at P=2,3,5,8 d:',[[int(P3[out[n][:,abs(P-p).argmin()]>c].max()) if (out[n][:,abs(P-p).argmin()]>c).any() else 0 for c in(2.1e-5,1e-4,1e-3)] for p in(2,3,5,8)])
T=pd.read_pickle('T6_main.pkl'); d=pd.DataFrame(dict(sys='TIC '+T.TIC.astype(str),P=T.P,P3=T.P3,x=T.share/(1-T.share),ef=T.ef,det=T.det,ecw=T.e,ee=T.ee,sample='DR4 triples'))
A=pd.read_csv('../ast/pred20.csv'); B=pd.read_csv('../ast/all_timed.csv').drop_duplicates('sys').set_index('sys'); o=[]
for r in A.itertuples():
    gx=k2.gx(r.P,r.m1,r.m2,B.rsum[r.sys]); old=k2.ps.prec(r.P,r.m1,r.m2,B.rsum[r.sys]); M=r.m1+r.m2; f=1-r.e3**2; al=((r.P/r.P3)**2*M/(M+r.m3))**(1/3); g1=.75*r.m3/M*al**3*f**-1.5; g3=.75*r.P/r.P3*r.m1*r.m2/M**2*al**2/f**2; o.append((r.sys,r.P,r.P3,g1/gx,r.ef*1e-5*abs(g1-g3+old)/abs(g1-g3+gx),bool(r.d),abs(r.ec)*1e-5,r.ee*1e-5,'first 20'))
d=pd.concat([d,pd.DataFrame(o,columns=d.columns)]); d['y']=d.ef*(1+1/d.x); d.to_csv(R+'regime_points.csv',index=False)
for lo,hi in((0,2.1e-5),(2.1e-5,1e-4),(1e-4,1e-3),(1e-3,1)): k=(d.ef>=lo)&(d.ef<hi); print('forced e %.1e-%.1e: detected %d of %d'%(lo,hi,d.det[k].sum(),k.sum()),'| e cos w < .01 only: %d'%((d.det&(d.ecw<.01))[k].sum()))
print(d[['x','y','ef']].describe(percentiles=[.02,.98]).to_string())
