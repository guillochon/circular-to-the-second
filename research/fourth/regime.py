import sys,os; sys.path.insert(0,'.')
from an4 import *; import predict as pr; ps=pr.ps
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): T,Z=build()
H=pd.read_csv('sample4.csv',dtype={'src':str}).set_index('TIC'); T['rs']=[min(max(np.sin(np.pi*min(H.loc[t,'w'],.2)) if np.isfinite(H.loc[t,'w']) else .25,.08),.5) for t in T.TIC]
m1=pr.mass(T.MG+.6); z=10**np.clip(pr.cA+pr.cB*np.log10(np.maximum(-np.log(T.dr),.003)),-4,np.log10(.6)); q=(1-z)/(1+z); m2=m1*q; M=m1+m2
al=((T.P/T.P3)**2*M/(M+T.m3))**(1/3); f=1-T.e3**2; g1=.75*T.m3/M*al**3*f**-1.5; gx=ps.prec(T.P,m1,m2,T.rs); T['share']=g1/(g1+gx); T['sat']=1.25*(m1-m2)/M*al*T.e3/f; T['m1']=m1;T['q']=q;T['g1']=g1;T['gx']=gx
T.to_pickle('../four/T.pkl'); np.save('../four/Z.npy',Z)
print('share of precession from third star, percentiles',np.percentile(T.share,[5,16,50,84,95]).round(4)); D=T[(abs(T.e)>3*T.ee)&(T.f50>1e-5)]; print('among detected with f50>1e-5: ',np.percentile(D.share,[5,16,50,84,95]).round(3),len(D))
print('detected above even the saturated maximum:',(D.e>D.sat).sum(),'of',len(D),' median e/sat %.2f, median e/f50 %.1f'%((D.e/D.sat).median(),(D.e/D.f50).median()))
if __name__=='__main__':
    k=int(sys.argv[1]); s=T.share; C=[('third star >20% of precession',s>.2),('3-20%',(s>.03)&(s<=.2)),('<3%',s<=.03),('m3-insens. & f50>1e-5',(s>.2)&(T.f50>1e-5)),('f50>1e-5',T.f50>1e-5),('f50>1e-5, share<=.2',(T.f50>1e-5)&(s<=.2))]
    go(C[k][0],T,Z,C[k][1],100)
