import sys; sys.path[:0]=['.','../four']; a=sys.argv; sys.argv=['x','9']
import io,contextlib,numpy as np,pandas as pd,psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
import predict as pr; ps=pr.ps; kf=float(a[1]); o=ps.ef; ps.ef=lambda P,m1,m2,rs,m3,P3,e3:o(P,m1,m2,rs,m3,P3,e3,kf)
import an4; from ftest import *
with contextlib.redirect_stdout(io.StringIO()): T,Z=an4.build()
s=pd.read_pickle('../four/T.pkl').share.values; R=[]
for nm,k in (('all',s>-1),('third>20%',s>.2),('3-20%',(s>.03)&(s<=.2)),('<3%',s<=.03)):
    u=T[k]; r=test(u.e.values,u.ee.values,Z[k],u['lt'].values,u.slt.values,u.P.values,np.random.default_rng(1),1); i1=np.argmin(abs(AG-1)); R.append('%s: dlnL(a=1) %.1f max %.1f alpha %.2f (%.2f-%.2f)'%(nm,r['prof'][i1],r['stat'],r['med'],r['lo'],r['hi']))
print('kf',kf,' | '.join(R))
