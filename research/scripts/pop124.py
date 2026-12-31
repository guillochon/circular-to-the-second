"""Width of the circular group with the 23 stars of held-out test 2 added, activity model for the scatter, and what drives the activity link."""
import re,glob,json
from scat import *
import act
from actperm import mx
if __name__=='__main__':
    T2=pd.read_csv('chen/tab2.csv'); T2=T2[~T2.amb&(T2.e<10)].copy(); T2['samp']='C'; T2['sys']='TIC '+T2.TIC.astype(str); S=pd.read_csv('chen/sample2.csv').set_index('TIC'); T2['rsum']=S.wid.loc[T2.TIC].values
    act.RH.update(json.load(open('chen/res.json'))); act.RD.update({'TIC %s'%k:v for k,v in json.load(open('chen/res.json')).items()}); act.ids.update({'TIC %d'%t:[0,0,t] for t in T2.TIC})
    R=dict(act.job((r.sys,'C',r.P,r.rsum)) for r in T2.itertuples()); T2['act']=[np.hypot(R[s][0],R[s][1]) if R[s] else np.nan for s in T2.sys]; T2['a']=T2.act/1000; T2['ee']=np.hypot(T2.e,T2.pe)*np.pi/2/T2.P/86400
    B=pd.concat([A,T2[['samp','sys','P','q','m1','m2','rsum','p','pe','x','e','ec','ee','act','a','xe']]],ignore_index=True); B.to_csv('pop124.csv',index=False); print(len(B),'missing act',B.act.isna().sum()); B['a']=B.a.fillna(B.a.median())
    c=B[B.samp=='C']; J=[('all 124',B,'',.15),('124, jitter~activity',B,'act',.15),('Chen only',c,'',.15),('held-out 1+2',B[B.samp!='D'],'',.15),('124 quiet half',B[B.act<=B.act.median()],'',.15),('124 raw noj k=1',B,'raw noj',0)]
    with Pool(6) as p:
        for r in p.imap(go,J): print(r,flush=True)
    b0=mx(A,'');g0=mx(A,'act'); print('activity gain, all 101: %.1f'%(g0-b0)); z=A[(abs(A.ec)<3e-4)&(A.act>2000)].sort_values('act'); print(z[['sys','P','act','p','x','e']].round(1).to_string())
    for s in A.sort_values('act').sys.values[-14:]:
        d=A[A.sys!=s]; print('  gain without',s,'%.1f'%(mx(d,'act')-mx(d,'')))
