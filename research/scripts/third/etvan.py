"""eclipse timing variations: common shift of both eclipses per sector from one linear ephemeris (light travel around a third star)"""
import json,numpy as np,pandas as pd
R=json.load(open('etv.json')); A=pd.read_csv('pop124.csv'); A['sys']=[s if not str(s).isdigit() else 'TIC '+str(s) for s in A.sys]; A=A.set_index('sys'); o=[]
for n,r in R.items():
    if not isinstance(r,dict) or n not in A.index: continue
    E=np.array(r['ep']); S=sorted(set(E[E[:,4]==0][:,0])&set(E[E[:,4]==1][:,0])); 
    t=[];v=[];e=[]
    for s in S:
        a=E[(E[:,0]==s)&(E[:,4]==0)][0]; b=E[(E[:,0]==s)&(E[:,4]==1)][0]; t.append((a[1]+b[1])/2); v.append((a[2]+b[2])/2); e.append(max(np.hypot(a[3],b[3])/2,.7))
    t,v,e=map(np.array,(t,v,e)); a=A.loc[n]; row=dict(sys=n,P=a.P,ec=a.ec,ee=a.ee,ns=len(t),span=np.ptp(t)/365.25 if len(t) else 0)
    if len(t)>=3:
        c=np.polyfit(t-t.mean(),v,1,w=1/e); q=v-np.polyval(c,t-t.mean()); row.update(chi=np.sum((q/e)**2)/(len(t)-2),rms=q.std()*np.sqrt(len(t)/(len(t)-2)),amp=np.ptp(q)/2,err=np.median(e))
    o.append(row)
T=pd.DataFrame(o); T.to_csv('third/etv.csv',index=False)
T['big']=T.ec.abs()>np.maximum(2.7e-5,3*T.ee); T['var']=(T.chi>9)&(T.amp>5)
print(len(T),'>=3 sectors',T.chi.notna().sum(),'median span',T.span[T.chi.notna()].median().round(1)); print(pd.crosstab(T.big[T.chi.notna()],T['var'][T.chi.notna()]))
print(T[T['var']].sort_values('amp',ascending=False).round(6).to_string())
print('mid-range stars'); print(T[T.big&(T.ec.abs()<6e-3)].round(6).to_string())
