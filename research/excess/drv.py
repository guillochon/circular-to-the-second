from qfit import *
import json
s=T.share.values; r=T.Lrs.astype(float).values; k=(s<=.2)&(r<.4); 
def per(a,nf=.14): i=np.argmin(abs(AG-a)); return np.log((1-nf)*A[:,i]+nf*fr)
D=per(4)-per(1); ev=json.load(open('etv.json')); Q=[]
for i,t in enumerate(T.itertuples()):
    z=np.array(ev[str(int(t.TIC))]); 
    if len(z)<6: Q.append((0,np.nan,np.nan,'')); continue
    P=t.P; ph=((z[:,1]-z[0,1])/P); 
    # split the two kinds of eclipse by phase, per-sector offset (sec-pri-P/2) up to a common constant/sign, linear ephemeris per sector from eclipse numbers
    kk=np.round(ph*2).astype(int); out=[]
    for q in np.unique(z[:,0]):
        m=z[:,0]==q; X=np.stack([np.ones(m.sum()),kk[m]-kk[m].mean(),kk[m]%2],1); 
        if m.sum()<5 or len(set(kk[m]%2))<2: continue
        w=1/z[m,2]; cov=np.linalg.pinv((X*w[:,None]).T@(X*w[:,None])); b=cov@((X*w[:,None]).T@(z[m,1]*w)); res=(z[m,1]-X@b)*w; f=max(1,res.std()*np.sqrt(m.sum()/max(1,m.sum()-3))); out.append((q,b[2]*86400,cov[2,2]**.5*86400*f))
    if not out: Q.append((0,np.nan,np.nan,'')); continue
    o_=np.array(out); 
    # odd/even labels can flip sign between sectors? same reference count -> consistent when the period is good; use |.| when it flips
    v,e=o_[:,1],o_[:,2]; v=np.where(np.abs(v)<.2*P*86400,v,np.nan); g_ok=np.isfinite(v); v,e=v[g_ok],e[g_ok]
    if len(v)==0: Q.append((0,np.nan,np.nan,'')); continue
    m0=np.sum(v/e**2)/np.sum(1/e**2); c2=np.sum(((v-m0)/e)**2); Q.append((len(v),np.sqrt(max(0,np.mean((v-m0)**2-e**2))),c2/max(1,len(v)-1),' '.join('%.0f±%.0f'%(a,b) for a,b in zip(v[:9],e[:9]))))
T['nsx'],T['xscat'],T['xchi'],T['xs']=zip(*Q); T['D']=D; T['ratio']=T.e/T.f1
if __name__=='__main__':
    pd.set_option('display.width',260,'display.max_colwidth',90); u=T[k]; print('sum D',u.D.sum().round(1),'from ratio>10:',u.D[u.ratio>10].sum().round(1)); print(u.reindex(u.D.abs().sort_values(ascending=False).index)[['TIC','P','share','Lrs','q','m1','MG','e3','x','xe','e','f1','ratio','D','nsx','xscat','xchi','xs']].head(16).round(5).to_string(index=False))
    # leave-k-out
    I=np.where(k)[0]; Oo=I[np.argsort(-D[I])]
    for j in range(0,7): kk=k.copy(); kk[Oo[:j]]=False; f=fit(kk,Bb,[0]); print('drop top',j,f['alpha'],'cost of 1:',f['cost_of_1'],'dl_none',f['dl_none'])
    print('scatter between sectors, stars with >=3 sectors: hot(m1>1.35) vs cool median s:',T.xscat[(T.nsx>=3)&(T.m1>1.35)].median().round(1),T.xscat[(T.nsx>=3)&(T.m1<=1.35)].median().round(1))
    for nm,kk in(('<=20% hot',(s<=.2)&(T.m1.values>1.35)),('<=20% cool',(s<=.2)&(T.m1.values<=1.35)),('sep hot',k&(T.m1.values>1.35)),('sep cool',k&(T.m1.values<=1.35)),('>20% hot',(s>.2)&(T.m1.values>1.35)),('>20% cool',(s>.2)&(T.m1.values<=1.35))): f=fit(kk,Bb,[0]); print(nm,kk.sum(),f['alpha'],'cost1',f['cost_of_1'],'dl',f['dl_none'])
