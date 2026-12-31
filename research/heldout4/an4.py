import sys,json,numpy as np,pandas as pd,psutil; psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
from predict import draws; from ftest import *
def build():
    H=pd.read_csv('sample4.csv',dtype={'src':str}); R=json.load(open('res4.json')); g=np.random.default_rng(1); o=[];Z=[];Q=[];C=dict(total=len(H))
    for r in H.itertuples():
        m,s=R[str(r.TIC)]; why='ok'
        if not m: why='not measured'
        elif min(m['d1'],m['d2'])<.001: why='shallow'
        elif abs(m['P']/r.P-1)>.01: why='period'
        elif m['xe']>30: why='error>30s'
        C[why]=C.get(why,0)+1
        if why!='ok': continue
        J=min(m['d2']/m['d1'],1); rs=min(max(np.sin(np.pi*min(r.w,.2)) if np.isfinite(r.w) else .25,.08),.5)
        v,p,m3=draws(dict(P=r.P,MG=r.MG,L=-np.log(J),rsum=rs,P3=r.P3,dP3=r.dP3,e3=r.e3,de3=r.de3,a0=r.a0,plx=r.plx,w=r.om,dw=r.dom,q=r.q,sq=r.sq),1000,g); c=np.pi/2/r.P/86400
        Z.append(abs(v)); o.append(dict(TIC=r.TIC,src=r.src,P=r.P,P3=r.P3,e3=r.e3,i3=r.i3,sig=r.sig,cats=r.cats,Tmag=r.Tmag,dr=J,d1=m['d1'],d2=m['d2'],x=m['x'],xe=m['xe'],ns=m['ns'],e=abs(m['x'])*c,ee=m['xe']*c,f16=np.percentile(abs(v),16),f50=np.median(abs(v)),f84=np.percentile(abs(v),84),lt=np.median(p)*c,slt=p.std()*c,m3=m3,MG=r.MG))
    T=pd.DataFrame(o); print(C); return T,np.array(Z)
def go(nm,T,Z,k=None,np_=2000):
    k=np.ones(len(T),bool) if k is None else np.asarray(k); u=T[k]; r=test(u.e.values,u.ee.values,Z[k],u['lt'].values,u.slt.values,u.P.values,np.random.default_rng(1),np_)
    print(f"{nm}: N={r['n']} dlnL={r['stat']:.1f} p={r['p']:.4f} alpha={r['alpha']:.2f} 95%={r['lo']:.2f}-{r['hi']:.2f} circular share={r['f']:.2f} Spearman={u[['e','f50']].corr('spearman').iloc[0,1]:.2f}",flush=True); return r
def low(T,Z):
    g=np.random.default_rng(2); q=[]
    for i,r in enumerate(T.itertuples()): m=abs(Z[i]+g.choice([1,-1],Z.shape[1])*(r.lt+r.slt*g.normal(size=Z.shape[1]))+g.normal(size=Z.shape[1])*r.ee); q.append(np.mean(m<=r.e))
    return np.array(q)
if __name__=='__main__':
    T,Z=build(); T['cdf']=low(T,Z); T.to_csv('tab4.csv',index=False); np.save('Z4.npy',Z)
    go('PRIMARY',T,Z); s=T[T.f16>5*T.ee]; print('strong predictions',len(s),'below 2.5%:',(s.cdf<.025).sum(),'below 16%:',(s.cdf<.16).sum(),'above 97.5%:',(s.cdf>.975).sum()); print(s.sort_values('f50',ascending=False)[['TIC','P','P3','e3','i3','cats','dr','d1','d2','x','xe','ns','e','f16','f50','f84','cdf']].round(5).head(70).to_string())
