import json,sys,numpy as np,pandas as pd
from debcat import D
from gridstat import run
KEY=sys.argv[1] if len(sys.argv)>1 else 'sap'
def table(KEY):
    R=json.load(open(f'resD_{KEY}.json')); o=[]
    for _,r in D.iterrows():
        n=r.System.replace('_',' ')
        if n not in R or not R[n][0] or r.Vmag>=13: continue
        m=R[n][0]; dT=r.logT1-r.logT2 if min(r.logT1,r.logT2)>0 else np.nan; p=r['dt']; pe=r.dte
        if np.isfinite(dT) and dT<0: p=-p
        if m['d2']>m['d1']: m['x']=-m['x']; m['d1'],m['d2']=m['d2'],m['d1']; m['n1'],m['n2']=m['n2'],m['n1']
        amb=(not np.isfinite(dT)) or (abs(dT)<.005 and abs(p)>3)
        o.append(dict(sys=n,P=m['P'],V=r.Vmag,q=r.q,rsum=r.rsum,m1=r.m1,m2=r.m2,dT=dT,p=p,pe=pe,x=m['x'],xe=m['xe'],fe=m['fe'],ns=m['ns'],n1=m['n1'],n2=m['n2'],d1=m['d1'],d2=m['d2'],amb=amb))
    T=pd.DataFrame(o); T['ec']=(T.x-T.p)*np.pi/2/T.P/86400; T['ece']=T.xe*np.pi/2/T.P/86400; return T
if __name__=='__main__':
    T=table(KEY); T.to_csv(f'tabD_{KEY}.csv',index=False); pd.set_option('display.width',230,'display.max_rows',300)
    print(len(T),'ambiguous',T.amb.sum(),'d2>d1',(T.d2>T.d1).sum()); U=T[~T.amb]
    print(U[(abs(U.x)<.02*U.P*86400)&(abs(U.p)>4)].sort_values('p').round(5).drop(columns=['amb','fe','m1','m2','n1','n2']).to_string())
    for n,u in (('D all',U),('D xe<5',U[U.xe<5])): 
        run(n,u.x,u.xe,u.P,u.p,u.pe,np_=200,nb=1000)
        c=u[abs(u.p)<3]; k=c[abs(c.x)<.02*c.P*86400]; print(' controls',len(c),'near-circ',len(k),'median x',np.median(k.x).round(2),'MAD sd',(1.4826*np.median(abs(k.x-k.x.median()))).round(2),'|ecosw|<1e-4:',(abs(k.ec)<1e-4).sum())
