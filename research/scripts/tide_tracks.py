"""Tides from evolutionary tracks (Claret 2004, 2006, 2007): each binary dated by its own radii, e-folds integrated from ZAMS to that age."""
import numpy as np,pandas as pd,psutil,io,sys
from multiprocessing import Pool
from debcat import D
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); G,Ms,Rs,Ls,yr=6.674e-8,1.989e33,6.957e10,3.828e33,3.156e7
def rd(f):
    L=[l for l in open(f,encoding='utf8') if l[0]!='#' and l.strip()]; h=L[0].rstrip('\n').split('\t'); d=pd.read_csv(io.StringIO(''.join(L[3:])),sep='\t',names=h,usecols=['logM','Ov','Age','log(L)','log(g)','log(Teff)','Mass','Xc','XBF','logE2']); return d.apply(pd.to_numeric,errors='coerce')
FB=sys.argv[1]
XG=np.linspace(0,1,120)   # main-sequence grid in fraction of the H-burning life
def tracks(z):
    d=rd(f'claret/{z}.tsv'); T={}
    for (lm,ov),g in d.groupby(['logM','Ov']):
        g=g.sort_values('Age'); g=g[(g.Age>0)]; x0=g.Xc.iloc[0]; ms=g[(g.Xc>1e-4)&(g.Xc<=x0+1e-9)]
        if len(ms)<15: continue
        # ZAMS: minimum radius
        lr=.5*(np.log10(ms.Mass)+4.4380-ms['log(g)']); i=int(np.argmin(lr.values[:max(5,len(lr)//3)])); ms=ms.iloc[i:]; lr=lr.iloc[i:]
        a=ms.Age.values; s=(a-a[0])/(a[-1]-a[0]); s,u=np.unique(s,return_index=True); c=lambda v:np.interp(XG,s,np.asarray(v)[u]); T[(round(lm,4),int(ov))]=(a[0],a[-1],c(lr),c(ms['log(L)']),c(np.where(ms.logE2<0,ms.logE2,-30. if FB=='none' else np.log10(1.592e-9*ms.Mass**2.84))),c(ms.XBF))
    return T
def interp(T,ov,m):
    ks=sorted(k[0] for k in T if k[1]==ov); lm=np.log10(m); lm=min(max(lm,ks[0]),ks[-1]-1e-9); i=np.searchsorted(ks,lm,side='right'); i=min(max(i,1),len(ks)-1); a,b=T[(ks[i-1],ov)],T[(ks[i],ov)]; w=(lm-ks[i-1])/(ks[i]-ks[i-1]); mix=lambda p,q:(1-w)*p+w*q
    return np.exp(mix(np.log(max(a[0],1e5)),np.log(max(b[0],1e5)))),np.exp(mix(np.log(a[1]),np.log(b[1]))),*[mix(a[j],b[j]) for j in(2,3,4,5)]
def rate(m,q,aR,r,lL,lE,xb):
    if m>=1.3: return 10.5*np.sqrt(G*m*Ms/(r*Rs)**3)*q*(1+q)**(11/6)*10**lE*aR**-10.5
    me=max(.35*((1.25-m)/.9)**2,1e-3)*(1-XG*.999)**.25 if m>.35 else m*np.ones(len(XG)); dep=np.clip(1-xb,.02,1)*r*Rs; tc=(me*Ms*dep*(r*Rs-dep/2)/3/(10**lL*Ls))**(1/3); return 10.5*(2/21)*me/m/tc*q*(1+q)*aR**-8
TR=None
def init():
    global TR; TR={z:tracks(z) for z in('z01','z02','z04')}
def one(a):
    nm,m1,e1,m2,e2,r1,er1,r2,er2,A,P=a; g=np.random.default_rng(__import__('zlib').crc32(nm.encode())); o=[]
    for _ in range(150):
        M=(m1*np.exp(g.normal(0,e1)),m2*np.exp(g.normal(0,e2))); T=TR[g.choice(['z01','z02','z04'],p=[.3,.5,.2])]; ov=int(g.integers(0,2)); I=[interp(T,ov,m) for m in M]; q=M[1]/M[0]; sep=4.2083*(P**2*(M[0]+M[1]))**(1/3)
        tend=min(I[0][1],I[1][1],1.38e10); t0=max(I[0][0],I[1][0]); ag=np.linspace(0,1,150)*max(tend-t0,1e6)+t0; c=0; F=0
        for (z0,z1,lr,lL,lE,xb),m,qq,r,er in((I[0],M[0],q,r1,er1),(I[1],M[1],1/q,r2,er2)):
            s=np.clip((ag-z0)/(z1-z0),0,1); lrs=np.interp(s,XG,lr); c=c+((lrs-np.log10(r))/np.hypot(er/2.3026,.0087))**2; R=rate(m,qq,sep/10**lr,10**lr,lL,lE,xb); Rs_=np.interp(s,XG,R); F=F+np.concatenate([[0],np.cumsum(.5*(Rs_[1:]+Rs_[:-1])*np.diff(ag))])*yr; end=0
        w=np.exp(-.5*(c-c.min())); j=g.choice(len(ag),p=w/w.sum()); o.append((ag[j],F[j],c.min(),F[-1]))
    o=np.array(o); W=np.exp(-.5*np.clip(o[:,2]-np.median(o[:,2]),-10,50)); i=np.random.default_rng(1).choice(len(o),2000,p=W/W.sum()); o=o[i]; q=lambda v:np.percentile(v,[2.5,50,97.5]); return nm,*q(o[:,0]),*q(o[:,1]),np.median(o[:,2]),np.median(o[:,3])
if __name__=='__main__':
    O=pd.read_csv('tide.csv').set_index('sys'); d=D.copy(); d['sys']=d.System.str.replace('_',' '); d=d.drop_duplicates('sys').set_index('sys'); L=[]
    ln=lambda v:max(2.3026*v,.003) if v>0 and v<1 else .02
    for s in O.index:
        r=d.loc[s]
        if min(r.m1,r.m2)<.75: print('skip low mass',s); continue
        L.append((s,r.m1,ln(r.logM1e),r.m2,ln(r.logM2e),r.r1,ln(r.logR1e),r.r2,ln(r.logR2e),r.a,O.P[s]))
    with Pool(3,init) as p: res=p.map(one,L,chunksize=3)
    X=pd.DataFrame(res,columns='sys alo age ahi nlo n nhi chi2 nTAMS'.split()).set_index('sys'); X=O.join(X,how='inner'); X.to_csv(f'tide3_{FB}.csv'); c=X[~X.ecc]; h=c[~c.cool]
    print('matched',len(X),'bad fit chi2>9:',(X.chi2>9).sum(),'| hot circular',len(h),'median n<1',(h.n<1).sum(),'97.5%% n<1: %d'%(h.nhi<1).sum(),'97.5%% x10 <1: %d'%(10*h.nhi<1).sum(),'n<8',(h.n<8).sum(),'| to TAMS <1',(h.nTAMS<1).sum(),'| old recipe<1',(h.nfold<1).sum())
    k=c[c.cool]; print('cool circular',len(k),'n<1',(k.n<1).sum(),'n<8',(k.n<8).sum(),'nlo<8',(k.nlo<8).sum()); e=X[X.ecc&X.cool]; print('cool ecc n>8',list(e[e.n>8].index))
    print(X[X.ecc&X.cool][['P','m1','m2','nfold','nlo','n','nhi','chi2']].to_string(float_format=lambda v:'%.3g'%v)); g=h[h.chi2<9]; print('hot circ good fits',len(g),(g.n<1).sum(),(g.nhi<1).sum(),'max nTAMS of n<1',h[h.n<1].nTAMS.max()); print(h[(h.n<1)].index.tolist())
