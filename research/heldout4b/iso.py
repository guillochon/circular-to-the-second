"""Masses of an eclipsing pair from its light curve and absolute magnitude, both stars the same age on Claret (2004-2007) tracks.
Data: r1=R1/a, r2=R2/a, surface-brightness ratio J (TESS band), absolute G corrected for third light, and K1 where DR4 has it.
Star 1 = the star of the deeper eclipse; q=m2/m1 may exceed 1. Below 0.8 Msun: empirical main sequence."""
import io,os,numpy as np,pandas as pd
B=os.path.dirname(os.path.abspath(__file__))+'/'; XG=np.linspace(0,1,120)
def load(z):
    L=[l for l in open(B+f'../claret/{z}.tsv',encoding='utf8') if l[0]!='#' and l.strip()]; h=L[0].rstrip('\n').split('\t'); d=pd.read_csv(io.StringIO(''.join(L[3:])),sep='\t',names=h,usecols=['logM','Ov','Age','log(L)','log(g)','log(Teff)','Mass','Xc','logK2']).apply(pd.to_numeric,errors='coerce'); T={}
    for (lm,ov),g in d.groupby(['logM','Ov']):
        g=g[g.Age>0].sort_values('Age'); ms=g[(g.Xc>1e-4)&(g.Xc<=g.Xc.iloc[0]+1e-9)]
        if len(ms)<15: continue
        lr=.5*(np.log10(ms.Mass)+4.4380-ms['log(g)']); i=int(np.argmin(lr.values[:max(5,len(lr)//3)])); ms,lr=ms.iloc[i:],lr.iloc[i:]; a=ms.Age.values; s,u=np.unique((a-a[0])/(a[-1]-a[0]),return_index=True); f=lambda v:np.interp(XG,s,v[u]); T[(round(lm,4),int(ov))]=(max(a[0],1e5),a[-1],np.stack([f(lr.values),f(ms['log(Teff)'].values),f(ms.logK2.values)]))
    return T
TR={z:load(z) for z in('z01','z02','z04')}
# low masses: mean dwarf sequence of Pecaut & Mamajek (2013), E. Mamajek's online table (eem_short.csv, from lowck.py); apsidal constants: polytropic trend to the 0.8 Msun track
_E=pd.read_csv(B+'eem_short.csv').sort_values('M'); _m=np.array([.09,.1,.15,.2,.25,.3,.4,.5,.6,.7,.8]); LOW=np.stack([_m]+[np.interp(_m,_E.M,_E[c]) for c in('R','T','MG')]+[np.interp(_m,[.25,.4,.6,.8],[-.88,-1.0,-1.2,-1.42])],1); _T=_E.groupby('T').bc.mean(); _T=_T[_T.index>2500]; _bs=np.interp(5772,_T.index,_T.values)
def star(m,age,z='z02'):
    """log R, log Teff, log k2, track end age"""
    ov=0 if m<1.25 else 1; T=TR[z]; ks=np.array(sorted(k[0] for k in T if k[1]==ov)); lm=np.log10(m); lc=np.clip(lm,ks[0],ks[-1]-1e-6); i=np.clip(np.searchsorted(ks,lc,side='right'),1,len(ks)-1); a,b=T[(ks[i-1],ov)],T[(ks[i],ov)]; w=(lc-ks[i-1])/(ks[i]-ks[i-1]); t0,t1=[a[j]**(1-w)*b[j]**w for j in(0,1)]; s=np.clip((np.asarray(age)-t0)/(t1-t0),0,1); r,t,k=[(1-w)*np.interp(s,XG,a[2][j])+w*np.interp(s,XG,b[2][j]) for j in range(3)]
    if m<.8: r=np.full_like(s,np.log10(np.interp(m,LOW[:,0],LOW[:,1]))); t=np.full_like(s,np.log10(np.interp(m,LOW[:,0],LOW[:,2]))); k=np.full_like(s,np.interp(m,LOW[:,0],LOW[:,4]))
    return r,t,k,t1
def bcG(lt): return np.interp(10**lt,_T.index,_T.values)-_bs   # G-band correction relative to the Sun, same table
lum=lambda lr,lt:2*lr+4*(lt-np.log10(5772))
MG_=lambda lr,lt:4.67-2.5*lum(lr,lt)-bcG(lt)
SB=lambda lt:1/np.expm1(14388/(.79*10**lt))   # TESS-band surface brightness, black body
M1=np.r_[np.arange(.2,.8,.05),np.geomspace(.8,4.6,48)]; Q=np.r_[np.arange(.08,1.0,.02),np.arange(1.,1.5,.04)]; NA=40
def grid(z='z02'):
    f=B+f'iso2_{z}.npz'
    if os.path.exists(f): d=np.load(f); return {k:d[k] for k in d}
    mm=np.geomspace(.08,4.9,400); u=np.linspace(.01,1,NA); out={k:np.zeros((len(M1),len(Q),NA)) for k in('r1','r2','lt1','lt2','k1','k2','age')}
    for i,m in enumerate(M1):
        for j,q in enumerate(Q):
            m2=np.clip(m*q,.09,4.9); te=min(star(max(m,m2),1e8,z)[3],1.38e10); ag=u*te; a=star(m,ag,z); b=star(m2,ag,z); out['r1'][i,j],out['lt1'][i,j],out['k1'][i,j]=a[:3]; out['r2'][i,j],out['lt2'][i,j],out['k2'][i,j]=b[:3]; out['age'][i,j]=ag
    np.savez(f,**out); return out
SR,SJ,SM=.04,.20,.30     # model scatter: ln radius, ln J, mag
def post(P,r1,e1,r2,e2,J,MG,l3=0,G=None,K1=None,eK=0,n=1000,seed=0,full=False,parts=(1,1,1),ci=None,ek=0):
    G=G or grid(); m=M1[:,None,None]; q=Q[None,:,None]; a=4.2083*(m*(1+q)*P**2)**(1/3); R1,R2=10**G['r1']/a,10**G['r2']/a; rs,kk=r1+r2,r2/r1; tot=ci is not None and ci<.9*abs(r1-r2); sk=np.hypot(ek if ek else np.hypot(e1/r1,e2/r2),.04*2**.5 if tot else .08); wide=.02 if tot else .25; u=np.log(R2/R1/kk)
    L=(np.log((R1+R2)/rs)**2)/(SR**2+(max(e1,e2)/rs)**2)-2*np.log((1-wide)*np.exp(-.5*(u/sk)**2)/sk+wide*np.exp(-.5*(u/.4)**2)/.4)-2*np.log(sk)
    L=L+parts[1]*(np.log(SB(G['lt2'])/SB(G['lt1'])/J)/SJ)**2; mg=-2.5*np.log10(10**(-.4*MG_(G['r1'],G['lt1']))+10**(-.4*MG_(G['r2'],G['lt2']))); L=L+parts[2]*((mg-(MG-2.5*np.log10(1-l3)))/SM)**2; c0=L.min(); lp=-.5*(L-c0)
    if K1:   # single-lined velocities: right to 4%, or too low because the lines are blended (30%)
        k=212.9*P**(-1/3)*m*q/(m*(1+q))**(2/3); s=np.hypot(.04*K1,eK); u=K1/k; lp=lp+np.log(.7*np.exp(-.5*((K1-k)/s)**2)/s+.3*((u<1)&(u>.25))/(.75*k)+1e-9)
    w=np.exp(lp-lp.max())*np.gradient(np.log(M1))[:,None,None]*np.gradient(Q)[None,:,None]; w=w/w.sum(); g=np.random.default_rng(seed); i=g.choice(w.size,n,p=w.ravel()); a_,b_,c_=np.unravel_index(i,w.shape); ms=M1[a_]*np.exp(g.uniform(-.5,.5,n)*np.log(4.6/.8)/47); qs=Q[b_]+g.uniform(-.5,.5,n)*np.where(Q[b_]<1,.02,.04)
    return dict(m1=ms,q=qs,k1=G['k1'].ravel()[i],k2=G['k2'].ravel()[i],age=G['age'].ravel()[i],R1=10**G['r1'].ravel()[i],R2=10**G['r2'].ravel()[i],chi=c0)
if __name__=='__main__': g=grid(); print({k:v.shape for k,v in g.items()}); print('Sun-like check: R,Teff at 4.6 Gyr',[round(float(10**x),3) for x in star(1.,4.6e9)[:2]],'MG',round(float(MG_(*star(1.,4.6e9)[:2])),2),'2 Msun young',[round(float(10**x),2) for x in star(2.,3e8)[:2]],round(float(MG_(*star(2.,3e8)[:2])),2))
