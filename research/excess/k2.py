"""Apsidal constants from Claret (2004, 2006, 2007) tracks at the age that gives the pair's measured radius sum, instead of zero-age values that depend on mass only"""
import io,sys,numpy as np,pandas as pd
sys.path[:0]=['../trip']; import os; B=os.path.dirname(os.path.abspath(__file__))+'/'
XG=np.linspace(0,1,150)
def tracks(z):
    L=[l for l in open(B+f'../claret/{z}.tsv',encoding='utf8') if l[0]!='#' and l.strip()]; h=L[0].rstrip('\n').split('\t'); d=pd.read_csv(io.StringIO(''.join(L[3:])),sep='\t',names=h,usecols=['logM','Ov','Age','log(g)','Mass','Xc','logK2']).apply(pd.to_numeric,errors='coerce'); T={}
    for (lm,ov),g in d.groupby(['logM','Ov']):
        g=g[g.Age>0].sort_values('Age'); ms=g[(g.Xc>1e-4)&(g.Xc<=g.Xc.iloc[0]+1e-9)]
        if len(ms)<15: continue
        lr=.5*(np.log10(ms.Mass)+4.4380-ms['log(g)']); i=int(np.argmin(lr.values[:max(5,len(lr)//3)])); ms,lr=ms.iloc[i:],lr.iloc[i:]; a=ms.Age.values; s,u=np.unique((a-a[0])/(a[-1]-a[0]),return_index=True); T[(round(lm,4),int(ov))]=(np.log(max(a[0],1e5)),np.log(a[-1]),np.interp(XG,s,lr.values[u]),np.interp(XG,s,ms.logK2.values[u]))
    return T
TR={z:tracks(z) for z in('z01','z02','z04')}
def star(m,age,z='z02',ov=1):
    if m<1.25: ov=0
    T=TR[z]; ks=np.array(sorted(k[0] for k in T if k[1]==ov)); lm=np.clip(np.log10(m),ks[0],ks[-1]-1e-6); i=np.clip(np.searchsorted(ks,lm,side='right'),1,len(ks)-1); a,b=T[(ks[i-1],ov)],T[(ks[i],ov)]; w=(lm-ks[i-1])/(ks[i]-ks[i-1]); t0,t1=[np.exp((1-w)*a[j]+w*b[j]) for j in(0,1)]; s=np.clip((age-t0)/(t1-t0),0,1); r,k=[(1-w)*np.interp(s,XG,a[j])+w*np.interp(s,XG,b[j]) for j in(2,3)]
    lo=10**ks[0]; r=r+np.where(m<lo,.9*np.log10(m/lo),0); return 10**r,k,s,t1
from importlib import import_module; import predict as pr; ps=pr.ps
def gx(P,m1,m2,rs,z='z02',ov=1,full=False):
    M=m1+m2; a=4.2083*(M*P**2)**(1/3); tm=min(star(max(m1,m2),1e5,z,ov)[3],1.38e10); ag=np.r_[1e6,np.geomspace(1e7,tm,250)]; R1,K1=np.array([star(m1,t,z,ov)[:2] for t in ag]).T; R2,K2=np.array([star(m2,t,z,ov)[:2] for t in ag]).T; tot=(R1+R2)/a; j=np.argmin(abs(np.log(tot/rs))); sc=rs/tot[j]; r1,r2=R1[j]*sc/a,R2[j]*sc/a; k1,k2=10**K1[j],10**K2[j]
    gr=3*4.925e-6*M/(a*2.3208); t=15*(k1*r1**5*m2/m1+k2*r2**5*m1/m2); ro=k1*r1**5*(1+m2/m1)+k2*r2**5*(1+m1/m2); g=gr+t+ro; return (g,gr,k1,k2,sc,ag[j]/tm,r1,r2) if full else g
if __name__=='__main__':
    T=pd.read_pickle(B+'T2.pkl'); q=lambda v:np.percentile(v,[5,16,50,84,95]).round(2)
    print('zero-age check: mass, table logk2 at ZAMS / mid / end, used'); 
    for m in(.8,1,1.2,1.4,1.7,2,2.5,3.5): print(m,[round(float(star(m,f*star(m,1e5)[3])[1]),2) for f in(.001,.5,.98)],round(float(np.log10(ps.kaps(m))),2))
    for z in('z02','z01','z04'):
        X=np.array([gx(r.P,r.m1,r.m1*r.q,r.rs,z,1,True) for r in T.itertuples()]); T['gxn_'+z]=X[:,0]
        if z=='z02': T[['gr','k1','k2','sc','age','r1','r2']]=X[:,1:]
        c=T.gxn_z02/T.gx if z=='z02' else T['gxn_'+z]/T.gx; b=np.digitize(T.share,[.03,.2]); print(z,'new/old precession: all',q(c),'| by share <3%, 3-20, >20: medians',[round(np.median(c[b==i]),2) for i in(0,1,2)])
    print('GR share of new gx',q(T.gr/T.gxn_z02),'radius rescale beyond the track',q(T.sc),'age fraction',q(T.age)); T.to_pickle(B+'T3.pkl')
