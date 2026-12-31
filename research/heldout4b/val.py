"""How well does iso.py recover the DEBCat masses from light curve + absolute magnitude alone? Compared with the old depth-ratio relation."""
import sys,os,json,numpy as np,pandas as pd; sys.path[:0]=['..','../trip']; import iso
c=os.getcwd(); os.chdir('..'); import debcat; D=debcat.D.copy(); os.chdir(c); D['s']=D.System.str.replace('_',' '); D=D.drop_duplicates('s').set_index('s')
A=pd.read_csv('caldeb.csv'); C=json.load(open('caldeb.json')); G=iso.grid(); g=np.random.default_rng(1); rows=[]
import predict as pr
for r in A.itertuples():
    f=C.get(str(r.t)); 
    if not isinstance(f,dict) or r.sys not in D.index: continue
    d=D.loc[r.sys]; 
    if min(d.logL1,d.logL2)<-9: continue
    sw=d.logT2>d.logT1; q0=d.m1/d.m2 if sw else d.m2/d.m1; lr=lambda i:.5*(d['logL%d'%i]-4*(d['logT%d'%i]-np.log10(5772))); MG=-2.5*np.log10(sum(10**(-.4*float(iso.MG_(lr(i),d['logT%d'%i]))) for i in(1,2)))+g.normal(0,.15)
    a1,a2=((d.r2,d.r1) if sw else (d.r1,d.r2)); a=d.a; kw=dict(P=r.P,r1=f['r1'],e1=f['er1'],r2=f['r2'],e2=f['er2'],J=f['J'],MG=MG,G=G,ci=f['ci'],ek=f['ek']/f['k']); z=iso.post(**kw); y=np.quantile(z['q'],[.16,.5,.84]); m=np.median(z['m1'])
    Lr=-np.log(min(f['d2']/f['d1'],.999)); mu=10**(pr.cA+pr.cB*np.log10(max(Lr,.003))); zz=np.median(iso.post(**kw,parts=(1,0,1))['q']); z3=np.median(iso.post(**dict(kw,r1=a1/a,r2=a2/a))['q'])
    rows.append((r.sys,r.P,q0,y[1],y[0],y[2],zz,z3,(1-mu)/(1+mu),(d.m2 if sw else d.m1),m,f['rs']/d.rsum,f['k']/(a2/a1),f['J'],10**(4*(min(d.logT1,d.logT2)-max(d.logT1,d.logT2))),z['chi'],f['rms'],d.rsum))
V=pd.DataFrame(rows,columns='sys P q0 q lo hi q_noJ q_trueR q_old m0 m rs_ k_ J J0 chi rms rsum'.split()); V.to_pickle('val.pkl')
def rep(n,k):
    v=V[k]; s=lambda c:'%s bias %+.3f scatter %.3f'%(c,np.median(v[c]-v.q0),1.4826*np.median(abs(v[c]-v.q0-np.median(v[c]-v.q0)))); dl=lambda c:np.median(abs(np.log10(abs(1-v[c]).clip(lower=.01)/abs(1-v.q0).clip(lower=.01)))); print(n,len(v),'|',' | '.join(s(c)+' |dex(1-q)| %.2f'%dl(c) for c in('q','q_noJ','q_trueR','q_old')),'| inside 68%%: %.2f'%np.mean((v.q0>v.lo)&(v.q0<v.hi)),'| m1 ratio',np.percentile(v.m/v.m0,[16,50,84]).round(2),'| rsum ratio',np.percentile(v.rs_,[16,50,84]).round(3),'k ratio',np.percentile(v.k_,[16,50,84]).round(2))
rep('all',V.P>0); rep('q<.8',V.q0<.8); rep('q .8-.95',(V.q0>=.8)&(V.q0<.95)); rep('q>.95',V.q0>.95); rep('rsum>.35',V.rsum>.35); rep('m1<1.3',V.m0<1.3)
print(V.sort_values('chi').tail(8).round(3).to_string())
