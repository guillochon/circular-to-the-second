"""forced e cos w predicted from the Gaia DR4 outer orbit of each timed binary, against the measured value (coplanar formula)"""
import sys,os; sys.path.insert(0,'..'); sys.path.insert(0,'../third'); import numpy as np,pandas as pd
os.chdir('..'); import importlib.util as u; sp=u.spec_from_file_location('ps','third/popsim.py'); ps=u.module_from_spec(sp); sp.loader.exec_module(ps); os.chdir('ast')
pd.set_option('display.width',260); pd.set_option('display.max_columns',40)
i=pd.read_csv('ids4.csv',dtype=str).drop_duplicates('sys').set_index('dr4'); f0=86400/np.pi/299792.458
# --- every measured binary, any error, DR4 velocities where they exist
D=pd.read_csv('../tabD_sap.csv'); D['e']=np.hypot(1.2*D.xe,1.5); D=D[['sys','P','m1','m2','rsum','p','pe','x','e','amb']]
A=pd.read_csv('../dr4/all_heldout.csv'); A['sys']='TIC '+A.TIC.astype(str); K1=A.K1.copy();K2=A.K2.copy()
h=pd.read_csv('../ho/heldout_sample.csv').set_index('TIC'); c=pd.read_csv('../chen/sample2.csv').set_index('TIC'); n=pd.read_csv('../dr4/sample3.csv').set_index('TIC')
def k(r):
    if np.isfinite(r.K1): return r.K1,r.K2
    z=h.loc[r.TIC] if r.TIC in h.index else c.loc[r.TIC]; return z.K1,z.K2
KK=[k(r) for r in A.itertuples()]; lo=np.array([min(a) for a in KK]); hi=np.array([max(a) for a in KK]); A['m1']=1.0361e-7*(lo+hi)**2*hi*A.P; A['m2']=1.0361e-7*(lo+hi)**2*lo*A.P
def rs(t):
    if t in c.index: return c.wid[t]
    w=(h if t in h.index else n).w[t]; return np.sin(np.pi*1.34*w) if np.isfinite(w) else .25
import types; tl=types.ModuleType('tl'); exec(open('tilt.py').read().split('if __name__')[0],tl.__dict__)
A['rsum']=[rs(t) for t in A.TIC]; A=A.rename(columns=dict(pbest='P_',pebest='pe_')); A['p']=A.P_; A['pe']=A.pe_
B=pd.concat([D,A[D.columns]],ignore_index=True).drop_duplicates('sys'); B=B[B.P>1]; sg=pd.read_csv('../dr4/sign.csv').set_index('sys').s; B['s']=B.sys.map(sg); B['p']=np.where(B.s.notna(),B.s*B.p.abs(),B.p); B['ec']=(B.x-B.p)*np.pi/2/B.P/86400; B['ee']=np.hypot(B.e,B.pe)*np.pi/2/B.P/86400; B.to_csv('all_timed.csv',index=False)
if __name__=='__main__':
    B=B.set_index('sys'); o=pd.read_csv('tap/a_o2.csv',dtype={'source_id':str}); m=pd.read_csv('tap/a_om.csv',dtype={'source_id':str}); o['sys']=o.source_id.map(i.sys); m['sys']=m.source_id.map(i.sys)
    H=A.set_index('sys'); o=o[(o.solution_type=='Orbital')&(o.period>20)&(o.significance>10)&o.sys.isin(B.index)]; g=np.random.default_rng(0); N=6000; R=[]; n0=lambda a,s:g.normal(a,s if np.isfinite(s) else 0,N)
    lum=lambda x:np.where(x<.43,.23*x**2.3,np.where(x<2,x**4,1.4*x**3.5)); G=np.linspace(.01,3,3000)
    for r in o.itertuples():
        b=B.loc[r.sys]; sm=m[(m.sys==r.sys)&(m.solution_type=='SB2SB1')]; k1=k2=None
        if r.sys in H.index: K=H.loc[r.sys]; ka,kb=sorted(KK[A.index[A.sys==r.sys][0]]); q=ka/kb; sq=K.pe_/(b.P*f0)/kb
        else: q=min(b.m1,b.m2)/max(b.m1,b.m2); sq=b.pe/(b.P*f0)/(212.9*b.P**(-1/3)*max(b.m1,b.m2)/(b.m1+b.m2)**(2/3))
        M=b.m1+b.m2; Q=n0(q,sq); m2=M*Q/(1+Q); m1=M-m2; Lb=lum(m1.mean())+lum(m2.mean()); s3=(r.period/365.25)**(2/3)*r.parallax
        aa=(M+G)**(1/3)*s3*(G/(M+G)-lum(G)/(Lb+lum(G))); up=np.where((aa[1:]>=r.semi_major_axis)&(aa[:-1]<r.semi_major_axis))[0]; dk=np.interp(r.semi_major_axis,(M+G)**(1/3)*s3*G/(M+G),G); br=G[up[0]+1] if len(up) and G[up[0]+1]<max(m1.mean(),.6*M) else np.nan
        rv=np.interp(sm.semi_amplitude_primary2.iloc[0]*np.sqrt(1-r.eccentricity**2)/np.sin(np.radians(r.inclination)),212.9*r.period**(-1/3)*G/(M+G)**(2/3),G) if len(sm) else np.nan
        hi=br if np.isfinite(br) else min(max(1.0*m1.mean(),dk),1.7*dk); m3=np.clip(n0(rv,.12*rv),.05,None) if np.isfinite(rv) else g.uniform(dk,max(hi,dk*1.001),N)
        e3=np.clip(n0(r.eccentricity,r.eccentricity_error),0,.95); P3=n0(r.period,r.period_error); W=r.arg_periastron%360; dw=min(np.degrees(r.arg_periastron_error) if False else r.arg_periastron_error,90)
        if len(sm) and np.cos(np.radians(W-sm.arg_periastron2.iloc[0]))<0: W=(W+180)%360
        w=np.radians(n0(W,dw)); ef=ps.ef(b.P,m1,m2,b.rsum,m3,P3,e3); s_=np.sign(ef); v=np.abs(ef)*np.cos(w)*np.where(m1>=m2,1,-1); v=np.abs(ef)*np.cos(w)
        p=lambda x:np.percentile(x,[16,50,84])*1e5; gx=ps.prec(b.P,m1,m2,b.rsum); K=1500; dO=np.radians(g.uniform(-60,60,K)); vt,et,tt=tl.forced(b.P,m1[:K],m2[:K],m3[:K],P3[:K],np.clip(e3[:K],0,.9),w[:K],np.radians(90),np.radians(r.inclination),dO,gx[:K]); ok=(tt<40)&(et<.02); tq=np.percentile(abs(vt[ok]),[16,50,84])*1e5 if ok.sum()>30 else [np.nan]*3; tmin=abs(90-r.inclination)
        R.append(dict(sys=r.sys,P=b.P,m1=m1.mean(),m2=m2.mean(),q=q,sq=sq,tmin=tmin,t16=tq[0],t50=tq[1],t84=tq[2],P3=r.period,e3=r.eccentricity,e3e=r.eccentricity_error,i3=r.inclination,sig=r.significance,flags=r.flags,m3=np.median(m3),dk=dk,rv=rv,W=W,dW=dw,sgn=len(sm)>0,ef=p(abs(ef))[1],lo=p(abs(v))[0],pc=p(abs(v))[1],hi=p(abs(v))[2],sv=np.sign(np.median(v)),ec=b.ec*1e5,ee=b.ee*1e5,wob=np.median(m3)/(M+np.median(m3))*(b.P/r.period)**2*1e5,x=b.x,p=b.p))
    T=pd.DataFrame(R).sort_values('P3'); T['s']=T.sys.map(B.s); T.to_csv('pred.csv',index=False); print(T.round(3).to_string())
