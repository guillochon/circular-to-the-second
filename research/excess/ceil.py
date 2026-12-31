import sys,numpy as np,pandas as pd; sys.path[:0]=['../trip']; import predict as pr; ps=pr.ps
T=pd.read_pickle('T5.pkl'); r=T.Lrs.astype(float).fillna(T.rs); d=np.load('dip.npy')*2*(np.pi/2/T.P/86400); T['ee2']=np.hypot(T.ee,d); T['lt_']=T['lt']; T['det']=(T.e-T.lt_)>3*np.hypot(T.ee2,T.slt)
o=pd.read_csv('../trip/tap/s2.csv',dtype={'source_id':str}).drop_duplicates('source_id',keep='last').set_index('source_id'); W=pd.read_csv('wfit.csv',dtype={'src':str}).set_index('src')
ok=(abs(T.lr)>3)&(abs(T.Afit)/T.eA>5)&(T.chib/T.dof<3); T['mu3']=np.where(ok,T.m3t,T.m3)
def E(t,q,kf,m3=None):
    M=t.m1*(1+t.q); return ps.ef(t.P,M/(1+q),M*q/(1+q),t.rs,m3 or t.mu3,t.P3,t.e3,kf)
def ceil(t,q):  # no GR, no tides
    M=t.m1*(1+t.q); m1,m2,m3=M/(1+q),M*q/(1+q),t.mu3; al=((t.P/t.P3)**2*M/(M+m3))**(1/3); f=1-t.e3**2; g1=.75*m3/M*al**3*f**-1.5; g3=.75*t.P/t.P3*m1*m2/M**2*al**2/f**2; return 15/16*m3/M*(m1-m2)/M*al**4*t.e3*f**-2.5/abs(g1-g3)
def PI(t,q): M=t.m1*(1+t.q); m3=t.mu3; al=((t.P/t.P3)**2*M/(M+m3))**(1/3); return 15/8*(t.P/t.P3)*m3/(M+m3)*(1-q)/(1+q)*al*(1-t.e3)**-2.5
R=[]
for t in T.itertuples(): R.append((E(t,t.q,1.),E(t,.35,1.),ceil(t,t.q),ceil(t,.35),PI(t,t.q)))
T[['f','fq35','ceil','ceil35','PI']]=R; T['r']=r; T['ex']=T.e/T.f; T['w']=np.radians(o.arg_periastron.reindex(T.src).values); T['cw']=abs(np.cos(T.w)); T['sig_e3']=o.eccentricity_error.reindex(T.src).values; T['sgn']=o.significance.reindex(T.src).values
pd.set_option('display.width',250); k=(T.share<=.2)&(r<.4); c=['TIC','P','P3','e3','sig_e3','sgn','q','m3','mu3','share','r','x','e','f','fq35','ceil','ceil35','PI','cw','MG']
print(T[k&(T.det|T.TIC.isin([349416180]))].sort_values('ex')[c].astype(float).to_string(index=False,float_format=lambda v:'%.3g'%v)); print('fast wobble / averaged prediction, separated low share:',np.percentile((T.PI/T.f)[k],[16,50,84,97]).round(3)); print('above own ceiling:',[int(x) for x in T.TIC[k&T.det&(T.e>T.ceil)]],'above ceiling with q=.35',[int(x) for x in T.TIC[k&T.det&(T.e>T.ceil35)]])
h=(T.share>.2); print('share>20%, separated: detections',(h&T.det).sum(),'above ceiling',[int(x) for x in T.TIC[h&T.det&(T.e>1.3*T.ceil)]]); T.to_pickle('T6.pkl')
# control: pairs with no known third star
A=pd.read_csv('../pop124.csv'); B=pd.read_csv('../ast/all_timed.csv'); print(A.samp.value_counts().to_dict(),B.shape); f0=86400/np.pi/299792.458
for n,D in(('pop124',A),('all_timed',B)):
    D=D[np.isfinite(D.x)&np.isfinite(D.m1)].copy(); D['lt']=(np.pi/2/D.P/86400)*D.P*f0*212.9*D.P**(-1/3)*(D.m1+D.m2)**(1/3)*(D.m1-D.m2)/(D.m1+D.m2); D['res']=abs((np.pi/2/D.P/86400)*D.x-D['lt']); D['se']=np.hypot(D.ee if 'ee' in D else D.xe*np.pi/2/D.P/86400,3e-5)
    for a,b in((1,5),(1,3),(3,5)): u=D[(D.rsum.between(.14,.4))&(D.P.between(a,b))]; z=u.res>3*u.se; print(n,'P %d-%d N=%d, 1e-4..5e-3: %d, >5e-3: %d, | largest-m1 median %.2f'%(a,b,len(u),(z&u.res.between(1e-4,5e-3)).sum(),(u.res>5e-3).sum(),u.m1.median()))
u=T[k]; print('triples sep low share P1-5: 1e-4..5e-3: %d, >5e-3 %d of %d'%((u.det&u.e.between(1e-4,5e-3)).sum(),(u.e>5e-3).sum(),len(u)),'forced alone would give >1e-4 (after |cos w|):',round(((u.f*u.cw)>1e-4).mean()*len(u),1))
