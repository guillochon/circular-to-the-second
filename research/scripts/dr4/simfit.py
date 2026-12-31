"""recovery of a known width, shuffled-variability test and leave-one-out, with the grid of gridfit.py made coarser"""
import sys,io,contextlib,re; sys.path.insert(0,'dr4'); import gridfit as G; from gridfit import *
G.LS=np.linspace(np.log(1e-7),np.log(1e-3),40); G.LB=np.linspace(np.log(2e-4),np.log(.3),9); G.F=np.linspace(.05,.95,16)
Z=sets()['all'][0]
def q(D,mode='',**k):
    b=io.StringIO()
    with contextlib.redirect_stdout(b): fit('x',D,mode,**k)
    t=b.getvalue(); return [float(re.search(p,t).group(1)) for p in(r's med ([\d.]+)',r'95%<([\d.]+)e',r'lnpost=(-?[\d.]+)')]
w=sys.argv[1]; k=int(sys.argv[2]); g=np.random.default_rng(100*k+(w=='s3'))
if w in('s0','s3'):
    s=0 if w=='s0' else 3e-5; o=[]
    for _ in range(int(sys.argv[3])):
        D=Z.copy(); n=len(D); c=g.random(n)<.74; ec=np.where(c,g.normal(0,1,n)*s,g.normal(0,1,n)*.014); D['x']=D.p+2*D.P*86400/np.pi*ec+g.normal(0,1,n)*np.hypot(D.e,D.pe); o.append(q(D)[:2])
    print(w,o,flush=True)
if w=='sh':
    b=q(Z)[2]
    if k==0: print('real gain',q(Z,'act')[2]-b,flush=True)
    o=[]
    for _ in range(int(sys.argv[3])): D=Z.copy(); D['a']=g.permutation(D.a.values); o.append(round(q(D,'act')[2]-b,1))
    print('shuffled gains',o,flush=True)
if w=='loo':
    c=Z[(Z.ec.abs()<1.5e-4)].copy(); c['z']=(c.x-c.p).abs()*c.a; o=[]
    for i in c.sort_values('z',ascending=False).index[k*3:k*3+3]: D=Z.drop(i); o.append((Z.sys[i],round(Z.act[i]),round(q(D,'act')[2]-q(D)[2],1)))
    print('leave out',o,flush=True)
