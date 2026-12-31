import numpy as np,pandas as pd,sys; from ftest import *
D=pd.read_csv('../trip/cand.csv'); H=pd.read_csv('sample7.csv'); ix=[D.index[D.TIC==t][0] for t in H.TIC]; Z=np.load('../trip/Z.npy')[ix]; lt=np.abs(np.median(np.load('../trip/pl.npy')[ix],1)); P=H.P.values; c=np.pi/2/P/86400
for a,f in((1,.6),(3.2,.6),(0,.6)):
    o=[]
    for s in range(10):
        g=np.random.default_rng(100+s); j=g.choice(len(H),30,replace=False); n=30; ee=3*c[j]; F=Z[j,g.integers(0,1000,n)]; circ=g.random(n)<f; fr=np.exp(g.uniform(np.log(1e-5),np.log(.1),n))*np.cos(g.uniform(0,6.28,n)); e=np.abs(np.where(circ,a*F+lt[j]*c[j]*g.choice([1,-1],n)+2e-5*g.normal(size=n),fr)+ee*g.normal(size=n)); r=test(e,ee,np.abs(Z[j]),lt[j]*c[j],.1*lt[j]*c[j],P[j],g,200); o.append((r['p']<.01,r['p'],r['lo'],r['med'],r['hi']))
    o=np.array(o); print('alpha',a,'share p<.01:',o[:,0].mean(),'median range',np.median(o[:,2:],0).round(2),'share of ranges that include .64-.99:',np.mean((o[:,2]<=.99)&(o[:,4]>=.64)),flush=True)
