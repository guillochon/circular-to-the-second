"""Do pairs with leftover e have more tilted third stars? Lower limit on the tilt = |90 - i3|. Also: how much wider must each have been for Kozai to act; drift of offset and depth between sectors."""
import numpy as np,pandas as pd,json; from scipy.stats import mannwhitneyu as mw,spearmanr,fisher_exact
T=pd.read_pickle('T6.pkl'); T['mt']=abs(90-T.i3); T['lo']=T.det&((T.e-T.lt_)>2.5*T.f); T['big']=T.e>5e-3; sepd=T.r<.4
T['wide']=np.where(T.g1*3>T.gx,1,(T.gx/T.g1/3)**.125); pd.set_option('display.width',220)
for n,k in(('all separated',sepd),('share<=20% sep',sepd&(T.share<=.2)),('share>20%',T.share>.2)):
    a,b=T[k&T.lo],T[k&~T.lo]; print('%-16s leftover %d, rest %d | min tilt median %.0f vs %.0f deg, p(more)=%.3f | tilt>39: %d/%d vs %d/%d'%(n,len(a),len(b),a.mt.median(),b.mt.median(),mw(a.mt,b.mt,alternative='greater').pvalue,(a.mt>39).sum(),len(a),(b.mt>39).sum(),len(b)),'| widening needed %.2f vs %.2f p=%.4f'%(a.wide.median(),b.wide.median(),mw(a.wide,b.wide).pvalue),'| inner P %.2f vs %.2f p=%.3f'%(a.P.median(),b.P.median(),mw(a.P,b.P).pvalue),'| P3 %.0f vs %.0f'%(a.P3.median(),b.P3.median()))
print('random orientation would give |90-i|>39 in %.2f of orbits; seen in all: %.2f'%(1-np.sin(np.radians(39)),(T.mt>39).mean()))
ev=json.load(open('etv.json')); out=[]
for t in T[T.lo&sepd].itertuples():
    z=np.array(ev[str(int(t.TIC))]); z=z.reshape(-1,4); kk=np.round((z[:,1]-z[0,1])/t.P*2).astype(int)%2 if len(z) else []; dep=[]
    for q in np.unique(z[:,0]) if len(z) else []:
        m=z[:,0]==q; dep.append('/'.join('%.3f'%np.median(z[m&(kk==j),3]) if (m&(kk==j)).any() else '-' for j in(0,1)))
    out.append((int(t.TIC),round(t.P,2),round(t.P3),round(t.share,3),'%.2g'%t.e,'%.2g'%t.f,'%.2g'%t.ceil,round(t.i3),round(t.mt),round(t.wide,2),len(dep),' '.join(dep[:7])))
print(pd.DataFrame(out,columns='TIC P P3 share e forced ceiling i3 mintilt widen nsec depths'.split()).to_string(index=False))
# simple check of past-Kozai expectation: chance that a random tilt was unstable at a separation widened by w (log-uniform 1-3), as a function of the present gx/g1
g=np.random.default_rng(0); e_=(T.gx/T.g1).values; w=np.exp(g.uniform(0,np.log(3),(4000,1))); s2=1-g.uniform(-1,1,(4000,1))**2; pk=(5*s2>2+e_[None]*w**-8).mean(0); T['pk']=pk
print('past-Kozai chance vs leftover, separated: rank %.2f p=%.4f; chance median by share <3,3-20,>20%%:'%tuple(spearmanr(pk[sepd],T.lo[sepd])),[round(np.median(pk[(T.share>a)&(T.share<=b)]),2) for a,b in((0,.03),(.03,.2),(.2,1))],'| leftover rate',['%d/%d'%(T.lo[sepd&(T.share>a)&(T.share<=b)].sum(),(sepd&(T.share>a)&(T.share<=b)).sum()) for a,b in((0,.03),(.03,.2),(.2,1))])
T.to_pickle('T7.pkl')
