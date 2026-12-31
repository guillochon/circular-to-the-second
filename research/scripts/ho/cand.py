import pandas as pd,numpy as np,json
def rd(f,use=None):
    L=[l for l in open(f,encoding='utf8') if l[0]!='#' and l.strip()]; h=L[0].rstrip('\n').split('\t')
    from io import StringIO
    d=pd.read_csv(StringIO(''.join(L[3:])),sep='\t',names=h,dtype=str,usecols=use); return d
a=rd('sb2.tsv');b=rd('sb2c.tsv');b['ecc']='0';b['e_ecc']='0'
G=pd.concat([a,b])[['Source','NSSmodel','RA_ICRS','DE_ICRS','Per','e_Per','ecc','e_ecc','K1','e_K1','K2','e_K2','Signi','goodness','Flags']]
for c in G.columns:
    if c not in('Source','NSSmodel'): G[c]=pd.to_numeric(G[c],errors='coerce')
G['Source']=G.Source.str.strip()
E=rd('tebs.tsv')[['TIC','RAJ2000','DEJ2000','Tmag','Per','Morph','Wp-pf','Dp-pf','Ws-pf','Ds-pf','Phip-pf','Phis-pf']].apply(pd.to_numeric,errors='coerce'); E.columns=['TIC','ra','de','Tmag','Pe','morph','Wp','Dp','Ws','Ds','php','phs']
I=rd('ijs.tsv'); print([c for c in I.columns][60:]); 
I=I.loc[:,~I.columns.duplicated()]
from scipy.spatial import cKDTree
xyz=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
def mt(E,cr,cd):
    t=cKDTree(xyz(E[cr].astype(float),E[cd].astype(float))); d,i=t.query(xyz(G.RA_ICRS,G.DE_ICRS)); return np.degrees(d)*3600,i
d,i=mt(E,'ra','de'); m=d<4; X=G[m].reset_index(drop=True).join(E.iloc[i[m]].reset_index(drop=True)); X['src']='prsa'
d,i=mt(I,'RAJ2000','DEJ2000'); m2=(d<4); print('gaia',len(G),'x prsa',m.sum(),'x ijs',m2.sum())
r=X.Pe/X.Per; X['r']=r; print((abs(r-1)<.01).sum(),(abs(r-.5)<.005).sum(),(abs(r-2)<.02).sum())
X['q']=X.K1/X.K2; X['x']=X.Per*86400*(X.K2-X.K1)/np.pi/299792.458; X['ex']=X.Per*86400*np.hypot(X.e_K1,X.e_K2)/np.pi/299792.458
X.to_csv('gp.csv',index=False)
Y=G[m2].reset_index(drop=True).join(I.iloc[i[m2]].reset_index(drop=True),rsuffix='_i'); Y.to_csv('gi.csv',index=False)
g=X[(abs(r-1)<.01)&(X.Per>1)]; print(len(g)); print(g[['TIC','Tmag','Per','ecc','e_ecc','K1','e_K1','K2','e_K2','Signi','q','x','ex','morph','Wp','Dp','Ds']].round(3).to_string())
