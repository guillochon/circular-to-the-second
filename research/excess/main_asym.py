# does lopsidedness matter in the paper's main sample? correlation of |e| with the recorded asymmetry
import pandas as pd,numpy as np; from scipy.stats import spearmanr
A=pd.read_csv('../pop124.csv'); 
for n,k in(('all',A.x.abs()<800),('rsum>.4',(A.x.abs()<800)&(A.rsum>.4)),('rsum<=.4',(A.x.abs()<800)&(A.rsum<=.4))):
    u=A[k&A.asym.notna()]; print(n,len(u),'|x| vs |asym| rank %.2f p=%.3f'%tuple(spearmanr(u.x.abs(),u.asym.abs())),'signed %.2f p=%.3f'%tuple(spearmanr(u.x,u.asym)))
