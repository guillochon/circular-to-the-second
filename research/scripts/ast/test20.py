import pandas as pd,numpy as np
from scipy.stats import rankdata
from math import comb
T=pd.read_csv('pred.csv'); g=np.random.default_rng(0); T['a']=T.ec.abs(); T['d']=T.a>3*T.ee; T.to_csv('pred20.csv',index=False)
print(T[['sys','P','q','sq','P3','e3','e3e','i3','tmin','sig','m3','W','dW','sgn','s','ef','lo','pc','hi','t16','t50','t84','sv','ec','ee','d','wob']].round(2).to_string())
def perm(x,y,n=100000):
    a=rankdata(x)-(len(x)+1)/2; b=rankdata(y)-(len(y)+1)/2; r=(a@b)/np.sqrt((a@a)*(b@b)); B=np.stack([g.permutation(b) for _ in range(20000)]); z=B@a/np.sqrt((a@a)*(b@b)); return round(r,2),round((1+(z>=r-1e-12).sum())/20001,5)
for nm,u in(('all',T),('sig>20',T[T.sig>20]),('no 220397947',T[T.sys!='TIC 220397947']),('ee<7',T[T.ee<7]),('unflagged',T[T['flags']==0])):
    k=int(u.d.sum()); top=int(u.sort_values('pc',ascending=False).d.iloc[:k].sum()); print(nm,len(u),'detected',k,'in top',top,'chance %.1e'%(sum(comb(k,j)*comb(len(u)-k,k-j) for j in range(top,k+1))/comb(len(u),k)),'| spearman pred-|ec|',perm(u.pc,u.a),'in units of error',perm(u.pc/u.ee,u.a/u.ee),'P/P3 alone',perm(u.wob,u.a))
n=T[~T.d]; print('nondetected',len(n),'max pred',n.pc.max(),'rms z',np.sqrt(np.mean((n.ec/n.ee)**2)))
