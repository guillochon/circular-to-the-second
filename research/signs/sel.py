import numpy as np,pandas as pd
def sel():
    R=pd.read_csv('wfit.csv',dtype={'src':str}); T=pd.read_pickle('T2.pkl').set_index('TIC'); R=R[R.new==1].copy(); R['TIC']=R.sys.str[4:].astype(int); R=R.set_index('TIC').join(T[['P','P3','m1','q','m3','e3','x','xe','e','ee','lt','slt','f16','f50','f84','share','dr']],rsuffix='_t'); R['M']=R.m1*(1+R.q); q=abs(R.Afit)/R.A0
    R['dir']=(abs(R.lr)>np.log(100))&(np.sign(R.lr)==np.sign(R.Afit))&(abs(R.Afit)>3*R.eA)&(q>.5)&(abs(R.Afit)<.65*499*((R.P3/365.25)**2*(R.M+R.m3+1))**(1/3))
    R['det']=(R.e-R['lt'])>3*np.hypot(R.ee,R.slt); H=pd.read_csv('../trip/sample4.csv').set_index('TIC'); w=np.radians(H.om[R.index]); d=np.radians(np.minimum(H.dom[R.index],100)); g=np.random.default_rng(0); R['pw']=[np.mean(np.cos(g.normal(a,b,4000))>0) if np.isfinite(b) else .5 for a,b in zip(w,d)]; R['pw']=np.maximum(R.pw,1-R.pw); R['w']=w.values; return R
if __name__=='__main__':
    R=sel(); A=R.det&(R.e<.01)&(R.f50>1e-5); print('direction known',R.dir.sum(),'| detected, e<.01, f50>1e-5:',A.sum(),'| with direction',(A&R.dir).sum(),'| and cos w sign sure >90%',(A&R.dir&(R.pw>.9)).sum(),'| f50>1e-4',(A&R.dir&(R.pw>.9)&(R.f50>1e-4)).sum(),'| third>20%',(A&R.dir&(R.pw>.9)&(R.share>.2)).sum())
    print(R[A&~R.dir][['ns','lr','Afit','eA','A0','P3','amb']].round(1).to_string())
