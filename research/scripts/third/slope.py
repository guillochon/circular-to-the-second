"""offset x when each sector has its own local period (common slope for both eclipses), against the fixed-period value"""
import json,numpy as np,pandas as pd
R=json.load(open('etv.json')); A=pd.read_csv('pop124.csv'); A['sys']=[s if not str(s).isdigit() else 'TIC '+str(s) for s in A.sys]; A=A.set_index('sys'); o=[]
for n,r in R.items():
    if n not in A.index: continue
    z=np.array(r['raw']); X=[];E=[];X0=[];E0=[];sl=[]
    for s in np.unique(z[:,0]):
        q=z[z[:,0]==s]; a=q[q[:,4]==0]; b=q[q[:,4]==1]
        if len(a)<2 or len(b)<2: continue
        ok=np.ones(len(q),bool)
        for w in(0,1):
            m=q[:,4]==w; md=np.median(q[m,2]); ok&=~(m&(abs(q[:,2]-md)>5*max(1.4826*np.median(abs(q[m,2]-md)),np.median(q[m,3]))))
        q=q[ok]; t=q[:,1]-q[:,1].mean(); B=np.stack([np.ones(len(q)),q[:,4],t],1); c,*_=np.linalg.lstsq(B,q[:,2],rcond=None); c0,*_=np.linalg.lstsq(B[:,:2],q[:,2],rcond=None)
        v=max(((q[:,2]-B@c)**2).sum()/max(len(q)-3,1),np.median(q[:,3])**2); C=np.linalg.inv(B.T@B)*v; X.append(c[1]);E.append(C[1,1]**.5);X0.append(c0[1]);E0.append(np.sqrt(v*np.linalg.inv(B[:,:2].T@B[:,:2])[1,1]));sl.append((c[2],C[2,2]**.5))
    if not X: continue
    X,E,X0,E0=map(np.array,(X,E,X0,E0)); w=1/E**2; w0=1/E0**2; sl=np.array(sl); k=np.pi/2/A.P[n]/86400
    o.append(dict(sys=n,P=A.P[n],ec=A.ec[n]*1e5,ee=A.ee[n]*1e5,fixed=(X0*w0).sum()/w0.sum(),local=(X*w).sum()/w.sum(),el=w.sum()**-.5,maxslope=np.abs(sl[:,0]).max(),sig=np.abs(sl[:,0]/sl[:,1]).max()))
T=pd.DataFrame(o); T['shift']=T.local-T.fixed; T['shift_e5']=T['shift']*np.pi/2/T.P/86400*1e5; T.to_csv('third/slope.csv',index=False)
print(len(T),'median |shift| s',T['shift'].abs().median().round(2),'90%',T['shift'].abs().quantile(.9).round(2)); print(T.sort_values('sig',ascending=False).head(16).round(2).to_string()); print(T.sort_values('shift',key=abs,ascending=False).head(12).round(2).to_string())
