import json,numpy as np
K=json.load(open('wsl/k8.json'));R=json.load(open('resD_sap.json')); o={}
for n,k in K.items():
    r=R[n][0];P=r['P'];w=np.arcsin(k['r1']+k['r2'])/2/np.pi; A=[]
    for s in k['secs']:
        z=np.load(f"lc/{k['tic']}_{s}.npz"); t=z['t'];y=z['sap'].astype(float); g=np.isfinite(y)&(y>0);t,y=t[g],y[g]/np.median(y[g]); ph=((t-r['Tpri'])/P)%1
        m=(abs((ph+.5)%1-.5)>1.1*w)&(abs(ph-.5)>1.1*w); t,y,ph=t[m],y[m],ph[m]; cut=np.flatnonzero(np.diff(t)>1); seg=np.searchsorted(cut,np.arange(len(t)),side='left'); C=[]
        for i in range(len(cut)+1):
            q=seg==i; u=np.zeros(len(t)); 
            if q.sum()<50: continue
            u[q]=2*(t[q]-t[q].min())/np.ptp(t[q])-1
            C+=[q*u**d for d in range(4)]
        M=np.stack(C+[f(2*np.pi*h*ph) for h in(1,2) for f in(np.sin,np.cos)],1); g=np.ones(len(t),bool)
        for _ in range(4): c=np.linalg.lstsq(M[g],y[g],rcond=None)[0]; q=y-M@c; g=abs(q)<4*1.4826*np.median(abs(q[g]))
        A.append(c[-4:]*1e6)
    A=np.array(A); o[n]=dict(med=np.median(A,0).tolist(),sd=A.std(0).tolist()); print(n,'sin,cos,sin2,cos2 ppm',np.median(A,0).round(),'sector sd',A.std(0).round())
json.dump(o,open('wsl/ooe.json','w'))
