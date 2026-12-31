"""KIC 5039441: search the Kepler eclipse times for a fourth body, and compare the limit with what is needed to force e cos w = 0.0026"""
import re,numpy as np; src=open('k503c.py').read().split("off=p[0,1]")[0]; exec(src)
off=p[0,1]-p[0,0]*P0; from scipy.optimize import least_squares
def res(v): return np.r_[(p[:,1]-mod(v,p[:,0],0))/np.hypot(p[:,2],3/86400),(s[:,1]-mod(v,s[:,0],1))/np.hypot(s[:,2],3/86400)]
r=min((least_squares(res,[off,P0,-300,.39,676.5,-1785,.24,w],x_scale=[1e-3,1e-6,20,.1,5,40,.05,.4],loss='soft_l1') for w in(5.9,2.8)),key=lambda a:a.cost); v=r.x; print('m3 %.3f e3 %.3f x %.1f'%(v[3],v[6],v[2]))
t=np.r_[p[:,1],s[:,1]]; y=86400*np.r_[p[:,1]-mod(v,p[:,0],0),s[:,1]-mod(v,s[:,0],1)]; e=np.r_[np.hypot(p[:,2]*86400,3),np.hypot(s[:,2]*86400,3)]; ok=abs(y-np.median(y))<5*e; t,y,e=t[ok],y[ok],e[ok]; w=1/e; L=np.r_[np.zeros(len(p)),np.ones(len(s))][ok]; B=np.stack([np.ones_like(t),t-t.mean(),L],1)
def amp(f,yy):
    out=[]; Qm,_=np.linalg.qr(B*w[:,None]); r0=yy*w; r0=r0-Qm@(Qm.T@r0)
    for x in f: c,s_=np.cos(2*np.pi*x*t)*w,np.sin(2*np.pi*x*t)*w; A=np.stack([c,s_],1); A=A-Qm@(Qm.T@A); k,*_=np.linalg.lstsq(A,r0,rcond=None); out.append((np.hypot(*k),r0@A@k))
    return np.array(out)
f=np.linspace(1/300,1/8,2600); a=amp(f,y); g=np.random.default_rng(0); mx=[amp(f[::2],g.permutation(y/e)*e)[:,1].max() for _ in range(40)]; i=a[:,1].argmax(); print('scatter of primaries %.1f s; best period %.1f d, amplitude %.2f s, power %.1f; 95%% false-alarm power %.1f, FAP %.2f'%(np.std(y[L==0]),1/f[i],a[i,0],a[i,1],np.quantile(mx,.95),np.mean(np.array(mx)>=a[i,1])))
top=np.argsort(-a[:,1])[:200]; seen=[]; 
for j in top:
    if all(abs(f[j]-h)>2/1470 for h in seen): seen.append(f[j]); print('  peak P=%.2f d A=%.2f s power %.1f'%(1/f[j],a[j,0],a[j,1]))
    if len(seen)>5: break
M=1.6; D=.366; gx=1.12e-5; m3=v[3]; g13=.75*m3/M*((P0/v[4])**2*M/(M+m3))*(1-v[6]**2)**-1.5
print('P4(d) e4  mass needed (MJup) for e=0.0026 | light-travel, dynamical amplitude (s) | 3-sigma limit (s)')
for P4 in(10,15,20,30,45,60,80,100,130):
    lim=np.median(a[abs(1/f-P4)<P4*.08,0])*2.5
    for e4 in(.05,.2,.4):
        m=np.geomspace(1e-5,1,600); al=((P0/P4)**2*M/(M+m))**(1/3); q=1-e4**2; ef=15/16*m/M*D*al**4*e4*q**-2.5/(g13+gx+.75*m/M*al**3*q**-1.5); j=np.where(ef>=.0026)[0]
        if not len(j): print(P4,e4,'cannot reach (max %.4f)'%ef.max()); continue
        m4=m[j[0]]; print(P4,e4,'%.1f'%(m4*1047),'| %.2f %.2f'%(499*(P4/365.25)**(2/3)*m4/(M+m4)**(2/3),86400*P0**2/(2*np.pi*P4)*m4/(M+m4)*q**-1.5*3*e4),'| %.2f'%lim)
