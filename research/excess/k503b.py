import sys; sys.path[:0]=['..','.']; import numpy as np; from timing import *; from scipy.optimize import least_squares
z=np.load('../kep/5039441.npz'); t,y,q=z['t'],z['y'],z['q']; P=2.1513832; hw=P*.215/2/np.pi*1.15; cad=.0204336; out=[]
yn=y.copy(); 
for a in np.unique(q): yn[q==a]/=np.median(y[q==a])
# global phase of the primary
ph=t/P%1; b=np.array([np.median(yn[(ph*150).astype(int)==j]) for j in range(150)]); p0=(b.argmin()+.5)/150; print('primary phase',p0)
# stack-based template in thirds of the data: cubic-spline free template from a folded curve, iterated with the times
import warnings; warnings.filterwarnings('ignore')
def ecl(off):
    E=[]
    for n in range(int(t[0]//P),int(t[-1]//P)+1):
        T0=(n+p0+off)*P; m=abs(t-T0)<hw*1.9
        if m.sum()>=int(3.8*hw/cad*.85): E.append((n,t[m]-T0,yn[m]))
    return E
RES={}
for nm,off in(('pri',0.),('sec',.5)):
    E=ecl(off); sh={n:0. for n,_,_ in E}; 
    for it in range(6):
        X=np.concatenate([x-sh[n] for n,x,_ in E]); Y=np.concatenate([v/np.median(v[abs(x-sh[n])>hw*1.15]) for n,x,v in E]); X2=np.r_[X,-X]; Y2=np.r_[Y,Y]; g=np.linspace(-2.2*hw,2.2*hw,141); w=g[1]-g[0]; T_=np.array([np.median(Y2[abs(X2-c)<w*.7]) for c in g]); T_=np.where(np.isfinite(T_),T_,1); T_=np.convolve(np.pad(T_,1,'edge'),[.2,.6,.2],'valid'); D=np.gradient(T_,g); N={}
        for n,x,v in E:
            s=sh[n]; u=x-s; v=v/np.median(v[abs(u)>hw*1.15]); A=np.stack([np.ones_like(u),u/hw,np.interp(u,g,T_)-1,-np.interp(u,g,D)],1); c=np.linalg.lstsq(A,v-0,rcond=None)[0]; r=v-A@c; sg=max(1.4826*np.median(abs(r)),2e-4); C=np.linalg.pinv(A.T@A)*sg**2; ds=np.clip(c[3]/c[2],-hw/3,hw/3); N[n]=(s+ds,np.sqrt(C[3,3])/abs(c[2]),c[2]); sh[n]=s+.8*ds
        md=np.median(list(sh.values())) 
    a=np.array([(n,(n+p0+off)*P+N[n][0],max(N[n][1],3e-5),N[n][2]) for n in N]); ok=(abs(a[:,3]-np.median(a[:,3]))<.25)&(a[:,2]<np.median(a[:,2])*3); RES[nm]=a[ok]; print(nm,ok.sum(),'median err s',np.median(a[ok,2])*86400)
p,s=RES['pri'],RES['sec']; np.savez('k503_times.npz',p=p,s=s)
def kep(M,e):
    M=(M+np.pi)%(2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(25): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def mod(v,n,sec):
    T0,PP,x,A,P3,tp,e,w,D=v; tt=T0+PP*(n+.5*sec); M=2*np.pi*(tt-tp)/P3; E=kep(M,e); X=np.cos(E)-e; Yy=np.sqrt(1-e*e)*np.sin(E); nu=np.arctan2(Yy,X); m=(M+np.pi)%(2*np.pi)-np.pi; dy=((nu-m+np.pi)%(2*np.pi)-np.pi)+e*np.sin(nu); return tt+(x*sec+A*(X*np.sin(w)+Yy*np.cos(w))+D*dy)/86400
def res(v): return np.r_[(p[:,1]-mod(v,p[:,0],0))/np.hypot(p[:,2],4/86400),(s[:,1]-mod(v,s[:,0],1))/np.hypot(s[:,2],4/86400)]
B=None; f=np.polyfit(p[:,0],p[:,1],1)
for tp in np.linspace(p[0,1],p[0,1]+675,8):
    for w in(0,2.,4.):
        r=least_squares(res,[f[1],f[0],-300,150,675,tp,.35,w,5],x_scale=[1e-3,1e-6,20,30,5,40,.05,.4,3],loss='soft_l1',bounds=([-np.inf,2,-2000,0,600,-1e5,0,-20,-300],[np.inf,2.3,2000,2000,760,1e5,.9,20,300])); 
        if B is None or r.cost<B.cost: B=r
C=np.linalg.pinv(B.jac.T@B.jac)*max(1,2*B.cost/(len(B.fun)-9)); e_=np.sqrt(np.diag(C)); 
for n_,a_,b_ in zip('T0 P x A P3 tp e3 w Ddyn'.split(),B.x,e_): print('%-5s %.6f +- %.6f'%(n_,a_,b_))
print('chi2/dof',2*B.cost/(len(B.fun)-9)); r=res(B.x); 
for k in range(4): 
    m=lambda a:(a[:,1]>p[0,1]+k*365)&(a[:,1]<p[0,1]+(k+1)*365); print('year',k,'x= %.1f'%(B.x[2]+86400*(np.average((s[:,1]-mod(B.x,s[:,0],1))[m(s)],weights=1/s[m(s),2]**2)-np.average((p[:,1]-mod(B.x,p[:,0],0))[m(p)],weights=1/p[m(p),2]**2))),end=' ')
