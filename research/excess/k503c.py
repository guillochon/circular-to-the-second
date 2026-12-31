"""KIC 5039441: one third-star mass sets the light-travel and the dynamical delays; Gaia outer orbit as a prior or not"""
import numpy as np; from scipy.optimize import least_squares
z=np.load('k503_times.npz'); p,s=z['p'],z['s']; M=1.60; P0=2.1513832; T0G=936.875+0
def kep(M,e):
    M=(M+np.pi)%(2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(25): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def mod(v,n,sec):
    T0,PP,x,m3,P3,tp,e,w=v; tt=T0+PP*(n+.5*sec); m=2*np.pi*(tt-tp)/P3; E=kep(m,e); X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); nu=np.arctan2(Y,X); mm=(m+np.pi)%(2*np.pi)-np.pi; dy=((nu-mm+np.pi)%(2*np.pi)-np.pi)+e*np.sin(nu)
    A=499.005*(P3/365.25)**(2/3)*m3/(M+m3)**(2/3); D=86400*P0**2/(2*np.pi*P3)*m3/(M+m3)*(1-e*e)**-1.5; return tt+(x*sec+A*(X*np.sin(w)+Y*np.cos(w))+D*dy)/86400
off=p[0,1]-p[0,0]*P0
for lab,pr in(('free',0),('Gaia prior on P3, tp, e3, w',1)):
    best=[]
    for tp in ([936.875-4.64-675.67*3] if pr else np.linspace(-1900,-1230,8)):
        for w in(np.radians([169.8,349.8]) if pr else (0,1.6,3.1,4.7)):
            def res(v):
                r=np.r_[(p[:,1]-mod(v,p[:,0],0))/np.hypot(p[:,2],4/86400),(s[:,1]-mod(v,s[:,0],1))/np.hypot(s[:,2],4/86400)]
                return np.r_[r,(v[4]-675.67)/1.28,(v[5]-(936.875-4.64-3*v[4]))/6.2,(v[6]-.367)/.021,(v[7]-w)/.061] if pr else r
            try: r=least_squares(res,[off,P0,-300,.6,675.7,tp,.3,w],x_scale=[1e-3,1e-6,20,.1,5,40,.05,.4],bounds=([-np.inf,2,-2000,0.01,600,-1e5,0,-20],[np.inf,2.3,2000,8,760,1e5,.9,20]),loss='soft_l1')
            except Exception as ex: print(ex); continue
            best.append(r)
    best.sort(key=lambda r:r.cost)
    for r in best[:2]:
        nn=len(p)+len(s)-8; c2=2*r.cost/nn; J=r.jac; J=J/np.maximum(np.linalg.norm(J,axis=0),1e-30); C=np.linalg.pinv(J.T@J)*max(1,c2)/np.outer(np.linalg.norm(r.jac,axis=0),np.linalg.norm(r.jac,axis=0)); e_=np.sqrt(np.diag(C)); print(lab,'chi2/dof %.3f cost %.1f'%(c2,r.cost),' '.join('%s=%.4f±%.4f'%q for q in zip('x m3 P3 tp e3 w'.split(),r.x[2:],e_[2:])))
