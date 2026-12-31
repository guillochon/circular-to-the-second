"""Forced e cos(omega) for a tilted outer orbit: linear secular (quadrupole + octupole) equations in vector form for small inner e,
with tides, rotation and GR precession, nodal precession of the inner orbit and weak damping; quasi-steady value today."""
import sys; import numpy as np
def frame(i,O):
    X=np.stack([np.cos(O),np.sin(O),0*O],-1); Y=np.stack([-np.cos(i)*np.sin(O),np.cos(i)*np.cos(O),np.sin(i)],-1); return X,Y,np.cross(X,Y)
dot=lambda a,b:(a*b).sum(-1,keepdims=True)
def rot(v,n,a): a=a[...,None]; return v*np.cos(a)+np.cross(n,v)*np.sin(a)+n*dot(n,v)*(1-np.cos(a))
def forced(P,m1,m2,m3,P3,e3,wA,i_in,i_out,dO,gx,damp=.08,turns=14,steps=36,hist=False):
    """arrays broadcast to one shape; angles rad; wA = argument of periastron of the pair's barycentric orbit; gx in units of n. Returns signed e cos w of star 1"""
    P,m1,m2,m3,P3,e3,wA,i_in,i_out,dO,gx=[np.array(a,float) for a in np.broadcast_arrays(P,m1,m2,m3,P3,e3,wA,i_in,i_out,dO,gx)]
    M=m1+m2; al=((P/P3)**2*M/(M+m3))**(1/3); f=1-e3**2; T=m3/M*al**3*f**-1.5; eps=(m1-m2)/M*al*e3/f; g3=.75*P/P3*m1*m2/M**2*al**2/f**2
    Xi,Yi,j0=frame(i_in,dO); Xo,Yo,n=frame(i_out,0*dO); w3=wA+np.pi; u0=np.cos(w3)[...,None]*Xo+np.sin(w3)[...,None]*Yo; c=dot(j0,n)[...,0]
    om=-.75*T*c; c2=.5*(3*c**2-1); g=gx+.75*T; dt=2*np.pi/g/steps; gam=(damp*g)[...,None]; ns=turns*steps; e=np.zeros(P.shape+(3,)); c_=c[...,None]; T_=T[...,None]; ep=eps[...,None]; H=[]
    def rhs(e,t):
        j=rot(j0,n,om*t); u=rot(u0,n,g3*c2*t); q=.75*T_*(c_*np.cross(e,n)+2*np.cross(j,e)-5*dot(e,n)*np.cross(j,n)); o=-75/64*ep*T_*((c_**2-.2)*np.cross(j,u)+2*c_*dot(j,u)*np.cross(j,n))
        return q+o+gx[...,None]*np.cross(j,e)-gam*(e-0)-0
    for k in range(ns):
        t=(k-ns)*dt; h=dt[...,None]; a=rhs(e,t); b=rhs(e+h/2*a,t+dt/2); d=rhs(e+h/2*b,t+dt/2); f_=rhs(e+h*d,t+dt); e=e+h/6*(a+2*b+2*d+f_)
        if hist: H.append(e.copy())
    v=-dot(e,Xi)[...,0]; r=(v,np.sqrt(dot(e,e))[...,0],np.degrees(np.arccos(np.clip(c,-1,1)))); return r+(H,) if hist else r
if __name__=='__main__':
    import os,importlib.util as U; os.chdir('..'); sp=U.spec_from_file_location('ps','third/popsim.py'); ps=U.module_from_spec(sp); sp.loader.exec_module(ps); os.chdir('ast')
    # check: coplanar limit against the closed formula
    P,m1,m2,m3,P3,e3=3.,1.4,1.1,.6,300.,.4; gx=ps.prec(P,m1,m2,.22); w=np.radians(np.array([0.,40,120,250])); i=np.full(4,np.pi/2)
    v,e,t=forced(P,m1,m2,m3,P3,e3,w,i,i,0*w,gx); ef=ps.ef(P,m1,m2,.22,m3,P3,e3); print('coplanar check, vector/formula',(v/(ef*np.cos(w))).round(3),(e/ef).round(3),'tilt',t)
    # V818 Tau
    r=ps.A.set_index('sys').loc['V818 Tau']; m1,m2=1.0245,.7426; k1,k2=ps.kaps(m1),ps.kaps(m2); P,P3=5.6092141,3077.8; M=m1+m2; a=4.2083*(M*P*P)**(1/3); r1,r2=.9226/a,.7388/a
    gx=3*4.925e-6*M/(a*2.3208)+15*(k1*r1**5*m2/m1+k2*r2**5*m1/m2)+k1*r1**5*(1+m2/m1)+k2*r2**5*(1+m1/m2)
    dO=np.radians(np.arange(0,360,5.)); 
    for lab,ii in(('i_in=85.66',85.66),('i_in=94.34',94.34)):
        v,e,t=forced(P,m1,m2,.261,P3,.354,np.radians(24.7),np.radians(ii),np.radians(64.9),dO,gx); al=((P/P3)**2*M/(M+.261))**(1/3); print(lab,'triple/other precession rate %.3f'%(.75*.261/M*al**3*(1-.354**2)**-1.5/gx),'min tilt %.0f'%t.min()); o=np.argsort(t)
        v=np.where(e<.01,v,np.nan); print('unstable or e>0.01 for tilts',np.round([t[e>=.01].min(),t[e>=.01].max()],0))
        for lo in range(20,161,10):
            q=(t>=lo)&(t<lo+10)
            if q.any(): print('  tilt %d-%d: e cos w (1e-4) %.2f to %.2f'%(lo,lo+10,np.nanmin(v[q])*1e4,np.nanmax(v[q])*1e4),end=';')
        print('\n  measured %.2f+-%.2f; share of node angles within 20%% %.2f, max %.2f'%(r.ec*1e4,r.ee*1e4,np.mean(abs(v/r.ec-1)<.2),np.nanmax(v)*1e4))
