import ellc,numpy as np
from scipy.optimize import least_squares
def prof(x,d,G):
    u=np.clip(abs(x/d),0,20); return 1-(1-np.exp(1-np.cosh(u)))**G
def mid(x,y,hw):
    """same symmetric-template midpoint as the pipeline (quadratic background)"""
    def res(p,full=False):
        f=prof(x-p[0],np.exp(p[1]),np.exp(p[2])); xs=x/hw; A=np.stack([np.ones_like(x),xs,xs**2,-f],1); c,*_=np.linalg.lstsq(A,y,rcond=None); return (y-A@c)*1e6
    return min((least_squares(res,[0,np.log(hw*d),0.],x_scale=[hw*.01,.3,.5],bounds=([-hw/2,np.log(hw*.03),-4],[hw/2,np.log(hw*2),5]),xtol=1e-13,ftol=1e-13) for d in(.3,.6)),key=lambda q:q.cost).x[0]
stars=dict(YZ=(4.4672,2.263,1.325,2.525,1.331,9520,6880),V4089=(4.6271,2.584,1.607,3.959,1.605,8433,7361),TVNor=(8.5244,2.05,1.67,1.85,1.56,9120,7798),V396=(5.505,2.4,1.9,2.6,1.78,9225,8550),V2154=(2.6306,1.269,0.754,1.477,0.723,6770,5020),V362=(2.748,1.936,.877,2.0,.86,8200,4950),HD60637=(1.446,1.5,.83,1.7,.8,7200,4900))
import sys
if __name__=='__main__':
    # A: does ellc include light travel?
    P,m1,m2,r1,r2,T1,T2=stars['YZ']; a=4.2066*(P*P*(m1+m2))**(1/3); q=m2/m1; hw=P*np.arcsin((r1+r2)/a)/2/np.pi
    x=np.linspace(-1.7*hw,1.7*hw,600)
    for aa in (None,a):
        kw=dict(radius_1=r1/a,radius_2=r2/a,sbratio=.45,incl=88.3,t_zero=0,period=P,a=aa,q=q,ld_1='quad',ldc_1=[.2,.2],ld_2='quad',ldc_2=[.2,.2],shape_1='roche',shape_2='roche',grid_1='fine',grid_2='fine')
        p=mid(x,ellc.lc(x,**kw),hw); s=mid(x,ellc.lc(x+P/2,**kw),hw); print('ellc a=',aa,'sec-pri-P/2 = %.2f s'%((s-p)*86400),'2a/c(1-q)/(1+q)=%.2f'%(2*a*2.3207*(1-q)/(1+q)))
    kw['a']=None
    for lab,extra in (('heating .5',dict(heat_1=.5,heat_2=.5)),('gdc 1.0/.3',dict(gdc_1=1.,gdc_2=.3)),('l3=.3',dict(light_3=.3))):
        k={**kw,**extra}; print(lab,'%.3f s'%((mid(x,ellc.lc(x+P/2,**k),hw)-mid(x,ellc.lc(x,**k),hw))*86400))
    # B: rotation + beaming seen during eclipse (own pixel model)
    h=6.626e-34;c=2.998e8;kB=1.381e-23;lam=786e-9
    def alpha(T): z=h*c/lam/kB/T; return z*np.exp(z)/(np.exp(z)-1)   # photon-weighted beaming ~ this (dlnF/d(v/c)) approx, +/-1
    for n,(P,m1,m2,r1,r2,T1,T2) in stars.items():
        a=4.2066*(P*P*(m1+m2))**(1/3); hw=P*np.arcsin((r1+r2)/a)/2/np.pi; x=np.linspace(-1.7*hw,1.7*hw,500); out=[]
        g=np.linspace(-1,1,401); X,Y=np.meshgrid(g,g)
        for rb,rf,T,Lo in ((r1,r2,T1,None),(r2,r1,T2,None)):
            rr=X*X+Y*Y; I=np.where(rr<1,1-.4*(1-np.sqrt(np.clip(1-rr,0,1))),0); v=2*np.pi*rb*6.957e8/(P*86400)
            I=I*(1+alpha(T)*(-X)*v/c)  # front star moves toward +X; limb at -X approaches the observer (prograde synchronous spin)
            b=.0; y=np.array([1-(I*((X*rb-a*np.sin(2*np.pi*t/P))**2+(Y*rb-b)**2<rf*rf)).sum()/I.sum() for t in x])
            out.append(mid(x,y,hw)*86400)
        print(n,'spin-beaming shift pri %.2f sec %.2f -> fake delay %.2f s'%(out[0],out[1],out[1]-out[0]),'predicted light travel %.1f'%(2*a*2.3207*(m1-m2)/(m1+m2)))
