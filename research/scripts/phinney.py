"""Residual eccentricity from convective noise: Phinney (1992) Eq. (7.30), sums over layers taken as integrals dr/H.
Check: reproduces the coefficient 3.4e-5 of his Eq. (7.33) for a thin-mass giant envelope. Then a Sun-like envelope and a fully convective star."""
import numpy as np
G,Ms,Rs,Ls,day=6.674e-8,1.989e33,6.957e10,3.828e33,86400.
def E(r,rho,H,v,Om=0.,restrict=False,edge=1.):
    """edge: an eddy counts if v/H > edge*Om. restrict: also drop slow eddies from the damping."""
    ok=v/H>edge*Om; I=lambda y:np.sum(.5*(y[1:]+y[:-1])*np.diff(r))
    n=I(np.where(ok,H**5*rho**2*v**3,0)/H); d=I((np.where(ok,1,0) if restrict else 1)*4*np.pi*rho*v*H**2/H); return n/d if d>0 else 0.
def ecc(En,P,m1=1.,m2=1.): a=(G*(m1+m2)*Ms*(P*day/2/np.pi)**2)**(1/3); return np.sqrt(2*a*En/(G*m1*m2*Ms**2))
# 1. giant envelope, Eq. (7.31); units R=L=Menv=1
x=np.linspace(1e-4,1-1e-4,200001); rho=(1/x-1)**1.5*4/np.pi**2; H=.4*(1-x)*x
for h in (.4,2/3):   # pressure or density scale height
    H=h*(1-x)*x; v=(np.pi/16)**(1/3)*(x/(1-x))**.5*x**(-2/3)
    print('giant coefficient, H=%.2f(R-r)r/R: %.2e (paper 3.4e-5)'%(h,E(x,rho,H,v)))
# 2. isentropic envelope of the Sun: base at 0.713 R, density 0.19 g/cm3 there
def sun(M=1.,R=1.,L=1.,rb=.713,rhob=.19,top=.995):
    r=np.linspace(rb,top,40001)*R*Rs; T=1/r-1/(R*Rs); rho=rhob*(T/T[0])**1.5; Hp=.4*(1/r-1/(R*Rs))*r*r; v=(L*Ls/(4*np.pi*r**2*rho))**(1/3); return r,rho,Hp,v
def allE(r,rho,H,v): return np.sum(.5*(4*np.pi*r**2*rho*v**2)[1:]*np.diff(r))
for nm,k in {'Hp':1.,'Hrho':5/3}.items():
    r,rho,Hp,v=sun(); H=Hp*k; print(nm,'Sun: envelope mass %.3f'%(np.sum((4*np.pi*r**2*rho)[1:]*np.diff(r))/Ms),'v base %.0f cm/s'%v[0],'turnover 2pi H/v at base %.0f d, H/v %.0f d'%(2*np.pi*H[0]/v[0]/day,H[0]/v[0]/day),'whole-envelope e(3 d) %.1e'%ecc(allE(r,rho,H,v),3))
    for P in (1,2,3,5,10,15):
        Om=2*np.pi/P/day; print('  P %2d'%P,'all layers %.1e'%ecc(E(r,rho,H,v),P),'fast only %.1e'%ecc(E(r,rho,H,v,Om),P),'fast only, damping too %.1e'%ecc(E(r,rho,H,v,Om,True),P))
# 3. fully convective pre-main-sequence star (n=1.5 polytrope)
def poly(M,R,L):
    h=1e-3; xi,th,dt=h,1-h*h/6,-h/3; o=[]
    while th>1e-4: o.append((xi,th,dt)); dt+=h*(-max(th,0)**1.5-2*dt/xi); th+=h*dt; xi+=h
    q=np.array(o); x1=q[-1,0]; mu=-x1**2*q[-1,2]; al=R*Rs/x1; rc=M*Ms/(4*np.pi*al**3*mu); r=q[:,0]*al; rho=rc*q[:,1]**1.5; Hp=-al*q[:,1]/q[:,2]/2.5; Hp=np.minimum(Hp,r); m=-q[:,0]**2*q[:,2]/mu; v=(L*Ls*m/(4*np.pi*r**2*rho))**(1/3); return r,rho,Hp,v
for nm,(M,R,L) in {'2 Msun, R 4, L 10':(2,4,10),'1 Msun, R 2, L 1.5':(1,2,1.5)}.items():
    s=poly(M,R,L); print(nm,{P:'all %.1e fast %.1e'%(ecc(E(*s),P,M,M),ecc(E(*s,2*np.pi/P/day),P,M,M)) for P in (3,5,10)})
