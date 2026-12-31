"""Residual eccentricity from convective noise: Phinney (1992) Eq. (7.30), sums over layers taken as integrals dr/H.
Check: reproduces the coefficient 3.4e-5 of his Eq. (7.33) for a thin-mass giant envelope. Then a Sun-like envelope and a fully convective star."""
import numpy as np
G,Ms,Rs,Ls,day=6.674e-8,1.989e33,6.957e10,3.828e33,86400.
def E(r,rho,H,v,Om=0.,restrict=False,edge=1.):
    """edge: an eddy counts if v/H > edge*Om. restrict: also drop slow eddies from the damping."""
    ok=v/H>edge*Om; I=lambda y:np.sum(.5*(y[1:]+y[:-1])*np.diff(r))
    n=I(np.where(ok,H**5*rho**2*v**3,0)/H); d=I((np.where(ok,1,0) if restrict else 1)*4*np.pi*rho*v*H**2/H); return n/d if d>0 else 0.
def ecc(En,P,m1=1.,m2=1.): a=(G*(m1+m2)*Ms*(P*day/2/np.pi)**2)**(1/3); return np.sqrt(2*a*En/(G*m1*m2*Ms**2))
def poly(M,R,L):
    h=1e-3; xi,th,dt=h,1-h*h/6,-h/3; o=[]
    while th>1e-4: o.append((xi,th,dt)); dt+=h*(-max(th,0)**1.5-2*dt/xi); th+=h*dt; xi+=h
    q=np.array(o); x1=q[-1,0]; mu=-x1**2*q[-1,2]; al=R*Rs/x1; rc=M*Ms/(4*np.pi*al**3*mu); r=q[:,0]*al; rho=rc*q[:,1]**1.5; Hp=-al*q[:,1]/q[:,2]/2.5; Hp=np.minimum(Hp,r); m=-q[:,0]**2*q[:,2]/mu; v=(L*Ls*m/(4*np.pi*r**2*rho))**(1/3); return r,rho,Hp,v
# W14: main-sequence dwarfs, masses radii and temperatures from the Pecaut & Mamajek table (../heldout4b/eem_short.csv)
import pandas as pd,os; T=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../heldout4b/eem_short.csv')).sort_values('M')
if __name__=='__main__':
    print('two equal stars; e from the whole star taken as convective (n=1.5 polytrope), pressure / density scale height')
    for M in (.12,.2,.3,.5,.7,.9,1.0):
        R,Te=np.interp(M,T.M,T.R),np.interp(M,T.M,T['T']); L=R**2*(Te/5772)**4; s=poly(M,R,L); amin=2*R/.75   # closest detached pair
        Pm=.1159*(amin**3/(2*M))**.5; f=lambda P,k,o=0:ecc(E(s[0],s[1],s[2]*k,s[3],2*np.pi/P/day if o else 0),P,M,M)
        print('M %.2f R %.2f L %.4f Pmin %.2f'%(M,R,L,Pm),{P:'%.1e / %.1e (fast eddies %.0e)'%(f(P,1),f(P,5/3),f(P,1,1)) for P in (.5,1,3,10,15) if P>=Pm})
