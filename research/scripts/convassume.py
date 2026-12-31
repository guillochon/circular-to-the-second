"""How the ceiling on convective excitation depends on its assumptions, for every detection above 1e-4.
Profiles: polytropes n=1.5, 2, 2.5, 3 (n=3 is close to a star with a radiative envelope), luminosity following mass or all released at the centre.
sum: Phinney's sum (damping by all layers). layer: energy of the single most energetic eddy, H^3 rho v^2/(4 pi), at any depth: no choice of
convective layers, or of a common weight for slow eddies in excitation and damping, can exceed it. H = density scale height, capped at r."""
import sys,os,numpy as np,pandas as pd; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import convection as c; R=H+'/../../paper/data/'
def lane(n):
    h=1e-3; xi,th,dt=h,1-h*h/6,-h/3; o=[]
    while th>1e-4 and xi<20: o.append((xi,th,dt)); k=lambda x,t,d:-max(t,0)**n-2*d/x; d2=dt+.5*h*k(xi,th,dt); t2=th+.5*h*dt; dt+=h*k(xi+.5*h,t2,d2); th+=h*d2; xi+=h
    return np.array(o)
PL={n:lane(n) for n in(1.5,2.,2.5,3.)}
def prof(n,M,Rr,L,central):
    q=PL[n]; x1=q[-1,0]; mu=-x1**2*q[-1,2]; al=Rr*c.Rs/x1; rc=M*c.Ms/(4*np.pi*al**3*mu); r=q[:,0]*al; rho=rc*q[:,1]**n; Hr=np.minimum(-al*q[:,1]/q[:,2]/n,r); m=1. if central else -q[:,0]**2*q[:,2]/mu; return r,rho,Hr,(L*c.Ls*m/(4*np.pi*r**2*rho))**(1/3)
if __name__=='__main__':
    Tm=c.T; Z=pd.read_csv(R+'pop_dr4.csv'); Z=Z[Z.ec.abs()>4*Z.ee]; Z['det']=Z.ec.abs(); C=['P','m1','m2','rsum','det']
    A=pd.concat([Z[C]]+[pd.read_csv(R+f).query('det').assign(m2=lambda d:d.m1*d.q,rsum=lambda d:d.rs).drop(columns='det').rename(columns={'e':'det'})[C] for f in('triples_measured.csv','triples_new.csv')],ignore_index=True); A=A[A.det>1e-4]
    for n in [float(x) for x in sys.argv[1:]] or PL:
        for cen in(0,1):
            o=[]
            for r in A.itertuples():
                a=4.2083*((r.m1+r.m2)*r.P**2)**(1/3); m1,m2=max(r.m1,r.m2),min(r.m1,r.m2); k=(m2/m1)**.8; w=2*np.pi/r.P/c.day; b=np.zeros(4)
                for m,x in((m1,1/(1+k)),(m2,k/(1+k))):
                    Rr=r.rsum*a*x; Te=np.interp(m,Tm.M,Tm['T']); s=prof(n,m,Rr,Rr**2*(Te/5772)**4,cen); y=s[2]**3*s[1]*s[3]**2/4/np.pi
                    b=np.maximum(b,[c.ecc(e,r.P,m1,m2) for e in(c.E(*s),y.max(),(y/(1+w*s[2]/s[3])).max(),(y/(1+(w*s[2]/s[3])**2)).max())])
                o.append(b/r.det)
            o=np.array(o); print(f'n={n} L {"central" if cen else "by mass"}: ceiling/measured, max (median), number>=1, number>0.5:',*[f'{t} {o[:,i].max():.2f} ({np.median(o[:,i]):.3f}) {(o[:,i]>=1).sum()} above .5: {(o[:,i]>.5).sum()}' for i,t in enumerate(('sum','layer','layer, slow eddies weighted linearly','same squared'))],'| N',len(o),flush=True)
            j=np.argsort(-o[:,1])[:3]; print('   largest:',[(round(A.P.iloc[i],2),round(A.m1.iloc[i],2),round(A.rsum.iloc[i],2),'%.1e'%A.det.iloc[i],round(o[i,1],2)) for i in j])
