"""Bounds on convective excitation that need no stellar structure. Eddy energy y = H^3 rho v^2/(4 pi), mixing length rho v^3 = L(r)/(4 pi r^2), H <= r, L(r) <= L.
A (all eddies): density falling outward gives rho <= 3M/(4 pi r^3), so y <= (3M/(4 pi))^(1/3) (R L)^(2/3) / (4 pi)^(5/3).
B (slow eddies weighted by v/(w H)): y v/(w H) = H^2 L(r)/(16 pi^2 r^2 w) <= L P/(32 pi^3). No density enters."""
import sys,os,numpy as np,pandas as pd; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import convection as c,convassume as ca; R=H+'/../../paper/data/'; pi=np.pi
A=lambda M,Rr,L:(3*M*c.Ms/4/pi)**(1/3)*(Rr*c.Rs*L*c.Ls)**(2/3)/(4*pi)**(5/3)
B=lambda P,L:L*c.Ls*P*c.day/32/pi**3
Tm=c.T; Z=pd.read_csv(R+'pop_dr4.csv'); Z=Z[Z.ec.abs()>4*Z.ee]; Z['det']=Z.ec.abs(); C=['P','m1','m2','rsum','det']
D=pd.concat([Z[C]]+[pd.read_csv(R+f).query('det').assign(m2=lambda d:d.m1*d.q,rsum=lambda d:d.rs).drop(columns='det').rename(columns={'e':'det'})[C] for f in('triples_measured.csv','triples_new.csv')],ignore_index=True); D=D[D.det>1e-4]
for fl in(1,2,4):   # luminosity too low by this factor
    o=[]; chk=0
    for r in D.itertuples():
        a=4.2083*((r.m1+r.m2)*r.P**2)**(1/3); m1,m2=max(r.m1,r.m2),min(r.m1,r.m2); k=(m2/m1)**.8; b=np.zeros(2); w=2*pi/r.P/c.day
        for m,x in((m1,1/(1+k)),(m2,k/(1+k))):
            Rr=r.rsum*a*x; L=fl*Rr**2*(np.interp(m,Tm.M,Tm['T'])/5772)**4; b=np.maximum(b,[A(m,Rr,L),B(r.P,L)])
            if fl==1:
                for n in(1.5,3.): s=ca.prof(n,m,Rr,L,1); y=s[2]**3*s[1]*s[3]**2/4/pi; chk=max(chk,y.max()/A(m,Rr,L),(y*np.minimum(1,s[3]/w/s[2])).max()/B(r.P,L))
        o.append([c.ecc(e,r.P,m1,m2)/r.det for e in b])
    o=np.array(o); print('L x',fl,'| polytropes/bound (must be <=1): %.3f'%chk if fl==1 else '',*[f'| {t}: max {o[:,i].max():.2f} median {np.median(o[:,i]):.3f} >=1: {(o[:,i]>=1).sum()} >0.5: {(o[:,i]>.5).sum()}' for i,t in enumerate(('A all eddies','B slow weighted'))])
    if fl==1: E=D.assign(A=o[:,0],B=o[:,1]).sort_values('A'); print(E.tail(6).round(5).to_string())
