import numpy as np,pandas as pd
# damping per resonance crossing after the lock fails: dln e = pi (gamma/w)/(3 e_stall^2), from Zanazzi&Wu eqs for t_orb_min and gamma_diff
def go(P,P0,L,M,R,Lam=300):
    w=2*np.pi/(P*86400); g=L*3.828e33/(M*1.989e33*(R*6.957e10)**2*w*w)*Lam; es=np.minimum(.4*(P/P0)**(31/6),1); return es,g/w,np.pi*g/w/(3*es**2)
for nm,a in {'sun 10 Myr':(6,.4,1,1.26),'2 Msun 5 Myr (L=20,R=2)':(10,20,2,2.)}.items():
    print(nm)
    for P in (1.5,2,2.5,3,4,5,6,8): print('  P=%.1f e_stall=%.1e gamma/w=%.1e dlne/crossing=%.1e'%((P,)+go(P,*a)))
A=pd.read_csv('pop.csv'); c=A[~((abs(A.ec)>4*A.ee)&(abs(A.ec)>1e-4))]; m=c[['m1','m2']].max(axis=1); lim=abs(c.ec)+2*c.ee
for nm,k in {'M<1.3':m<1.3,'M<1.3,P>3':(m<1.3)&(c.P>3),'M>1.3,P>3':(m>=1.3)&(c.P>3),'M>1.3,P>5':(m>=1.3)&(c.P>5),'no mass':m.isna()}.items(): 
    u=c[k]; l=lim[k]; print(nm,len(u),'median lim %.1e'%l.median(),'median stall6/lim %.0f'%np.median(.4*(u.P/6).clip(upper=1.19)**(31/6)/l),'median stall10/lim %.0f'%np.median(.4*(u.P/10)**(31/6)/l), 'log10 p(6d scale) %.0f'%np.log10(2/np.pi*np.arcsin(np.clip(l/np.minimum(.4*(u.P/6)**(31/6),1),0,1))).sum())
