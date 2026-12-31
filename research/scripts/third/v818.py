import sys; sys.path.insert(0,'third'); import popsim as p,numpy as np
g=np.random.default_rng(3); n=200000; r=p.A.set_index('sys').loc['V818 Tau']; W=lambda a,b:g.normal(a,b,n)
m1,m2=1.0245,.7426; M=m1+m2
for lab,I in (('edge-on outer orbit',np.full(n,90.)),('i_AB=64.9 (Torres+2026), formula still coplanar',W(64.9,1.1))):
    e3=W(.354,.017); w=np.radians(W(24.7,2.9)); f=W(.1474,.0030)/np.sin(np.radians(I)); m3=np.full(n,.25)
    for _ in range(40): m3=f*(M+m3)**(2/3)
    r1,r2=W(.9226,.015),W(.7388,.026); k1,k2=[10**W(np.log10(p.kaps(m)),.1) for m in(m1,m2)]; P,P3=5.6092141,3077.8
    a=4.2083*(M*P*P)**(1/3); gr=3*4.925e-6*M/(a*2.3208); X=15*(k1*(r1/a)**5*m2/m1+k2*(r2/a)**5*m1/m2)+k1*(r1/a)**5*(1+m2/m1)+k2*(r2/a)**5*(1+m1/m2)
    al=((P/P3)**2*M/(M+m3))**(1/3); q=1-e3**2; g1=.75*m3/M*al**3*q**-1.5; g3=.75*P/P3*m1*m2/M**2*al**2/q**2; oc=15/16*m3/M*(m1-m2)/M*al**4*e3*q**-2.5
    e=oc/(g1-g3+gr+X); v=e*np.cos(w)
    print(lab,'m3 %.3f'%np.median(m3),'rates (n): triple %.1e, outer %.1e, GR %.1e, tides+rot %.1e'%tuple(map(np.median,(g1,np.ones(1)*g3,np.ones(1)*gr,X))),'forced e %s'%np.percentile(e,[2.5,50,97.5]),'e cos w %s'%np.percentile(v,[2.5,50,97.5]))
print('measured e cos w',r.ec,'+-',r.ee, 'offset (s) x',r.x,'delay p',r.p)
