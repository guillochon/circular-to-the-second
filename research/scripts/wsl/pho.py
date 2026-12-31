import phoebe,numpy as np,sys,ellc
sys.path.insert(0,'./wsl'); from asym import mid,stars
P,m1,m2,r1,r2,T1,T2=stars['YZ']; a=4.2066*(P*P*(m1+m2))**(1/3); q=m2/m1; hw=P*np.arcsin((r1+r2)/a)/2/np.pi; x=np.linspace(-1.7*hw,1.7*hw,141)
b=phoebe.default_binary(); b.set_value('period@orbit',P); b.set_value('sma@binary',a); b.set_value('q',q); b.set_value('incl@binary',88.3)
b.set_value('requiv@primary',r1); b.set_value('requiv@secondary',r2); b.set_value('teff@primary',7900); b.set_value('teff@secondary',6500)
b.set_value_all('ntriangles',6000)
b.add_dataset('lc',times=np.r_[x,x+P/2],dataset='lc01'); b.set_value_all('ld_mode','manual') ; b.set_value_all('ld_func','linear'); b.set_value_all('ld_coeffs',[.4]); b.set_value_all('atm','blackbody')
for l in (False,True):
    b.set_value('ltte',l); b.run_compute(model=f'm{l}',overwrite=True,irrad_method='none'); f=b.get_value('fluxes',model=f'm{l}'); f/=f.max(); print('PHOEBE ltte',l,'sec-pri-P/2 %.2f s'%((mid(x,f[141:],hw)-mid(x,f[:141],hw))*86400),'geometric formula %.2f'%(2*a*2.3207*(1-q)/(1+q)),flush=True)
x=np.linspace(-1.7*hw,1.7*hw,600)
for qq in (.2,.6,1.,1.5):
    k=dict(radius_1=.12,radius_2=.08,sbratio=.5,incl=89,t_zero=0,period=P,a=a,q=qq); d=(mid(x,ellc.lc(x+P/2,**k),hw)-mid(x,ellc.lc(x,**k),hw))*86400; print('ellc q',qq,'%.2f'%d,'formula %.2f'%(2*a*2.3207*(1-qq)/(1+qq)))
