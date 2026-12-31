import sys,numpy as np,pandas as pd; sys.path.insert(0,'.'); import iso
L=open('../eem/eem.txt',errors='ignore').read().split('\n'); i=[k for k,l in enumerate(L) if l.startswith('#SpT')][0]; h=L[i].split(); R=[]
for l in L[i+1:]:
    if l.startswith('#SpT'): break
    p=l.split()
    if len(p)>=len(h)-1 and l.strip(): R.append(dict(zip(h,p)))
D=pd.DataFrame(R); print(h); f=lambda c:pd.to_numeric(D[c].str.replace(':',''),errors='coerce'); d=pd.DataFrame({'T':f('Teff'),'logL':f('logL'),'R':f('R_Rsun'),'M':f('Msun'),'MG':f('M_G')}).dropna().sort_values('M'); 
for m,r,t,mg,_ in iso.LOW: print('M=%.2f mine R %.2f T %d MG %.1f | table R %.2f T %d MG %.1f | my MG formula %.1f'%(m,r,t,mg,*[np.interp(m,d.M,d[c]) for c in('R','T','MG')],float(iso.MG_(np.log10(r),np.log10(t)))))
d['bc']=4.74-2.5*d.logL-d.MG; e=d.sort_values('T'); z=np.interp(5772,e['T'],e.bc)
for t in(3000,3400,3800,4300,5000,5800,7000,8500,10000,13000,18000): print(t,'BC_G-Sun mine %.2f table %.2f'%(float(iso.bcG(np.log10(t))),np.interp(t,e['T'],e.bc)-z))
print('BC sun',z)
d[['M','R','T','MG','bc']].to_csv('eem_short.csv',index=False)
