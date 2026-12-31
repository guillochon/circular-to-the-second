import json,numpy as np
A=np.array(sum((json.load(open(f'evo{i}.json')) for i in range(1,10)),[]),dtype=float); np.save('evo.npy',A); print(len(A))
for r in(5,10,30,60,200):
    for td in(300,1000):
        u=A[(A[:,0]==r)&(A[:,1]==td)]; k=np.isfinite(u[:,10])&(u[:,8]>.1)&(u[:,2]/u[:,6]>1.03)&(u[:,9]==0)&(u[:,7]<.02); 
        if k.sum()>5: v=u[k]; print('r0',r,'td',td,'n',len(u),'shrunk & done',k.sum(),'still cycling',int(u[:,9].sum()),'e at last unstable moment',np.percentile(v[:,4],[5,16,50,84,95]).round(2),'E0',np.percentile(v[:,10],[16,50,84]).round(2),'final gx/g1',np.percentile(v[:,11],[16,50,84]).round(1),'a_quench/a_now',np.percentile(v[:,5]/v[:,6],[16,50,84]).round(2))
