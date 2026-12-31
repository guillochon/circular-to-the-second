import ellc,json,numpy as np,os
from multiprocessing import Pool
from asym import mid
os.nice(10); B='./wsl/'; K=json.load(open(B+'k8.json')); R={r['sys']:r for r in json.load(open(B+'lcfit_base.json'))}
def job(n):
    k=K[n]; p=R[n]['p']; P=k['P']; w=np.arcsin(k['r1']+k['r2'])/2/np.pi; g=np.random.default_rng(hash(n)%999); x=np.linspace(-1.7*w,1.7*w,220); out=[]
    kw=dict(radius_1=p[0],radius_2=p[1],sbratio=p[2],incl=np.degrees(np.arccos(p[3])),light_3=p[6],t_zero=0,period=1,a=None,q=k['q'],ld_1='power-2',ldc_1=[p[4],.6],ld_2='power-2',ldc_2=[p[5],.6],shape_1='sphere',shape_2='sphere')
    f=lambda **e:(mid(x,ellc.lc(x+.5,**kw,**e),w)-mid(x,ellc.lc(x,**kw,**e),w))*P*86400
    z0=f(); ph=np.linspace(0,1,60)
    for j in range(36):
        lon=g.uniform(-180,180); lat=np.degrees(np.arcsin(g.uniform(-.9,.9))); st=1+(j%2); e={f'spots_{st}':[[lon],[lat],[g.uniform(6,16)],[.75 if j%4<2 else 1.25]]}
        oe=ph[(abs((ph+.5)%1-.5)>1.1*w)&(abs(ph-.5)>1.1*w)]; F=ellc.lc(oe,**kw,**e); out.append((f(**e)-z0,np.ptp(F)*1e6/2))
    o=np.array(out); q=o[:,0]/np.maximum(o[:,1],50)*1000   # s per 1000 ppm semi-amplitude
    return n,z0,np.median(o[:,0]),np.sqrt(np.mean(np.clip(q,-1e3,1e3)**2)),np.percentile(abs(q),[50,90]),np.mean(o[:,0]>0)
if __name__=='__main__':
    with Pool(8) as p:
        for r in p.imap_unordered(job,list(K)): print(r[0],'no-spot %.2f'%r[1],'median fake %.2f'%r[2],'per 1000 ppm modulation: rms %.1f s, 50/90%% %s'%(r[3],r[4].round(1)),'fraction positive %.2f'%r[5],flush=True)
