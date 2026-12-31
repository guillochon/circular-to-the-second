"""Would Gaia DR4 see the third stars that force a measurable eccentricity? Same assumed population as popsim.py, on the DR4 sample"""
import sys,os; import numpy as np,pandas as pd,importlib.util as U; os.chdir('..'); sp=U.spec_from_file_location('ps','third/popsim.py'); ps=U.module_from_spec(sp); sp.loader.exec_module(ps); os.chdir('ast')
Z=pd.read_csv('../dr4/pop4.csv'); i=pd.read_csv('ids4.csv',dtype=str).drop_duplicates('sys').set_index('sys'); a=pd.read_csv('tap/a_as_.csv',dtype=dict(source_id=str)).set_index('source_id'); Z['dr4']=Z.sys.map(i.dr4); Z['plx']=Z.dr4.map(a.parallax); Z['ruwe']=Z.dr4.map(a.ruwe); Z['G']=Z.dr4.map(a.raw_g_mean_mag)
Z['plx']=Z.plx.fillna(Z.plx.median()); lum=lambda x:np.where(x<.43,.23*x**2.3,np.where(x<2,x**4,1.4*x**3.5))
o=pd.read_csv('tap/a_o2.csv',dtype=dict(source_id=str)); o=o[(o.solution_type=='Orbital')&(o.period>20)&(o.significance>10)]; q=o[['source_id','period','semi_major_axis','significance']].copy(); q['s1']=q.semi_major_axis/q.significance*1e3; print('sigma of a0 (uas) vs period:',[(round(x),round(y,1)) for x,y in sorted(zip(q.period,q.s1))])
ac=pd.read_csv('tap/a_ac.csv',dtype=dict(source_id=str)); Z['orb']=Z.dr4.isin(o.source_id); Z['acc']=Z.dr4.isin(ac.source_id)&~Z.orb; m=pd.read_csv('tap/a_mu.csv',dtype=dict(source_id=str)); Z['wide']=Z.dr4.isin(m.source_id)
if __name__=='__main__':
    res=[]
    for lab,kw,sc in(('standard',{},1.),('P3 peak 1e4 d',dict(mu=4.),1.),('threshold x2',{},2.),('threshold x0.5',{},.5)):
        O=[];F=[];AC=[];E=[];PP=[]
        for r in Z.itertuples():
            e,P3,has,m3,e3=ps.draw(r.P,r.m1,r.m2,r.rsum,**kw); M=r.m1+r.m2; Lb=lum(r.m1)+lum(r.m2); L3=lum(m3); a0=((M+m3)*(P3/365.25)**2)**(1/3)*abs(m3/(M+m3)-L3/(Lb+L3))*r.plx
            lim=.12*sc*np.maximum(1,P3/900)**2; vis=has&(a0>lim)&(P3<3500); acc=has&~vis&(P3>=1500)&(a0*(2*np.pi*365.25/P3)**2>.06*sc); O.append(vis);AC.append(acc);E.append(np.abs(e)); PP.append(P3); F.append(has)
        O,AC,E,PP,F=map(np.stack,(O,AC,E,PP,F)); ee=Z.ee.values[:,None]; d=E>4*ee; k=E>2.7e-5
        print(f'{lab:15s} forced |e cos w|>2.7e-5: {k.mean():.3f} of binaries; of those DR4 orbit {O[k].mean():.2f}, orbit or acceleration {(O|AC)[k].mean():.2f}; >1e-4: {O[E>1e-4].mean():.2f}/{(O|AC)[E>1e-4].mean():.2f}; detectable by timing (4 sig) {d.sum(0).mean():.1f} ({np.percentile(d.sum(0),2.5):.0f}-{np.percentile(d.sum(0),97.5):.0f}); expected DR4 orbits in sample {O.sum(0).mean():.1f}, accelerations {AC.sum(0).mean():.1f}; median P3 of k {np.median(PP[k]):.0f}')
        if lab=='standard':
            for lo,hi in((0,1e-4),(1e-4,1e-3),(1e-3,1e-2),(1e-2,1)): print('   band %.0e-%.0e predicted %.1f'%(lo,hi,(d&(E>=lo)&(E<hi)).sum(0).mean()),'observed',((Z.ec.abs()>4*Z.ee)&(Z.ec.abs()>=lo)&(Z.ec.abs()<hi)).sum())
    print('observed in sample of',len(Z),': orbits',Z.orb.sum(),'accelerations',Z.acc.sum(),'resolved',Z.wide.sum()); det=Z.ec.abs()>4*Z.ee
    print('orbit among detected-eccentric %d/%d, others %d/%d'%(Z.orb[det].sum(),det.sum(),Z.orb[~det].sum(),(~det).sum()),'| any flag',(Z.orb|Z.acc)[det].sum(),(Z.orb|Z.acc)[~det].sum(),'| RUWE>1.4:',(Z.ruwe[det]>1.4).sum(),(Z.ruwe[~det]>1.4).sum()); sm=det&(Z.ec.abs()<1e-3); print('e cos w<1e-3 detected:',sm.sum(),'orbits',Z.orb[sm].sum(),'accel',Z.acc[sm].sum(),'ruwe>1.4',(Z.ruwe[sm]>1.4).sum()); print(Z[sm][['sys','P','m1','m2','ec','ee','orb','acc','wide','ruwe','G']].round(6).to_string()); Z.to_csv('seen.csv',index=False)
