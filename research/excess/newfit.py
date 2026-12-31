"""Forced scale for all triples with measured inputs. Star-2 mass: K1 where it agrees with the radius within 35%, else the radius."""
import pandas as pd,numpy as np,qfit as Q
U=pd.read_pickle('uni.pkl').set_index('TIC'); T=Q.T; T['mt']=pd.read_pickle('T7.pkl').mt.values; u=U.reindex(T.TIC.astype(int)); gK=np.isfinite(u.qK.values)&(np.abs(np.log(u.qK/u.qR)).values<.35); pick=lambda a,b:np.where(gK,u[a],u[b])
f,lt,lo,hi=pick('fK','fR'),pick('ltK','ltR'),pick('loK','loR'),pick('hiK','hiR'); f=np.where(f>0,f,np.nan); s=u.shareR.values; r=u.rs.values; sg=np.clip(np.log(np.maximum(hi,1e-9)/np.maximum(lo,1e-9))/3.29,.1,1.); g=np.random.default_rng(0); n=len(T); ok=np.isfinite(f)
Q.SE=np.hypot(Q.SE,2*np.load('dip.npy')*Q.c); F=np.nan_to_num(f)[:,None]*np.exp(np.nan_to_num(sg)[:,None]*g.normal(size=(n,1500))); L=np.nan_to_num(lt)[:,None]*np.exp(.1*g.normal(size=(n,1500))); An=Q.lik(L,F); Ao=Q.lik(Q.LA,Q.FA); sh=T.share.values; mt=T.mt.values; em=np.abs(np.abs(Q.E)-0); em=np.minimum(np.abs(Q.E-lt),1)
def go(k):
    o=[]
    for A in(An,Ao): Q.A=A; a=Q.fit(k,A,[0]); o.append('scale %s, cost of 1 %.1f, gain %.1f, lnL %.1f'%(a['alpha'],a['cost_of_1'],a['dl_none'],a['lnL']))
    return ' || old: '.join(o)
if __name__=='__main__':
    print('q from K1 and radius agree within 35%%: %d of %d; usable pairs %d'%(gK.sum(),np.isfinite(u.qK).sum(),ok.sum())); four=T.TIC.isin([441224398,427240420,116417661,170740143]).values; sep=r<.4; oldlow=(sh<=.2)&(T.Lrs.astype(float).fillna(T.rs).values<.4)
    for nm,k in(('all',ok),('separated',ok&sep),('separated, old share<=20% (the excess group)',ok&oldlow),('same without the four',ok&oldlow&~four),('all without the four',ok&~four),('old share>20%',ok&(sh>.2)),('flat <=10 deg, separated',ok&sep&(mt<=10)),('tilted >30, separated',ok&sep&(mt>30)),('mass ratio confirmed twice',ok&gK)): print('%-44s N=%d new:'%(nm,k.sum()),go(k))
    d=T[['TIC','P','P3','share','mt']].copy(); d['q']=pick('qK','qR'); d['new']=f; d['lo']=lo; d['hi']=hi; d['meas']=em; d['se']=Q.SE; d['s_new']=s; d['gK']=gK; z=d[ok&(em>4*Q.SE)&(em>2e-4)].sort_values('new',ascending=False); z['ratio']=z.meas/z.new; print(z.astype(float).round(5).to_string(index=False)); d.to_pickle('newd.pkl')
    m=ok&sep&(f>3*Q.SE)&(f>3e-4); print('pairs predicted to be clearly detectable:',m.sum(),'; detected at >3 sigma:',(m&(em>3*Q.SE)).sum(),'; within a factor 2:',(m&(em/f<2)&(em/f>.5)).sum(),'; ratios',np.sort((em/f)[m]).round(2))
