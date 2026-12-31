"""offsets sector by sector for the four triples with detected e cos w, against outer phase"""
import json,pandas as pd,numpy as np
T=pd.read_csv('pred20.csv').set_index('sys'); R={}
for f in('../ho/res.json','../chen/res.json','../dr4/res.json','../resD_sap.json'): R.update(json.load(open(f)))
ids=pd.read_csv('ids4.csv',dtype=str).drop_duplicates('sys').set_index('sys'); o=pd.read_csv('tap/a_o2.csv',dtype=dict(source_id=str)); o=o[o.period>20].sort_values('significance').drop_duplicates('source_id',keep='last').set_index('source_id')
for s in('TIC 220397947','TIC 63192395','Gaia DR3 6439558201924841600','TIC 255802749'):
    r=R.get(s) or R.get(s.replace('TIC ','')); r=r[0]; P3=T.P3[s]; z=o.loc[ids.dr4[s]]; f=2/np.pi*r['P']*86400
    print(s,'P %.3f P3 %.1f  1e-5 of e cos w = %.2f s; wobble scale %.0f s'%(r['P'],P3,f*1e-5,T.wob[s]*f*1e-5))
    for x in r['xs']: print('   ',[round(float(v),4) if not isinstance(v,str) else v for v in x][:6])
    print({k:v for k,v in r.items() if k!='xs' and not isinstance(v,(list,dict))})
