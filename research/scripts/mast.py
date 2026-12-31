import json, urllib.request, urllib.parse, numpy as np, pandas as pd, psutil, sys, time
from concurrent.futures import ThreadPoolExecutor
from debcat import D
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
def q(service,params,fmt='json'):
    d=urllib.parse.urlencode({'request':json.dumps(dict(service=service,params=params,format=fmt,pagesize=5000,page=1))}).encode()
    for k in range(3):
        try: return json.loads(urllib.request.urlopen(urllib.request.Request('https://mast.stsci.edu/api/v0/invoke',d,{'Content-Type':'application/x-www-form-urlencoded'}),timeout=40).read())
        except Exception as e: err=e; time.sleep(1)
    raise err
sel=D[(D.Vmag<13)&(D.Pday>1)&(D.Pday<15)&(D.rsum<0.45)&(D.logg1>3)&(D.logg2>3)].reset_index(drop=True)
def one(i):
    r=sel.loc[i]; n=r.System.replace('_',' ')
    try:
        c=q('Mast.Name.Lookup',dict(input=n,format='json'))['resolvedCoordinate']
        if not c: return i,None,None,[]
        ra,de=c[0]['ra'],c[0]['decl']
        o=q('Mast.Caom.Filtered.Position',dict(columns='target_name,sequence_number,t_exptime,dataURL,s_ra,s_dec',filters=[dict(paramName='obs_collection',values=['TESS']),dict(paramName='dataproduct_type',values=['timeseries']),dict(paramName='provenance_name',values=['SPOC'])],position=f'{ra},{de},0.004'))['data']
        L=sorted({(x['target_name'],x['sequence_number'],x['dataURL']) for x in o if x['dataURL'] and x['dataURL'].endswith('s_lc.fits') and 'a_fast' not in x['dataURL']})
        return i,ra,de,L
    except Exception as e: return i,str(e)[:60],None,[]
with ThreadPoolExecutor(8) as ex: res=list(ex.map(one,range(len(sel))))
json.dump([[sel.System[i],ra,de,L] for i,ra,de,L in res],open('mast.json','w'))
print(len(sel),'resolved',sum(isinstance(r[1],float) for r in res),'with data',sum(len(r[3])>0 for r in res),'files',sum(len(r[3]) for r in res))
print([sel.System[r[0]] for r in res if not r[3]][:60]); print([len({l[0] for l in r[3]}) for r in res if len({l[0] for l in r[3]})>1])
