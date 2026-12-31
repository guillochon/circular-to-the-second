import json,urllib.request,urllib.parse,time,numpy as np
from concurrent.futures import ThreadPoolExecutor
from debcat import D
from gonogo import M
sel=D[(D.Vmag<13)&(D.Pday>1)&(D.Pday<15)&(D.rsum<0.45)&(D.logg1>3)&(D.logg2>3)].reset_index(drop=True)
def get(u,t=25): return urllib.request.urlopen(u,timeout=t).read().decode('utf8','replace')
def look(n):
    for k in range(2):
        try:
            d=urllib.parse.urlencode({'request':json.dumps(dict(service='Mast.Name.Lookup',params=dict(input=n,format='json'),format='json'))}).encode()
            c=json.loads(urllib.request.urlopen('https://mast.stsci.edu/api/v0/invoke',d,timeout=20).read())['resolvedCoordinate']
            break
        except Exception: c=[]
    if not c: return None
    ra,de=c[0]['ra'],c[0]['decl']
    for host in ('vizier.cfa.harvard.edu',)*2:
        try:
            t=get(f'https://{host}/viz-bin/asu-tsv?-source=IV/39/tic82&-c={ra}{de:+}&-c.rs=15&-out=TIC,Tmag,_r&-out.max=20')
            L=[l.split('\t') for l in t.splitlines() if l and l[0]!='#'][3:]
            L=[(int(a),float(b),float(r)) for a,b,r in L if b.strip()]
            if L: b=min(L,key=lambda z:z[1]); return ra,de,b[0],b[1],b[2],[z for z in L if z!=b][:3]
        except Exception as e: err=e
    return ra,de,None,str(err) if 'err' in dir() else None
names=[s.replace('_',' ') for s in sel.System]+['KIC %d'%k for k in M[M['dt'].notna()].KIC.astype(int)]
t=time.time()
with ThreadPoolExecutor(12) as ex: r=list(ex.map(look,names))
json.dump(dict(zip(names,r)),open('ids.json','w'))
ok=[x for x in r if x and x[2]]; print(len(names),len(ok),round(time.time()-t)); print([n for n,x in zip(names,r) if not(x and x[2])]); print([ (n,x[2],x[3],x[4]) for n,x in list(zip(names,r))[:3]])
