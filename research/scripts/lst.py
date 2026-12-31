import json,urllib.request,re,time,asyncio
from concurrent.futures import ThreadPoolExecutor
import http.client,threading
I=json.load(open('ids.json')); loc=threading.local()
def g(path):
    for k in range(3):
        try:
            if not hasattr(loc,'c'): loc.c=http.client.HTTPSConnection('stpubdata.s3.amazonaws.com',timeout=20)
            loc.c.request('GET',path); r=loc.c.getresponse(); b=r.read()
            if r.status==200: return b.decode()
        except Exception: 
            try: del loc.c
            except Exception: pass
    return 'FAIL'
def one(a):
    n,t,s=a; z='%016d'%t; p='/'.join(z[i:i+4] for i in range(0,16,4)); x=g(f'/?list-type=2&prefix=tess/public/tid/s{s:04d}/{p}/')
    return n,s,[k for k in re.findall('<Key>([^<]+)</Key>',x) if k.endswith('s_lc.fits')],x=='FAIL'
J=[(n,v[2],s) for n,v in I.items() for s in range(1,106)]; t=time.time()
with ThreadPoolExecutor(64) as ex: r=list(ex.map(one,J))
F={}
for n,s,k,f in r:
    if k: F.setdefault(n,{})[s]=k[0]
json.dump(F,open('files.json','w')); print(len(J),'fail',sum(x[3] for x in r),'stars',len(F),'files',sum(map(len,F.values())),'max sector',max(max(v) for v in F.values()),round(time.time()-t))
