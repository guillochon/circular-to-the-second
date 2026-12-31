import json,urllib.request,urllib.parse,time
def q(service,params):
    d=urllib.parse.urlencode({'request':json.dumps(dict(service=service,params=params,format='json'))}).encode(); t=time.time()
    try: r=json.loads(urllib.request.urlopen(urllib.request.Request('https://mast.stsci.edu/api/v0/invoke',d),timeout=30).read()); print(service,round(time.time()-t,1)); return r
    except Exception as e: print(service,e,round(time.time()-t,1))
c=q('Mast.Name.Lookup',dict(input='YZ Cas',format='json')); print(str(c)[:300])
r=q('Mast.Caom.Cone',dict(ra=11.4,dec=74.99,radius=0.003)); 
r=q('Mast.Catalogs.Filtered.Tic.Position',dict(columns='ID,Tmag',filters=[],ra=11.41,dec=74.988,radius=0.003)); print(str(r)[:300])
