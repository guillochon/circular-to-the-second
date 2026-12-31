"""submit jobs in parallel to the Gaia archive's async queue: python atap.py name1 name2 ... (queries in jobs/NAME.sql -> tap/NAME.csv)"""
import subprocess,sys,time,re
B='https://gea.esac.esa.int/tap-server/tap/async'
def c(*a): return subprocess.run(['curl','-s','-m','60',*a],capture_output=True,text=True).stdout
J={}
for n in sys.argv[1:]:
    q=' '.join(open(f'jobs/{n}.sql').read().split())
    for _ in range(10):
        r=c('-i','-X','POST',B,'--data-urlencode','REQUEST=doQuery','--data-urlencode','LANG=ADQL','--data-urlencode','FORMAT=csv','--data-urlencode','PHASE=RUN','--data-urlencode','QUERY='+q); m=re.search(r'(?i)location:\s*(\S+)',r)
        if m: J[n]=m.group(1); break
        time.sleep(5)
    print(n,J.get(n,r[-300:]),flush=True)
t=time.time()
while J and time.time()-t<3000:
    time.sleep(4)
    for n,u in list(J.items()):
        p=c(u+'/phase').strip()
        if p in('COMPLETED','ERROR','ABORTED'):
            s=c('-L','-m','300',u+('/results/result' if p=='COMPLETED' else '/error')); open(f'tap/{n}.csv','w',encoding='utf8').write(s); print(n,p,round(time.time()-t),'s',len(s.splitlines()),s[:200] if p!='COMPLETED' else '',flush=True); del J[n]
