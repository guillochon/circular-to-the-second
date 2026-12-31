"""python get8.py sample.csv outdir nmax : TESS-SPOC full-frame light curves (200 s) from the public MAST bucket"""
import sys,os,io,subprocess,numpy as np,pandas as pd,psutil; from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS); f,out,mx=sys.argv[1],sys.argv[2],int(sys.argv[3]); H=pd.read_csv(f); B='https://stpubdata.s3.amazonaws.com/mast/hlsp/tess-spoc/'
def one(a):
    t,s=a; o=f'{out}/{t}_{s}.npz'
    if os.path.exists(o): return 1
    z=f'{t:016d}'; u=f'{B}s{s:04d}/target/{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}/hlsp_tess-spoc_tess_phot_{z}-s{s:04d}_tess_v1_lc.fits'; r=subprocess.run(['curl','-s','-f','-m','60','--retry','3',u],capture_output=True)
    if r.returncode: return -r.returncode
    with fits.open(io.BytesIO(r.stdout)) as h: d=h[1].data; q=(d['QUALITY']==0)&np.isfinite(d['TIME']); np.savez_compressed(o,t=d['TIME'][q].astype('f8'),sap=d['SAP_FLUX'][q].astype('f4'),pdc=d['PDCSAP_FLUX'][q].astype('f4'))
    return 1
J=[]
for r in H.itertuples(): s=[int(x) for x in str(r.secs).split()]; J+=[(int(r.TIC),s[i]) for i in sorted(set(np.linspace(0,len(s)-1,min(mx,len(s))).astype(int)))]
with ThreadPoolExecutor(16) as ex: R=list(ex.map(one,J))
print(len(J),pd.Series(R).value_counts().to_dict())
