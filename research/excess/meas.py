"""Forced e from MEASURED inputs: K1 (DR4), radii (TESS refit), star-1 mass from its density + luminosity on Claret tracks, m3 from the photocentre with the fitted third light. No depth-ratio mass ratios."""
import json,sys,numpy as np,pandas as pd; sys.path[:0]=['../trip']; import k2,predict as pr; ps=pr.ps
T=pd.read_pickle('T7.pkl'); T['dip2']=2*np.load('dip.npy'); I=pd.read_csv('inner_k1.csv',dtype={'source_id':str}); G={}; 
for f in('lcg_k1.json','lcg_rest.json'):
    try: G.update({int(k):v for k,v in json.load(open(f)).items() if isinstance(v,dict)})
    except Exception: pass
o=pd.read_csv('../trip/tap/s2.csv',dtype={'source_id':str}); o=o[o.solution_type.isin(['Orbital','AstroSpectroSB1','OrbitalAlternative'])].sort_values('significance').drop_duplicates('source_id',keep='last').set_index('source_id')
# track grid: density and absolute G (bolometric ~ G for FGK) against mass and age
MM=np.geomspace(.8,4.5,60); AG=[]; 
for m in MM:
    t1=min(float(k2.star(m,1e5)[3]),1.38e10); a=np.linspace(.02,1,60)*t1; R,k,_,_=k2.star(m,a); AG.append((R,k))
R_=np.array([a[0] for a in AG]); K_=np.array([a[1] for a in AG]); rho=MM[:,None]/R_**3
def Lum(m,R): # luminosity from mass (weak dependence on age): use pr.lum scaled with evolution R^0.6
    z=np.array([k2.star(x,1e8)[0] for x in np.atleast_1d(m)]); return pr.lum(np.atleast_1d(m))*(R/z)**.6
LG=np.array([Lum(m,R_[i]) for i,m in enumerate(MM)]).reshape(R_.shape); MGg=4.67-2.5*np.log10(LG)
def Rms(m): return np.where(m<.8,.03+.95*m,m**.9)
def solve(t,g,K1,eK,n=400,seed=0,q_fix=None):
    rg=np.random.default_rng(seed); P=t.P; k=np.exp(np.log(g['k'])+rg.normal(0,max(g['ek']/g['k'],.01),n)); rs=np.exp(np.log(g['rs'])+rg.normal(0,max(g['ers'],.005),n)); r1=rs/(1+k); r2=rs-r1; L2=g['J']*g['k']**2; l3=np.clip(rg.normal(g['l3'],max(g['el3'],.03),n),0,.8); MG1=t.MG-2.5*np.log10((1-l3)/(1+L2))+rg.normal(0,.15,n); out=[]
    for j in range(n):
        kk=rg.normal(K1,eK); q=.4 if q_fix is None else q_fix
        for _ in range(12):
            rh1=1/(4.2083**3*P**2*(1+q)*r1[j]**3)   # M1/R1^3 (Sun)
            if MG1[j]>7: m1=float(np.interp(MG1[j],[7,8,8.6,9.2,9.8,10.5,11.5],[.68,.58,.52,.45,.37,.28,.2])); kp=np.log10(ps.kaps(m1))
            else:
                D=((np.log(rho)-np.log(rh1))/.05)**2+((MGg-MG1[j])/.2)**2; a=np.unravel_index(D.argmin(),D.shape); m1=MM[a[0]]; kp=K_[a]; 
            if q_fix is None:
                c=kk/(212.9*P**(-1/3)); m2=.4*m1
                for _ in range(30): m2=c*(m1+m2)**(2/3)
                q=min(m2/m1,1.5)
        m2=q*m1; M=m1+m2; a=4.2083*(M*P*P)**(1/3); ks=ps.kaps(m2) if m2<.8 else 10**float(k2.star(m2,1e9)[1]); k1_=10**kp*10**rg.normal(0,.06); ks=ks*10**rg.normal(0,.06)
        gr=3*4.925e-6*M/(a*2.3208); gx=gr+15*(k1_*r1[j]**5*q+ks*r2[j]**5/q)+k1_*r1[j]**5*(1+q)+ks*r2[j]**5*(1+1/q)
        s3=(t.P3/365.25)**(2/3)*PLX[t.src]; m3g=np.linspace(.03,4,800); ap=(M+m3g)**(1/3)*s3*(m3g/(M+m3g)-l3[j]); dn=np.where(ap>=rg.normal(A0[t.src],EA[t.src]))[0]; m3=m3g[dn[0]] if len(dn) else np.nan
        e3=np.clip(rg.normal(t.e3,t.sig_e3 if np.isfinite(t.sig_e3) else .03),.01,.93); al=((P/t.P3)**2*M/(M+m3))**(1/3); f=1-e3**2; g1=.75*m3/M*al**3*f**-1.5; g3=.75*P/t.P3*q/(1+q)**2*al**2/f**2
        ef=15/16*m3/M*(1-q)/(1+q)*al**4*e3*f**-2.5/abs(g1-g3+gx); w=np.radians(rg.normal(W[t.src],min(EW[t.src],60) if np.isfinite(EW[t.src]) else 60)); lt=.5*86400*1/299792.458/86400*212.9*P**(-1/3)*M**(1/3)*(1-q)/(1+q)
        out.append((m1,q,m2,m3,r1[j]*a,r2[j]*a,gx,g1/(g1+gx),ef,ef*abs(np.cos(w)),lt))
    return np.array(out)
PLX,A0,EA,W,EW=[o[c].to_dict() for c in('parallax','semi_major_axis','semi_major_axis_error','arg_periastron','arg_periastron_error')]; C='m1 q m2 m3 R1 R2 gx share f fcos lt'.split()
if __name__=='__main__':
    I['ok']=I.semi_amplitude_primary/I.semi_amplitude_primary_error; J=I.sort_values('ok').drop_duplicates('source_id',keep='last').set_index('source_id'); rows=[]
    for t in T[T.src.isin(J.index)].itertuples():
        g=G.get(int(t.TIC)); 
        if g is None or not np.isfinite(A0.get(t.src,np.nan)): continue
        K1=J.semi_amplitude_primary[t.src]; z=solve(t,g,K1,J.semi_amplitude_primary_error[t.src]); md=np.nanmedian(z,0); lo,hi=np.nanpercentile(z[:,9],[5,95]); rows.append(dict(TIC=int(t.TIC),P=t.P,K1=K1,eK=J.semi_amplitude_primary_error[t.src],typ=J.solution_type[t.src],x=t.x,e=t.e,ee=np.hypot(t.ee,t.dip2*np.pi/2/t.P/86400),r_old=t.r,rs=g['rs'],k=g['k'],J=g['J'],l3=g['l3'],rms=g['rms'],q_old=t.q,f_old=t.f1,lo=lo,hi=hi,R2ms=float(Rms(md[2])),**dict(zip(C,md))))
    Z=pd.DataFrame(rows); Z.to_pickle('meas.pkl'); pd.set_option('display.width',260,'display.max_columns',50); f4=[441224398,427240420,116417661,170740143]
    print(Z[Z.TIC.isin(f4)][['TIC','K1','m1','q','m2','m3','R1','R2','R2ms','r_old','rs','share','e','lt','f_old','fcos','lo','hi']].round(6).to_string(index=False))
