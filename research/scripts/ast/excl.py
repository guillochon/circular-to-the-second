"""for each binary with small detected e cos w and no DR4 orbit: of the third stars that could force the observed value, what share would DR4 have shown?"""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open('seen.py').read().split("if __name__=='__main__':")[0])
ps.N=60000; ps.fT=lambda P:1.
det=(Z.ec.abs()>4*Z.ee)&(Z.ec.abs()<1e-3)
for r in Z[det].itertuples():
    e,P3,has,m3,e3=ps.draw(r.P,r.m1,r.m2,r.rsum,n=60000,scale=9); M=r.m1+r.m2; Lb=lum(r.m1)+lum(r.m2); L3=lum(m3); a0=((M+m3)*(P3/365.25)**2)**(1/3)*abs(m3/(M+m3)-L3/(Lb+L3))*r.plx
    vis=((a0>.12*np.maximum(1,P3/900)**2)&(P3<3500))|((P3>=1500)&(a0*(2*np.pi*365.25/P3)**2>.06)); k=np.abs(e)>abs(r.ec)-r.ee; print(f'{r.sys:30s} ec {r.ec*1e5:7.1f} orb {r.orb} acc {r.acc} ruwe {r.ruwe:.2f}: able {k.mean():.4f} visible share {vis[k].mean() if k.sum()>5 else float("nan"):.2f} (n {k.sum()}) longest P3 {P3[k].max() if k.any() else 0:.0f}')
