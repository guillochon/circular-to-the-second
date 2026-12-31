"""TYC 4749-560-1: longest outer period of a coplanar third star that can force the measured e cos w, against its mass"""
import os,sys,numpy as np,pandas as pd; H=os.path.dirname(os.path.abspath(__file__)); t=pd.read_csv(H+'/../../paper/data/tide_tracks.csv').set_index('sys').loc['TYC 4749-560-1']; print(t[['P','m1','m2','r1a','rsum','ec','age']].to_dict()); sys.path.insert(0,os.environ.get('ISO',H+'/../heldout4b')); import iso
def forced(P,m1,m2,r1,r2,k1,k2,m3,P3,e3):   # as in pred6.py
    M=m1+m2; a=4.2083*(M*P*P)**(1/3); gr=3*4.925e-6*M/(a*2.3208); gx=gr+15*(k1*r1**5*m2/m1+k2*r2**5*m1/m2)+k1*r1**5*(1+m2/m1)+k2*r2**5*(1+m1/m2); al=((P/P3)**2*M/(M+m3))**(1/3); f=1-e3**2
    g1=.75*m3/M*al**3*f**-1.5; g3=.75*P/P3*m1*m2/M**2*al**2/f**2; return 15/16*m3/M*(m1-m2)/M*al**4*e3*f**-2.5/abs(g1-g3+gx),g1-g3+gx
P3=np.geomspace(5,5000,4000)
for dm in(0,.02):
    m1,m2=t.m1+dm*(t.m1+t.m2)/2,t.m2-dm*(t.m1+t.m2)/2; k1,k2=[10**float(iso.star(m,t.age)[2]) for m in(m1,m2)]
    for e3 in(.3,.5,.7):
        o=[]
        for m3 in(.08,.2,.4,.8,1.5,3.):
            ok=P3*(1-e3)**1.2>5*t.P*(1+m3/(m1+m2))**.1*(1+e3)**.3; v,d=forced(t.P,m1,m2,t.r1a,t.rsum-t.r1a,k1,k2,m3,P3,e3); g=ok&(v>=abs(t.ec)); o.append('%.2f: %.0f%s'%(m3,P3[g].max() if g.any() else 0,' neg' if (d[ok]<0).any() else ''))
        print('extra diff',dm,'e3',e3,'max P3 by m3:',o,'k2 %.4f'%k1)
