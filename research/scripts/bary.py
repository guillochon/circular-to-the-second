"""Eclipse instants by ray tracing for a circular orbit whose centre of mass moves uniformly across the sky: does the motion shift secondary - primary?"""
import numpy as np
from scipy.optimize import brentq
c=299792.458
def off(P,a,q,v):   # days, km, m2/m1, km/s
    P*=86400; w=2*np.pi/P; a1=a*q/(1+q); a2=a/(1+q); x=[lambda t:-a1*np.sin(w*t)+v*t,lambda t:a2*np.sin(w*t)+v*t]; z=[lambda t:-a1*np.cos(w*t),lambda t:a2*np.cos(w*t)]   # z toward observer
    def arr(b,f,t0):   # light leaves star b at t, meets star f at t+dt: same x at the encounter
        def g(t):
            dt=0
            for _ in range(8): dt=(z[f](t+dt)-z[b](t))/c
            return x[f](t+dt)-x[b](t)
        t=brentq(g,t0-P/20,t0+P/20,xtol=1e-9); return t-z[b](t)/c
    return arr(1,0,P/2)-arr(0,1,0)-P/2
for nm,P,a,q in(('YZ Cas',4.47,15.7*6.957e5,.585),('TV Nor',8.52,27.3*6.957e5,.81)): print(nm,'Eq1 %.3f'%(2*a/c*(1-q)/(1+q)),[(v,round(off(P,a,q,v),4)) for v in(0,29,100,-100)])
