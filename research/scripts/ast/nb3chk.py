import json,numpy as np
exec(open('tilt.py').read().split("if __name__")[0])
for l in open('nb3.txt'):
    d=json.loads(l); j,n,u,e=[np.array(d[k]) for k in 'jnue']; m1,m2,m3=1.2,.8,.5; M=2.
    X=np.cross(n,j); s=np.linalg.norm(X); X=X/s if s>1e-3 else u; Y=np.cross(j,X); im=np.arctan2(s,j@n); O=np.arctan2(n@np.cross(u,X),u@X)
    v,em,t=forced(1.,m1,m2,m3,d['PR'],d['e3'],np.pi,im,0.,O,3*d['J']); print('tilt %.0f->%.0f P3/P=%d J=%.0e: |e| direct %.2e formula %.2e; along node direct %+.2e formula %+.2e'%(d['tilt'],t,d['PR'],d['J'],np.linalg.norm(e),em,e@X,-v))
