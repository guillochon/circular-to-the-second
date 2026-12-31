import sys; sys.path.insert(0,'four'); import signed as s,numpy as np
r=np.maximum(s.T.Lrs.values.astype(float),0); sh=s.T.share.values
K=dict(sep=(r<.4,None,1000),sep35=(r<.35,None,150),sep45=(r<.45,None,150),close=(r>=.4,None,150),sep_mid=((r<.4)&(sh<=.2),None,150),sep_hi=((r<.4)&(sh>.2),None,150))
k,w,n=K[sys.argv[1]]; print(sys.argv[1],s.run(k,w,n,seed=int(sys.argv[2])))
