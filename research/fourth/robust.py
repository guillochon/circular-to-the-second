import sys; sys.path.insert(0,'four'); import signed as s,numpy as np
sh=s.T.share.values; r=s.T.Lrs.values.astype(float)
K={'hi>.1':sh>.1,'hi>.2':sh>.2,'hi>.3':sh>.3,'lo<=.1':sh<=.1,'lo<=.2':sh<=.2,'lo<=.2 sep.45':(sh<=.2)&(r<.45)}
k=sys.argv[1]; print(k,'free' if len(sys.argv)>2 else 'old',s.run(K[k],None if len(sys.argv)>2 else 0.,150,seed=3))
