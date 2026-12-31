import numpy as np
p=np.array([.99,.86,.94,.92,.82,.87,.79,.84,.95,.81,.84,.85,.74,.80,.82,.90,.93,.50]); g=np.random.default_rng(0)
for f in(1,.8,.6,.4,0):
    q=f*p+(1-f)*.5; n=(g.random((200000,18))<q).sum(1); print('forced share',f,'expected %.1f'%q.sum(),'P(<=11)=%.3f P(>=11)=%.3f'%((n<=11).mean(),(n>=11).mean()),'P(=11)=%.3f'%(n==11).mean())
