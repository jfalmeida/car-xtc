from lib import *; import time
p=(.01,-.02,3.); t=time.time(); a=Hfull(p); print('H',time.time()-t); t=time.time(); m=meas(p); print('meas',time.time()-t)
t=time.time(); b=Hk(p); b=Hk(p); print('Hk x2',time.time()-t, abs(a[DEC]-b).max()); t=time.time(); C=filt(m[DEC],f[DEC]); print('filt',time.time()-t)
C1=B.baseline(m); print('diff',abs(C1[DEC]-C).max())
print('dec',imp(b,C,f[DEC]).round(1).tolist()); print('ful',imp(a,C1,f).round(1).tolist())
C0=filt(meas((0,0,0))[DEC],f[DEC])
for k in B.MOVES: print(k,fmt([imp(Hk(q),C0,f[DEC]) for q in poses(k)]))
