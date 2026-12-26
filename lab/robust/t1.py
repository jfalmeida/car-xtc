from lib import *; import time
t=time.time(); S=getset(5); print(time.time()-t); H0=b.H(); Hm=b.fdw(H0)
show('none',S,np.tile(I2,(len(f),1,1))); show('baseline',S,b.baseline(Hm)); show('baseline 300-6000',S,b.baseline(Hm,300,6000))
show('rho0',S,solve(R_rho(Hm,0)))
for hi in (3000,6000):
  for s in (3,6,10,14,20): show(f'rho s={s} hi={hi}',S,solve(R_rho(Hm,s),hi=hi))
for mu in (2,4,10): show(f'rho s=10 mu={mu}',S,solve(R_rho(Hm,10),hi=6000,mu=mu)); show(f'rho s=10 mu={mu} eq',S,solve(R_rho(Hm,10),hi=6000,mu=mu,eq=True))
for g in (6,8,14): show(f'rho s=10 gmax={g}',S,solve(R_rho(Hm,10),hi=6000,gmax=g))
for cy in (5,10,40): show(f'rho s=10 cycles={cy}',S,solve(R_rho(b.fdw(H0,cy,.002),10),hi=6000)); show(f'base cycles={cy}',S,b.baseline(b.fdw(H0,cy,.002)))
print(time.time()-t)
