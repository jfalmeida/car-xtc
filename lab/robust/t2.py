from lib2 import *; import time
S=getset(5); H0=b.H(); Hm=b.fdw(H0); kw=dict(hi=6000,mu=3)
sh=lambda t,R,**k:show(t,S,solve(R,**{**kw,**k}))
show('baseline',S,b.baseline(Hm)); sh('rho10',R_rho(Hm,10)); sh('rho8 ',R_rho(Hm,8)); sh('rho10 floor.05',R_rho(Hm,10,.05)); sh('rho10 floor.02',R_rho(Hm,10,.02))
for pp in (1,1.5): sh(f'rho s=8 p={pp}',R_rho(Hm,8,p=pp))
for mm,dg in ((5,1),(10,2),(20,4),(30,6)): V=virtual(Hm,32,mm,dg); sh(f'virtual {mm},{dg}',Rof(V))
V=virtual(Hm,32,20,4); show('virtual 20 minimax',S,minimax(V,**kw)); V=virtual(Hm,32,20,4,kr=0.); sh('virtual 20 direct only moves (kr=0)',Rof(V)); V=virtual(Hm,32,20,4,kr=.5); sh('virtual 20 kr=.5',Rof(V)); 
V=virtual(Hm,32,20,4,edges=(60.,)); sh('virtual rigid delay all',Rof(V))
for oc in (1/48,1/24,1/12): sh(f'freq-smooth {oc:.3f} s=8',R_fs(Hm,8,oc))
def real(P,**k): return [b.fdw(b.H(**p)) [K] for p in P]
g=lambda a:[dict(),dict(dx=-a,yaw=0),dict(dx=a),dict(dy=-a),dict(dy=a)]
sh('real 3 pos x 15mm',Rof(real([dict(),dict(dx=-.015),dict(dx=.015)])))
sh('real 5 pos 15mm',Rof(real(g(.015)))); R5=Rof(real(g(.015)))
sq=[dict(dx=x,dy=y) for x in (-.02,0,.02) for y in (-.02,0,.02)]; sh('real 9 pos 20mm',Rof(real(sq)))
def rj(R,s):
    R=R.copy(); r=np.exp(-(2*np.pi*fk*s/1e3/343)**2/2); R[:,:,0,1]*=r[:,None]; R[:,:,1,0]*=r[:,None]; return R
sh('real 5 pos + rho5',rj(R5,5)); show('real 9 minimax',S,minimax(real(sq),**kw))
for k in ('normal','loose'):
    P=b.heads(k,40,99); X=[b.H(**p)[K] for p in P]; sh(f'ORACLE 40 {k} positions, no window',Rof(X))
