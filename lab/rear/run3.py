"""How hard the front works in the bass, and the gain of the rears cabin by cabin"""
import sys; sys.argv=['x','none']
from design import *
r=np.random.default_rng(5)
for rear in ('panels','shelf'):
    d=[]; g=[]
    for ci in range(8):
        b=np.array(BOX0)+r.uniform(-.08,.08,6); b[0]=min(b[0],-.40); b[1]=max(b[1],.99); s=r.uniform(.75,1.02); kw=dict(box=tuple(b),refl=tuple((min(a*s,.92),c*s) for a,c in REFL0))
        mh=[{}]+heads(25,3,2,ci); Ms=[fdw(car(rear,**kw,**h)) for h in mh]; q=goal(Ms[0][:,:,:2]); F=solve(Ms,mh,q,(55,3000)); T=solve(Ms,mh,q,(55,3000),(90,700)); hs=heads(20,4,6,50+ci); Hs=[car(rear,**kw,**h) for h in hs]
        m=[np.r_[np.mean([stage(H,h,C,q)[:3] for H,h in zip(Hs,hs)],0),np.mean([bass(H,C,q)[2] for H in Hs])] for C in (F,T)]; d.append(m[1]-m[0])
        g.append([20*np.log10(np.linalg.norm(F[(f>a)&(f<c)],2,axis=(1,2)).max()) for a,c in ((50,80),(80,200),(200,700))])
    d=np.array(d); print(rear,'ganho com tras (150-300, 300-700, 700-1500 dB, queda ms): media',d.mean(0).round(1),'min',d.min(0).round(1),'max',d.max(0).round(1),'| ganho max da frente 50-80, 80-200, 200-700 dB',np.max(g,0).round(1),np.mean(g,0).round(1))
