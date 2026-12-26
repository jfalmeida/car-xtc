from interp import *
def show(nm,fn): print(f'{nm:34s}',' | '.join(fmt(ev(fn,k)) for k in ('normal','loose')),flush=True)
class GX(Grid):
    """x by y grid (yaw 0): reuse Grid with y axis in place of yaw"""
    def __init__(s,xs,yy):
        s.xs,s.ys=list(xs),list(yy); s.P=[(x,y,0.) for x in s.xs for y in s.ys]; s.H=np.stack([M(p) for p in s.P],1); s.C=np.stack([filt(M(p),F) for p in s.P],1)
        s.r_dly=np.stack([dly(p) for p in s.P],1); s.r_dir=np.stack([dirH(p) for p in s.P],1)
    def w(s,p): return super().w((p[0],0,p[1]))
if __name__=='__main__':
    mm=lambda *a:tuple(v/1e3 for v in a)
    for n,x,y in [('3y 20',mm(0),mm(-20,0,20)),('5x 10',mm(-20,-10,0,10,20),mm(0)),('5x 20',mm(-40,-20,0,20,40),mm(0)),('2x(+-20)2y(+-20)',mm(-20,20),mm(-20,20)),('2x2y +-15',mm(-15,15),mm(-15,15)),('3x3 20',mm(-20,0,20),mm(-20,0,20)),('3x3 30',mm(-30,0,30),mm(-30,0,30)),('3x3 40',mm(-40,0,40),mm(-40,0,40)),
      ('3x20 2y+-15',mm(-20,0,20),mm(-15,15)),('5x20 3y20',mm(-40,-20,0,20,40),mm(-20,0,20)),('5x20 3y40',mm(-40,-20,0,20,40),mm(-40,0,40)),('5x20 5y20',mm(-40,-20,0,20,40),mm(-40,-20,0,20,40))]:
        g=GX(x,y)
        for how in ('near','filt','cplx','align'): show(n+' '+how,lambda q:g.C_(q,how))
    print('== scattered poses, diffuse-field kernel')
    for N in (5,9,15,30):
        for box,(m,d) in (('normal',(.02,4)),('loose',(.04,8))):
            r=np.random.default_rng(5); P=[K0]+[(r.uniform(-m,m),r.uniform(-m,m),r.uniform(-d,d)) for _ in range(N-1)]
            for mode,nz in (('one',.02),('one',.002),('dly',.02),('dir',.02)):
                g=GP(P,nz,mode); show(f'GP {box} N{N} {mode} {nz}',lambda q:g.C_(q))
