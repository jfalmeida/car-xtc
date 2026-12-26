from interp import *
# height: not in the bench's MOVES
C0=filt(M(K0),F)
def go(dz,fn,kind='normal'):
    g=[]
    for q in poses(kind,20):
        Hx=B.H(dx=q[0],dy=q[1],dz=dz,yaw=q[2])[DEC]; g.append(imp(Hx,fn(q),F))
    return fmt(g)
g=Grid((-.02,0,.02),(0.,))
for dz in (0,.005,.01,.02,.04,-.02): print('dz',dz,'static',go(dz,lambda q:C0),' tracked 3x',go(dz,lambda q:g.C_(q,'filt')))
