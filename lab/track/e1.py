from interp import *
import time
C0=filt(M(K0),F)
print('== axis alone, static centre filter')
for kind in ('normal','loose'):
    for sel in ('','x','y','w','xy','xw','yw','xyw'): print(kind,sel or 'none',fmt(ev(lambda q:C0,kind,sel or 'z')))
print('== oracle, tracking all or some axes (rest unaware)')
for kind in B.MOVES:
    for sel in ('x','y','w','xw','xyw'):
        print(kind,'track',sel,fmt(ev(lambda q:filt(M(tuple(v if k in sel else 0. for k,v in zip('xyw',q))),F),kind)))
print('== geometric prediction from the centre')
m0=M(K0);d0=dly(K0);s0=dirH(K0)
def early(p,ms):
    H=Hfull(p)
def tail(q,ref,r0,blend):  # direct part only moved, rest static; blend=direct energy fraction
    return filt(m0*(blend*ref(q)/r0+1-blend),F)
for kind in B.MOVES:
    print(kind,'delay       ',fmt(ev(lambda q:filt(m0/d0*dly(q),F),kind)))
    print(kind,'delay+sphere',fmt(ev(lambda q:filt(m0/s0*dirH(q),F),kind)))
    print(kind,'delay 50%   ',fmt(ev(lambda q:tail(q,dly,d0,.5),kind)))
    print(kind,'sphere yaw only',fmt(ev(lambda q:filt(m0/s0*dirH((0,0,q[2])),F),kind)))
