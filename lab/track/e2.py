from interp import *
def show(nm,fn): print(f'{nm:34s}',' | '.join(fmt(ev(fn,k)) for k in ('normal','loose')),flush=True)
G={'3yaw 4deg':((0.,),(-4,0,4)),'3yaw 8deg':((0.,),(-8,0,8)),'3x 20mm':((-.02,0,.02),(0.,)),'3x 40mm':((-.04,0,.04),(0.,)),
 '5yaw 2deg':((0.,),(-4,-2,0,2,4)),'5yaw 4deg':((0.,),(-8,-4,0,4,8)),
 '9 20mm4deg':((-.02,0,.02),(-4,0,4)),'9 40mm8deg':((-.04,0,.04),(-8,0,8)),'9 30mm6deg':((-.03,0,.03),(-6,0,6)),
 '25 20mm4deg':((-.04,-.02,0,.02,.04),(-8,-4,0,4,8))}
for n,(x,w) in G.items():
    g=Grid(x,tuple(float(a) for a in w))
    for how in ('robust','near','filt','cplx','align','alignS','logmag','nearG'): show(n+' '+how,lambda q:g.C_(q,how))
