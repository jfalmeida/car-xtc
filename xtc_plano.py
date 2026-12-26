#!/usr/bin/env python3
"""Add-on to xtc.py: two extra modes whose filters keep the loudspeaker signal flat
and cancel through phase and the balance between speakers. Same commands as xtc.py:
  python3 xtc_plano.py filters L1.wav R1.wav L2.wav R2.wav --angles 21 48
  python3 xtc_plano.py export Tesla"""
import sys, numpy as np, xtc
CAP=.5   # dB, gain cap before flattening: low values gave the best tone in simulation
xtc.VIRT.update({'Plano 30°':('flat',30),'Plano sep.':('flat',None)})
_design,_target=xtc.design,xtc.target
def flat(A,C0,C):
    """scale both channels alike so that the largest filter gain is the same at every frequency"""
    n=lambda X:np.linalg.norm(X,2,axis=(1,2)); return C*(n(C0)/n(C))[:,None,None]
def design(A,C0,deg,beta=.05):
    if not isinstance(deg,tuple): return _design(A,C0,deg,beta)
    old,g=xtc.tone,xtc.GMAX; xtc.tone,xtc.GMAX=flat,CAP
    try: return _design(A,C0,deg[1],beta)
    finally: xtc.tone,xtc.GMAX=old,g
xtc.design=design; xtc.target=lambda P,deg:_target(P,deg[1] if isinstance(deg,tuple) else deg)
if __name__=='__main__':
    c=sys.argv[1:]
    if '--angles' in c: i=c.index('--angles'); xtc.ANGLES[:]=map(float,c[i+1:i+3]); del c[i:i+3]
    if c[:1]==['filters']: xtc.filters(c[1:])
    elif c[:1]==['export']: xtc.export(' '.join(c[1:]) or 'Tesla')
    else: print(__doc__)
