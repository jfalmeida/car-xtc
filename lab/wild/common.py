import sys,os; os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); sys.path.insert(0,'/home/claude/lab')
import numpy as np, bench as B
f=B.f; R=np.nonzero((f>=200)&(f<=7000))[0]; fr=f[R]; BANDS=B.BANDS
P='/home/claude/lab/wild/heads.npz'
if not os.path.exists(P):
    d={k:np.stack([B.H(**h)[R] for h in B.heads(k)]) for k in B.MOVES}; d['H0']=B.H(); np.savez(P,**d)
_z=np.load(P); H0=_z['H0']; HD={k:_z[k] for k in B.MOVES}
def bsep(Hx,C):
    """[head,band,ear] dB; C on R bins"""
    G=np.abs(Hx@C)**2; o=[]
    for a,b in BANDS:
        k=(fr>=a)&(fr<b); E=(G[:,k]/fr[k][None,:,None,None]).sum(1); o.append(np.stack([E[:,0,0]/E[:,0,1],E[:,1,1]/E[:,1,0]],1))
    return 10*np.log10(np.stack(o,1))
I=np.tile(np.eye(2,dtype=complex),(len(R),1,1)); S0={k:bsep(HD[k],I) for k in HD}
def imp(C,kind):
    if len(C)==len(f): C=C[R]
    return bsep(HD[kind],C)-S0[kind]
def line(C,kinds=('still','normal')):
    return ' | '.join(' '.join(f'{np.median(g[:,b]):.1f}/{np.percentile(g[:,b],10):.1f}' for b in range(4)) for g in (imp(C,k) for k in kinds))
def score(C,kind='still'):
    """median improvement 700-3000 Hz (mean of the two bands)"""
    return float(np.median(imp(C,kind)[:,1:3].mean(1)))
