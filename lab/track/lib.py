"""Fast helpers on top of ../bench.py (never edited). pose = (dx,dy,yaw) in m, m, degrees."""
import os; os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); os.environ.setdefault('OMP_NUM_THREADS','1')
import sys; sys.path.insert(0,'/home/claude/lab')
import numpy as np, bench as B
f=B.f; NM=('mid_L','mid_R')
ALL=np.nonzero((f>=200)&(f<=7000))[0]; DEC=ALL[::int(os.environ.get('TRACK_STEP',4))]
_im=[B._images(B.SPK[n]) for n in NM]
IP=[np.array([q for q,_ in im]) for im in _im]
_i0=np.minimum(B._fi.astype(int),len(B.FG)-2); _u=B._fi-_i0
def ears(p):
    yw=np.radians(p[2]); o=[]
    for s in (-1,1):
        a=np.radians(90)-s*np.radians(100)+yw; o.append([np.cos(a),np.sin(a),0])
    return np.array(o)
def Hk(p,K=DEC,direct=False):
    """same maths as bench.H, only on bins K"""
    out=np.zeros((len(K),2,2),complex); h=np.array([p[0],p[1],0]); E=ears(p); i0=_i0[K]; u=_u[K][:,None]; fk=f[K]
    for j in (0,1):
        P=np.array([B.SPK[NM[j]]]) if direct else IP[j]
        G=np.ones((len(K),1)) if direct else GG(j,K)
        v=P-h; d=np.linalg.norm(v,axis=1); base=G/d*np.exp(-2j*np.pi*fk[:,None]*d/B.c0)
        for e in (0,1):
            t=np.degrees(np.arccos(np.clip(v@E[e]/d,-1,1)))/3; k=np.minimum(t.astype(int),59); w=t-k
            col=B.TB[:,k]*(1-w)+B.TB[:,k+1]*w; out[:,e,j]=(base*(col[i0]*(1-u)+col[i0+1]*u)).sum(1)
    return out
_gg={}
def GG(j,K):
    key=(j,len(K),K[0])
    if key not in _gg: _gg[key]=np.stack([np.broadcast_to(g,f.shape)[K] for _,g in _im[j]],1)
    return _gg[key]
def Hfull(p): return B.H(dx=p[0],dy=p[1],yaw=p[2])
_ms={}
def meas(p):
    """windowed 'measurement' at a pose, full bins"""
    k=tuple(np.round(p,6))
    if k not in _ms: _ms[k]=B.fdw(Hfull(p))
    return _ms[k]
def filt(h,fk,lo=300,hi=3000,gmax=10.,T=None):
    """bench.baseline on any bin set. h[bins,2,2] (or [bins,n,2,2] stacked poses -> pose-averaged robust filter)"""
    if h.ndim==3: h=h[:,None]
    C=np.tile(np.eye(2,dtype=complex),(len(fk),1,1)); lim=10**(gmax/20); lf=np.log2(np.maximum(fk,1)); l=np.log2(1.3)
    w=.5-.5*np.cos(np.pi*np.clip((lf-np.log2(lo/1.3))/l,0,1)*np.clip((np.log2(hi*1.3)-lf)/l,0,1)); K=np.nonzero(w)[0]; h=h[K]
    hh=h.conj().transpose(0,1,3,2); Tt=np.einsum('fnii->fni',h)[...,None]*np.eye(2); G=(hh@h).mean(1); R=(hh@(Tt-h)).mean(1); t=np.einsum('fii->f',G).real
    D=np.zeros_like(R); todo=np.arange(len(K))
    for b in 10**np.arange(-4,2.1,.1):
        S=np.linalg.solve(G[todo]+(b*t[todo])[:,None,None]*np.eye(2),R[todo]); D[todo]=S
        M=np.eye(2)+S; fr=(abs(M)**2).sum((1,2)); dt=abs(M[:,0,0]*M[:,1,1]-M[:,0,1]*M[:,1,0])**2
        s=np.sqrt((fr+np.sqrt(np.maximum(fr**2-4*dt,0)))/2); todo=todo[s>lim]
        if not len(todo): break
    C[K]+=w[K][:,None,None]*D; return C
_ref={}
def sepk(Hx,C,fk):
    G=Hx@C; o=[]
    for a,b in B.BANDS:
        k=(fk>=a)&(fk<b); E=(abs(G[k])**2/fk[k][:,None,None]).sum(0); o.append([10*np.log10(E[0,0]/E[0,1]),10*np.log10(E[1,1]/E[1,0])])
    return np.array(o)
def imp(Hx,C,fk): return sepk(Hx,C,fk)-sepk(Hx,np.eye(2)[None].astype(complex),fk)
def fmt(g):
    g=np.array(g); return ' '.join(f'{np.median(g[:,b]):5.1f}/{np.percentile(g[:,b],10):5.1f}' for b in range(4))
def poses(kind,n=40): return [(h['dx'],h['dy'],h['yaw']) for h in B.heads(kind,n)]
