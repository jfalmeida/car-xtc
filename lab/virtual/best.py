"""Virtual-speaker crosstalk filter. design(Hm)->C[f,speaker,input] on bench.f.
Unknown delay per row (each ear recorded in turn): the two arrival differences INSIDE each row are known, so p+q is known
(p = interaural delay of the left speaker, q = of the right one). The split p/q is not observable; it is taken from the
speaker angles as seen from the head (tape measure, degrees from straight ahead) through the sphere head. trim_us corrects what is left by ear."""
import os; os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import sys; sys.path.insert(0,'/home/claude/lab')
import numpy as np
from bench import H,f,N,FS
J=2j*np.pi*f
def src(az,r=2.): a=np.radians(az); return (r*np.sin(a),r*np.cos(a),0.)
def lag(a,b,lo=1000,hi=7000,mx=.004):
    """arrival of a minus arrival of b, s (early part, cross-correlation, sub-sample)"""
    def early(x):
        h=np.fft.irfft(x*((f>150)&(f<9000)),N); k0=int(np.argmax(np.abs(h)>.35*np.abs(h).max())); k=np.arange(N)-k0
        return np.fft.rfft(h*np.where(k<-48,0,np.where(k<12,1,np.where(k<36,.5+.5*np.cos(np.pi*(k-12)/24),0))))
    k=(f>lo)&(f<hi); X=early(a)[k]*np.conj(early(b)[k]); X/=np.abs(X)**.5+1e-30; t=np.arange(-mx,mx,5e-6); return t[np.argmax((np.exp(np.outer(t,J[k]))@X).real)]
def smooth(P,octv=1.):
    q=np.geomspace(20,24000,240); c=np.r_[0,np.cumsum(P)]; ix=lambda v:np.clip(np.searchsorted(f,v),1,len(f)); a,b=ix(q*2**(-octv/2)),ix(q*2**(octv/2)); b=np.maximum(b,a+1); b=np.minimum(b,len(f)); a=np.minimum(a,b-1)
    return np.exp(np.interp(np.log(np.maximum(f,20)),np.log(q),np.log((c[b]-c[a])/(b-a)+1e-20)))
_itd={}
def sphere_itd(az):
    if az not in _itd: D=H([src(az)],direct=True); _itd[az]=abs(lag(D[:,0,0],D[:,1,0]))
    return _itd[az]
def align(Hm,angles=(21,48),trim_us=0.):
    """(rows put on one clock, C0 = delay+gain alignment of the two speakers, attenuation only)"""
    a=lag(Hm[:,0,0],Hm[:,0,1]); b=lag(Hm[:,1,0],Hm[:,1,1]); s=b-a; p,q=sphere_itd(angles[0]),sphere_itd(angles[1]); p,q=s*p/(p+q),s*q/(p+q)
    now=lag(Hm[:,1,0],Hm[:,0,0]); A=Hm.copy(); A[:,1]*=np.exp(-J*(p-now+trim_us*1e-6))[:,None]
    D=-(a+b)/2; k=(f>300)&(f<4000); g=np.sqrt([(np.abs(Hm[k][:,:,j])**2/f[k][:,None]).sum() for j in (0,1)]); g=g.min()/g
    C0=np.zeros((len(f),2,2),complex); C0[:,0,0]=g[0]*np.exp(-J*max(D,0)); C0[:,1,1]=g[1]*np.exp(-J*max(-D,0)); return A,C0
def target(deg,leak=1.):
    """ideal pair at +-deg, or None = full separation. leak scales the far-ear path"""
    T=np.tile(np.eye(2,dtype=complex),(len(f),1,1)) if deg is None else H([src(-deg),src(deg)],direct=True)*np.exp(J*2/343.)[:,None,None]
    T[:,0,1]*=leak; T[:,1,0]*=leak; return T
def solve(Hm,T,lo=300,hi=3000,gmax=6.,beta=.02,slope=0.,angles=(21,48),trim_us=0.):
    A,C0=align(Hm,angles,trim_us); P=A@C0
    g=np.sqrt(smooth((np.abs(P)**2).sum((1,2)))/smooth((np.abs(T)**2).sum((1,2)))); T=T*g[:,None,None]
    k=(f>300)&(f<1600); X=((P*T.conj()).sum((1,2)))[k]; X/=np.abs(X)**.5+1e-30; t=np.arange(-.002,.008,5e-6); T=T*np.exp(-J*t[np.argmax((np.exp(np.outer(t,J[k]))@X).real)])[:,None,None]
    lf=np.log2(np.maximum(f,1)); l=np.log2(1.3); w=.5-.5*np.cos(np.pi*np.clip((lf-np.log2(lo/1.3))/l,0,1)*np.clip((np.log2(hi*1.3)-lf)/l,0,1)); K=np.nonzero(w)[0]
    h=A[K]; hh=h.conj().transpose(0,2,1); G=hh@h; R=hh@(T[K]-P[K]); m=smooth((np.abs(A)**2).sum((1,2)))[K]*(f[K]/1000)**slope; lim=10**(gmax/20)*np.abs(C0).max(); D=np.zeros_like(h); todo=np.ones(len(K),bool)
    for b in np.geomspace(beta,100,45):
        S=np.linalg.solve(G+(b*m)[:,None,None]*np.eye(2),R); D[todo]=S[todo]; todo&=np.linalg.norm(C0[K]+D,2,axis=(1,2))>lim
        if not todo.any(): break
    C=C0.copy(); C[K]+=w[K][:,None,None]*D; return C
def design(Hm,mode='room',**kw):
    """mode: 'room' = virtual pair at +-30 (winner), 'wide' = +-45, 'dry' = +-30 with half the far-ear path, 'full' = full separation.
    Options: angles=(left,right) of the real speakers in degrees, trim_us (positive moves the image right), gmax dB, lo, hi.
    C is zero-phase style: add ~20 ms bulk delay when making the FIR, and ~6.5 dB of digital headroom."""
    T={'room':(30,1.),'wide':(45,1.),'dry':(30,.5),'full':(None,1.)}[mode]; return solve(Hm,target(*T),**{'gmax':4.,'beta':.05,**kw})
