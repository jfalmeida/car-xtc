from lib import *
F=f[DEC]; K0=(0.,0.,0.)
def M(p): return meas(p)[DEC]
_d={}
def dirH(p):
    k=tuple(np.round(p,6))
    if k not in _d:
        if len(_d)>4000: _d.clear()
        _d[k]=Hk(p,direct=True)
    return _d[k]
def dly(p):
    """pure direct path length ear<->speaker as phase, [bins,2,2]"""
    E=ears(p)*B.A+np.array([p[0],p[1],0]); d=np.array([[np.linalg.norm(np.array(B.SPK[n])-e) for n in NM] for e in E]); return np.exp(-2j*np.pi*F[:,None,None]*d/B.c0)
def gridw(ax,q):
    """linear weights on sorted 1-D axis, clamped"""
    q=np.clip(q,ax[0],ax[-1]); i=min(max(np.searchsorted(ax,q)-1,0),len(ax)-2); u=(q-ax[i])/(ax[i+1]-ax[i]); w=np.zeros(len(ax)); w[i]=1-u; w[i+1]=u; return w
class Grid:
    """tensor grid of measurements in x and yaw (y=0)"""
    def __init__(s,xs=(0.,),yaws=(0.,)):
        s.xs,s.ys=list(xs),list(yaws); s.P=[(x,0.,y) for x in s.xs for y in s.ys]; s.H=np.stack([M(p) for p in s.P],1); s.C=np.stack([filt(M(p),F) for p in s.P],1)
        s.r_dly=np.stack([dly(p) for p in s.P],1); s.r_dir=np.stack([dirH(p) for p in s.P],1)
    def w(s,p):
        a=gridw(s.xs,p[0]) if len(s.xs)>1 else np.ones(1); b=gridw(s.ys,p[2]) if len(s.ys)>1 else np.ones(1); return np.outer(a,b).ravel()
    def C_(s,p,how):
        w=s.w(p)[None,:,None,None]
        if how=='near': return s.C[:,np.argmax(w)]
        if how=='filt': return (s.C*w).sum(1)
        if how=='cplx': return filt((s.H*w).sum(1),F)
        if how=='robust': return s.rob if hasattr(s,'rob') else s.__dict__.setdefault('rob',filt(s.H,F))
        if how=='logmag': # log-mag + phase, delay-aligned
            R=s.H/s.r_dly; i=np.argmax(w); ph=np.angle(R/R[:,i:i+1])
            return filt(np.exp((np.log(abs(R))*w).sum(1)+1j*(ph*w).sum(1))*R[:,i]/abs(R[:,i])*dly(p),F)
        if how=='align': return filt((s.H/s.r_dly*w).sum(1)*dly(p),F)
        if how=='alignS': return filt((s.H/s.r_dir*w).sum(1)*dirH(p),F)
        if how=='nearG': i=np.argmax(w); return filt(s.H[:,i]/s.r_dly[:,i]*dly(p),F)
class GP:
    """diffuse-field kernel sinc(k|dr|) per ear on arbitrary poses; mean = delay+sphere direct prediction (fraction g of the energy is reverberant)"""
    def __init__(s,P,noise=.02,mode='dir',mix=1.):
        s.P=P; s.H=np.stack([M(p) for p in P],1); s.mode=mode; s.r=np.stack([s.ref(p) for p in P],1); s.noise=noise; s.E=np.stack([ears(p)*B.A+np.array([p[0],p[1],0]) for p in P])
        s.k=2*F/B.c0; s.Z=[]
        for e in (0,1):
            d=np.linalg.norm(s.E[:,None,e]-s.E[None,:,e],axis=-1); K=np.sinc(s.k[:,None,None]*d)+noise*np.eye(len(P)); s.Z.append(np.linalg.inv(K))
    def ref(s,p): return dirH(p) if s.mode=='dir' else dly(p) if s.mode=='dly' else np.ones((len(F),2,2))
    def h(s,p):
        E=ears(p)*B.A+np.array([p[0],p[1],0]); out=np.zeros((len(F),2,2),complex); Rp=s.ref(p)
        for e in (0,1):
            ks=np.sinc(s.k[:,None]*np.linalg.norm(s.E[:,e]-E[e],axis=-1)); w=(ks[:,None]@s.Z[e])[:,0]
            if s.mode=='mean':pass
            # direct part taken as deterministic: fit complex gain a*ref, residual by kernel
            for j in (0,1):
                h=s.H[:,:,e,j]; r=s.r[:,:,e,j]
                if s.mode=='one': out[:,e,j]=(w*h).sum(1); continue
                Zr=(s.Z[e]@r[...,None])[...,0]; lam=1e-3
                a=(np.conj(Zr)*h).sum(1)/((np.conj(Zr)*r).sum(1).real+lam*abs(r[:,0])**2)
                # smooth a over ~1/3 oct so it is the direct sound, not the room
                a=smooth(a)
                out[:,e,j]=a*Rp[:,e,j]+(w*(h-a[:,None]*r)).sum(1)
        return out
    def C_(s,p,how=None): return filt(s.h(p),F)
_S=None
def smooth(a,oct=1/3):
    global _S
    if _S is None:
        L=np.log2(F); _S=np.exp(-.5*((L[:,None]-L[None])/(oct/2))**2)/F[None]; _S/=_S.sum(1,keepdims=True)
    return _S@a
HX={}
def ev(fn,kind,sel=None,n=40):
    g=[]
    for q in poses(kind,n):
        if sel: q=tuple(v if k in sel else 0. for k,v in zip(('x','y','w'),q))
        k=tuple(np.round(q,6))
        if k not in HX: HX[k]=Hk(q); HX[k,'r']=sepk(HX[k],np.eye(2)[None].astype(complex),F)
        g.append(sepk(HX[k],fn(q),F)-HX[k,'r'])
    return g
