import os; os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import sys, numpy as np; sys.path.insert(0,'/home/claude/lab'); import bench as B
from scipy.special import spherical_jn, spherical_yn, eval_legendre
f=B.f; K=np.nonzero((f>=200)&(f<=7000))[0]; fk=f[K]
def pair(x,y,z): return [(-x,y,z),(x,y,z)]
WILD={'headrest':pair(.15,-.12,0.),'headrest_close':pair(.17,-.04,0.),'headrest_narrow':pair(.08,-.17,0.),'headliner':pair(.15,.05,.24),'dipole':pair(.06,.60,-.20),'dipole_wide':pair(.15,.60,-.20)}
SP=['mid_L','mid_R','door_L','door_R','tw_L','tw_R','rear_L','rear_R','center']+[p for v in WILD.values() for p in v]
ID={'mids':[0,1],'doors':[2,3],'tw':[4,5],'rear':[6,7],'center':[8]}
for i,n in enumerate(WILD): ID[n]=[9+2*i,10+2*i]
def idx(c): return sum((ID[n] for n in c.split('+')),[])
FC=np.r_[np.geomspace(2,24000,260)]
def near(p,dx=0.,dy=0.,dz=0.,yaw=0.,c0=B.c0,nmax=60):
    """near_exact on a coarse grid with the travel phase removed, then interpolated"""
    r=np.linalg.norm(np.array(p)-[dx,dy,dz]); o=near_exact(p,dx,dy,dz,yaw,c0,nmax,FC)*np.exp(2j*np.pi*FC*r/c0)[:,None]; q=np.maximum(B.f,2)
    return np.stack([np.interp(np.log(q),np.log(FC),o[:,e]) for e in (0,1)],1)*np.exp(-2j*np.pi*B.f*r/c0)[:,None]
def near_exact(p,dx=0.,dy=0.,dz=0.,yaw=0.,c0=B.c0,nmax=60,f=f):
    """exact point source outside a rigid sphere, pressure at both ears (bench uses plane-wave incidence, wrong for r<0.5 m)"""
    v=np.array(p)-[dx,dy,dz]; r=np.linalg.norm(v); k=2*np.pi*np.maximum(f,1)/c0; n=np.arange(nmax)[:,None]; yw=np.radians(yaw); o=[]
    with np.errstate(all='ignore'):
        R=(spherical_jn(n,k*r)-1j*spherical_yn(n,k*r))/(spherical_jn(n,k*B.A,True)-1j*spherical_yn(n,k*B.A,True))
    R=np.where(np.isfinite(R),R,0)*(2*n+1)
    for s in (-1,1):
        a=np.radians(90)-s*np.radians(100)+yw; ct=(v@[np.cos(a),np.sin(a),0])/r
        o.append(-(eval_legendre(np.arange(nmax),ct)@R)/(k*B.A**2))
    return np.stack(o,1)
def Hall(names=SP,**h):
    X=B.H(names,**h)
    for j,p in enumerate(names):
        if not isinstance(p,str):
            if np.linalg.norm(np.array(p))<.5: X[:,:,j]+=near(p,c0=B.c0,**h)-B.H([p],direct=True,**h)[:,:,0]
    return X
def restrict():
    """simulate only the bins K (true responses for scoring, 3.5x faster)"""
    B._cache.clear(); B.f=fk; B._fi=np.interp(fk,B.FG,np.arange(len(B.FG)))
def meas(X):
    """windowed 'measurement', each pair windowed from its own start"""
    o=np.empty((len(K),)+X.shape[1:],np.complex64)
    for g in ID.values(): o[:,:,g]=B.fdw(X[:,:,g])[K]
    return o
def limits(fq):
    """usable-band weight per speaker: smooth crossover-like amplitude factor"""
    lf=np.log2(fq); up=lambda c,w=.4: 1/(1+np.exp(-(lf-np.log2(c))/w*4)); S=np.ones((len(fq),len(SP)))
    S[:,[0,1,8]]=up(230)[:,None]; S[:,2:4]=(1-up(2300))[:,None]; S[:,4:6]=up(2200)[:,None]; S[:,2:4][fq>3000]=0; S[:,4:6][fq<1800]=0
    for n in WILD: S[:,ID[n]]=up(250)[:,None]
    return S
def design(HT,ids,main=(0,1),tgt=(0,1),lo=300,hi=6000,gmax=10.,bmin=1e-3,fq=fk,S=None,cross=1.):
    """HT[p,f,ear,all speakers]. min sum_p |E(Hp C-Tp)|^2+b|D|^2, C=C0+D, C0=identity on the 'main' pair, Tp=diag(own-side of tgt pair); weight 'cross' on the crosstalk rows"""
    P=len(HT); S=limits(fq) if S is None else S; h=HT[:,:,:,ids]*S[None,:,None,ids]; n=len(ids); C0=np.zeros((n,2)); C0[ids.index(main[0]),0]=C0[ids.index(main[1]),1]=1
    T=np.zeros(HT.shape[:3]+(2,),complex); T[:,:,0,0]=HT[:,:,0,tgt[0]]; T[:,:,1,1]=HT[:,:,1,tgt[1]]
    Rz=T-HT[:,:,:,ids]@C0; D=np.zeros((len(fq),n,2),complex); lim=10**(gmax/20); hc=h.conj()
    for q in (0,1):      # per input, ears weighted separately
        w=np.ones(2); w[1-q]=cross**2; G=np.einsum('pfei,e,pfej->fij',hc,w,h)/P; V=np.einsum('pfei,e,pfe->fi',hc,w,Rz[:,:,:,q])/P
        D[:,:,q]=0; (GV0:=None)
        if q==0: G0,V0=G,V
        else: G1,V1=G,V
    t=np.einsum('fii->f',G0+G1).real/2; todo=np.arange(len(fq)); E=np.eye(n)
    for b in 10**np.arange(np.log10(bmin),2.1,.1):
        r=(b*t[todo])[:,None,None]*E; D[todo,:,0]=np.linalg.solve(G0[todo]+r,V0[todo][...,None])[...,0]; D[todo,:,1]=np.linalg.solve(G1[todo]+r,V1[todo][...,None])[...,0]
        C=C0+S[todo][:,ids,None]*D[todo]; todo=todo[np.linalg.norm(C,2,axis=(1,2))>lim]
        if not len(todo): break
    lf=np.log2(fq); l=np.log2(1.3); w=.5-.5*np.cos(np.pi*np.clip((lf-np.log2(lo/1.3))/l,0,1)*np.clip((np.log2(hi*1.3)-lf)/l,0,1))
    return C0+w[:,None,None]*S[:,ids,None]*D
def psep(G,fq=fk):
    """G[...,f,2,2] -> sep [...,band,ear]"""
    o=[]
    for a,b in B.BANDS:
        k=(fq>=a)&(fq<b); E=np.einsum('...fij,f->...ij',np.abs(G[...,k,:,:])**2,1/fq[k]); o.append(np.stack([10*np.log10(E[...,0,0]/E[...,0,1]),10*np.log10(E[...,1,1]/E[...,1,0])],-1))
    return np.stack(o,-2)
def score(X,C,ids,fq=fk,ref=True):
    """X[head,f,ear,spk] true responses: improvement over raw mids -> (median, p10) per band"""
    g=psep(X[:,:,:,ids]@C[None],fq)-(psep(X[:,:,:,:2],fq) if ref else 0); return np.array([(np.median(g[:,b]),np.percentile(g[:,b],10)) for b in range(4)])
def show(s): return ' '.join(f'{a:5.1f}/{b:5.1f}' for a,b in s)
def full(C,ids,main):
    Z=np.zeros((len(f),len(ids),2),complex); Z[:,ids.index(main[0]),0]=Z[:,ids.index(main[1]),1]=1; Z[K]=C; return Z
