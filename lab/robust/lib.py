import sys,os; sys.path.insert(0,'/home/claude/lab')
import numpy as np, bench as b
f=b.f; K=np.nonzero((f>=200)&(f<=7000))[0]; fk=f[K]; I2=np.eye(2)
def getset(seed,names=('mid_L','mid_R'),n=40,off=None):
    """cached true responses: dict kind->[head,f,2,2]"""
    p=f'/home/claude/lab/robust/c_{seed}_{"_".join(names)}_{n}_{"" if off is None else "off"}.npz'
    if os.path.exists(p): z=np.load(p); return {k:z[k] for k in b.MOVES}
    o={}
    for k in b.MOVES:
        hs=b.heads(k,n,seed)
        o[k]=np.stack([b.H(names,**h)[K] for h in hs]).astype(np.complex64)
    np.savez(p,**o); return o
OCT=[(c,(fk>=c*2**(-1/6))&(fk<c*2**(1/6))) for c in 1000*2**(np.arange(-5,8)/3) ]
def ev(S,C,full=True):
    """S from getset, C full-length filter. returns improvement [kind][band]=(med,p10), colour dict"""
    c=C[K]; r={}; col={}
    for k,Hs in S.items():
        G=Hs@c; g=[]
        for a,bb in b.BANDS:
            m=(fk>=a)&(fk<bb); w=1/fk[m][None,:,None,None]
            E=(abs(G[:,m])**2*w).sum(1); E0=(abs(Hs[:,m])**2*w).sum(1); s=lambda E:10*np.log10(np.stack([E[:,0,0]/E[:,0,1],E[:,1,1]/E[:,1,0]],1))
            x=s(E)-s(E0); g.append((np.median(x),np.percentile(x,10)))
        r[k]=np.array(g)
        d=[];mo=[]
        for _,m in OCT:
            P=lambda G:np.stack([(abs(G[:,m,e,e])**2).sum(1) for e in (0,1)],1); d.append(10*np.log10(P(G)/P(Hs)))
            Q=lambda G:(abs(G[:,m].sum(3))**2).sum(1); mo.append(10*np.log10(Q(G)/Q(Hs)))
        d=np.array(d); mo=np.array(mo); col[k]=(np.sqrt((d**2).mean()),abs(np.median(d,1)).max(),np.sqrt((mo**2).mean()))
    sv=np.linalg.norm(c,2,axis=(1,2)); m=(fk>300)&(fk<6000)
    rms=10*np.log10(np.average((abs(c)**2).sum((1,2))/2,weights=1/fk))
    return r,col,(20*np.log10(sv.max()),rms)
def show(t,S,C):
    r,c,g=ev(S,C); print(f'{t:34s}'+' | '.join(' '.join(f'{x[0]:4.1f}/{x[1]:4.1f}' for x in r[k]) for k in r)+f' | col {c["normal"][0]:.1f} max {c["normal"][1]:.1f} mono {c["normal"][2]:.1f} | gain pk {g[0]:.1f} rms {g[1]:.1f}',flush=True)
def bandw(lo,hi):
    lf=np.log2(np.maximum(f,1)); l=np.log2(1.3); return .5-.5*np.cos(np.pi*np.clip((lf-np.log2(lo/1.3))/l,0,1)*np.clip((np.log2(hi*1.3)-lf)/l,0,1))
def solve(R,lo=300,hi=3000,gmax=10.,mu=1.,lam0=1e-4,eq=False):
    """R[f(all K),ear,2,2]=E[h^H h] for each ear's row. mu = weight on leakage vs own-ear target."""
    C=np.tile(np.eye(2,dtype=complex),(len(f),1,1)); w=bandw(lo,hi)[K]; lim=10**(gmax/20)
    tr=np.einsum('feii->f',R).real; D=np.zeros((len(K),2,2),complex); todo=np.ones(len(K),bool); A=[];B=[]
    for q in (0,1):
        A.append(R[:,q]+mu*R[:,1-q]); B.append(R[:,q][:,:,q]-A[q][:,:,q])     # solve for c-e_q, so regularisation shrinks to 'no filter'
    A=np.stack(A,1); B=np.stack(B,1)
    for l in lam0*10**np.arange(0,6.2,.1):
        S=np.linalg.solve(A+(l*tr)[:,None,None,None]*I2,B[...,None])[...,0].transpose(0,2,1)
        D[todo]=S[todo]; todo&=np.linalg.norm(I2+D,2,axis=(1,2))>lim
        if not todo.any(): break
    Ck=I2+D
    if eq:
        for q in (0,1):
            p=np.einsum('fi,fij,fj->f',Ck[:,:,q].conj(),R[:,q],Ck[:,:,q]).real; p0=R[:,q,q,q].real
            # 1/3-oct smoothed magnitude correction
            o=np.log2(fk); cs=lambda x:np.r_[0,np.cumsum(x)]; i=np.searchsorted(o,o-1/6); j=np.searchsorted(o,o+1/6,side='right')
            s=lambda x:cs(x)[j]-cs(x)[i]; Ck[:,:,q]*=np.sqrt(np.clip(s(p0)/s(p),.5,2))[:,None]
    C[K]=I2+w[:,None,None]*(Ck-I2); return C
def outer(h): return h.conj()[...,:,None]*h[...,None,:]   # row h[...,2] -> h^H h
def norm(Hm):
    h=Hm[K]; return h/np.sqrt((abs(h)**2).mean((0,2),keepdims=True))   # row gains out
def R_rho(Hm,s_mm,floor=0.,p=2):
    """closed form: differential path jitter of s_mm (std) decorrelates the two speakers at each ear"""
    R=outer(norm(Hm)); r=(1-floor)*np.exp(-(2*np.pi*fk*s_mm/1e3/343)**p/2); R[:,:,0,1]*=r[:,None]; R[:,:,1,0]*=r[:,None]; return R
