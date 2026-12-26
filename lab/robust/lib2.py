from lib import *
DIRS=np.array([[-.36,.93,0],[.75,.66,0]])           # generic guess: near speaker ahead-left, far speaker ahead-right
def draws(n,mm,deg,seed=0):
    r=np.random.default_rng(seed); 
    return np.c_[r.uniform(-mm,mm,(n,2))/1e3,np.zeros(n)],np.radians(r.uniform(-deg,deg,n))
def segs(Hm,edges_ms=(1.,2.,3.,4.5,6.5,9,13,20)):
    """split the measured impulse response in time slices after the direct sound"""
    h=np.fft.irfft(Hm,b.N,axis=0); e=abs(h).max((1,2)); a=int(np.argmax(e>.2*e.max())); out=[]; k=np.arange(b.N); lo=None
    ed=[a+int(x*48) for x in edges_ms]; r=12
    st=[np.clip((k-x+r)/(2*r),0,1) for x in ed]; W=[1-st[0]]+[st[i]-st[i+1] for i in range(len(st)-1)]+[st[-1]]
    return np.stack([np.fft.rfft(h*w[:,None,None],axis=0)[K] for w in W])
def virtual(Hm,n=24,mm=20,deg=4,seed=0,kd=1.,kr=1.,edges=(1.,2.,3.,4.5,6.5,9,13,20)):
    """(a) displaced responses: slice 0 moves with direct geometry, later slices arrive from random directions"""
    X=segs(Hm,edges); d,y=draws(n,mm,deg,seed); r=np.random.default_rng(seed+1); out=[]
    for p in range(n):
        u=r.normal(size=(len(X),2,3)); u/=np.linalg.norm(u,axis=2,keepdims=True); u[0]=DIRS       # direction per slice and speaker
        h=0
        for e in (0,1):
            pass
        H=np.zeros((len(K),2,2),complex)
        for e,s in ((0,-1),(1,1)):
            ear=s*.0875*np.array([np.cos(y[p])-1,np.sin(y[p]),0])+d[p]
            tau=-(u@ear)/343; tau[0]*=kd; tau[1:]*=kr
            H[:,e]=(X[:,:,e]*np.exp(-2j*np.pi*fk[None,:,None]*tau[:,None,:])).sum(0)
        out.append(H)
    return np.stack(out)
def Rof(Hs): return np.mean([outer(h/np.sqrt((abs(h)**2).mean((0,2),keepdims=True))) for h in Hs],0)
def Rsm(R,oct_):
    """frequency smoothing of the covariance"""
    o=np.log2(fk); i=np.searchsorted(o,o-oct_/2); j=np.searchsorted(o,o+oct_/2,side='right'); c=np.concatenate([np.zeros((1,)+R.shape[1:]),np.cumsum(R,0)]); return (c[j]-c[i])/(j-i)[:,None,None,None]
def align(Hm):
    """remove each path's bulk delay from the off-diagonal so covariance can be smoothed; returns phase to restore"""
    h=norm(Hm); x=np.zeros((len(K),2),complex)
    for e in (0,1):
        q=np.zeros(len(f),complex); g=Hm[:,e,0].conj()*Hm[:,e,1]; m=(f>300)&(f<4000); q[m]=(g/np.maximum(abs(g),1e-9))[m]
        r=np.fft.irfft(q); n=np.argmax(np.abs(r)); n=n-b.N if n>b.N/2 else n; x[:,e]=np.exp(-2j*np.pi*fk*n/48000)
    return x
def R_fs(Hm,s,oc):
    R=R_rho(Hm,s); x=align(Hm); R=R.copy(); R[:,:,0,1]*=x.conj(); R[:,:,1,0]*=x; R=Rsm(R,oc); R[:,:,0,1]*=x; R[:,:,1,0]*=x.conj(); return R
def minimax(Hs,it=6,p=1.,**k):
    """reweight positions (per frequency) toward those with worst leakage"""
    O=np.stack([outer(h/np.sqrt((abs(h)**2).mean((0,2),keepdims=True))) for h in Hs]); w=np.ones(O.shape[:2])
    for _ in range(it):
        W=w/w.sum(0); C=solve((O*W[:,:,None,None,None]).sum(0),**k); c=C[K]
        L=sum(np.einsum('fi,pfij,fj->pf',c[:,:,q].conj(),O[:,:,1-q],c[:,:,q]).real for q in (0,1)); w=(w*(L/L.mean(0))**(p/2))
    return C
