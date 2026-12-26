"""Head-movement-robust XTC from ONE measured 2x2 response. numpy only.
design(Hm) -> C[f,speaker,input], Hm[f,ear,speaker] on rfftfreq(16384,1/48000). Unknown per-ear delay and gain do not matter.
Idea: use E[h^H h] per ear, not h. Movement of the head makes the phase between the two speakers uncertain by about
2*pi*f*jitter/c, so the off-diagonal term shrinks by exp(-phase_std^2/2); it is also averaged over 1/24 octave after the
bulk inter-speaker delay is removed, which discounts reflections that change quickly with frequency (and with position)."""
import numpy as np
def design(Hm,fs=48000,jitter_mm=8.,smooth_oct=1/24,leak_weight=4.,gmax=8.,lo=300.,hi=6000.,eq=True):
    N=2*(len(Hm)-1); f=np.fft.rfftfreq(N,1/fs); I=np.eye(2); C=np.tile(I.astype(complex),(len(f),1,1))
    l=np.log2(1.3); lf=np.log2(np.maximum(f,1)); w=.5-.5*np.cos(np.pi*np.clip((lf-np.log2(lo/1.3))/l,0,1)*np.clip((np.log2(hi*1.3)-lf)/l,0,1))
    K=np.nonzero((f>lo/1.5)&(f<hi*1.4))[0]; q=f[K]; o=np.log2(q); n=len(K)
    def sm(x,wd):
        i=np.searchsorted(o,o-wd/2); j=np.searchsorted(o,o+wd/2,side='right'); c=np.concatenate([np.zeros((1,)+x.shape[1:],x.dtype),np.cumsum(x,0)]); return (c[j]-c[i])/(j-i).reshape((-1,)+(1,)*(x.ndim-1))
    h=Hm[K]/np.sqrt((abs(Hm[K])**2).mean((0,2),keepdims=True)); R=h.conj()[...,:,None]*h[...,None,:]     # [f,ear,2,2]
    rho=np.exp(-(2*np.pi*q*jitter_mm/1e3/343)**2/2)
    for e in (0,1):
        g=Hm[:,e,0].conj()*Hm[:,e,1]; g=np.where((f>300)&(f<4000),g/np.maximum(abs(g),1e-30),0); d=int(np.argmax(abs(np.fft.irfft(g,N)))); d-=N*(d>N/2)
        x=np.exp(-2j*np.pi*q*d/fs); a=R[:,e,0,1]*rho*x.conj(); a=(sm(a,smooth_oct) if smooth_oct else a)*x; R[:,e,0,1]=a; R[:,e,1,0]=a.conj()
        for s in (0,1): R[:,e,s,s]=sm(R[:,e,s,s],smooth_oct) if smooth_oct else R[:,e,s,s]
    A=np.stack([R[:,i]+leak_weight*R[:,1-i] for i in (0,1)],1); B=np.stack([R[:,i][:,:,i]-A[:,i][:,:,i] for i in (0,1)],1)
    t=np.einsum('feii->f',R).real; D=np.zeros((n,2,2),complex); todo=np.ones(n,bool)
    for b in 1e-4*10**np.arange(0,6.2,.1):
        S=np.linalg.solve(A+(b*t)[:,None,None,None]*I,B[...,None])[...,0].transpose(0,2,1); D[todo]=S[todo]
        todo&=np.linalg.norm(I+D,2,axis=(1,2))>10**(gmax/20)
        if not todo.any(): break
    c=I+D
    if eq:      # give each own ear back its unfiltered 1/3-octave level (within 6 dB)
        for i in (0,1):
            p=np.einsum('fi,fij,fj->f',c[:,:,i].conj(),R[:,i],c[:,:,i]).real; c[:,:,i]*=np.sqrt(np.clip(sm(R[:,i,i,i].real,1/3)/sm(p,1/3),.25,4))[:,None]
    C[K]=I+w[K][:,None,None]*(c-I); return C
