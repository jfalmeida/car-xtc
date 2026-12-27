"""Stage with left edge, centre and right edge set one by one."""
import io,contextlib,sys,numpy as np
with contextlib.redirect_stdout(io.StringIO()): import final2 as Z
import tempos as Q, xtc
f=xtc.f;N=xtc.N;J=xtc.J;I=Q.I;S=Z.S;sph=Z.sph; BANDS=((300,700),(700,1500),(1500,3000),(3000,7000))
def stage(l,c,r,mix=1.):
    L,R,C=sph(l),sph(r),sph(c); p=lambda X:xtc.smooth((np.abs(X)**2).sum(1)); k=np.sqrt(p(L+R)/p(C)); k=np.minimum(k,2.)[:,None]; e=(k*C-L-R)/2*mix; return np.stack([L+e,R+e],2)
orig=xtc.target; TT=[None]
def target(P,deg):
    T=TT[0]; T=T*np.sqrt(xtc.smooth((np.abs(P)**2).sum((1,2)))/xtc.smooth((np.abs(T)**2).sum((1,2))))[:,None,None]
    k=(f>300)&(f<1600); X=((P*T.conj()).sum((1,2)))[k]; X/=np.abs(X)**.5+1e-30; t=np.arange(-.002,.02,5e-6); T=T*np.exp(-J*t[np.argmax((np.exp(np.outer(t,J[k]))@X).real)])[:,None,None]
    Y=(P*T.conj()).sum((1,2)); Y=xtc.csmooth(Y/(np.abs(Y)**.5+1e-12),2.); ph=np.unwrap(np.angle(Y)); ph-=2*np.pi*np.round(ph[int(np.argmin(abs(f-1000)))]/2/np.pi); return T*np.exp(1j*ph)[:,None,None]
def ild(v,lo,hi): k=(f>lo)&(f<hi); return 10*np.log10((np.abs(v[k,1])**2/f[k]).sum()/(np.abs(v[k,0])**2/f[k]).sum())
def hf(c,A,HI,ang):                                      # level between speakers above the cancelling band, so that treble sits with the voice
    out=[]
    for lo,hi in ((HI*1.2,4500),(4500,9000)):
        w=ild(sph(ang),lo,hi); g=np.arange(-3,3.01,.25); e=[abs(ild((A@(c*np.array([10**(-x/20),10**(x/20)])[None,None])).sum(2),lo,hi)-w) for x in g]; out.append(g[int(np.argmin(e))])
    x=np.interp(np.log2(np.maximum(f,1)),np.log2([HI*.8,HI*1.3,4000 if HI<3000 else 4500,7000]),[0,out[0],out[0],out[1]]); return c*np.stack([10**(-x/20),10**(x/20)],1)[:,None,:],out
def make(n,i,ang,HI,cap=None):
    w,b=xtc.VIRT[n][1:]; xtc.HI=HI; A,c=Q.align(xtc.matrix_fdw(I[2*i],I[2*i+1],*w),take=i,d=0.); W=Q.align(S[i],take=i,d=0.)[0]; c,o=hf(c,W,HI,ang[1]); TT[0]=stage(*ang); xtc.target=target
    C=xtc.design(A,c,0,b,xtc.LOW.get(n),cap or xtc.CAP.get(n)); xtc.target=orig; return (xtc.voice(A,C) if n in xtc.VOICE else C),o
g=np.arange(-90,91,1.); SP=np.stack([sph(float(a)) for a in g])
def seen(v,lo,hi):
    k=(f>lo)&(f<hi); X=v[k,1]*v[k,0].conj(); X/=np.abs(X)**.5+1e-30; q=SP[:,k,1]*SP[:,k,0].conj(); return int(g[int(np.argmax((X[None]*q.conj()).real.sum(1)))])
def report(name,mk):
    for lb,x in (('esq',[1,0]),('centro',[1,1]),('dir',[0,1])):
        o=[]
        for lo,hi in BANDS:
            r=[(seen(v,lo,hi),round(float(ild(v,lo,hi)),1)) for i in (0,1) for v in [Q.align(xtc.matrix_fdw(I[2*(1-i)],I[2*(1-i)+1]),take=1-i,d=0.)[0]@mk(i)@np.array(x)]]; o.append(r)
        print(f'{name:26s}{lb:7s}',*(f'{lo}: ang {r[0][0]:+d}/{r[1][0]:+d} niv {r[0][1]:+.1f}/{r[1][1]:+.1f} |' for (lo,hi),r in zip(BANDS,o)),flush=True)
if __name__=='__main__':
    for a in (-60,-45,-30,0,11,30,45,60): print('ideal',a,[round(float(ild(sph(a),*b)),1) for b in BANDS])
    for n in Z.h[0]: report(n,lambda i:Z.h[i][n])
    for n,HI in (('Sala 30°',3000),('Sala máxima',1500),('Sala máxima',2200)):
        for ang in ((-30,11,30),(-45,11,45),(-60,11,45)):
            C=[make(n,i,ang,HI) for i in (0,1)]; print('HF',[c[1] for c in C],'pre',round(np.mean([xtc.preecho(S[1-i],C[i][0]) for i in (0,1)]),1),'ganho',round(20*np.log10(np.linalg.norm(C[0][0],2,axis=(1,2)).max()),1)); report(f'{n} {HI} {ang}',lambda i:C[i][0])
