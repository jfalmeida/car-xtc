"""Steadier timing: mids (500-1500 Hz, short window) instead of the broadband first peak, one estimate shared by both takes."""
import sys; sys.path.insert(0,'/home/claude/xtc'); import numpy as np, xtc
xtc.timing(True); xtc.ANGLES[:]=[22,57]; f=xtc.f; J=xtc.J; I=np.load('irs.npy'); t=np.arange(-.0015,.0015,5e-6)
def tm(X,lo,hi):                                         # arrival of a minus arrival of b, X=a*conj(b)
    k=(f>lo)&(f<hi); Y=X[k]/(np.abs(X[k])**.5+1e-30); c=(np.exp(np.outer(t,J[k]))@Y).real/np.abs(Y).sum(); return t[c.argmax()],c.max()
W=[xtc.matrix(I[a],I[a+1],.003) for a in (0,2)]; G=[xtc.matrix_fdw(I[a],I[a+1]) for a in (0,2)]
lagE=[tm(sum(G[1][:,e,s]*G[0][:,e,s].conj() for s in (0,1)),300,3000)[0] for e in (0,1)]        # take 2 minus take 1, per ear
W2=[W[0],W[1]*np.exp(J[:,None]*np.array(lagE)[None])[:,:,None]]
a,ca=tm(sum(w[:,0,0]*w[:,0,1].conj() for w in W2),500,1500); b,cb=tm(sum(w[:,1,0]*w[:,1,1].conj() for w in W2),500,1500); x,cx=tm(sum(w[:,1,0]*w[:,0,0].conj() for w in W2),500,1500)
s=b-a; d=-(a+b)/2; p,q=(abs(xtc.arrive(v[:,0],v[:,1])) for v in map(xtc.sphere,xtc.ANGLES)); share=p/(p+q)
SHIFT=[s*share-x,s*share-x-0]; D=d; old=xtc.align
def align(H,say=True,take=0,d=None):
    d=D if d is None else d; A=H.copy(); A[:,1]*=np.exp(-J*(s*share-x))[:,None]
    if take: A*=np.exp(J[:,None]*np.array(lagE)[None])[:,:,None]
    k=(f>300)&(f<4000); g=np.sqrt([(np.abs(H[k][:,:,j])**2/f[k][:,None]).sum() for j in (0,1)]); g=g.min()/g; C=np.zeros_like(xtc.EYE)
    C[:,0,0]=g[0]*np.exp(-J*max(d,0)); C[:,1,1]=g[1]*np.exp(-J*max(-d,0)); return A,C
if __name__=='__main__':
    print('lag g2-g1 por ouvido ms',np.round(np.array(lagE)*1e3,3)); print('E-D ouvido esq',round(a*1e3,3),round(ca,2),'ouvido dir',round(b*1e3,3),round(cb,2),'soma',round(s*1e3,3),'modelo',round((p+q)*1e3,2),'| esq adiantado',round(d*1e3,3),'ms')
    for lo,hi in ((150,400),(300,800),(500,1500),(800,2500),(1500,4000)):
        for w in (.003,.007): 
            M=xtc.matrix(I[0],I[1],w); u=tm(M[:,0,0]*M[:,0,1].conj(),lo,hi); v=tm(M[:,1,0]*M[:,1,1].conj(),lo,hi); print(lo,hi,w,'soma',round((v[0]-u[0])*1e3,2),'esq adiantado',round(-(u[0]+v[0])*500,2),'corr',round(u[1],2),round(v[1],2))
    B=((150,300),(300,700),(700,1500),(1500,3000))
    for n in ('Sala 30°','Sala máxima'):
        deg,win,beta=xtc.VIRT[n]; M=[xtc.matrix_fdw(I[i],I[i+1],*win) for i in (0,2)]
        for dd in (D,D/2,0.):
            for HI in (1000,1500,2000,3000):
                xtc.HI=HI; r=[]
                for i,j in ((0,1),(1,0)):
                    A,c=align(M[i],take=i,d=dd); Bq=align(M[j],take=j,d=dd)[0]; C=xtc.design(A,c,deg,beta,xtc.LOW.get(n),xtc.CAP.get(n)); r.append((xtc.fit(Bq,c,deg),xtc.fit(Bq,C,deg),xtc.preecho(xtc.matrix(I[2*j],I[2*j+1],.08),C)))
                r0=np.mean([z[0] for z in r],0); r1=np.mean([z[1] for z in r],0); print(f'{n:12s} d {dd*1e3:+.2f} HI {HI}',' '.join(f'{u:5.1f}->{v:4.1f}' for u,v in zip(r0,r1)),'pre',round(np.mean([z[2] for z in r]),1),flush=True)
