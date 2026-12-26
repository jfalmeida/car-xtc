import sys; sys.path[:0]=['/home/claude/lab/virtual','/home/claude/lab']
import numpy as np, bench, importlib.util
from ev import *           # metrics, KI, S, src, H, heads...
import best as V
sp=importlib.util.spec_from_file_location('rb','/home/claude/lab/robust/best.py'); RB=importlib.util.module_from_spec(sp); sp.loader.exec_module(RB)
def solve(Hm,T,lo=300,hi=3000,gmax=4.,beta=.05,jit=8.,angles=(21,48)):
    A,C0=V.align(Hm,angles); P=A@C0
    g=np.sqrt(V.smooth((np.abs(P)**2).sum((1,2)))/V.smooth((np.abs(T)**2).sum((1,2)))); T=T*g[:,None,None]
    k=(f>300)&(f<1600); X=((P*T.conj()).sum((1,2)))[k]; X/=np.abs(X)**.5+1e-30; t=np.arange(-.002,.008,5e-6); T=T*np.exp(-J*t[np.argmax((np.exp(np.outer(t,J[k]))@X).real)])[:,None,None]
    lf=np.log2(np.maximum(f,1)); l=np.log2(1.3); w=.5-.5*np.cos(np.pi*np.clip((lf-np.log2(lo/1.3))/l,0,1)*np.clip((np.log2(hi*1.3)-lf)/l,0,1)); K=np.nonzero(w)[0]
    ph=(2*np.pi*f[K]*jit/1e3/343)**2; rho=np.exp(-ph/2); rt=np.exp(-ph/8)
    h=A[K]; hh=h.conj().transpose(0,2,1); G=hh@h; G[:,0,1]*=rho; G[:,1,0]*=rho; R=(hh@T[K])*rt[:,None,None]-G@C0[K]
    m=V.smooth((np.abs(A)**2).sum((1,2)))[K]; lim=10**(gmax/20)*np.abs(C0).max(); D=np.zeros_like(h); todo=np.ones(len(K),bool)
    for b in np.geomspace(beta,100,45):
        s=np.linalg.solve(G+(b*m)[:,None,None]*np.eye(2),R); D[todo]=s[todo]; todo&=np.linalg.norm(C0[K]+D,2,axis=(1,2))>lim
        if not todo.any(): break
    C=C0.copy(); C[K]+=w[K][:,None,None]*D; return C
if __name__=='__main__':
    r=np.random.default_rng(9)
    CARS={'mesmo carro':dict(bench.BOX),'carro B':dict(x=(-.46,1.0),y=(-1.1,.95),z=(-.9,.34)),'carro C':dict(x=(-.38,1.1),y=(-1.5,1.2),z=(-1.0,.24))}
    names=('mid_L','mid_R'); ref=metrics(H([src(-30),src(30)],direct=True)[KI])['aze'][:7]
    for car,bx in CARS.items():
        bench.BOX.clear(); bench.BOX.update(bx); bench._cache.clear()
        # imperfect measurement: a few mm, 1 deg, 1 dB, separate clocks
        a,b=(H(names,dx=r.normal(0,.004),dy=r.normal(0,.004),yaw=r.normal(0,1.)) for _ in range(2)); M=np.stack([a[:,0],b[:,1]*1.1*np.exp(-J*.0031)[:,None]],1); Hm=bench.fdw(np.stack([a[:,0],b[:,1]],1)); Hm[:,1]*=1.1*np.exp(-J*.0031)[:,None]
        A,C0=V.align(Hm); T=lambda d,l=1.:V.target(d,l); F={'sem nada':np.tile(np.eye(2,dtype=complex),(len(f),1,1)),'alinhado':C0,'XTC v2 alinhado':bench.baseline(Hm)@C0,'XTC robusto alin.':RB.design(Hm)@C0,
          'sala30 (agente)':solve(Hm,T(30),jit=0),'sala30 robusta':solve(Hm,T(30)),'sala30 rob. 5k':solve(Hm,T(30),hi=5000),'largo45 robusto':solve(Hm,T(45)),'largo45 agente':solve(Hm,T(45),jit=0),'separado robusto':solve(Hm,T(None))}
        print('##',car,'| erro posicao, erro centro p90, largura, ondulacao centro dB, IC, variacao timbre centro dB  [normal | solto]')
        Hs={k:[H(names,**q)[KI] for q in heads(k,16,777)] for k in ('normal','loose')}
        for n,C in F.items():
            o=[]
            for k in Hs:
                m=[metrics(h@C[KI]) for h in Hs[k]]; az=np.array([q['aze'][:7] for q in m]); L=np.array([q['levs'][:,3] for q in m]); L=L-L.mean(1,keepdims=True); rp=np.sqrt((L**2).mean(1)).mean(); vr=L.std(0).mean()
                o.append(f"{np.sqrt(((az-ref)**2).mean()):5.1f} {np.percentile(abs(az[:,3]),90):5.1f} {np.mean(az[:,6]-az[:,0]):6.1f} {rp:4.1f} {np.mean([q['ic'] for q in m]):.2f} {vr:.1f}")
            print(f'{n:18s}',' | '.join(o),f'| ganho {20*np.log10(np.linalg.norm(C[KI],2,axis=(1,2)).max()):.1f} dB',flush=True)
