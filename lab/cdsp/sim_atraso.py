import numpy as np, itertools
from scipy.linalg import toeplitz, cho_factor, cho_solve
FS=48000;N=16384;f=np.fft.rfftfreq(N,1/FS);c=343.
def path(src,ear,side,g=1.):
    # frequency response src->ear, crude head shadow; side=+1 right ear
    v=src-ear;d=np.linalg.norm(v);s=side*v[0]/d
    sh=max(0,-s);extra=.0875*sh*(np.pi/2-1+0.6)   # extra path round the head
    fc=1500/(sh+1e-3);return g/d*np.exp(-2j*np.pi*f*(d+extra)/c)/np.sqrt(1+(f/fc)**2)
def car(head,spk,dim,R,order,rng):
    H=np.zeros((len(f),2,2),complex)
    for e,sd in ((0,-1),(1,1)):
        ear=head+np.array([sd*.075,0,0])
        for s in range(2):
            for n in itertools.product(range(-order,order+1),repeat=3):
                for p in itertools.product((0,1),repeat=3):
                    k=sum(abs(n[i]-p[i])+abs(n[i]) for i in range(3))
                    if k>order*2: continue
                    im=np.array([(1-2*p[i])*spk[s][i]+2*n[i]*dim[i] for i in range(3)])
                    sg=(1+0*f)*R**k/np.sqrt(1+(f/6000)**2)**k
                    H[:,e,s]+=path(im,ear,sd)*sg
    return H
from scipy.signal import lfilter
import sys
LM=4096
def normal(Hs,Ts,w,D):
    A=B=0
    z=np.exp(-2j*np.pi*f*D/FS)[:,None,None]
    for H,T in zip(Hs,Ts):
        h=np.conj(np.swapaxes(H,1,2));A=A+h@H*np.maximum(w,.02)[:,None,None];B=B+h@((T-H)*w[:,None,None])*z
    A/=len(Hs);B/=len(Hs)
    a=np.fft.irfft(A,N,axis=0);b=np.fft.irfft(B,N,axis=0)[:LM]
    M=np.block([[toeplitz(a[:LM,i,j],np.r_[a[0,i,j],a[-1:-LM:-1,i,j]]) for j in range(2)] for i in range(2)])
    return M,b,np.trace(M)/(2*LM)
t=np.arange(LM)
def modes(x,n=30,L=640):
    """pick n decaying resonances for the tail after L (OMP), return basis"""
    fr=np.geomspace(200,3600,240);F,TA=np.meshgrid(fr,np.array([4,8,15,30,60])*1e-3);F=F.ravel();TA=TA.ravel()
    k=t[:LM-L]/FS;E=np.exp(-k[:,None]/TA)*np.exp(2j*np.pi*k[:,None]*F);E/=np.linalg.norm(E,axis=0)
    y=x[L:];r=y.copy();S=[]
    for _ in range(n):
        c=E.real.T@r;s=E.imag.T@r;g=c*c+s*s
        if S:g[S]=0
        S.append(int(g.argmax()));Q=np.hstack([E[:,S].real,E[:,S].imag]);q=np.linalg.lstsq(Q,y,rcond=1e-8)[0];r=y-Q@q
    P=np.zeros((LM,2*n));P[L:]=Q
    U,sv,_=np.linalg.svd(P,full_matrices=False)
    return U[:,sv>1e-7*sv[0]],10*np.log10((r@r)/(y@y))
def solve(M,b,tr,beta,bases,D):
    d=np.zeros((LM,2,2))
    for c in range(2):
        P0,P1=bases[0][c],bases[1][c]
        G=np.zeros((2*LM,P0.shape[1]+P1.shape[1]));G[:LM,:P0.shape[1]]=P0;G[LM:,P0.shape[1]:]=P1
        key=id(P0),id(P1),id(M),c
        if key not in cache:cache[key]=(G.T@(M@G),G.T@np.r_[b[:,0,c],b[:,1,c]])
        R,q=cache[key];x=np.linalg.solve(R+beta*tr*np.eye(len(q)),q) ;v=G@x;d[:,0,c]=v[:LM];d[:,1,c]=v[LM:]
    z=np.exp(-2j*np.pi*f*D/FS)[:,None,None];return np.eye(2)*z+np.fft.rfft(d,N,axis=0),d
def err(H,C,T,D):
    G=H@C*np.exp(2j*np.pi*f*D/FS)[:,None,None]
    e=[10*np.log10((abs(G[k]-T[k])**2).sum()/(abs(T[k])**2).sum()) for a,b in((300,700),(700,1500),(1500,3000)) for k in[(f>a)&(f<b)]]
    # mono voice level at the ears, 1/6 oct, deviation from target
    m=[]
    for e_ in range(2):
        x=[];
        for fc in 300*2**(np.arange(0,3.33,1/6)):
            k=(f>fc*2**(-1/12))&(f<fc*2**(1/12));x.append(10*np.log10((abs(G[k,e_].sum(-1))**2).sum()/(abs(T[k,e_].sum(-1))**2).sum()))
        m.append(np.std(x))
    # separation: wrong-side level vs target
    return e+[np.mean(m)]
gain=lambda C:20*np.log10(np.linalg.norm(C[(f>300)&(f<3000)],2,axis=(1,2)).max())
out={};I_=np.eye(LM);Z=np.zeros((LM,0))
for seed in [int(sys.argv[1])]:
    cache={};r=np.random.default_rng(seed);dim=np.array([1.4,2.2,1.1])*r.uniform(.95,1.05,3)
    h0=np.array([.38,1.35,.85])+r.uniform(-.03,.03,3);spk=[np.array([.12,.45,.6]),np.array([1.28,.45,.6])]
    vs=[h0+.8*np.array([q*.5,-.866,0]) for q in(-1,1)]
    def pos(o):
        h=h0+np.array(o);return car(h,spk,dim,.62,3,r),np.stack([np.stack([path(v,h+[sd*.075,0,0],sd) for v in vs],-1) for sd in(-1,1)],1)
    des=[pos(o) for o in([0,0,0],[.02,0,0],[-.02,0,0])];tst=[des[0],pos([.008,.004,0]),pos([.03,.01,0]),pos([.06,.02,0])]
    H,T=des[0];ph=[];k=(f>300)&(f<3000)
    for s in range(2):
        tt=max((abs((np.conj(H[k,:,s])*T[k,:,s]*np.exp(2j*np.pi*f[k]*q)[:,None]).sum()),q) for q in np.arange(-.004,.004,5e-6))[1]
        ph.append(np.sqrt((abs(T[k,:,s])**2).sum()/(abs(H[k,:,s])**2).sum())*np.exp(-2j*np.pi*f*tt))
    ph=np.stack(ph,-1)[:,None,:];des=[(a*ph,b) for a,b in des];tst=[(a*ph,b) for a,b in tst]
    lf=np.log2(np.maximum(f,1));w=np.clip((lf-np.log2(250))/.3,0,1)*np.clip((np.log2(3600)-lf)/.3,0,1)
    I=np.tile(np.eye(2,dtype=complex),(len(f),1,1))
    out.setdefault(('so alinhado',0),[]).append([err(a,I,b,0) for a,b in tst]+[[0]*4])
    H,T=des[0]   # aligned car: design and test must use the same one
    def pre(C,D):
        # energy at the ears more than 5 ms before the main arrival, mono voice 300-3000
        b=((f>300)&(f<3000))[:,None];y=np.fft.irfft((H@C).sum(-1)*b*np.exp(2j*np.pi*f*.02)[:,None]**-1,N,axis=0);e=(y**2).sum(1);p=int(e.argmax());c=p-240
        return 10*np.log10(e[:c].sum()/e.sum())
    for D in(240,400,520,1200):
        M,b,tr=normal([H],[T],w,D);F6=I_[:,:640]
        cl=cho_factor(M+.5*tr*np.eye(2*LM),overwrite_a=True);x=cho_solve(cl,np.vstack([b[:,0],b[:,1]]));del cl
        lon=np.stack([x[:LM],x[LM:]],1)
        def rec(nm,C,be):out.setdefault((f'{nm} D={D/48:.0f}ms',be),[]).append([err(a,C,q,D) for a,q in tst]+[[gain(C),pre(C,D),0,0]])
        if D<600:
            ii=[[np.hstack([F6,modes(lon[:,i,c])[0]]) for c in range(2)] for i in range(2)]
            for nm,ba in(('640',[[F6,F6],[F6,F6]]),('640+30IIR',ii),('Dirac ideal',[[ii[0][0],Z],[Z,ii[1][1]]])):
                for be in(.5,1.,2.,4.):
                    C,_=solve(M,b,tr,be,ba,D);rec(nm,C,be)
        else:
            for be in(1.,3.):
                x=cho_solve(cho_factor(M+be*tr*np.eye(2*LM),overwrite_a=True),np.vstack([b[:,0],b[:,1]]))
                rec('4096',np.eye(2)*np.exp(-2j*np.pi*f*D/FS)[:,None,None]+np.fft.rfft(np.stack([x[:LM],x[LM:]],1),N,axis=0),be)
        cache.clear();del M
    rec0=out.setdefault(('alinhado pre',0),[]);rec0.append([err(a,I,b,0) for a,b in tst]+[[0,pre(I,0),0,0]])
import json;json.dump([[k,v] for k,v in out.items()],open(f'v{seed}.json','w'),default=float);print('ok',seed)
