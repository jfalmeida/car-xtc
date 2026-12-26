from combo import *
CARS={'A':dict(bench.BOX),'B':dict(x=(-.46,1.0),y=(-1.1,.95),z=(-.9,.34)),'C':dict(x=(-.38,1.1),y=(-1.5,1.2),z=(-1.0,.24))}
names=('mid_L','mid_R'); r=np.random.default_rng(9); ref=metrics(H([src(-30),src(30)],direct=True)[KI])['aze'][:7]; res={}
for car,bx in CARS.items():
    bench.BOX.clear(); bench.BOX.update(bx); bench._cache.clear()
    a,b=(H(names,dx=r.normal(0,.004),dy=r.normal(0,.004),yaw=r.normal(0,1.)) for _ in range(2)); Hm=bench.fdw(np.stack([a[:,0],b[:,1]],1)); A,C0=V.align(Hm)
    S0=lambda d:solve(Hm,V.target(d),jit=0)
    def flat(C):          # constant largest filter gain at every frequency (the published BACCH aim)
        s=np.linalg.norm(C,2,axis=(1,2)); s0=np.linalg.norm(C0,2,axis=(1,2)); return C*(s0/s)[:,None,None]
    def eq(C,mix=.5,o=1/3): # one common EQ: music-like input (centre + sides) keeps at the ears the level it has with alignment only
        M=np.array([[1,mix],[mix,1]]); p=lambda X:np.einsum('fij,jk,fik->f',X,M,X.conj()).real
        g=np.sqrt(V.smooth(p(A@C0),o)/V.smooth(p(A@C),o)); w=np.clip(np.log2(np.maximum(f,1)/200)/np.log2(1.5),0,1)*np.clip(np.log2(5000/np.maximum(f,1))/np.log2(1.3),0,1); return C*(np.clip(g,.5,2)**w)[:,None,None]
    F={'Alinhado':C0}
    for lb,d in (('Sala30',30),('Largo45',45),('Separado',None)):
        C=S0(d); F.update({lb:C,lb+' plano':flat(C),lb+' EQ comum':eq(C),lb+' EQ comum 1/6':eq(C,o=1/6)})
    hs=[H(names,**q)[KI] for q in heads('normal',16,777)]; base=[metrics(h@C0[KI])['levs'] for h in hs]
    for n,C in F.items():
        m=[metrics(h@C[KI]) for h in hs]; az=np.array([q['aze'][:7] for q in m]); d=np.array([q['levs'][:,:7]-b[:,:7] for q,b in zip(m,base)]); d=d-d.mean(1,keepdims=True)
        e=lambda k:np.sqrt((d[:,:,k]**2).mean()); g=20*np.log10(np.linalg.norm(C[KI],2,axis=(1,2)).max())
        res.setdefault(n,[]).append([np.sqrt(((az-ref)**2).mean()),np.percentile(abs(az[:,3]),90),e(3),e([0,6]),np.abs(d[:,:,3].mean(0)).max(),g])
print('media de 3 carros: erro pos, centro p90, cor da voz dB rms, cor dos lados dB rms, pior terco voz dB, ganho pico dB')
for n,v in res.items(): print(f'{n:22s}',np.round(np.mean(v,0),1))
