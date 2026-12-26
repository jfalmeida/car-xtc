import sys; sys.path[:0]=['/home/claude/lab/final','/home/claude/xtc']
from combo import *; sys.path.insert(0,'/home/claude/xtc'); sys.modules.pop('xtc',None); import xtc, xtc_plano as X
CARS={'A':dict(bench.BOX),'B':dict(x=(-.46,1.0),y=(-1.1,.95),z=(-.9,.34)),'C':dict(x=(-.38,1.1),y=(-1.5,1.2),z=(-1.0,.24))}
names=('mid_L','mid_R'); r=np.random.default_rng(9); ref=metrics(H([src(-30),src(30)],direct=True)[KI])['aze'][:7]; res={}
q=np.random.default_rng(0); n=FS*12; fr=np.fft.rfftfreq(n,1/FS); a,b,m=(np.fft.irfft(np.fft.rfft(q.normal(size=n))/np.sqrt(np.maximum(fr,40)),n) for _ in range(3)); mus=np.stack([m+.6*a,m+.6*b],1); mus/=abs(mus).max()
for car,bx in CARS.items():
    bench.BOX.clear(); bench.BOX.update(bx); bench._cache.clear()
    a,b=(H(names,dx=r.normal(0,.004),dy=r.normal(0,.004),yaw=r.normal(0,1.)) for _ in range(2)); Hm=bench.fdw(np.stack([a[:,0],b[:,1]],1)); A,C0=xtc.align(Hm,False)
    F={'Alinhado':C0,'Sala 30':xtc.design(A,C0,30),'Separado':xtc.design(A,C0,None)}
    for cap in (4.,2.,.5):
        X.CAP=cap; F[f'Plano 30 cap{cap}']=xtc.design(A,C0,('flat',30)); F[f'Plano sep cap{cap}']=xtc.design(A,C0,('flat',None))
    hs=[H(names,**k)[KI] for k in heads('normal',16,777)]; base=[metrics(h@C0[KI])['levs'] for h in hs]; hr=np.fft.irfft(H(names),N,axis=0)[:4096]
    for nm,C in F.items():
        mm=[metrics(h@C[KI]) for h in hs]; az=np.array([k['aze'][:7] for k in mm]); d=np.array([k['levs'][:,3]-b[:,3] for k,b in zip(mm,base)]); d-=d.mean(1,keepdims=True)
        o=xtc.run(np.roll(np.fft.irfft(C,N,axis=0),4096,axis=0)[:12288],mus); vol=-20*np.log10(abs(o).max()*1/ xtc.loud(o,np.moveaxis(hr,0,-1)))
        res.setdefault(nm,[]).append([np.sqrt(((az-ref)**2).mean()),np.percentile(abs(az[:,3]),90),np.mean(az[:,6]-az[:,0]),np.sqrt((d**2).mean()),abs(d.mean(0)).max(),vol])
v0=np.mean(res['Alinhado'],0)[5]; print('media 3 carros: erro pos, centro p90, largura, cor voz rms, pior, volume possivel sem saturar vs alinhado dB')
for k,v in res.items(): v=np.mean(v,0); v[5]-=v0; print(f'{k:18s}',np.round(v,1))
