import sys; sys.path[:0]=['/home/claude/lab/final','/home/claude/xtc']
import numpy as np, soundfile as sf, xtc, importlib
from combo import *
from scipy.signal import fftconvolve
names=('mid_L','mid_R'); r=np.random.default_rng(4); x=xtc.sweep_file()
def rec(fn,e,ppm,gain,pre,**kw):
    h=np.fft.irfft(H(names,**kw)[:,e],N,axis=0)[:6000]; y=sum(fftconvolve(x[:,j],h[:,j]) for j in (0,1)); y=xtc.stretch(np.r_[np.zeros(pre),y]*gain,1+ppm*1e-6)
    sf.write(fn,y+r.normal(0,3e-4,len(y)),FS,subtype='PCM_24')
q=lambda:dict(dx=r.normal(0,.004),dy=r.normal(0,.004),yaw=r.normal(0,1.))
rec('L1.wav',0,60,.2,30000,**q()); rec('R1.wav',1,64,.22,51234,**q()); rec('L2.wav',0,70,.2,7000,**q()); rec('R2.wav',1,75,.2,44444,**q())
print('--- trocadas'); xtc.filters(['R1.wav','L1.wav']); print('--- certas'); xtc.filters(['L1.wav','R1.wav','L2.wav','R2.wav'])
z=np.load('filters.npz'); ref=metrics(H([src(-30),src(30)],direct=True)[KI])['aze'][:7]; hs=[H(names,**k)[KI] for k in heads('normal',16,777)]
for n in ['nada']+[k for k in z if k!='H']:
    C=np.tile(np.eye(2),(len(f),1,1)) if n=='nada' else np.fft.rfft(z[n],axis=0); m=[metrics(h@C[KI]) for h in hs]; az=np.array([k['aze'][:7] for k in m]); base=globals().setdefault('BASE',{}); L=np.array([k['levs'][:,3] for k in m]); base[n]=L; d=L-base.get('Alinhado',L); d=(d-d.mean(1,keepdims=True)).mean(0)
    print(f"{n:10s} erro posicao {np.sqrt(((az-ref)**2).mean()):5.1f}  centro p90 {np.percentile(abs(az[:,3]),90):5.1f}  largura {np.mean(az[:,6]-az[:,0]):5.1f}  cor da voz rms {np.sqrt((d**2).mean()):.1f} pior {abs(d).max():.1f}")
xtc.export('Carro simulado'); xtc.testfile()
