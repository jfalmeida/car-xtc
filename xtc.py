#!/usr/bin/env python3
"""XTC test for the car. Needs numpy, scipy, soundfile.
  python3 xtc.py sweep                                  -> XTC_sweep.wav
  python3 xtc.py split recording.wav                    -> L1 R1 L2 R2.wav, from one recording of XTC_guia.flac
  python3 xtc.py filters L1.wav R1.wav [L2.wav R2.wav]  -> filters.npz + report
  python3 xtc.py apply song.flac [...]                  -> blind A/B/C files + key.txt
  python3 xtc.py export [name]                          -> XTC_filtro.json for xtc-youtube.user.js
  python3 xtc.py testfile                               -> XTC_teste.json: left only, right only
Recordings: L1 = mic at LEFT ear, R1 = mic at RIGHT ear, each of the whole sweep file.
L2/R2 = second take, used only to check the filters on data they never saw.
Method: C = I + (H^H H + bI)^-1 H^H (diag(H) - H). Each ear keeps its own-side response,
so tone and an unknown start time or gain per recording cancel out."""
import sys, os, random, json, base64
import numpy as np, soundfile as sf
from scipy.signal import resample_poly, fftconvolve
FS=48000; F1,F2=100.,20000.; T=6.; P=8.; LEAD=3.; AMP=.25; N=16384; PRE,POST=2048,6144  # filter taps before and after its delay
LO,HI,GMAX=300,3000,10.                # XTC band in Hz, max filter gain in dB
WIN=np.array([60,40,25,16,10,7])/1000  # window after the first arrival: about 20 cycles, so long in the low mids, short above
ORIG,ALIGN,XTC='Original','Alinhado','XTC'

def ess():
    t=np.arange(int(T*FS))/FS; k=np.log(F2/F1)
    s=np.sin(2*np.pi*F1*T/k*(np.exp(t*k/T)-1))
    a=int(.05*FS); b=int(.01*FS)
    s[:a]*=.5-.5*np.cos(np.pi*np.arange(a)/a); s[-b:]*=.5+.5*np.cos(np.pi*np.arange(b)/b)
    return s
def sweep_file():
    x=np.zeros((int((LEAD+4*P+1)*FS),2)); s=AMP*ess()
    for k in range(4):
        i=int((LEAD+k*P)*FS); x[i:i+len(s),k%2]=s
    return x
def load(p):
    x,fs=sf.read(p,always_2d=True)
    if fs!=FS: x=resample_poly(x,FS,fs,axis=0)
    return x
def deconv(y):
    s=ess(); n=1<<int(np.ceil(np.log2(len(y)+len(s)))); S=np.fft.rfft(s,n)
    p=np.abs(S)**2; f=np.fft.rfftfreq(n,1/FS)
    reg=p.max()*1e-6*np.where((f>F1)&(f<F2*.95),1,1e4)
    return np.fft.irfft(np.fft.rfft(y,n)*S.conj()/(p+reg),n)[:len(y)]
def lag(a,b):
    """delay of b against a, in samples, sub-sample"""
    n=2*len(a); f=np.fft.rfftfreq(n,1/FS); X=np.fft.rfft(b,n)*np.fft.rfft(a,n).conj()
    X[(f<300)|(f>8000)]=0; u=16; c=np.fft.irfft(X,n*u); i=int(np.argmax(c))
    y0,y1,y2=c[i-1],c[i],c[(i+1)%len(c)]; d=i+.5*(y0-y2)/(y0-2*y1+y2)
    return (d-n*u if d>n*u/2 else d)/u
def stretch(y,r):
    u=8; z=resample_poly(y,u,1); t=np.arange(int(len(y)/r)-2)*r*u
    i=t.astype(int); w=t-i; i=np.minimum(i,len(z)-2); return z[i]*(1-w)+z[i+1]*w
def measure(path):
    """returns IRs (left speaker, right speaker) to this mic position, common time origin"""
    x=load(path); y=x[:,np.argmax((x**2).sum(0))]
    if np.mean(np.abs(y)>.99)>1e-5: print(f'  WARNING {path}: clipped, record again with less gain')
    total=0.; p=int(P*FS); m=4096
    for _ in range(3):
        h=deconv(y); e=np.convolve(h**2,np.ones(240)/240,'same'); L=len(e)-3*p
        if L<=0: sys.exit(f'{path}: too short, it must hold the whole sweep file')
        i=int(np.argmax(np.minimum(np.minimum(e[:L],e[p:p+L]),np.minimum(e[2*p:2*p+L],e[3*p:3*p+L]))))-m//4
        i=max(i,0); g=[h[i+k*p:i+k*p+m] for k in range(4)]
        r=(lag(g[0],g[2])+lag(g[1],g[3]))/2/(2*p); total+=r
        if abs(r)<2e-8: break
        y=stretch(y,1+r)
    pk=max(np.abs(q).max() for q in g); nz=np.sqrt(np.mean(h[max(i-6000,0):max(i-2000,1)]**2))
    same=min(np.corrcoef(g[0],g[2])[0,1],np.corrcoef(g[1],g[3])[0,1])
    print(f'  {os.path.basename(path)}: clock {total*1e6:+.0f} ppm, peak/noise {20*np.log10(pk/max(nz,1e-12)):.0f} dB, repeat match {same:.3f}')
    if same<.95: print('  WARNING: the two sweeps differ. Head or mic moved, or noise. Record again.')
    return np.array([(g[0]+g[2])/2,(g[1]+g[3])/2])
def window(ir,after):
    """same window on both speakers, from the first arrival, so their timing is kept"""
    e=np.abs(ir).max(0); a=int(np.argmax(e>.2*e.max())); pre=48; n=int(after*FS)
    w=np.zeros(ir.shape[1]); s=max(a-pre,0); w[s:a]=np.linspace(0,1,a-s,endpoint=False)
    k=np.arange(n); w2=np.where(k<n/2,1,.5+.5*np.cos(np.pi*(k-n/2)/(n/2))); w[a:a+n]=w2[:len(w)-a]
    return np.roll(ir*w,480-a,axis=1)
def matrix(l,r,after):
    return np.moveaxis(np.fft.rfft(np.stack([window(l,after),window(r,after)]),N),-1,0)  # [f,ear,speaker]
def matrix_fdw(l,r):
    f=np.fft.rfftfreq(N,1/FS); q=np.clip(20/np.maximum(f,1),WIN[-1],WIN[0]); M=[matrix(l,r,w) for w in WIN]
    p=np.interp(-np.log(q),-np.log(WIN),np.arange(len(WIN))); i=np.minimum(p.astype(int),len(WIN)-2); u=(p-i)[:,None,None]
    M=np.stack(M); k=np.arange(len(f)); return M[i,k]*(1-u)+M[i+1,k]*u
def align(l,r):
    """per-channel delay (samples) and gain that bring both speakers together at the head centre.
    Uses only left/right differences inside each recording, so the recordings need no common clock"""
    d=(lag(*window(l,.003))+lag(*window(r,.003)))/2    # right speaker later than left
    H=matrix(l,r,.008); f=np.fft.rfftfreq(N,1/FS); k=(f>LO)&(f<HI); w=1/f[k]
    g=.5*np.log10(((np.abs(H[k,0,0])**2*w).sum())/((np.abs(H[k,1,1])**2*w).sum())); g=np.clip(g,-.3,.3)
    print(f'  left speaker {"earlier" if d>0 else "later"} by {abs(d)/FS*1e3:.2f} ms, own-ear level left-right {20*g:+.1f} dB')
    return np.array([max(d,0),max(-d,0)]),10**-np.array([max(g,0),max(-g,0)])
def design(H,lo,hi,gmax):
    f=np.fft.rfftfreq(N,1/FS); C=np.tile(np.eye(2,dtype=complex),(len(f),1,1)); lim=10**(gmax/20)
    lf=np.log2(np.maximum(f,1)); w=np.clip((lf-np.log2(lo/1.3))/np.log2(1.3),0,1)*np.clip((np.log2(hi*1.3)-lf)/np.log2(1.3),0,1)
    w=.5-.5*np.cos(np.pi*w)
    for i in np.nonzero(w)[0]:
        h=H[i]; A=h.conj().T@h; B=h.conj().T@(np.diag(np.diag(h))-h); t=np.trace(A).real
        for b in 10**np.arange(-4,2.1,.1):
            D=np.linalg.solve(A+b*t*np.eye(2),B)
            if np.linalg.norm(np.eye(2)+D,2)<=lim: break
        C[i]+=w[i]*D
    return trim(np.roll(np.fft.irfft(C,N,axis=0),N//4,axis=0))
def trim(c):
    d=N//4; w=np.zeros(N)
    w[d-PRE:d]=.5-.5*np.cos(np.pi*np.minimum(2*np.arange(PRE)/PRE,1)); w[d:d+POST]=.5+.5*np.cos(np.pi*np.maximum(2*np.arange(POST)/POST-1,0))
    return c*w[:,None,None]
def crosstalk(H,C=None):
    G=H if C is None else H@C
    return np.array([np.abs(G[:,0,1])**2/np.abs(G[:,0,0])**2, np.abs(G[:,1,0])**2/np.abs(G[:,1,1])**2])
def bands(H,C=None):
    f=np.fft.rfftfreq(N,1/FS); G=H if C is None else H@C; out=[]
    for fc in (315,500,800,1250,2000,3150,5000):
        k=(f>fc/2**(1/3))&(f<fc*2**(1/3)); E=(np.abs(G[k])**2).sum(0)
        out.append((10*np.log10(E[0,0]/E[0,1]),10*np.log10(E[1,1]/E[1,0])))
    return np.array(out)
GUIDE=[1571123,3603010,7547301,11186627,14982459,18762130]  # sweep_file() starts in XTC_guia.flac: 2 level checks, L1 R1 L2 R2
def split(path):
    x=load(path); y=x[:,np.argmax((x**2).sum(0))]; h=deconv(y); B=480
    e=np.log(np.add.reduceat(h**2,np.arange(0,len(h),B))+1e-12); e=np.maximum(e,np.r_[e[1:],e[-1]])
    slot=lambda g:[int(round((g/FS+k*P)*FS/B)) for k in range(4)]
    def best(ps,lo,hi):
        s=[sum(e[q+p] if 0<=q+p<len(e) else -28 for p in ps) for q in range(lo,hi)]; return lo+int(np.argmax(s))
    t=best([p for g in GUIDE for p in slot(g)],-GUIDE[2]//B,max(1,len(e)-GUIDE[-1]//B))
    for g,n in zip(GUIDE[2:],('L1','R1','L2','R2')):
        q=best(slot(g),t-300,t+300)*B+g; a,b=q-FS//2,q+int(37.5*FS)
        if a<0 or q+int(36*FS)>len(y): print(f'  {n}: MISSING, recording started late or stopped early'); continue
        c=y[a:b]; pk=20*np.log10(np.abs(c).max()); print(f'  {n}: starts at {q/FS:.1f} s, peak {pk:.0f} dBFS, offset {(q-g)/FS-t*B/FS:+.2f} s')
        if abs((q-g)/FS-t*B/FS)>.5: print('  WARNING: the track was paused or dropped out before this point')
        sf.write(n+'.wav',c,FS,subtype='FLOAT')
def filters(a):
    print('Recordings'); I=[measure(p) for p in a]
    H=matrix_fdw(I[0],I[1]); chk=[('same take, all reflections',matrix(I[0],I[1],.06))]
    if len(I)==4: chk.append(('SECOND TAKE (the one that counts)',matrix(I[2],I[3],.06)))
    out={'H':np.stack([window(I[0],.06),window(I[1],.06)])}
    d,g=align(I[0],I[1]); f=np.fft.rfftfreq(N,1/FS); P=np.exp(-2j*np.pi*f[:,None]*d/FS)*g
    c=design(H,LO,HI,GMAX); C=np.fft.rfft(c,N,axis=0)
    out[ALIGN]=trim(np.roll(np.fft.irfft(P[:,:,None]*np.eye(2),N,axis=0),N//4,axis=0)); out[XTC]=trim(np.fft.irfft(C*P[:,None,:],N,axis=0))
    for lab,M in chk:
        b0,b1=bands(M),bands(M,np.fft.rfft(out[XTC],N,axis=0))
        print(f'\n{lab}: separation in dB, before -> after\n   Hz      left ear        right ear')
        for fc,x,y in zip((315,500,800,1250,2000,3150,5000),b0,b1):
            print(f'{fc:5d}  {x[0]:5.1f} -> {y[0]:5.1f}   {x[1]:5.1f} -> {y[1]:5.1f}')
    np.savez('filters.npz',**out); print('\nfilters.npz written')
def run(c,x): return np.stack([sum(fftconvolve(x[:,j],c[:,i,j]) for j in range(2)) for i in range(2)],1)
def loud(x,H):
    y=run(np.moveaxis(H,-1,0),x); n=1<<int(np.ceil(np.log2(len(y)))); f=np.fft.rfftfreq(n,1/FS)**2
    A=12194**2*f**2/((f+20.6**2)*np.sqrt((f+107.7**2)*(f+737.9**2))*(f+12194**2))
    return np.sqrt((np.abs(np.fft.rfft(y,n,axis=0)*A[:,None])**2).sum()/n/len(y))
def apply(songs):
    z=np.load('filters.npz'); key=[]
    for p in songs:
        x=load(p); x=x[:,:2] if x.shape[1]>1 else np.repeat(x,2,1); d=np.zeros((N//4+1,2,2)); d[-1]=np.eye(2)
        v={ORIG:run(d,x)}; v.update({k:run(z[k],x) for k in (ALIGN,XTC)})
        L=min(map(len,v.values())); v={k:q[:L]/loud(q[:L],z['H']) for k,q in v.items()}   # equal A-weighted level at the ears
        pk=max(np.abs(q).max() for q in v.values()); names=list(v); random.SystemRandom().shuffle(names)
        for l,k in zip('ABC',names):
            o=f'{os.path.splitext(os.path.basename(p))[0]}_{l}.flac'; sf.write(o,v[k]*.89/pk,FS,subtype='PCM_24'); key.append(f'{o} = {k}')
    open('key.txt','w').write('\n'.join(key)+'\n'); print(len(key),'files written, answers in key.txt')
def write_json(path,name,c,gain):
    """c: {label: filter [taps, out, in] with delay PRE, or None for the untouched sound}"""
    b=lambda q: base64.b64encode(np.concatenate([q[:,o,i] for i in range(2) for o in range(2)]).astype('<f4').tobytes()).decode()  # L>L L>R R>L R>R
    json.dump({'type':'xtc-filter','version':2,'name':name,'fs':FS,'delay':PRE,'modes':[{'label':k,'gain':gain[k],**({} if q is None else {'ir':b(q)})} for k,q in c.items()]},open(path,'w'),ensure_ascii=False); print(path)
def level(c,H):
    """gains: equal A-weighted level at the ears for music-like noise, and no clipping on it"""
    r=np.random.default_rng(0); n=FS*20; f=np.fft.rfftfreq(n,1/FS); w=1/np.sqrt(np.maximum(f,40)); d=np.zeros((PRE+1,2,2)); d[-1]=np.eye(2)
    a,b,m=(np.fft.irfft(np.fft.rfft(r.normal(size=n))*w,n) for _ in range(3)); x=np.stack([m+.6*a,m+.6*b],1); x/=np.abs(x).max()
    y={k:run(d if q is None else q,x) for k,q in c.items()}; g={k:1/loud(q,H) for k,q in y.items()}
    s=max(g[k]*np.abs(y[k]).max() for k in y)*10**(1/20); g={k:float(v/s) for k,v in g.items()}
    print({k:f'{20*np.log10(v):.1f} dB' for k,v in g.items()}); return g
def export(name):
    z=np.load('filters.npz'); c={ORIG:None,**{k:z[k][N//4-PRE:N//4+POST] for k in (ALIGN,XTC)}}
    write_json('XTC_filtro.json',name,c,level(c,z['H']))
def testfile():
    c={'Original':None,'Só esquerdo':np.zeros((PRE+POST,2,2)),'Só direito':np.zeros((PRE+POST,2,2))}
    for i,k in enumerate(('Só esquerdo','Só direito')): c[k][PRE,i,i]=1
    write_json('XTC_teste.json','TESTE',c,dict.fromkeys(c,.7))
if __name__=='__main__':
    c=sys.argv[1:] or ['']
    if c[0]=='sweep': sf.write('XTC_sweep.wav',sweep_file(),FS,subtype='PCM_24')
    elif c[0]=='split' and len(c)==2: split(c[1])
    elif c[0]=='filters' and len(c) in (3,5): filters(c[1:])
    elif c[0]=='apply' and len(c)>1: apply(c[1:])
    elif c[0]=='export': export(' '.join(c[1:]) or 'Tesla')
    elif c[0]=='testfile': testfile()
    else: print(__doc__)
