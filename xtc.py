#!/usr/bin/env python3
"""XTC test for the car. Needs numpy, scipy, soundfile.
  python3 xtc.py sweep                                  -> XTC_sweep.wav
  python3 xtc.py split recording.wav                    -> L1 R1 L2 R2.wav, from one recording of XTC_guia.flac
  python3 xtc.py all recording.wav [name] --pos ...     -> split, filters and export in one go
  python3 xtc.py filters L1.wav R1.wav [L2.wav R2.wav]  -> filters.npz + report
  python3 xtc.py filters CL.wav CR.wav EL.wav ER.wav DL.wav DR.wav L2.wav R2.wav   head in the middle, SHIFT to the left, to the right,
                                                        and in the middle again: one filter from the first three, checked with the last
  python3 xtc.py apply song.flac [...]                  -> blind A, B, C... files + key.txt
  python3 xtc.py export [name]                          -> XTC_filtro.json for xtc-youtube.user.js
  python3 xtc.py testfile                               -> XTC_teste.json: left only, right only
Recordings: L1 = mic at LEFT ear, R1 = mic at RIGHT ear, each of the whole sweep file.
L2/R2 = second take, used only to check the filters on data they never saw.
Add --pos 60 38 60 60 98 60 to filters: cm from the middle of the head to each mid, forward side down (left), then right.
Or --angles 26 52: the same as sideways angles in degrees.
Method: regularised least squares towards what an ideal speaker pair would give at the ears (rigid-sphere head)."""
import sys, os, random, json, base64
import numpy as np, soundfile as sf
from scipy.signal import resample_poly, fftconvolve
from scipy.special import spherical_jn, spherical_yn, eval_legendre
FS=48000; F1,F2=100.,20000.; T=6.; P=8.; LEAD=3.; AMP=.25; N=16384; PRE,POST=2048,6144  # filter taps before and after its delay
LO,HI,GMAX=300,3000,4.                 # XTC band in Hz, max filter gain in dB
ANGLES=[21.,48.]                        # left and right speaker, degrees from straight ahead, seen from the driver's head
ORIG,ALIGN='Original','Alinhado'
# mode: target (ideal speaker pair at +-deg, None = full separation), window (cycles, shortest s, longest s), regularisation.
# Short windows and more regularisation: less sound before the voice (pre-echo), a little less precise image.
VIRT={'Sala 30°':(30,(20,.007,.06),.05),'Sala 30° mais':(30,(20,.007,.06),.05),'Sala longa':(30,(40,.015,.12),.05),'Sala máxima':(30,(80,.03,.12),.02)}
VOICE={'Sala 30° mais','Sala longa','Sala máxima'}   # modes with a finer common EQ on the centred voice
CAP={'Sala máxima':8.}   # max filter gain in dB where it differs from GMAX
BOTH={'Sala máxima'}   # modes made from the average of both takes; their check still uses a filter made from the first take alone
LOW={'Sala longa':150,'Sala máxima':150}   # lower band edge in Hz where it differs from LO: less drag in the body of a snare

def ess():
    t=np.arange(int(T*FS))/FS; k=np.log(F2/F1)
    s=np.sin(2*np.pi*F1*T/k*(np.exp(t*k/T)-1))
    a=int((.1 if F1<100 else .05)*FS); b=int(.01*FS)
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
def matrix_fdw(l,r,cycles=20,tmin=.007,tmax=.06):
    WIN=np.geomspace(tmax,tmin,6)   # window after the first arrival: `cycles` periods, within limits
    f=np.fft.rfftfreq(N,1/FS); q=np.clip(cycles/np.maximum(f,1),WIN[-1],WIN[0]); M=[matrix(l,r,w) for w in WIN]
    p=np.interp(-np.log(q),-np.log(WIN),np.arange(len(WIN))); i=np.minimum(p.astype(int),len(WIN)-2); u=(p-i)[:,None,None]
    M=np.stack(M); k=np.arange(len(f)); return M[i,k]*(1-u)+M[i+1,k]*u
f=np.fft.rfftfreq(N,1/FS); J=2j*np.pi*f; EYE=np.tile(np.eye(2,dtype=complex),(len(f),1,1))
def sphere(az):
    """rigid-sphere head (radius 8.75 cm, ears at +-100 deg): both ears for a far source at az degrees, right positive"""
    g=np.geomspace(50,24000,160); o=np.zeros((len(g),2),complex); m=np.cos(np.radians(np.array([az+100,az-100,90])))
    for i,q in enumerate(g):
        x=2*np.pi*q*.0875/343; n=np.arange(int(x*1.3+12)); d=spherical_jn(n,x,True)-1j*spherical_yn(n,x,True)
        v=((2*n+1)*1j**(n-1)/d)@np.array([eval_legendre(k,m) for k in n])/x**2; o[i]=v[:2]
        if i==0: ph=np.conj(v[2])/abs(v[2])
    o*=ph; g=np.r_[0,g]; o=np.r_[np.ones((1,2)),o]; return np.stack([np.interp(f,g,o[:,e].real)+1j*np.interp(f,g,o[:,e].imag) for e in (0,1)],1)
def arrive(a,b,lo=1000,hi=7000,mx=.004):
    """arrival of a minus arrival of b, seconds, from the early sound only"""
    def early(x):
        h=np.fft.irfft(x*((f>150)&(f<9000)),N); k=np.arange(N)-int(np.argmax(np.abs(h)>.35*np.abs(h).max()))
        return np.fft.rfft(h*np.where(k<-48,0,np.where(k<12,1,np.where(k<36,.5+.5*np.cos(np.pi*(k-12)/24),0))))
    k=(f>lo)&(f<hi); X=early(a)[k]*np.conj(early(b)[k]); X/=np.abs(X)**.5+1e-30; t=np.arange(-mx,mx,5e-6); return t[np.argmax((np.exp(np.outer(t,J[k]))@X).real)]
def smooth(P,o=1.):
    q=np.geomspace(20,24000,240); c=np.r_[0,np.cumsum(P)]; ix=lambda v:np.clip(np.searchsorted(f,v),1,len(f)); a,b=ix(q*2**(-o/2)),ix(q*2**(o/2)); b=np.minimum(np.maximum(b,a+1),len(f)); a=np.minimum(a,b-1)
    return np.exp(np.interp(np.log(np.maximum(f,20)),np.log(q),np.log((c[b]-c[a])/(b-a)+1e-20)))
def align(H,say=True):
    """H with both ears on one clock, and the filter that only lines up the speakers (delay and level).
    The two recordings share no clock. Differences inside each give the sum of the two interaural delays; ANGLES split it."""
    a=arrive(H[:,0,0],H[:,0,1]); b=arrive(H[:,1,0],H[:,1,1]); s=b-a
    if say and s<=1e-4: print('  WARNING: the left speaker does not reach the left ear first. Ears or left/right channels are probably swapped.')
    p,q=(abs(arrive(v[:,0],v[:,1])) for v in map(sphere,ANGLES)); p=s*p/(p+q); A=H.copy(); A[:,1]*=np.exp(-J*(p-arrive(H[:,1,0],H[:,0,0])))[:,None]
    d=-(a+b)/2; k=(f>300)&(f<4000); g=np.sqrt([(np.abs(H[k][:,:,j])**2/f[k][:,None]).sum() for j in (0,1)]); g=g.min()/g; C=np.zeros_like(EYE)
    C[:,0,0]=g[0]*np.exp(-J*max(d,0)); C[:,1,1]=g[1]*np.exp(-J*max(-d,0))
    if say: print(f'  left speaker {"earlier" if d>0 else "later"} by {abs(d)*1e3:.2f} ms and {"louder" if g[0]<g[1] else "quieter"} by {abs(20*np.log10(g[0]/g[1])):.1f} dB')
    return A,C
def csmooth(X,o):
    q=np.geomspace(20,24000,480); c=np.r_[0,np.cumsum(X)]; ix=lambda v:np.clip(np.searchsorted(f,v),1,len(f)); a,b=ix(q*2**(-o/2)),ix(q*2**(o/2)); b=np.minimum(np.maximum(b,a+1),len(f)); a=np.minimum(a,b-1); y=(c[b]-c[a])/(b-a)
    return np.interp(f,q,y.real)+1j*np.interp(f,q,y.imag)
def target(P,deg,x=0.):
    """what each ear should get, scaled and timed to fit the aligned car response P. x: head moved to the right, metres; the ideal pair stays where it was"""
    T=EYE.copy() if deg is None else np.stack([sphere(-deg),sphere(deg)],2)
    if x and deg is not None: T=T*np.exp(-J[:,None]*np.array([1,-1])*x*np.sin(np.radians(deg))/343)[:,None,:]
    T=T*np.sqrt(smooth((np.abs(P)**2).sum((1,2)))/smooth((np.abs(T)**2).sum((1,2))))[:,None,None]
    k=(f>300)&(f<1600); X=((P*T.conj()).sum((1,2)))[k]; X/=np.abs(X)**.5+1e-30; t=np.arange(-.002,.02,5e-6); T=T*np.exp(-J*t[np.argmax((np.exp(np.outer(t,J[k]))@X).real)])[:,None,None]
    # follow the slow phase of the car itself (crossovers, bass arriving later): changing it is not needed, costs gain and
    # leaves a hole and a jump in time where the filter band starts
    Z=(P*T.conj()).sum((1,2)); Z=csmooth(Z/(np.abs(Z)**.5+1e-12),2.); ph=np.unwrap(np.angle(Z)); ph-=2*np.pi*np.round(ph[int(np.argmin(abs(f-1000)))]/2/np.pi); return T*np.exp(1j*ph)[:,None,None]
def design(As,C0,deg,beta=.05,lo=None,cap=None,xs=None):
    """min sum over head positions of |AC-T|^2, + b|C-C0|^2, between LO and HI, with b raised where the filter gain would pass GMAX. As: one car response or a list"""
    As=As if isinstance(As,list) else [As]; xs=xs or [0.]*len(As)
    lf=np.log2(np.maximum(f,1)); l=np.log2(1.3); w=.5-.5*np.cos(np.pi*np.clip((lf-np.log2((lo or LO)/1.3))/l,0,1)*np.clip((np.log2(HI*1.3)-lf)/l,0,1)); K=np.nonzero(w)[0]; G=R=m=0.
    for A,x in zip(As,xs):
        P=A@C0; T=target(P,deg,x); h=A[K]; hh=h.conj().transpose(0,2,1); G=G+hh@h/len(As); R=R+hh@(T-P)[K]/len(As); m=m+smooth((np.abs(A)**2).sum((1,2)))[K]/len(As)
    lim=10**((cap or GMAX)/20)*np.abs(C0).max(); D=np.zeros_like(h); todo=np.ones(len(K),bool)
    for b in np.geomspace(beta,100,45):
        S=np.linalg.solve(G+(b*m)[:,None,None]*np.eye(2),R); D[todo]=S[todo]; todo&=np.linalg.norm(C0[K]+D,2,axis=(1,2))>lim
        if not todo.any(): break
    C=C0.copy(); C[K]+=w[K][:,None,None]*D; return tone(As,C0,C)
def tone(As,C0,C):
    """one EQ, the same for both channels, so it cannot move the image: music (centre plus sides) keeps at the ears
    the 1/3-octave level it has with alignment only. Boost at most 3 dB, cut at most 6 dB"""
    M=np.array([[1,.5],[.5,1]]); p=lambda c:smooth(sum(np.einsum('fij,jk,fik->f',A@c,M,(A@c).conj()).real for A in As),1/3); g=np.clip(np.sqrt(p(C0)/p(C)),.5,2**.5)
    w=np.clip(np.log2(np.maximum(f,1)/110)/np.log2(1.5),0,1)*np.clip(np.log2(5000/np.maximum(f,1))/np.log2(1.3),0,1); return C*(g**w)[:,None,None]
def voice(As,C,o=1/6):
    """finer common EQ: evens out the ripple that reflections leave on a centred voice. Boost at most 3 dB, cut at most 6"""
    As=As if isinstance(As,list) else [As]; p=lambda o:smooth(sum((np.abs((H@C).sum(2))**2).mean(1) for H in As),o); g=np.sqrt(np.clip(p(1.)/p(o),.25,2.)); w=np.clip(np.log2(np.maximum(f,1)/110)/np.log2(1.5),0,1)*np.clip(np.log2(5000/np.maximum(f,1))/np.log2(1.3),0,1); return C*(g**w)[:,None,None]
def fit(A,C,deg,x=0.):
    """how close the ears get to the target, in dB per band (0 = as wrong as silence)"""
    P=A@C; T=target(P,deg,x); return [-10*np.log10((np.abs(P-T)[k]**2).sum()/(np.abs(T)[k]**2).sum()) for k in ((f>=a)&(f<b) for a,b in ((150,300),(300,700),(700,1500),(1500,3000)))]
def trim(c):
    d=N//4; w=np.zeros(N)
    w[d-PRE:d]=.5-.5*np.cos(np.pi*np.minimum(2*np.arange(PRE)/PRE,1)); w[d:d+POST]=.5+.5*np.cos(np.pi*np.maximum(2*np.arange(POST)/POST-1,0))
    return c*w[:,None,None]
POSITIONS=[431999,2243116,3635115,5411115,6803114,8579114,9971114,11747114,13139113]  # in XTC_posicoes.flac: level check, then both ears: middle, left, right, middle
SHIFT=.02                                # metres the head moves to each side in XTC_posicoes.flac
GUIDE=[1571123,3603010,7547301,11186627,14982459,18762130]  # sweep_file() starts in XTC_guia.flac: 2 level checks, L1 R1 L2 R2
SHORT=[480000,1824000]                                            # sweep starts in XTC_curta.flac: left ear, right ear
BASS=[480000,2016000]                                             # the same in XTC_graves.flac
def timing(track):
    """'long' (or False): 6 s sweeps every 8 s. 'short' (or True) and 'positions': 3 s every 4 s. 'bass': 4 s every 5 s, from 40 Hz instead of 100"""
    global T,P,LEAD,F1
    T,P,LEAD,F1={'long':(6.,8.,3.,100.),'short':(3.,4.,1.,100.),'bass':(4.,5.,1.,40.),'positions':(3.,4.,1.,100.)}[{True:'short',False:'long'}.get(track,track)]
def locate(y,G,use):
    h=deconv(y); B=480; e=np.log(np.add.reduceat(h**2,np.arange(0,len(h),B))+1e-12); e=np.maximum(e,np.r_[e[1:],e[-1]]); lo=np.median(e)
    slot=lambda g:[int(round((g/FS+LEAD+k*P)*FS/B)) for k in range(4)]
    def best(ps,a,b):
        s=[sum(e[q+p] if 0<=q+p<len(e) else lo for p in ps) for q in range(a,b)]; i=int(np.argmax(s)); return a+i,s[i]/len(ps)-lo
    t,sc=best([p for g in G for p in slot(g)],-G[use[0]]//B-200,max(1,len(e)-G[-1]//B)); return t*B,sc,[best(slot(g),t-300,t+300)[0]*B+g for g in (G[i] for i in use)]
def split(paths):
    """one recording of the long track or of the one with positions, or one or two of the short one. Writes L1 R1 ... and returns their names"""
    out=[]
    for x in paths:
        x=load(x); y=x[:,np.argmax((x**2).sum(0))]; R={}
        for k,G,use in (('short',SHORT,[0,1]),('bass',BASS,[0,1]),('positions',POSITIONS,list(range(1,9))),('long',GUIDE,[2,3,4,5])): timing(k); R[k]=(locate(y,G,use),G,use)
        k=max(R,key=lambda k:R[k][0][1]); short=k in ('short','bass'); timing(k); (t,_,Q),G,use=R[k]; print(f'  {k} track'); L=int((LEAD+4*P)*FS)
        for g,q,n in zip((G[i] for i in use),Q,('CL','CR','EL','ER','DL','DR','L2','R2') if k=='positions' else ('L1','R1','L2','R2') if not short else (('L1','R1') if not out else ('L2','R2'))):
            a=max(q-FS//2,0); 
            if q+LEAD*FS<0 or q+L-FS//2>len(y): print(f'  {n}: MISSING, recording started late or stopped early'); continue
            c=y[a:q+L+FS]; print(f'  {n}: starts at {q/FS:.1f} s, peak {20*np.log10(np.abs(c).max()):.0f} dBFS, offset {(q-g-t)/FS:+.2f} s')
            if abs(q-g-t)>FS/2: print('  WARNING: the track was paused or dropped out before this point')
            sf.write(n+'.wav',c,FS,subtype='FLOAT'); out.append(n+'.wav')
    return out
def preecho(H,C):
    """energy more than 5 ms before the main arrival of a centred voice, 300-3500 Hz, against the total"""
    w=np.clip(np.log2(np.maximum(f,1)/300)*3,0,1)*np.clip(np.log2(3500/np.maximum(f,1))*3,0,1)
    e=(np.fft.irfft((H@C).sum(2)*w[:,None]*np.exp(-J*.05)[:,None],N,axis=0)**2).sum(1); k=int(np.argmax(np.convolve(e,np.ones(48),'same'))); return 10*np.log10(e[max(0,k-1920):k-240].sum()/e.sum()+1e-9)
def filters(a):
    d=sf.info(a[0]).duration; timing('short' if d<20 else 'bass' if d<27 else 'long'); print('Recordings'); I=[measure(p) for p in a]; side=I[2:6] if len(I)==8 else []; I=I[:2]+I[6:] if side else I; C0=align(matrix_fdw(I[0],I[1]))[1]; F={ALIGN:C0}; full=matrix(I[0],I[1],.08)
    print(f'  speaker angles used: {ANGLES[0]:.0f} and {ANGLES[1]:.0f} deg'); out={'H':np.stack([window(I[0],.06),window(I[1],.06)])}
    pairs=[(side[0],side[1],-SHIFT),(side[2],side[3],SHIFT)] if side else []
    def one(k,J2,more=()):
        d,w,b=VIRT[k]; A,c=align(matrix_fdw(J2[0],J2[1],*w),False); As=[A]+[align(matrix_fdw(l,r,*w),False)[0] for l,r,_ in more]
        C=design(As,c,d,b,LOW.get(k),CAP.get(k),[0.]+[x for _,_,x in more]); return voice(As,C) if k in VOICE else C
    chk={}
    for k in VIRT: F[k]=chk[k]=one(k,I[:2],pairs); F[k]=(F[k]+one(k,I[2:]))/2 if k in BOTH and len(I)==4 and not side else F[k]
    for k,C in F.items(): out[k]=trim(np.roll(np.fft.irfft(C,N,axis=0),N//4,axis=0))
    print('\nPre-echo of the voice at the ears, dB (lower is better):',{k:round(float(preecho(full,C)),1) for k,C in F.items()})
    if len(I)==4:
        print('\nSecond take, never seen by the filters. Closeness to the target in dB, aligned only -> with filter\n              150-300        300-700        700-1500       1500-3000 Hz')
        for k,(d,w,b) in VIRT.items(): B=align(matrix_fdw(I[2],I[3],*w),False)[0]; print(f'{k:10s}',*(f'{x:5.1f} -> {y:4.1f} ' for x,y in zip(fit(B,C0,d),fit(B,chk[k],d))))
    if side:
        print(f'\nOne head position against three. Closeness to the target in dB, aligned only -> one position -> three\n{"":31s}150-300              300-700              700-1500             1500-3000 Hz')
        for k in ('Sala 30° mais','Sala máxima'):
            d,w,b=VIRT[k]; C1=one(k,I[:2])
            for n,l,r,x in [('middle, second time',I[2],I[3],0.)]+[(n,*p) for n,p in zip(('left','right'),pairs)]:
                B=align(matrix_fdw(l,r,*w),False)[0]; print(f'{k:14s}{n:20s}',*(f'{u:5.1f} ->{v:5.1f} ->{z:5.1f} ' for u,v,z in zip(*(fit(B,q,d,x) for q in (C0,C1,F[k])))))
        print('Only the middle, second time, is new to both filters. The sides are new to the one-position filter only.')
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
        v={ORIG:run(d,x)}; v.update({k:run(z[k],x) for k in (ALIGN,*VIRT)})
        L=min(map(len,v.values())); v={k:q[:L]/loud(q[:L],z['H']) for k,q in v.items()}   # equal A-weighted level at the ears
        pk=max(np.abs(q).max() for q in v.values()); names=list(v); random.SystemRandom().shuffle(names)
        for l,k in zip('ABCDEFGH',names):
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
    z=np.load('filters.npz'); c={ORIG:None,**{k:z[k][N//4-PRE:N//4+POST] for k in (ALIGN,*VIRT)}}
    write_json('XTC_filtro.json',name,c,level(c,z['H']))
def testfile():
    c={'Original':None,'Só esquerdo':np.zeros((PRE+POST,2,2)),'Só direito':np.zeros((PRE+POST,2,2))}
    for i,k in enumerate(('Só esquerdo','Só direito')): c[k][PRE,i,i]=1
    write_json('XTC_teste.json','TESTE',c,dict.fromkeys(c,.7))
if __name__=='__main__':
    c=sys.argv[1:] or ['']
    if '--pos' in c:   # cm from the middle of the head to each mid: forward side down (left), forward side down (right)
        i=c.index('--pos'); p=np.abs(np.array(list(map(float,c[i+1:i+7]))).reshape(2,3)); ANGLES[:]=np.degrees(np.arcsin(p[:,1]/np.linalg.norm(p,axis=1))); del c[i:i+7]
    if '--angles' in c: i=c.index('--angles'); ANGLES[:]=map(float,c[i+1:i+3]); del c[i:i+3]
    if c[0]=='sweep': sf.write('XTC_sweep.wav',sweep_file(),FS,subtype='PCM_24')
    elif c[0]=='split' and len(c)>1: split(c[1:])
    elif c[0]=='filters' and len(c) in (3,5,9): filters(c[1:])
    elif c[0]=='apply' and len(c)>1: apply(c[1:])
    elif c[0]=='all' and len(c)>1: w=[q for q in c[1:] if os.path.isfile(q)]; filters(split(w)); export(' '.join(q for q in c[1:] if q not in w) or 'Carro')
    elif c[0]=='export': export(' '.join(c[1:]) or 'Tesla')
    elif c[0]=='testfile': testfile()
    else: print(__doc__)
