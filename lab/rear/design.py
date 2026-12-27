from lib import *
from scipy.signal import hilbert
EYE=np.tile(np.eye(2,dtype=complex),(len(f),1,1))
def fdw(H,cycles=40,tmin=.015,tmax=.25): return B.fdw(H,cycles,tmin,tmax)
def taper(lo,hi,o=1/3):
    lf=np.log2(np.maximum(f,1)); return (.5-.5*np.cos(np.pi*np.clip((lf-np.log2(lo)+o)/o,0,1)))*(.5-.5*np.cos(np.pi*np.clip((np.log2(hi)+o-lf)/o,0,1)))
def ideal(h): 
    hd=h.get('head',(0,0,0)); return 2*B.H([(-1,3**.5,0),(1,3**.5,0)],direct=True,dx=hd[0],dy=hd[1],dz=hd[2],yaw=h.get('yaw',0.))
def goal(M0):
    """per-frequency common factor that fits the ideal +-30 pair to this car: its level (bass: flat with a 3 dB shelf) and slow phase"""
    T0=np.stack([X.sphere(-30),X.sphere(30)],2); T=X.target(M0,30); q=(T*T0.conj()).sum((1,2))/(np.abs(T0)**2).sum((1,2)); k=(f>250)&(f<1000)
    ref=np.exp(np.log(np.abs(q[k])).mean()); lf=np.log2(np.maximum(f,1)); lev=ref*10**(3/20*np.clip((np.log2(200)-lf)/np.log2(200/110),0,1)); u=np.clip((lf-np.log2(150))/np.log2(250/150),0,1)
    lev=lev*np.abs(lr4(38,1)); return np.exp(np.log(np.abs(q)+1e-12)*u+np.log(lev+1e-12)*(1-u))*np.exp(1j*np.angle(q))
def solve(Ms,hs,q,front=(55,3000),rear=None,beta=.05,brear=.05,cap=6.,capr=0.):
    """Ms: measured [f,ear,4] per position. Least squares from the plain front pair towards the ideal pair; rears only in their band.
    cap: dB limit of the front filters, capr: of the rear ones (0 dB = as hard as the front drives normally)"""
    I0=ideal({}); T=[ideal(h)*(X.sphere(0)[:,:1]*0+1)[:,None]*np.exp(J*2/343.)[:,None,None]*q[:,None,None] for h in hs]
    n=4 if rear else 2; C0=np.zeros((len(f),n,2),complex); C0[:,0,0]=C0[:,1,1]=1; wf=taper(*front); S=np.stack([wf,wf]+([taper(*rear)]*2 if rear else []),1); K=np.nonzero(wf>0)[0]
    h=[M[K][:,:,:n]*S[K][:,None,:] for M in Ms]; G=sum(a.conj().transpose(0,2,1)@a for a in h)/len(h); V=sum(a.conj().transpose(0,2,1)@(t[K]-M[K][:,:,:n]@C0[K]) for a,t,M in zip(h,T,Ms))/len(h)
    m=X.smooth((np.abs(Ms[0][:,:,:2])**2).sum((1,2)))[K]; bw=np.array([1,1]+([brear/beta]*2 if rear else [])); D=np.zeros((len(K),n,2),complex); todo=np.ones(len(K),bool)
    for b in np.geomspace(beta,100,40):
        s=np.linalg.solve(G+(b*m)[:,None,None]*np.diag(bw),V); D[todo]=s[todo]; c=C0[K]+S[K][:,:,None]*D; bad=np.linalg.norm(c[:,:2],2,axis=(1,2))>10**(cap/20)
        if rear: bad|=np.linalg.norm(c[:,2:],2,axis=(1,2))>10**(capr/20)
        todo&=bad
        if not todo.any(): break
    C=C0.copy(); C[K]=C0[K]+S[K][:,:,None]*D
    d=N//4; t=np.fft.irfft(C*np.exp(-J*d/FS)[:,None,None],N,axis=0); return np.fft.rfft(X.trim(t),axis=0)*np.exp(J*d/FS)[:,None,None]     # what 8192 taps with 43 ms delay can hold
def eq(M0,q,lo=55,hi=200):
    """today's idea for the bass: one 1/3-octave level EQ per side, no help from the rears"""
    P=np.stack([X.smooth((np.abs(M0[:,:,i])**2).mean(1),1/3) for i in (0,1)],1); t=(np.abs(q)**2)[:,None]; g=np.clip(np.sqrt(t/np.maximum(P,1e-12)),10**(-15/20),10**(6/20)); w=taper(lo,hi)[:,None]
    C=np.zeros((len(f),2,2),complex); a=np.log(g)*w
    c=np.fft.irfft(np.r_[a,a[-2:0:-1]],axis=0).real if 0 else np.fft.irfft(a,N,axis=0); c[1:N//2]*=2; c[N//2+1:]=0; m=np.exp(np.fft.rfft(c,axis=0)); C[:,0,0]=m[:,0]; C[:,1,1]=m[:,1]; return C   # minimum phase
FB=70*2**(np.arange(0,9)/6)       # 70-176 Hz
def bass(H,C,q):
    """rms and worst error in dB of the 1/6-octave level at each ear against the target (each channel alone); time to fall 20 dB, 80-180 Hz; energy before the sound"""
    G=(H[:,:,:C.shape[1]]@C); e=[]
    for c in FB:
        k=(f>c*2**(-1/12))&(f<c*2**(1/12)); e.append(10*np.log10((np.abs(G[k])**2).mean(0))-10*np.log10((np.abs(q[k])**2).mean()))
    e=np.array(e); w=taper(80,180)*np.exp(-J*.1); h=np.fft.irfft(G*w[:,None,None],N,axis=0); E=(np.abs(hilbert(h,axis=0))**2); tt=[]; pre=[]
    for a in range(2):
        for b in range(2):
            x=E[:,a,b]; i=int(x.argmax()); s=np.cumsum(x[::-1])[::-1]; tt.append((np.argmax(s<s[i]*.01)-i)/48); pre.append(10*np.log10(x[:max(i-960,1)].sum()/x.sum()+1e-9))
    return np.sqrt((e**2).mean()),np.percentile(e,95),np.mean(tt),np.mean(pre)
XB=((150,300),(300,700),(700,1500),(1500,3000))
def stage(H,h,C,q):
    G=H[:,:,:C.shape[1]]@C; T=ideal(h)*np.exp(J*2/343.)[:,None,None]*q[:,None,None]; return [-10*np.log10((np.abs(G-T)[k]**2).sum()/(np.abs(T)[k]**2).sum()) for k in ((f>=a)&(f<b) for a,b in XB)]
