from common import *
import time; from scipy.optimize import minimize, differential_evolution; t0=time.time()
w=2j*np.pi*fr; ONE=np.array([1,1.]); Cb=B.baseline(B.fdw(H0))[R]
o3=[np.exp(-.5*((np.log2(fr/c))/(1/12))**2) for c in np.geomspace(300,3000,28)]; o3=np.array([x/x.sum() for x in o3])   # ~1/6 oct smoothing kernels
def spec(Hx,C,v): return 10*np.log10(np.einsum('cf,hfe->hce',o3,np.abs(np.einsum('hfes,fs->hfe',Hx@C,np.tile(v,(len(fr),1))))**2))
def rms(x): x=x-x.mean(1,keepdims=True); return np.sqrt((x**2).mean())
Hc=H0[R][None]
def centre(C):
    """[tint at rest vs no filter, change of centre spectrum when head moves (still, normal)] dB rms, 300-3000, 1/6 oct"""
    a=spec(Hc,C,ONE); return [rms(a-spec(Hc,I,ONE))]+[rms(spec(HD[k],C,ONE)-a) for k in ('still','normal')]
def width(C,k='normal',rc=.5):
    """interaural coherence (lower = wider) for pink stereo with a centre: L/R correlation rc, 300-3000 Hz, median over heads"""
    G=HD[k]@C; Rx=np.array([[1,rc],[rc,1]]); S=G@Rx@G.conj().transpose(0,1,3,2); m=(fr>300)&(fr<3000); W=1/fr[m]; X=(S[:,m,0,1]*W); p=np.sqrt((S[:,m,0,0].real*W).sum(1)*(S[:,m,1,1].real*W).sum(1))
    tau=np.linspace(-1e-3,1e-3,81); return float(np.median(np.abs((X@np.exp(np.outer(w[m],tau))).real).max(1)/p))
def ildside(C,k='normal'):
    """level of side input at ears relative to mid input, 700-3000 Hz, dB"""
    G=HD[k]@C; m=(fr>700)&(fr<3000); q=[(np.abs(G[:,m]@v)**2/fr[m][None,:,None]).sum(1) for v in (np.array([1,-1.]),ONE)]; return float(np.median(10*np.log10(q[0]/q[1])))
def show(n,C):
    c=centre(C); g=20*np.log10(np.linalg.norm(C,2,axis=(1,2)).max()); print(f'{n:40s} {line(C)} || 700-3k {score(C):.1f}/{score(C,"normal"):.1f} | centre tint {c[0]:.1f} move {c[1]:.1f}/{c[2]:.1f} | IACC {width(C,"still"):.2f}/{width(C):.2f} S-M {ildside(C):.1f} | gain {g:.1f}',flush=True)
if __name__=='__main__':
    show('no filter',I); show('baseline',Cb)
    Pm=np.full((2,2),.5); Ps=np.eye(2)-Pm
    for a in (0,.25,.5,.75): show(f'M/S: mid correction x{a}',I+(Cb-I)@(Ps+a*Pm))
    # equalise the centre: keep cancellation, restore own-spectrum by a mono EQ on the mid path only
    a=spec(Hc,Cb,ONE)[0]; b=spec(Hc,I,ONE)[0]; d=(b-a).mean(1); d-=d.mean(); eq=10**(np.interp(np.log(fr),np.log(np.geomspace(300,3000,28)),d,0,0)/20); show('baseline + EQ on mid only',Cb@(Ps+eq[:,None,None]*Pm))
    # --- RACE-like
    lf=np.log2(fr); bw=.5-.5*np.cos(np.pi*np.clip((lf-np.log2(300/1.3))/np.log2(1.3),0,1)*np.clip((np.log2(3900)-lf)/np.log2(1.3),0,1))
    def race(t1,g1,t2,g2,sl=0.,rec=True):
        s=(fr/1000)**-sl; x=g1*s*np.exp(-w*t1*1e-6); y=g2*s*np.exp(-w*t2*1e-6); C=np.zeros_like(I); d=1/(1-x*y) if rec else 1.
        C[:,0,0]=C[:,1,1]=d; C[:,0,1]=-x*d; C[:,1,0]=-y*d; return I+bw[:,None,None]*(C-I)
    # t1: delay of right speaker vs left at LEFT ear, t2: left vs right at RIGHT ear (negative: left arrives first)
    p=np.array([B.SPK['mid_L'],B.SPK['mid_R']]); e=np.array([[-.0875,0,0],[.0875,0,0]]); d=np.linalg.norm(p[None]-e[:,None],axis=2); tg=((d[0,1]-d[0,0])/343e-6,(d[1,0]-d[1,1])/343e-6); print('tape-measure delays us',tg)
    show('RACE, tape-measure delays, g=.7',race(tg[0],.7*d[0,0]/d[0,1],tg[1],.7*d[1,1]/d[1,0]))
    HT=HD['still'][::4]
    def sc(C): return bsep(HT,C)[:,1:3].mean()
    def fit(fn,bd,pop=14): r=differential_evolution(lambda q:-sc(fn(q)),bd,popsize=pop,maxiter=45,seed=1,tol=1e-4); return r.x
    # 3 params: common ITD-ish offset x, seat offset D, gain
    q=fit(lambda q:race(q[1]+q[0],q[2],-q[1]+q[0],q[2]),[(0,900),(0,3500),(.1,.95)]); print(np.round(q,2)); show('RACE 3 params, perfectly tuned',race(q[1]+q[0],q[2],-q[1]+q[0],q[2]))
    q=fit(lambda q:race(*q),[(500,3500),(.1,.95),(-3500,500),(.1,2)]); print(np.round(q,2)); show('RACE 4 params, perfectly tuned',race(*q))
    q=fit(lambda q:race(*q),[(500,3500),(.1,.95),(-3500,500),(.1,2),(-.5,.8)]); print(np.round(q,2)); show('RACE 4 params + slope, tuned',race(*q)); np.save('race.npy',q)
    # --- parametric models of the measured H
    HS=B.H(direct=True); show('sphere+geometry, no reflections',B.baseline(HS)[R])
    Hm=B.fdw(H0); m=np.nonzero((f>250)&(f<3900))[0]; hh=np.fft.irfft(Hm,B.N,axis=0)
    def taps(K):
        """K delayed gains per path (matching pursuit with refit, 1/4-sample grid), fitted 250-3900 Hz with 1/sqrt(f) weight"""
        out=np.zeros_like(Hm); W=1/np.sqrt(f[m]); 
        for e in (0,1):
            for s in (0,1):
                y=Hm[m,e,s]*W; tau=np.arange(0,1200)/4/B.FS+.001; A=np.exp(-2j*np.pi*np.outer(f[m],tau))*W[:,None]; n=np.sqrt((W**2).sum()); sel=[]; r=y
                for _ in range(K):
                    sel.append(int(np.argmax(np.abs((A.conj().T@r).real)))); X=A[:,sel]; g=np.linalg.lstsq(np.r_[X.real,X.imag],np.r_[y.real,y.imag],rcond=None)[0]; r=y-X@g
                out[:,e,s]=np.exp(-2j*np.pi*np.outer(f,tau[sel]))@g
        return out
    for K in (1,2,4,8,16,32): show(f'taps model, {K} per path',B.baseline(taps(K))[R])
    # model rescues a bad measurement?
    r=np.random.default_rng(3); sg=np.sqrt((np.abs(H0[(f>700)&(f<3000)])**2).mean()); keep=Hm
    for snr in (0,-5):
        Hm=B.fdw(H0+sg*10**(-snr/20)*(r.standard_normal(H0.shape)+1j*r.standard_normal(H0.shape))/2**.5); print(f'noise, per-bin SNR {snr} dB: raw',round(score(B.baseline(Hm)),1),'taps 8/16:',round(score(B.baseline(taps(8))),1),round(score(B.baseline(taps(16))),1))
    print(time.time()-t0)
