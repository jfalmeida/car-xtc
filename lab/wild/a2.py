from a import *
from scipy.signal import stft,istft,oaconvolve,butter,sosfilt
from scipy.ndimage import uniform_filter1d,maximum_filter1d
r=np.random.default_rng(5); t0=time.time(); FS=B.FS
# 0. sanity: does RACE work when there are no reflections?
Hf=np.stack([B.H(direct=True,**h)[R] for h in B.heads('still',12)]); base=bsep(Hf,I)
def race(t1,g1,t2,g2): 
    x=g1*np.exp(-w*t1*1e-6); y=g2*np.exp(-w*t2*1e-6); C=np.zeros_like(I); d=1/(1-x*y); C[:,0,0]=C[:,1,1]=d; C[:,0,1]=-x*d; C[:,1,0]=-y*d; return C
fr_=lambda q:-(bsep(Hf,race(*q))-base)[:,1:3].mean()
o=differential_evolution(fr_,[(500,3500),(.1,.95),(-1800,500),(.1,1.2)],popsize=14,maxiter=40,seed=1); print('RACE 4p tuned, NO reflections: gain dB 700-3k',round(-o.fun,1),np.round(o.x,2)); print('  measured filter, no reflections:',round(-(lambda C:-(bsep(Hf,C)-base)[:,1:3].mean())(B.baseline(B.H(direct=True))[R]),1),flush=True)
# 1. how much reflected energy must go before RACE works
for a in (.75,.5,.25):
    Hx=HD['still'][::4]*a+(1-a)*np.stack([B.H(direct=True,**h)[R] for h in B.heads('still')[::4]]); b0=bsep(Hx,I); o=differential_evolution(lambda q:-(bsep(Hx,race(*q))-b0)[:,1:3].mean(),[(500,3500),(.1,.95),(-1800,500),(.1,1.2)],popsize=12,maxiter=30,seed=1); print(f'  RACE with reflections x{a}: {-o.fun:.1f}',flush=True)
# 2. sliders on a flawed measurement
def adj(C0,us,db): d=np.exp(w[:,None,None]*us*1e-6*np.array([0,1])[None,:,None])*10**(np.array([0,1])[None,:,None]*db/20); return I+(1/d)*(C0-I)*np.swapaxes(d,1,2)   # undo a column error: D^-1 (C-I) D
Cc=B.baseline(B.fdw(H0*np.exp(2j*np.pi*f[:,None,None]*np.array([0,1])*60e-6)*10**(np.array([0,1])*3/20)))[R]; print('check: 60us+3dB',round(score(Cc),1),'undone',round(score(adj(Cc,60,3)),1),round(score(adj(Cc,-60,-3)),1),flush=True)
sg=1 if score(adj(Cc,60,3))>score(adj(Cc,-60,-3)) else -1; dirs=np.eye(3)
def trial(C,jnd): return bsep(HD['still'][r.integers(40)][None],C)[0,1:3].mean()+r.normal(0,jnd)
for jnd in (0.,1.,2.,4.):
    o=[]
    for i in range(16):
        us=r.uniform(-100,100); db=r.uniform(-4,4); u=r.standard_normal((2,3)); u/=np.linalg.norm(u,axis=1)[:,None]; Hs=[B.H(dx=v[0]*.01,dy=v[1]*.01,dz=v[2]*.01) for v in u]; Hb=np.stack([Hs[0][:,0],Hs[1][:,1]],1)
        Cx=B.baseline(B.fdw(Hb*np.exp(2j*np.pi*f[:,None,None]*np.array([0,1])*us*1e-6)*10**(np.array([0,1])*db/20)))[R]; a=[0.,0.]; n=0
        for k,g in ((0,np.arange(-120,121,20.)),(1,np.arange(-6,6.1,1.5)),(0,np.arange(-15,16,7.5)),(1,np.arange(-1.5,1.6,.75))):
            c=a[k]; v=[]
            for q in g: a[k]=c+q; v.append(trial(adj(Cx,*[sg*z for z in a]),jnd)); n+=1
            a[k]=c+g[int(np.argmax(v))]
        o.append((score(Cx),score(adj(Cx,*[sg*z for z in a])),score(B.baseline(B.fdw(Hb)))))
    o=np.array(o); print(f'sliders, judgement noise {jnd} dB, {n} trials: before {np.median(o[:,0]):.1f} after {np.median(o[:,1]):.1f} (p10 {np.percentile(o[:,1],10):.1f}); limit without column error {np.median(o[:,2]):.1f}',flush=True)
# 3. signal-dependent
T=8*FS; Cfull=B.baseline(B.fdw(H0)); hD=np.fft.fftshift(np.fft.irfft(Cfull-np.eye(2),B.N,axis=0),axes=0); dl=B.N//2
def pink(n): X=np.fft.rfft(r.standard_normal(n)); X/=np.sqrt(np.maximum(np.arange(len(X)),1)); x=np.fft.irfft(X,n); return x/x.std()
def bursts(): e=np.zeros(T); [e.__setitem__(slice(k,k+FS//5),np.maximum(e[k:k+FS//5],np.exp(-np.arange(min(FS//5,T-k))/(.03*FS)))) for k in r.integers(0,T-FS//5,20)]; return pink(T)*e
def phr(): e=(np.sin(2*np.pi*r.uniform(.2,.5)*np.arange(T)/FS+r.uniform(0,6))>-.2).astype(float); return pink(T)*uniform_filter1d(e,2400)
comp={'centre':(lambda s:np.stack([s,s]))(phr()),'panL':np.stack([.6*phr()+1.5*bursts(),np.zeros(T)]),'panR':np.stack([np.zeros(T),.6*phr()+1.5*bursts()])}
def corr(x): return np.stack([sum(oaconvolve(x[s],hD[:,o_,s])[dl:dl+T] for s in (0,1)) for o_ in (0,1)])
wet={k:corr(v) for k,v in comp.items()}; Z=lambda x:stft(x,FS,nperseg=1024,noverlap=768)[2]; iZ=lambda X:istft(X,FS,nperseg=1024,noverlap=768)[1][...,:T]
mix=Z(sum(comp.values())); sm=lambda x:uniform_filter1d(x,9,axis=-1); ll,rr=sm(abs(mix[0])**2),sm(abs(mix[1])**2); lr=sm(mix[0]*mix[1].conj()); sim=2*np.clip(lr.real,0,None)/(ll+rr+1e-12)
en=np.log((abs(mix)**2).sum((0,1))+1e-9); on=np.r_[0,np.diff(en)]>.5; tr=maximum_filter1d(on.astype(float),9,origin=-4); ff=np.fft.rfftfreq(1024,1/FS)
def bp(x,a,b): return sosfilt(butter(4,(a,b),'band',fs=FS,output='sos'),x)
hs=[H0]+[B.H(**h) for h in B.heads('normal',4)]; hh=[np.fft.irfft(x,B.N,axis=0) for x in hs]
def ears(x,h): return np.stack([sum(oaconvolve(x[s],h[:,e,s])[:T] for s in (0,1)) for e in (0,1)])
def bl(x): return 10*np.log10(np.array([[np.mean(bp(x[e],a,b)**2) for e in (0,1)] for a,b in BANDS[:3]]))
dry=[{k:bl(ears(v,h)) for k,v in comp.items()} for h in hh]; cb=np.geomspace(300,3000,15)
def cbl(x): return 10*np.log10(np.array([[np.mean(bp(x[e],a,b)**2) for e in (0,1)] for a,b in zip(cb[:-1],cb[1:])]))
d0=cbl(ears(comp['centre'],hh[0]))
masks={'always on (baseline)':1.,'gated by L/R similarity':1-sim,'gated, sharper':np.clip((.9-sim)/.5,0,1),'gated, slow 0.4 s':1-uniform_filter1d(sim,75,axis=-1),'transients only (~45 ms)':tr[None,None],'M/S fixed (side only)':None}
print('share of frames flagged transient',tr.mean().round(2))
for n,m in masks.items():
    if m is None: out={k:v+corr((v-v[::-1])/2) for k,v in comp.items()}
    else: out={k:v+(wet[k] if np.isscalar(m) else iZ(m*Z(wet[k]))) for k,v in comp.items()}
    imps=[]
    for h,d in zip(hh,dry):
        L,Rr=bl(ears(out['panL'],h)),bl(ears(out['panR'],h)); imps.append([((L[b,0]-L[b,1])-(d['panL'][b,0]-d['panL'][b,1])+(Rr[b,1]-Rr[b,0])-(d['panR'][b,1]-d['panR'][b,0]))/2 for b in range(3)])
    imps=np.array(imps); t=cbl(ears(out['centre'],hh[0]))-d0; t-=t.mean(0)
    # pumping: how much the centre's gain wobbles over time (50 ms levels, 700-3000)
    c=bp(out['centre'][0],700,3000); c0=bp(comp['centre'][0],700,3000); q=2400; lv=lambda z:10*np.log10((z[:T//q*q].reshape(-1,q)**2).mean(1)+1e-9); ok=lv(c0)>lv(c0).max()-15; pump=(lv(c)-lv(c0))[ok].std()
    print(f'{n:28s} improvement of panned sounds, centred head: {np.round(imps[0],1)} moved heads: {np.round(imps[1:].mean(0),1)} | centre tint {np.sqrt((t**2).mean()):.1f} dB | centre pumping {pump:.2f} dB',flush=True)
print(time.time()-t0)
