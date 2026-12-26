from e5 import *
# robustness of scattered capture: seeds, pose-label error, measurement noise; and other baselines
rob=lambda P:filt(np.stack([M(p) for p in P],1),F)
class GPn(GP):
    def __init__(s,Ptrue,Plab,noise,mode,snr,rng):
        H=[M(p) for p in Ptrue]
        super().__init__(Plab,noise,mode); s.H=np.stack(H,1)
        if snr: s.H=s.H+abs(s.H).std()*10**(-snr/20)*(rng.standard_normal(s.H.shape)+1j*rng.standard_normal(s.H.shape))/2**.5
def acc(mk,kind,seeds=range(4)):
    g=[]
    for s in seeds: G=mk(np.random.default_rng(50+s)); g+=ev(lambda q:G(q),kind,n=24)
    return fmt(g)
def cap(r,N,m,d): return [K0]+[(r.uniform(-m,m),r.uniform(-m,m),r.uniform(-d,d)) for _ in range(N-1)]
for N in (5,9,15):
    for lab in (0,2,5):
        for nz in (.005,.05):
            def mk(r):
                P=cap(r,N,.03,6); Q=[tuple(np.array(p)+r.standard_normal(3)*[lab/1e3,lab/1e3,lab/3]) for p in P]; g=GPn(P,Q,nz,'dir',30,r); return lambda q:g.C_(q)
            print(f'scatter N{N} label {lab}mm/{lab/3:.1f}deg nz{nz} snr30',' | '.join(acc(mk,k) for k in ('normal','loose')),flush=True)
def mk(r):
    C=rob(cap(r,9,.02,4)); return lambda q:C
print('static averaged over 9 poses +-20mm',' | '.join(acc(mk,k) for k in ('normal','loose')))
# constant offset between webcam zero and the measured centre
g3=Grid(mm(-20,0,20),(0.,))
for b in (0,3,5,10): print('3x bias x',b,fmt(ev(lambda q:g3.C_((q[0]+b/1e3,q[1],q[2]),'filt'),'normal')),'| avg of both signs',fmt(ev(lambda q:g3.C_((q[0]-b/1e3,q[1],q[2]),'filt'),'normal')))
# hybrid: x known exactly within a grid, robust in y
