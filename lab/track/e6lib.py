from e5 import *
# robustness of scattered capture: seeds, pose-label error, measurement noise; and other baselines
rob=lambda P:filt(np.stack([M(p) for p in P],1),F)
class GPn(GP):
    def __init__(s,Ptrue,Plab,noise,mode,snr,rng):
        H=[M(p) for p in Ptrue]
        super().__init__(Plab,noise,mode); s.H=np.stack(H,1)
        if snr: s.H=s.H+abs(s.H).std()*10**(-snr/20)*(rng.standard_normal(s.H.shape)+1j*rng.standard_normal(s.H.shape))/2**.5
def cap(r,N,m,d): return [K0]+[(r.uniform(-m,m),r.uniform(-m,m),r.uniform(-d,d)) for _ in range(N-1)]
