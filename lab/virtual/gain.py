from best import *
from bench import fdw
H0=H()
for nm,sp,an in (('mid',('mid_L','mid_R'),(21,48)),('tw',('tw_L','tw_R'),(27,54)),('door',('door_L','door_R'),(40,65))):
    Hm=fdw(H(sp)); A,C0=align(Hm,an); k=(f>330)&(f<2700); q=(f>330)&(f<2700)
    for t,l in ((None,1),(20,1),(30,1),(35,1),(45,1),(60,1),(90,1),(30,.5)):
        T=target(t,l); r=[]
        C=solve(Hm,T,gmax=40,beta=1e-6,angles=an)[k]; s=20*np.log10(np.linalg.norm(C,2,axis=(1,2))); w=1/f[k]/np.sum(1/f[k]); rms=10*np.log10((w*(np.abs(C)**2).sum((1,2))).sum()/2)
        ref=A[k]@C
        for g in (3,6): X=A[k]@solve(Hm,T,gmax=g,beta=1e-3,angles=an)[k]; r.append(10*np.log10((w*(np.abs(X-ref)**2).sum((1,2))).sum()/(w*(np.abs(ref)**2).sum((1,2))).sum()))
        print(nm,t,l,'no cap: peak %.1f p95 %.1f rms %.1f | target error at cap 3: %.1f, 6: %.1f dB'%(s.max(),np.percentile(s,95),rms,*r),flush=True)
