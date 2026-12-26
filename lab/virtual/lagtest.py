from ev import *
def L2(a,b,lo,hi,n1,n2,mx=.004):
    def e(x):
        h=np.fft.irfft(x*((f>150)&(f<9000)),N); k0=int(np.argmax(np.abs(h)>.35*np.abs(h).max())); k=np.arange(N)-k0
        return np.fft.rfft(h*np.where(k<-48,0,np.where(k<n1,1,np.where(k<n2,.5+.5*np.cos(np.pi*(k-n1)/(n2-n1)),0))))
    k=(f>lo)&(f<hi); X=e(a)[k]*np.conj(e(b)[k]); X/=np.abs(X)**.5+1e-30; t=np.arange(-mx,mx,5e-6); return t[np.argmax((np.exp(np.outer(t,J[k]))@X).real)]
Hs=[H(('mid_L','mid_R'),**h) for h in [{}]+heads('loose',5,3)]+[H(('door_L','door_R')),H(('tw_L','tw_R'))]
for lo,hi,n1,n2 in ((400,1600,72,168),(400,1600,30,72),(1000,5000,24,60),(1000,7000,12,36),(2000,8000,12,36),(1500,6000,72,168)):
    o=[]
    for h in Hs:
        g=lambda i,j,k,l:L2(h[:,i,j],h[:,k,l],lo,hi,n1,n2)*1e6
        p=g(1,0,0,0);q=g(0,1,1,1); s=g(1,0,1,1)-g(0,0,0,1); sp=[L2(D[:,1,0],D[:,0,0],lo,hi,n1,n2)*1e6 for D in (H([src(-a)],direct=True) for a in (21,48))]
        o.append((p,q,s,s*sp[0]/sum(sp)-p))
    print(lo,hi,n1,n2,np.round(sp),'| p,q,sum,err:',[tuple(int(x) for x in v) for v in o],flush=True)
