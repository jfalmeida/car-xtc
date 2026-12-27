"""Bass response down to about 70-80 Hz out of the 100 Hz sweeps: the sweep's faded edge still holds some energy there."""
import sys; sys.path.insert(0,'/home/claude/xtc'); import numpy as np, xtc
FS=48000
def low(path,m=9600):                                    # IRs [take of sweep, speaker, samples], 200 ms, lightly regularised
    y=xtc.load(path)[:,0]; y=xtc.stretch(y,1-157e-6) ; s=xtc.ess(); n=1<<int(np.ceil(np.log2(len(y)+len(s)))); X=np.fft.rfft(s,n); p=np.abs(X)**2; f=np.fft.rfftfreq(n,1/FS)
    reg=p.max()*1e-7*np.where((f>62)&(f<18000),1,1e6); h=np.fft.irfft(np.fft.rfft(y,n)*X.conj()/(p+reg),n)[:len(y)]
    hp=np.fft.irfft(np.fft.rfft(h)*(np.fft.rfftfreq(len(h),1/FS)>400),len(h)); P=int(xtc.P*FS); e=np.convolve(hp**2,np.ones(240)/240,'same'); L=len(e)-3*P; i=int(np.argmax(np.min([e[k*P:k*P+L] for k in range(4)],0)))-1200
    return np.array([[h[i+(k+2*r)*P:i+(k+2*r)*P+m] for k in (0,1)] for r in (0,1)]),h[max(i-14400,0):i-2400]
if __name__=='__main__':
    xtc.timing('short'); fr=[63,70,75,80,85,90,95,100,106,112,118,125,140,160,180,200,250]; g=np.fft.rfftfreq(48000,1/FS); w=np.ones(9600); w[-2400:]=.5+.5*np.cos(np.pi*np.arange(2400)/2400); w[:480]=np.linspace(0,1,480); R={}
    print('Hz',fr)
    for t in ('1','2'):
        for e in 'LR':
            Q_,nz=low(e+t+'.wav'); F=np.abs(np.fft.rfft(Q_*w,48000,axis=2))**2; nf=np.abs(np.fft.rfft(nz[:9600]*w[:len(nz[:9600])],48000))**2
            for s in (0,1):
                z=[[10*np.log10(F[r,s][(g>q*.95)&(g<q*1.05)].mean()/F[:,s][:,(g>300)&(g<3000)].mean()) for q in fr] for r in (0,1)]; R[t,e,s]=np.mean(z,0)
                print(t,'ouv',e,'alt','ED'[s],np.round(np.mean(z,0),1).tolist(),'| dif sweeps',np.round(np.abs(np.subtract(*z))[:6],1).tolist(),'| ruido',np.round([10*np.log10(nf[(g>q*.95)&(g<q*1.05)].mean()/F[:,s][:,(g>300)&(g<3000)].mean()) for q in fr[:6]],0).tolist())
