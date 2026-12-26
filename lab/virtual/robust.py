import run
from run import *
hs=heads('normal',12,7); RR=[metrics(H([src(-30),src(30)],direct=True,**h)[KI]) for h in hs]
def go(tag,hd,C):
    e=[];c=[];s=[]
    for h,R in zip(hd,RR): m=metrics(h@C[KI]); e.append(m['aze'][:7]-R['aze'][:7]); s.append(m['spreade'][3])
    e=np.array(e); print(f"{tag:42s} pos {np.sqrt((e**2).mean()):5.1f} cbias {np.median(e[:,3]):6.1f} c90 {np.percentile(abs(e[:,3]),90):5.1f} spread {np.mean(s):4.0f} peak {20*np.log10(np.linalg.norm(C[KI],2,axis=(1,2)).max()):4.1f}",flush=True)
for nm,sp,an in (('mid',('mid_L','mid_R'),(21,48)),('tw',('tw_L','tw_R'),(27,54)),('door',('door_L','door_R'),(40,65))):
    hd=[H(sp,**h)[KI] for h in hs]; m=fdw(H(sp))*np.exp(-J[:,None]*np.array([0,.0023]))[:,:,None]
    F=lambda t,l=1.,g=4,m=m,**k:solve(m,target(t,l),gmax=g,beta=.05,**{'angles':an,**k})
    go(nm+' aligned',hd,align(m,an)[1]); go(nm+' vs30',hd,F(30)); go(nm+' vs45',hd,F(45)); go(nm+' full',hd,F(None)); go(nm+' partial.5',hd,F(30,.5))
    if nm!='mid': continue
    for d in ((-8,0),(8,0),(0,8),(8,8),(-8,8),(8,-8)): go(f'mid vs30 angle error {d}',hd,F(30,angles=(21+d[0],48+d[1])))
    for t in (50,100,200): go(f'mid vs30 trim {t} us',hd,F(30,trim_us=t))
    for t in (100,): go(f'mid full trim {t} us',hd,F(None,trim_us=t))
    g=m.copy(); g[:,1]*=10**(2/20); go('mid vs30 right-ear recording +2 dB',hd,F(30,m=g)); go('mid full right-ear recording +2 dB',hd,F(None,m=g))
    r=np.random.default_rng(3); nz=(r.normal(size=m.shape)+1j*r.normal(size=m.shape))/2**.5*10**(-20/20)*np.sqrt((np.abs(m[KI])**2).mean()); go('mid vs30 measurement noise -20 dB',hd,F(30,m=m+nz)); go('mid full measurement noise -20 dB',hd,F(None,m=m+nz))
    for hh in heads('loose',3,5):
        mm=fdw(H(sp,**hh)); go('mid vs30 measured at displaced head %.0f %.0f mm %.0f deg'%(hh['dx']*1e3,hh['dy']*1e3,hh['yaw']),hd,F(30,m=mm)); go('   full, same',hd,F(None,m=mm))
    C=F(30); h=np.fft.irfft(C,N,axis=0); e=(h**2).sum((1,2)); e/=e.sum(); print('FIR energy dB: before -1ms %.0f, before -5ms %.0f, before -20ms %.0f; after 40 ms %.0f, after 85 ms %.0f'%tuple(10*np.log10(x) for x in (e[N//2:-48].sum(),e[N//2:-240].sum(),e[N//2:-960].sum(),e[1920:N//2].sum(),e[4080:N//2].sum())))
