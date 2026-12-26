"""Shared car simulator for XTC experiments. READ ONLY: import it, do not edit it.
Image sources to order 3 in a car-sized box, frequency-dependent walls, rigid-sphere head (analytic), driver on the left.
H[f,ear,source], ear 0=left; f = rfftfreq(N,1/FS)."""
import numpy as np, itertools
from scipy.special import spherical_jn, spherical_yn, eval_legendre
FS=48000; N=16384; f=np.fft.rfftfreq(N,1/FS); c0=343.; A=.0875
def _table():
    th=np.radians(np.arange(0,181,3)); fg=np.r_[0,np.geomspace(50,24000,160)]; T=np.ones((len(fg),len(th)),complex)
    for i,q in enumerate(fg[1:],1):
        x=2*np.pi*q*A/c0; M=int(x*1.3+12); n=np.arange(M)
        dh=spherical_jn(n,x,True)-1j*spherical_yn(n,x,True)
        P=np.array([eval_legendre(k,np.cos(th)) for k in n]); T[i]=((2*n+1)*1j**(n+1-2)*(1/dh))@P/x**2
        T[i]*=np.exp(0j)
    s=T[1,30]; T[1:]*=np.conj(s)/abs(s)   # overall phase so that low frequencies are ~1
    return th,fg,T
TH,FG,TB=_table()
_fi=np.interp(f,FG,np.arange(len(FG)))
# listener frame: origin = head centre, x right, y forward, z up (metres)
BOX=dict(x=(-.42,1.02),y=(-1.3,1.05),z=(-.95,.28))   # side glass, far glass, rear, windscreen, floor, roof
REFL=dict(x=((.85,.8),(.85,.8)),y=((.5,.25),(.8,.75)),z=((.35,.12),(.6,.3)))  # pressure reflection at (300 Hz, 5 kHz)
SPK={'mid_L':(-.30,.78,-.18),'mid_R':(.88,.78,-.18),'door_L':(-.38,.45,-.62),'door_R':(.98,.45,-.62),
 'tw_L':(-.36,.70,-.05),'tw_R':(.96,.70,-.05),'rear_L':(-.35,-1.1,-.1),'rear_R':(.95,-1.1,-.1),'center':(.30,.85,-.18)}
def _images(p,order=3):
    ax=[]
    for k,a in enumerate('xyz'):
        lo,hi=BOX[a]; L=hi-lo; o=[]
        for n in range(-2,3):
            for q in (0,1):
                pos=2*n*L+(p[k] if q==0 else 2*lo-p[k]); nlo=abs(n-q) if True else 0; nhi=abs(n)
                if nlo+nhi<=order: o.append((pos,nlo,nhi))
        ax.append(o)
    lf=np.clip(np.log(np.maximum(f,1)/300)/np.log(5000/300),0,1.3); R={(a,s):REFL[a][s][0]*(REFL[a][s][1]/REFL[a][s][0])**lf for a in 'xyz' for s in (0,1)}
    out=[]
    for X,Y,Z in itertools.product(*ax):
        if X[1]+X[2]+Y[1]+Y[2]+Z[1]+Z[2]>order: continue
        g=1.
        for a,q in zip('xyz',(X,Y,Z)): g=g*R[a,0]**q[1]*R[a,1]**q[2]
        out.append((np.array([X[0],Y[0],Z[0]]),g))
    return out
_cache={}
def H(names=('mid_L','mid_R'),dx=0.,dy=0.,dz=0.,yaw=0.,direct=False,ear_deg=100.):
    """transfer from each named speaker (or xyz tuple) to both ears. yaw in degrees, positive = turn left. direct=True: no reflections"""
    out=np.zeros((len(f),2,len(names)),complex); h=np.array([dx,dy,dz]); yw=np.radians(yaw)
    ears=[]
    for s in (-1,1):
        a=np.radians(90)-s*np.radians(ear_deg)+yw; ears.append(np.array([np.cos(a),np.sin(a),0]))
    i0=np.minimum(_fi.astype(int),len(FG)-2); u=_fi-i0
    for j,nm in enumerate(names):
        p=SPK[nm] if isinstance(nm,str) else tuple(nm); im=_cache.setdefault(p,_images(p)) if not direct else [(np.array(p),1.)]
        for q,g in im:
            v=q-h; d=np.linalg.norm(v); base=g/d*np.exp(-2j*np.pi*f*d/c0)
            for e in (0,1):
                t=np.degrees(np.arccos(np.clip(v@ears[e]/d,-1,1)))/3; k=min(int(t),59); w=t-k
                col=TB[:,k]*(1-w)+TB[:,k+1]*w; out[:,e,j]+=base*(col[i0]*(1-u)+col[i0+1]*u)
    return out
BANDS=((300,700),(700,1500),(1500,3000),(3000,6000))
def sep(Hx,C):
    """own channel over other channel in dB, [band, ear], for 2 inputs. C[f,speaker,input]"""
    G=Hx@C; o=[]
    for a,b in BANDS:
        k=(f>=a)&(f<b); w=1/f[k][:,None,None]; E=(np.abs(G[k])**2*w).sum(0); o.append([10*np.log10(E[0,0]/E[0,1]),10*np.log10(E[1,1]/E[1,0])])
    return np.array(o)
MOVES={'still':(5,1),'normal':(20,4),'loose':(40,8)}      # +-mm in x and y, +-degrees yaw, uniform
def heads(kind,n=40,seed=100):
    r=np.random.default_rng(seed); mm,dg=MOVES[kind]; return [dict(dx=r.uniform(-mm,mm)/1e3,dy=r.uniform(-mm,mm)/1e3,yaw=r.uniform(-dg,dg)) for _ in range(n)]
def fdw(Hx,cycles=20,tmin=.007,tmax=.06):
    """what a measurement with xtc.py's frequency-dependent window would give (all sources share one start time)"""
    h=np.fft.irfft(Hx,N,axis=0); e=np.abs(h).max((1,2)); a=int(np.argmax(e>.2*e.max())); W=np.geomspace(tmax,tmin,6); M=[]
    for t in W:
        n=int(t*FS); k=np.arange(N)-a; w=np.where(k<-48,0,np.where(k<0,(k+48)/48,np.where(k<n/2,1,np.where(k<n,.5+.5*np.cos(np.pi*(k-n/2)/(n/2)),0)))); M.append(np.fft.rfft(h*w[:,None,None],axis=0))
    q=np.clip(cycles/np.maximum(f,1),tmin,tmax); p=np.interp(-np.log(q),-np.log(W),np.arange(6)); i=np.minimum(p.astype(int),4); u=(p-i)[:,None,None]; M=np.stack(M); k=np.arange(len(f))
    return M[i,k]*(1-u)+M[i+1,k]*u
def baseline(Hm,lo=300,hi=3000,gmax=10.):
    """current XTC filter (no alignment): C=I+(H'H+bI)^-1 H'(diag(H)-H), largest singular value capped at gmax dB"""
    C=np.tile(np.eye(2,dtype=complex),(len(f),1,1)); lim=10**(gmax/20); lf=np.log2(np.maximum(f,1)); l=np.log2(1.3)
    w=.5-.5*np.cos(np.pi*np.clip((lf-np.log2(lo/1.3))/l,0,1)*np.clip((np.log2(hi*1.3)-lf)/l,0,1)); K=np.nonzero(w)[0]
    h=Hm[K]; hh=h.conj().transpose(0,2,1); T=np.einsum('fii->fi',h)[:,:,None]*np.eye(2); G=hh@h; B=hh@(T-h); t=np.einsum('fii->f',G).real; D=np.zeros_like(h); todo=np.ones(len(K),bool)
    for b in 10**np.arange(-4,2.1,.1):
        S=np.linalg.solve(G+(b*t)[:,None,None]*np.eye(2),B); D[todo]=S[todo]; todo&=np.linalg.norm(np.eye(2)+D,2,axis=(1,2))>lim
        if not todo.any(): break
    C[K]+=w[K][:,None,None]*D; return C
def report(C,names=('mid_L','mid_R'),n=40,seed=100):
    """improvement over no filter: median / worst 10% across heads and both ears, per band"""
    I=np.eye(2)[None]*np.ones((len(f),1,1))
    for kind in MOVES:
        g=[]
        for h in heads(kind,n,seed):
            Hx=H(names,**h); g.append(sep(Hx,C)-sep(H(('mid_L','mid_R'),**h),I))
        g=np.array(g); print(f'{kind:7s}',' '.join(f'{np.median(g[:,b]):5.1f}/{np.percentile(g[:,b],10):5.1f}' for b in range(4)),flush=True)
if __name__=='__main__':
    import time; t=time.time(); Hd=H(direct=True); k=[np.argmin(abs(f-q)) for q in (100,500,1000,3000,8000)]
    print('sphere, source at own ear / opposite, dB:',[(round(20*np.log10(abs(H([(-1.5,0,0)],direct=True)[i,0,0]*1.5)),1),round(20*np.log10(abs(H([(-1.5,0,0)],direct=True)[i,1,0]*1.5)),1)) for i in k])
    D=H([(-1.5,0,0)],direct=True); j=(f>200)&(f<600); print('ITD at 90 deg, ms:',-np.polyfit(2*np.pi*f[j],np.unwrap(np.angle(D[j,1,0]/D[j,0,0])),1)[0]*1e3)
    Hm=H(); I=np.tile(np.eye(2),(len(f),1,1)); print('no filter',np.round(sep(Hm,I),1).tolist()); h=np.fft.irfft(Hm[:,0,0]); e=np.cumsum(h[::-1]**2)[::-1]; print('T20-ish ms',(np.argmax(e<e[0]*.01)-np.argmax(np.abs(h)>.3*np.abs(h).max()))/48)
    print('8 ms window, 300-6000'); report(baseline(xtc_m:=fdw(Hm,1e-9,.008,.0081),300,6000)); print('current: 20 cycles, 300-3000'); report(baseline(fdw(Hm))); print(round(time.time()-t,1),'s')
