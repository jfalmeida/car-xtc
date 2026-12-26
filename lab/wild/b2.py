from common import *
import time; t0=time.time()
r=np.random.default_rng(1); w=2j*np.pi*f[:,None,None]
def pe(C,k): return np.median(imp(C,k)[:,1:3].mean(1),0)
def ev(Hm): C=B.baseline(B.fdw(Hm)); return np.r_[pe(C,'still'),pe(C,'normal')]   # per ear
base=ev(H0); print('H time/base',time.time()-t0,base,line(B.baseline(B.fdw(H0))),flush=True)
def smooth_rand(n=1,oct=1/12):
    g=np.arange(0,16,oct); lf=np.clip(np.log2(np.maximum(f,1)),0,15); return np.stack([np.interp(lf,g,r.standard_normal(len(g))) for _ in range(n)],-1)/.816
def rows(a,b): return np.stack([a[:,0],b[:,1]],1)
res={}
def run(name,sizes,fn,reps):
    y=np.array([np.array([ev(fn(s,i)) for i in range(reps)]).mean(0) for s in sizes]); res[name]=(sizes,y)
    out=[]
    for ks in ((0,1),(2,3)):
        c=[]
        for k in ks:
            h=base[k]/2; v=np.r_[base[k],y[:,k]]; s=np.r_[0,sizes]; j=np.nonzero(v<h)[0]; c.append(s[j[0]-1]+(s[j[0]]-s[j[0]-1])*(v[j[0]-1]-h)/(v[j[0]-1]-v[j[0]]) if len(j) else np.inf)
        out.append(f'{min(c):.3g}' if min(c)<np.inf else f'>{sizes[-1]}')
    print(f'{name:34s} half (worse ear): still {out[0]:>6} normal {out[1]:>6} | '+' '.join(f'{s}:{min(q[:2]):.1f}/{min(q[2:]):.1f}' for s,q in zip(sizes,y)),flush=True)
dirs=[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
mm=[5,10,20,30,45,60,80]
def head(u,s): return B.H(dx=u[0]*s/1e3,dy=u[1]*s/1e3,dz=u[2]*s/1e3)
hc={(u,s):head(u,s) for u in dirs for s in mm}
print('heads',time.time()-t0,flush=True)
run('mic off BOTH ears, random dirs mm',mm,lambda s,i:rows(hc[dirs[i%6],s],hc[dirs[(i*5+1)%6],s]),6)
for a,u in (('x (left-right)',0),('y (fwd-back)',2),('z (up-down)',4)): run(f'head between L/R takes, {a} mm',mm,lambda s,i:rows(H0,hc[dirs[u+i],s]),2)
run('mic round the head, ear_deg mm arc',mm,lambda s,i:rows(*(B.H(ear_deg=100+q*np.degrees(s/87.5)) for q in ((1,-1),(-1,1),(1,1),(-1,-1))[i])),4)
run('head turned between takes, deg',[2,5,10,15,20,30],lambda s,i:rows(H0,B.H(yaw=s*(-1)**i)),2)
run('speaker timing (columns), us',[1,5,10,25,50,100,200],lambda s,i:H0*np.exp(w*np.array([0,1])*s*1e-6*(-1)**i),2)
run('speaker level (columns), dB',[1,2,3,6,9],lambda s,i:H0*10**(np.array([0,1])*s*(-1)**i/20),2)
run('ear gain (rows), dB',[1,3,6,12],lambda s,i:H0*10**(np.array([0,1])[:,None]*s*(-1)**i/20),2)
run('ear delay (rows), us',[25,100,1000],lambda s,i:H0*np.exp(w*np.array([0,1])[:,None]*s*1e-6*(-1)**i),2)
run('mic response common, 1-oct smooth, dB rms',[1,3,6],lambda s,i:H0*10**(smooth_rand(1,1)[:,:,None]*s/20),4)
run('mic response DIFFERENT per ear, dB rms',[1,3,6],lambda s,i:H0*10**(smooth_rand(2,1)[:,:,None]*s/20),4)
run('random phase, 1-oct smooth, deg',[5,10,20,40,60],lambda s,i:H0*np.exp(1j*np.radians(s)*smooth_rand(4,1).reshape(-1,2,2)),6)
run('random mag, 1-oct smooth, dB',[1,2,3,6,9],lambda s,i:H0*10**(smooth_rand(4,1).reshape(-1,2,2)*s/20),6)
run('clock drift uncorrected ppm x 8 s',[2,5,10,20,50,100],lambda s,i:H0*np.exp(w*np.array([0,8])*s*1e-6*(-1)**i),2)
sg=np.sqrt((np.abs(H0[(f>700)&(f<3000)])**2).mean())
run('noise: -SNR dB (per bin)',[-20,-10,-5,0,5,10],lambda s,i:H0+sg*10**(s/20)*(r.standard_normal(H0.shape)+1j*r.standard_normal(H0.shape))/2**.5,3)
run('random phase per path, deg rms',[2,5,10,20,40,60],lambda s,i:H0*np.exp(1j*np.radians(s)*smooth_rand(4).reshape(-1,2,2)),4)
run('random mag per path, dB rms',[.5,1,2,3,6,9],lambda s,i:H0*10**(smooth_rand(4).reshape(-1,2,2)*s/20),4)
for n,X in (('ear recordings swapped',H0[:,::-1]),('speaker columns swapped',H0[:,:,::-1]),('both swapped',H0[:,::-1,::-1])):
    print(n,np.round(ev(X),1),line(B.baseline(B.fdw(X))),flush=True)
print(time.time()-t0)
