"""Rear speakers as helpers for the front: car model for the bass as well (image sources to order 14, not 3).
Front channel = under-seat woofer + door mid, LR4 at 200 Hz, time-aligned. Rears = 4" BMR in free air (fs 95 Hz, Q 0.85).
Build first: gcc -O3 -march=native -ffast-math -shared -fPIC img.c -o /tmp/img.so -lm -lmvec"""
import os,sys; os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'../..'); sys.path[:0]=[R,R+'/lab']
import numpy as np, ctypes, bench as B, xtc as X
f,J,N,FS=B.f,2j*np.pi*B.f,B.N,B.FS; NF=int(3600/(FS/N)); L=ctypes.CDLL('/tmp/img.so')
P=lambda a:a.ctypes.data_as(ctypes.c_void_p)
_gi=np.minimum(B._fi.astype(int),len(B.FG)-2)[:NF].astype(np.int32); _gu=(B._fi-np.minimum(B._fi.astype(int),len(B.FG)-2))[:NF].copy(); _TB=np.ascontiguousarray(B.TB)
LF=np.clip(np.log(np.maximum(f[:NF],1)/300)/np.log(5000/300),0,1.3)
BOX0=(-.42,1.02,-1.45,1.05,-.95,.28); REFL0=((.85,.8),(.85,.8),(.5,.25),(.8,.75),(.35,.12),(.6,.3))
CAR=dict(wo_L=(-.02,.05,-.85),wo_R=(.62,.05,-.85),mid_L=(-.31,.64,-.30),mid_R=(.96,.55,-.30))
REAR={'panels':dict(re_L=(-.36,-.85,-.30),re_R=(.96,-.85,-.30)),'shelf':dict(re_L=(-.25,-1.30,-.05),re_R=(.85,-1.30,-.05))}
def lr4(fc,hi):
    s=1j*f/fc; b=1/(s*s+2**.5*s+1); return (b*s*s if hi else b)**2
def raw(pos,head=(0,0,0),yaw=0.,c=343.,box=BOX0,refl=REFL0,order=14):
    lr=np.array([[np.log(a),np.log(b/a)] for a,b in refl]); y=np.radians(yaw); ears=np.array([[np.cos(np.radians(90)-s*np.radians(100)+y),np.sin(np.radians(90)-s*np.radians(100)+y),0] for s in (-1,1)]); o=np.zeros((len(pos),2,NF),complex)
    L.img(NF,ctypes.c_double(FS/N),ctypes.c_double(c),P(np.array(box,float)),P(lr),P(LF),P(_TB),P(_gi),P(_gu),len(pos),P(np.array(pos,float)),P(np.array(head,float)),P(ears),order,P(o)); F=np.zeros((len(f),2,len(pos)),complex); F[:NF]=np.moveaxis(o,-1,0).transpose(0,2,1); return F
BMR=(lambda s:s*s/(s*s+s/.85+1))(1j*f/95)
def car(rear='panels',**k):
    """[f,ear,(front L, front R, rear L, rear R)]. Woofer and mid of a side arrive together at the resting head; the sides too (tuned car)"""
    pos=list(CAR.values())+list(REAR[rear].values()); h=raw(pos,**k); d=np.array([np.linalg.norm(p) for p in pos]); t=(d.max()-d)/343.; t[4:]=0
    h=h*np.exp(-J[:,None]*t)[:,None,:]*(f>0)[:,None,None]; lo,hi=lr4(200,0),lr4(200,1); sub=lr4(38,1)
    lev=d/d[2]  # sides level-matched
    return np.stack([sub[:,None]*(lo[:,None]*h[:,:,0]*lev[0]*1.6+hi[:,None]*h[:,:,2]*lev[2]),sub[:,None]*(lo[:,None]*h[:,:,1]*lev[1]*1.6+hi[:,None]*h[:,:,3]*lev[3]),BMR[:,None]*h[:,:,4],BMR[:,None]*h[:,:,5]],2)
def heads(mm,dg,n,seed):
    r=np.random.default_rng(seed); return [dict(head=(r.uniform(-mm,mm)/1e3,r.uniform(-mm,mm)/1e3,r.uniform(-mm,mm)/2e3),yaw=r.uniform(-dg,dg)) for _ in range(n)]
