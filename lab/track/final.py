"""final numbers: every bin, true H from bench.H, scored with bench.sep. run with TRACK_STEP=1"""
from e5 import *; from e6lib import *
import sys
I=np.eye(2)[None]*np.ones((len(f),1,1))
def full(C): o=I.astype(complex).copy(); o[DEC]=C; return o
_c={}
def score(p,C):
    k=tuple(np.round(p,7))
    if k not in _c: h=Hfull(p); _c[k]=(h,B.sep(h,I))
    h,r=_c[k]; return B.sep(h,full(C))-r
C0=filt(M(K0),F); g3=Grid(mm(-20,0,20),(0.,)); g9=GX(mm(-30,0,30),mm(-30,0,30))
caps=[]
for s in range(3):
    r=np.random.default_rng(80+s); P=cap(r,9,.03,6); Q=[tuple(np.array(p)+r.standard_normal(3)*[2e-3,2e-3,.7]) for p in P]; caps.append(GPn(P,Q,.005,'dir',30,r))
# virtual table: the 9-pose model evaluated once on a 5x5 grid (yaw 0), filters crossfaded with gains only
class V(GX):
    def __init__(s,gp,xs,yy): s.xs,s.ys=list(xs),list(yy); s.C=np.stack([gp.C_((x,y,0.)) for x in xs for y in yy],1)
vt=[V(g,mm(-40,-20,0,20,40),mm(-40,-20,0,20,40)) for g in caps]
FN={'static':[lambda q:C0],'3 x positions, crossfade':[lambda q:g3.C_(q,'filt')],'3 x positions, switch':[lambda q:g3.C_(q,'near')],'3x3 x-y 30 mm, crossfade':[lambda q:g9.C_(q,'filt')],
 '9 free poses, model':[(lambda q,g=g:g.C_(q)) for g in caps],'9 free poses, 5x5 table':[(lambda q,g=g:g.C_(q,'filt')) for g in vt],'oracle':[lambda q:filt(M(q),F)]}
print('HEADS STILL IN PLACE, perfect tracker')
for nm,fs in FN.items(): print(f'{nm:28s}',' | '.join(fmt([score(q,fn(q)) for fn in fs for q in poses(k,40 if len(fs)==1 else 20)]) for k in B.MOVES),flush=True)
print('MOVING, webcam noise x 2 mm, y 8 mm, yaw 2 deg; predictor on')
def dyn(fs,kind,model,lag,n=40):
    if lag is None: W=None;L=0
    tr=motion(kind,model); r=np.random.default_rng(7); s=np.array([2e-3,8e-3,2]); ob=tr+r.standard_normal(tr.shape)*s; g=[]
    if lag is not None: L=int(round(lag*FS/1000)); t2=motion(kind,model,seed=2); W=wiener(t2,t2+r.standard_normal(t2.shape)*s,L)
    for i in np.linspace(200,len(tr)-50,n).astype(int):
        p=tr[i] if lag is None else np.array([ob[i-L-2*np.arange(30),c]@W[c] for c in range(3)]); g+=[score(tr[i],fn(tuple(p))) for fn in fs]
    return fmt(g)
for kind in ('normal','loose'):
    for model in ('calm','restless'):
        print(f'{kind} {model} static',dyn(FN['static'],kind,model,None),flush=True)
        for nm in ('3 x positions, crossfade','9 free poses, 5x5 table'): print(f'{kind} {model} {nm:26s}',' | '.join(f'{lab} '+dyn(FN[nm],kind,model,lag) for lab,lag in (('cable 70ms',70),('BT 250ms',250))),flush=True)
