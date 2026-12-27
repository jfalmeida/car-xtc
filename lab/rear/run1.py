from design import *; import time
t0=time.time(); r=np.random.default_rng(5); res={}
CABS=[(BOX0,REFL0)]
for i in range(5):
    b=np.array(BOX0)+r.uniform(-.08,.08,6); b[0]=min(b[0],-.40); b[1]=max(b[1],.99); s=r.uniform(.75,1.02); CABS.append((tuple(b),tuple((min(a*s,.92),c*s) for a,c in REFL0)))
def noisy(H,r):   # what drifts between measuring and listening / mic errors: 0.5 dB and 4 deg, smooth, per speaker
    lf=np.log2(np.maximum(f,20)/20); kn=np.linspace(0,10,9); o=H.copy()
    for j in range(4): o[:,:,j]*=(10**(np.interp(lf,kn,r.normal(0,.5,9))/20)*np.exp(1j*np.radians(np.interp(lf,kn,r.normal(0,4,9)))))[:,None]
    return o
REARS=sys.argv[1:] or ['panels','shelf']
for rear in REARS:
  for ci,(bx,rf) in enumerate(CABS):
    kw=dict(box=bx,refl=rf); mh=[{}]+heads(25,3,2,ci); Ms=[fdw(noisy(car(rear,**kw,**{'head':tuple(np.add(h.get('head',(0,0,0)),r.normal(0,.004,3))),'yaw':h.get('yaw',0)+r.normal(0,1)}),r)) for h in mh]; q=goal(Ms[0][:,:,:2])
    V={'original':EYE,'EQ por lado':eq(Ms[0],q)}
    V['XTC frente, 150+ e EQ']=solve(Ms[:1],mh[:1],q,(150,3000),cap=4); V['XTC frente, 150+ e EQ']=V['XTC frente, 150+ e EQ']@np.eye(2)*1; e=eq(Ms[0],q); V['XTC frente, 150+ e EQ']=V['XTC frente, 150+ e EQ']@e
    for np_ in (1,3):
        a=(Ms[:np_],mh[:np_],q); s=f' ({np_} pos)'
        V['frente 55+'+s]=solve(*a,(55,3000)); V['+tras grave 90-200'+s]=solve(*a,(55,3000),(90,200)); V['+tras 200-700'+s]=solve(*a,(55,3000),(200,700)); V['+tras 90-700'+s]=solve(*a,(55,3000),(90,700))
    hs=heads(20,4,10,100+ci); Hs=[car(rear,**kw,**h) for h in hs]
    for n,C in V.items():
        ba=np.mean([bass(H,C,q) for H in Hs],0); st=np.mean([stage(H,h,C,q) for H,h in zip(Hs,hs)],0); g=20*np.log10(max(np.abs(C[(f>60)&(f<200),2:]).max() if C.shape[1]>2 else 1e-3,1e-3)); res.setdefault((rear,n),[]).append(np.r_[ba,st,g])
  print(f'\n== {rear}: media de {len(CABS)} habitaculos | grave 70-176: erro rms dB, pico p95 dB, queda 20 dB ms, antes dB | palco 150-300 300-700 700-1500 1500-3000 (dB mais perto do alvo) | ganho tras grave dB')
  for (a,n),v in res.items():
    if a==rear: print(f'{n:30s}',np.round(np.mean(v,0),1),' pior',np.round(np.min(np.array(v)[:,4:8],0),1),np.round(np.max(np.array(v)[:,0]),1),flush=True)
print(time.time()-t0)
