from lib2 import *; from t3 import meas; from best import design
H0=b.H(); Hm=b.fdw(H0); base=b.baseline(Hm); C=design(Hm)
print('check vs lib',abs(C[K]-solve(R_fs(Hm,8,1/24),hi=6000,mu=4,eq=True,gmax=8)[K]).max(), 'row invariance',abs(design(Hm*np.array([2,.5])[None,:,None]*np.exp(-2j*np.pi*f*.002)[:,None,None]*np.array([1,1])[None,:,None])-C).max())
for sd in (100,777):
    for t,c in (('baseline',base),('baseline to 6k',b.baseline(Hm,300,6000)),('BEST',C)): print('bench.report',t,'seed',sd); b.report(c,seed=sd)
S=getset(777)
show('baseline',S,base); show('BEST',S,C); show('base gmax8',S,b.baseline(Hm,gmax=8)); show('BEST hi=3000',S,design(Hm,hi=3000)); show('BEST no eq',S,design(Hm,eq=False)); show('BEST mu=1',S,design(Hm,leak_weight=1))
P=[dict(),dict(dx=-.015),dict(dx=.015),dict(dy=-.015),dict(dy=.015)]; X=[b.fdw(b.H(**p))[K] for p in P]; show('REAL 5 pos same mu/eq/gmax',S,solve(Rof(X),hi=6000,mu=4,eq=True,gmax=8))
kw=dict(hi=6000,mu=4,eq=True,gmax=8); show('REAL 3 pos',S,solve(Rof(X[:3]),**kw)); sq=[b.fdw(b.H(dx=x,dy=y))[K] for x in (-.02,0,.02) for y in (-.02,0,.02)]; show('REAL 9 pos',S,solve(Rof(sq),**kw)); show('VIRTUAL heads 10mm',S,solve(Rof(virtual(Hm,32,10,2)),**kw))
print('imperfect measurement (4 mm / 1 deg / 1 dB / delay / noise per ear), 6 draws, pooled differences BEST-baseline')
d=[]; col=[]
for i in range(10,16):
    m=meas(i); a=ev(S,b.baseline(m)); z=ev(S,design(m)); d.append([[a[0][k],z[0][k]] for k in S]); col.append([a[1]['normal'],z[1]['normal']])
d=np.array(d); 
for j,k in enumerate(S): print(k,'base',np.round(d[:,j,0].mean(0),1).tolist(),'best',np.round(d[:,j,1].mean(0),1).tolist(),'min gain in median',np.round((d[:,j,1]-d[:,j,0])[...,0].min(0),1).tolist())
print('colour base/best',np.round(np.mean(col,0),2).tolist())
nd=('door_L','door_R'); Sd=getset(777,nd); hd=b.fdw(b.H(nd)); show('DOOR baseline',Sd,b.baseline(hd)); show('DOOR best',Sd,design(hd))
for L in (2048,4096,8192):
  for t,c in (('base',base),('BEST',C)):
    h=np.roll(np.fft.irfft(c,b.N,axis=0),L//2,0); h[L:]=0; h[:L]*=np.hanning(L)[:,None,None]**.25; show(f'{t} FIR {L} taps',S,np.fft.rfft(np.roll(h,-L//2,0),axis=0))
def g1(c): 
    x=c[(f>300)&(f<6000)]; return 20*np.log10(abs(x).sum(2).max())
print('worst-case (both inputs) speaker drive peak dB base/best',g1(base),g1(C))
