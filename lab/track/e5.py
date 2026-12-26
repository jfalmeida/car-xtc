from interp import *; from e3 import GX
FS=30
def motion(kind,model,T=600,seed=1):
    """gaussian x,y,yaw; rms equal to the bench's uniform ranges. calm: PSD 1/(1+(f/.1)^2) cut at 1 Hz; restless: flat .02-1 Hz"""
    r=np.random.default_rng(seed); n=T*FS; q=np.fft.rfftfreq(n,1/FS); A=np.where((q>.003)&(q<1),1/np.sqrt(1+(q/.1)**2),0) if model=='calm' else ((q>.02)&(q<1))*1.
    x=np.fft.irfft(A[:,None]*(r.standard_normal((len(q),3))+1j*r.standard_normal((len(q),3))),n,axis=0); x/=x.std(0); mm,dg=B.MOVES[kind]; return x*np.array([mm/1e3,mm/1e3,dg])/np.sqrt(3)
def wiener(tr,obs,lag,taps=30,step=2):
    """linear predictor of the pose `lag` frames ahead from the last 2 s of noisy observations; trained on other data"""
    i=np.arange(taps*step+1,len(tr)-lag); X=np.stack([obs[i-k*step] for k in range(taps)],1); return [np.linalg.lstsq(X[:,:,a].T@X[:,:,a]+1e-9*np.trace(X[:,:,a].T@X[:,:,a])*np.eye(taps),X[:,:,a].T@tr[i+lag,a],rcond=None)[0] for a in range(3)]
NOI={'0':(0,0,0),'2mm1':(2,2,1),'5mm2':(5,5,2),'10mm3':(10,10,3),'web 2/8mm2':(2,8,2)}
_t={}
def run(fn,kind,model,lag,noise='0',pred=False,n=60,bias=0):
    tr=motion(kind,model); r=np.random.default_rng(7); s=np.array(NOI[noise])*[1e-3,1e-3,1]; ob=tr+r.standard_normal(tr.shape)*s; L=int(round(lag*FS/1000)); I=np.linspace(200,len(tr)-50,n).astype(int); g=[]
    if pred:
        t2=motion(kind,model,seed=2); o2=t2+r.standard_normal(t2.shape)*s; W=wiener(t2,o2,L)
    for i in I:
        k=(kind,model,i)
        if k not in _t: _t[k]=Hk(tr[i]); _t[k,'r']=sepk(_t[k],np.eye(2)[None].astype(complex),F)
        a=max(L,0); p=np.array([ob[i-L-2*np.arange(30),c]@W[c] for c in range(3)]) if pred else ob[i-L]
        g.append(sepk(_t[k],fn(tuple(p)),F)-_t[k,'r'])
    return fmt(g)
mm=lambda *a:tuple(v/1e3 for v in a)
r=np.random.default_rng(5); PL=[K0]+[(r.uniform(-.04,.04),r.uniform(-.04,.04),r.uniform(-8,8)) for _ in range(8)]
if __name__=='__main__':
    g3=Grid(mm(-20,0,20),(0.,)); g9=GX(mm(-30,0,30),mm(-30,0,30)); gp=GP(PL,.005,'dir'); C0=filt(M(K0),F)
    FN={'static':lambda q:C0,'3x filt':lambda q:g3.C_(q,'filt'),'3x3 30 cplx':lambda q:g9.C_(q,'cplx'),'GP9':lambda q:gp.C_(q)}
    for k in ('normal','loose'):
        for m in ('calm','restless'):
            v=motion(k,m); print(f'#### {k} {m}: rms speed x {np.diff(v[:,0]).std()*FS*1e3:.0f} mm/s, yaw {np.diff(v[:,2]).std()*FS:.1f} deg/s'); print('static        ',run(FN['static'],k,m,0))
            for nm in ('3x filt','GP9'):
                for lag in (0,50,150,300): print(f'{nm:12s} lag {lag}',run(FN[nm],k,m,lag),flush=True)
                for no in list(NOI)[1:]: print(f'{nm:12s} noise {no}',run(FN[nm],k,m,0,no),flush=True)
            for nm in FN:
                if nm=='static': continue
                for lab,lag in (('cable',70),('BT',250)): print(f'{nm:12s} {lab}{lag} web noise     ',run(FN[nm],k,m,lag,'web 2/8mm2'),' +predict',run(FN[nm],k,m,lag,'web 2/8mm2',True),flush=True)
