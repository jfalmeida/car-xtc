from final import *; t=time.time(); X3=3.
def hot(C,ids): return score(T['hot'],C,ids)
def drift(C,ids,sd=(.5,5.),n=12):
    r=np.random.default_rng(3); X=T['te_normal'][:n].copy(); lf=np.log2(fk/200); kn=np.linspace(0,lf[-1],6)
    for j in range(X.shape[-1]):
        g=np.interp(lf,kn,r.normal(0,sd[0],6)); p=np.interp(lf,kn,r.normal(0,sd[1],6)); X[...,j]*=(10**(g/20)*np.exp(1j*np.radians(p)))[None,:,None]
    return score(X,C,ids)
def passenger(C,ids,C0,i0):
    o=[]
    P=T['pass']
    for a,b in B.BANDS:
        k=(fk>=a)&(fk<b); e=lambda C,i:(np.abs(P[:,k][:,:,:,i]@C[None,k])**2/fk[k][None,:,None,None]).sum((1,2,3)); o.append(np.median(10*np.log10(e(C,ids)/e(C0,i0))))
    return np.array(o)
def line(name,C,ids,tgt=(0,1),C0=None,i0=None):
    print(f'{name:30s}',' | '.join(show(score(T['te_'+k],C,ids)) for k in KW)); k=(fk>300)&(fk<6000)
    d=own(T['te_normal'],C,ids,tgt); print(' '*12,'hot 12C:',show(hot(C,ids)),' drift:',show(drift(C,ids)),f' maxgain {20*np.log10(np.abs(C[k]).max()):.1f} dB, own-channel tone rms {np.sqrt((d**2).mean()):.1f} dB, max {np.abs(d).max():.1f}','passenger dB',np.round(passenger(C,ids,C0 if C0 is not None else np.tile(np.eye(2),(len(fk),1,1)),i0 or [0,1]),1),flush=True)
Bm=np.zeros((len(f),2,2),complex); Bm[K]=D['one'][0][:,:,:2]; Cb=B.baseline(Bm)[K]; line('BASELINE',Cb,[0,1])
REAL=['mids','mids+doors','mids+tw','mids+center','mids+rear','mids+doors+tw','mids+doors+center','mids+doors+tw+center','mids+doors+tw+rear','mids+doors+tw+rear+center']
print('\n== realistic, 12 positions'); 
for c in REAL: line(c,*mk(c,cross=X3))
print('\n== b=1e-4'); 
for c in REAL[:1]+REAL[5:6]+REAL[7:8]+REAL[-1:]: line(c,*mk(c,cross=X3,b=1e-4))
print('\n== one position only (single measurement)')
for c in REAL: line(c,*mk(c,'one',cross=X3,b=1e-2))
print('\n== number of measured positions (mids+doors+tw+center / +rear), normal | loose')
for c in ('mids','mids+doors+tw','mids+doors+tw+center','mids+doors+tw+rear+center'):
    for n in (1,2,3,4,6,12):
        TR['sub']=np.concatenate([D['one'],D['tr_loose']])[:n]; C,ids=mk(c,'sub',cross=X3); print(f'  {c:28s} n={n:2d}',' | '.join(show(score(T['te_'+k],C,ids)) for k in KW[1:]),flush=True)
print('\n== wild, programme through the pair itself, NO cancellation (absolute natural separation, then improvement on mids)')
print(f"{'mids no filter':30s}",'absolute',' | '.join(show(score(T['te_'+k],np.tile(np.eye(2),(len(fk),1,1)),[0,1],ref=False)) for k in KW))
for n in WILD:
    C=np.tile(np.eye(2,dtype=complex),(len(fk),1,1)); print(f'{n:30s}','absolute',' | '.join(show(score(T['te_'+k],C,ID[n],ref=False)) for k in KW)); print(' '*30,'vs mids ',' | '.join(show(score(T['te_'+k],C,ID[n])) for k in KW),flush=True)
print('\n== wild, programme through the pair itself, with cancellation')
for n in WILD:
    c,m,g=wild(n,'alone'); line(n,*mk(c,main=m,tgt=g,cross=X3),tgt=g,C0=np.tile(np.eye(2),(len(fk),1,1)),i0=ID[n])
    line(n+' (1 pos)',*mk(c,'one',main=m,tgt=g,cross=X3,b=1e-2),tgt=g,C0=np.tile(np.eye(2),(len(fk),1,1)),i0=ID[n])
print('\n== wild, programme through mids, pair helps to cancel')
for n in WILD: c,m,g=wild(n,'mids'); line(c,*mk(c,cross=X3))
for c in ('mids+doors+tw+headrest','mids+doors+tw+center+headrest','mids+doors+tw+headliner'): line(c,*mk(c,cross=X3))
line('mids+headrest (1 pos)',*mk('mids+headrest','one',cross=X3,b=1e-2))
print(time.time()-t)
