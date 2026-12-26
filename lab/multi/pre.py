from lib import *; import time,sys; t=time.time(); D={}
p=WILD['headrest'][0]; a=near(p); b=near_exact(p); print('interp err',abs(a/b-1)[(f>100)&(f<8000)].max())
def tens(hs,m=False):
    o=np.empty((len(hs),len(K),2,len(SP)),np.complex64)
    for i,h in enumerate(hs): X=Hall(**h); o[i]=meas(X) if m else X
    return o
if sys.argv[1]=='train':
    D['one']=tens([{}],True); print(time.time()-t,flush=True)
    for kind in ('normal','loose'): D['tr_'+kind]=tens(B.heads(kind,12,1),True); print(kind,time.time()-t,flush=True)
else:
    restrict()
    for kind in B.MOVES: D['te_'+kind]=tens(B.heads(kind,40,100)); D['va_'+kind]=tens(B.heads(kind,10,7)); print(kind,time.time()-t,flush=True)
    D['pass']=tens([dict(dx=.60+a,dy=b) for a in (-.03,0,.03) for b in (-.03,.03)])
    c=B.c0; B.c0=c*(1+.5*12/293); D['hot']=tens(B.heads('normal',12,100)); B.c0=c
np.savez(f'/home/claude/lab/multi/{sys.argv[1]}.npz',**D); print('done',time.time()-t)
