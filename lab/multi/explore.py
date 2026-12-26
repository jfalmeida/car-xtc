from lib import *; import time; t=time.time()
D=dict(np.load('train.npz')); T=dict(np.load('test.npz')); dec=slice(None,None,4); fq=fk[dec]
Bm=np.zeros((len(f),2,2),complex); Bm[K]=D['one'][0][:,:,:2]; Cb=B.baseline(Bm)[K]
print('baseline check',*[k+' '+show(score(T['te_'+k],Cb,[0,1])) for k in B.MOVES],sep='\n  ')
tr={'one':D['one'],'normal':D['tr_normal'],'loose':D['tr_loose']}; tr={k:v[:,dec] for k,v in tr.items()}; va={k:T['va_'+k][:,dec] for k in B.MOVES}
def run(c,train,bmin,main=(0,1),tgt=(0,1),**kw):
    ids=idx(c); C=design(tr[train],ids,main,tgt,bmin=bmin,fq=fq,**kw); return C,ids
for c in ('mids','mids+doors','mids+tw','mids+center','mids+rear','mids+doors+tw+rear+center'):
    print(c)
    for train in tr:
        for b in (1e-3,1e-2,1e-1):
            C,ids=run(c,train,b); print(f'  {train:6s} b={b:5.0e}',' | '.join(show(score(va[k],C,ids,fq)) for k in ('normal','loose')),flush=True)
print(time.time()-t)
