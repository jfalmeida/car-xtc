from lib import *; import time; t=time.time()
D=dict(np.load('train.npz')); T=dict(np.load('test.npz')); TR={'one':D['one'],'normal':D['tr_normal'],'loose':D['tr_loose'],'both':np.concatenate([D['tr_normal'],D['tr_loose']])[::2]}
KW=['still','normal','loose']; S0=limits(fk)
def wild(n,mode):   # mode 'alone' : programme through that pair; 'mids' : programme through mids, pair helps
    return (n,tuple(ID[n]),tuple(ID[n])) if mode=='alone' else ('mids+'+n,(0,1),(0,1))
def mk(c,train='loose',main=(0,1),tgt=(0,1),b=1e-3,fq=fk,dec=1,**kw): ids=idx(c); return design(TR[train][:,::dec],ids,main,tgt,bmin=b,fq=fq[::dec],**kw),ids
def own(X,C,ids,tgt,fq=fk):
    G=np.abs(X[:,:,:,ids]@C[None])**2; R=np.abs(X)**2; e=np.geomspace(300,6000,14); o=[]
    for a,b in zip(e,e[1:]):
        k=(fq>=a)&(fq<b); o+= [10*np.log10(G[:,k,q,q].sum(1)/R[:,k,q,tgt[q]].sum(1)) for q in (0,1)]
    return np.array(o)
if __name__=='__main__':
    REAL=['mids','mids+doors','mids+tw','mids+center','mids+rear','mids+doors+tw','mids+doors+tw+center','mids+doors+tw+rear','mids+doors+tw+rear+center']
    print('== hyperparameters on validation heads (decimated): mean over normal+loose, bands, median and p10')
    for tr in ('normal','loose','both'):
        for b in (1e-4,1e-3,1e-2):
            for x in (1.,3.):
                r=[]
                for c in ('mids','mids+doors+tw','mids+doors+tw+center','mids+doors+tw+rear+center'):
                    C,ids=mk(c,tr,b=b,dec=4,cross=x); r.append(np.mean([score(T['va_'+k][:,::4],C,ids,fk[::4]).mean() for k in ('normal','loose')]))
                print(f'  {tr:6s} b={b:.0e} cross={x:.0f}',np.round(r,2),flush=True)
    print(time.time()-t)
