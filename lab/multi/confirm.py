from final import *; import sys
if sys.argv[1]=='report':   # official numbers through bench.report; H is swapped for the near-field-correct one only when a speaker is within 0.5 m
    Bm=np.zeros((len(f),2,2),complex); Bm[K]=D['one'][0][:,:,:2]; print('BASELINE'); B.report(B.baseline(Bm))
    for c in ('mids','mids+doors','mids+doors+tw','mids+doors+tw+center'):
        C,ids=mk(c,cross=3.); print(c); B.report(full(C,ids,(0,1)),[SP[i] for i in ids])
    B0=B.H
    def H2(names=('mid_L','mid_R'),**h):
        X=B0(names,**h)
        for j,p in enumerate(names):
            if not isinstance(p,str): X[:,:,j]+=near(p,**h)-B0([p],direct=True,**h)[:,:,0]
        return X
    B.H=H2
    for n in ('headrest','headrest_close'):
        C,ids=mk(n,'one',main=tuple(ID[n]),tgt=tuple(ID[n]),cross=3.,b=1e-2); print(n,'1 position'); B.report(full(C,ids,tuple(ID[n])),[SP[i] for i in ids])
else:                       # other random cabins: box +-6 cm, reflections x0.8-1.1, speakers +-4 cm; normal movement, 12 train and 12 test heads
    box={k:v for k,v in B.BOX.items()}; ref={k:v for k,v in B.REFL.items()}; spk=dict(B.SPK); ff,fi=B.f,B._fi; names=SP[:9]+[p for n in ('headrest','headrest_close') for p in WILD[n]]; R={}
    for s in range(4):
        r=np.random.default_rng(50+s); B._cache.clear(); B.f,B._fi=ff,fi
        B.BOX.update({k:(v[0]-r.uniform(-.02,.06),v[1]+r.uniform(-.02,.06)) for k,v in box.items()}); g=r.uniform(.8,1.1); B.REFL.update({k:tuple((min(a*g,.95),b*g) for a,b in v) for k,v in ref.items()}); B.SPK.update({k:tuple(np.array(v)+r.uniform(-.04,.04,3)*[0 if k[-1]=='L' or k[-1]=='R' else 1,1,1]) for k,v in spk.items()})
        def tens(hs,m):
            o=[]
            for h in hs:
                X=Hall(names,**h)
                if m: Y=np.empty((len(K),2,len(names)),np.complex64); [Y.__setitem__((slice(None),slice(None),g),B.fdw(X[:,:,g])[K]) for g in ([0,1],[2,3],[4,5],[6,7],[8],[9,10],[11,12])]; X=Y
                o.append(X)
            return np.array(o,np.complex64)
        TR['c']=tens(B.heads('loose',12,1),True); TR['c1']=tens([{}],True); restrict(); te=tens(B.heads('normal',12,100),False)
        Z=np.zeros((len(ff),2,2),complex); Z[K]=TR['c1'][0][:,:,:2]; B.f=ff; R.setdefault('baseline',[]).append(score(te,B.baseline(Z)[K],[0,1]))
        for c in ('mids','mids+doors','mids+tw','mids+center','mids+rear','mids+doors+tw','mids+doors+tw+center','mids+doors+tw+rear+center'): R.setdefault(c,[]).append(score(te,*mk(c,'c',cross=3.)))
        R.setdefault('mids+doors+tw (1 pos)',[]).append(score(te,*mk('mids+doors+tw','c1',cross=3.,b=1e-2)))
        for n in ('headrest','headrest_close'):
            R.setdefault(n+' natural',[]).append(score(te,np.tile(np.eye(2),(len(K),1,1)),ID[n])); R.setdefault(n+' (1 pos)',[]).append(score(te,*mk(n,'c1',main=tuple(ID[n]),tgt=tuple(ID[n]),cross=3.,b=1e-2)))
        print('cabin',s,flush=True)
    for c,v in R.items(): v=np.array(v); print(f'{c:28s} mean',show(v.mean(0)),'  worst cabin',show(v.min(0)))
