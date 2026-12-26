from ev import *
D=pickle.load(open('heads.pkl','rb')); H0=H(); Hm=fdw(H0)*np.exp(-J[:,None]*np.array([0,.0023]))[:,:,None]
A,C0=align(Hm); I2=np.tile(np.eye(2,dtype=complex),(len(f),1,1))
P0=(H0@C0)[KI]; GREF=10*np.log10(np.einsum('bf,fes->b',WB,(np.abs(smooth((np.abs(H0@C0)**2).sum((1,2))))[KI])[:,None,None])/WB.sum(1))  # smooth car tone, dB per band
REF={k:[metrics(r) for _,r in v] for k,v in D.items()}
fr=REF['zero'][0]; L30=10*np.log10((10**(fr['levs'][:,3]/10)))
RC=fr['levs'][:,3]; RC=RC-RC.mean(); print('room centre own ripple',RC.std().round(2),RC.round(1))
def ev(name,C):
    CK=C[KI]; out=[]; sv=np.linalg.norm(CK,2,axis=(1,2)); pk=20*np.log10(sv.max()); rows=20*np.log10(np.abs(CK).sum(2).max())
    z0=metrics(D['zero'][0][0]@CK); lvl=np.mean(z0['levs'][:,:7]-metrics(P0)['levs'][:,:7])
    c0=z0['levs'][:,3]-GREF; c0=c0-c0.mean()
    r=dict(name=name,peak=pk,rowpk=rows,lvl=lvl,dip=c0.std(),troom=(c0-RC).std(),width=z0['aze'][6]-z0['aze'][0],ild=np.sqrt(np.mean((z0['ilds']-fr['ilds'])[~lowb][:,:7]**2)))
    for kd in ('still','normal','loose'):
        e=[];c=[];s5=[];w=[];ic=[];col=[];sp=[];ss=[];dl=[];it=[]
        for (h,_),R in zip(D[kd],REF[kd]):
            m=metrics(h@CK); e.append(m['aze']-R['aze']); s5.append(m['azs']-R['azs']); w.append(m['aze'][6]-m['aze'][0]); ic.append(m['ic']-R['ic']); sp.append(m['spreade'][3]-R['spreade'][3]); dl.append(m['az5e'][3]-R['az5e'][3]); it.append(m['itde'][:7]-R['itde'][:7])
            x=m['levs'][:,3]-z0['levs'][:,3]; col.append(x-x.mean())
        e=np.array(e); s5=np.array(s5); c=np.abs(e[:,3])
        r[kd]=dict(pos=np.sqrt((e[:,:7]**2).mean()),delay=np.abs(e[:,7]).mean(),cbias=np.median(e[:,3]),c=np.median(c),c90=np.percentile(c,90),c90s=np.percentile(np.abs(s5[:,3]),90),poss=np.sqrt((s5[:,:7]**2).mean()),c90b=np.percentile(np.abs(dl),90),w=np.median(w),icl=np.mean(np.array(ic)[:,lowb]),ich=np.mean(np.array(ic)[:,~lowb]),col=np.sqrt(np.mean(np.array(col)**2)),spread=np.mean(sp),itd=np.sqrt(np.mean(np.array(it)**2)))
    return r
HDR='name                 | peak rowpk lvl  tone width ILDerr | '+' | '.join(f'{k}: pos  c50  c90 (st) wid  move ICl' for k in ('still','normal','loose'))
def show(r):
    print(f"{r['name']:20s} | {r['peak']:4.1f} {r['rowpk']:4.1f} {r['lvl']:4.1f} {r['dip']:4.1f}/{r['troom']:3.1f} {r['width']:5.0f} {r['ild']:4.1f}  | "+' | '.join(f"{q['pos']:5.1f}/{q['poss']:4.0f} {q['c']:4.1f} {q['c90']:4.0f} {q['c90s']:4.0f} {q['w']:4.0f} {q['col']:4.1f} {q['icl']:5.2f} sp{q['spread']:4.0f} d{q['delay']:3.0f}" for q in (r[k] for k in ('still','normal','loose'))),flush=True)
def al(Cx): return Cx
if __name__=='__main__':
    print(HDR); R=[]
    # current XTC: own arrivals aligned at the ears by p/q-corrected delay on the inputs
    Cb=baseline(Hm); own=A@Cb; d=lag(own[:,1,1],own[:,0,0]); g=np.abs(np.einsum('fii->fi',C0)).max(0); Cx=Cb*(np.stack([g[0]*np.exp(-J*max(d,0)),g[1]*np.exp(-J*max(-d,0))],1)[:,None,:])
    TM=lambda k:target(30)@(np.array([[1+k,1-k],[1-k,1+k]])/2)
    w=np.clip((np.log2(np.maximum(f,1))-np.log2(600))/1,0,1)[:,None,None]; mix=lambda a,b:(1-w)*a+w*b
    L=[('car untouched',I2),('aligned',C0),('current XTC',Cb),('current XTC+align',Cx),('full 6dB',solve(Hm,target(None))),('full 6dB b.1',solve(Hm,target(None),beta=.1))]
    L+=[(f'vs{a} 300-3k',solve(Hm,target(a))) for a in (30,45,60,90)]
    L+=[('vs30 300-1500',solve(Hm,target(30),hi=1500)),('vs30 300-6k',solve(Hm,target(30),hi=6000)),('vs30 4dB b.05',solve(Hm,target(30),gmax=4,beta=.05)),('vs30 3dB b.05',solve(Hm,target(30),gmax=3,beta=.05)),('vs45 4dB b.05',solve(Hm,target(45),gmax=4,beta=.05)),('vs30 side x1.4',solve(Hm,TM(1.4))),('vs30 side x1.8',solve(Hm,TM(1.8))),('vs60 low/30 high',solve(Hm,mix(target(60),target(30)))),('partial .5 of 30',solve(Hm,target(30,.5))),('partial .3 of 45',solve(Hm,target(45,.3)))]
    for n,C in L: r=ev(n,C); show(r); R.append(r)
    pickle.dump(R,open('res.pkl','wb'))
