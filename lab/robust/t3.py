from lib2 import *; import itertools
S={k:v[:24] for k,v in getset(5).items()}; H0=b.H(); r=np.random.default_rng(0)
# imperfect measurement: each ear recorded at its own small position error, gain and delay error
def meas(sd,names=('mid_L','mid_R'),cyc=20):
    q=np.random.default_rng(sd); h=[b.H(names,dx=q.normal()*.004,dy=q.normal()*.004,yaw=q.normal()) for _ in (0,1)]; X=np.stack([h[0][:,0],h[1][:,1]],1)
    X=X*(10**(q.normal(size=2)/20))[None,:,None]*np.exp(-2j*np.pi*f[:,None]*q.uniform(0,3e-3,2))[:,:,None]
    n=q.normal(size=X.shape)+1j*q.normal(size=X.shape); return b.fdw(X+n*.02*np.sqrt((abs(X)**2).mean()),cyc)
if __name__=='__main__':
    M=[meas(1),meas(2)]
    def score(C):
        x,col,g=ev(S,C); v=np.concatenate([x['normal'],.5*x['loose'],.3*x['still']]); return v.mean(1).reshape(3,4)[:, :].sum(0)/1.8,col['normal'][0],col['normal'][1],g
    print('base',[np.round(score(b.baseline(m))[0],1).tolist() for m in M])
    res=[]
    for s,oc,mu,eq,fl,g in itertools.product((6,8,10,13),(0,1/48,1/24),(1,2,4),(True,),(0,.03),(8,)):
        z=[score(solve(R_fs(m,s,oc)*1 if not fl else (lambda R:R)(R_fs(m,s,oc)*np.array([[1,1-fl],[1-fl,1]])),hi=6000,mu=mu,eq=eq,gmax=g)) for m in M]
        sc=np.mean([q[0] for q in z],0); res.append((sc.mean(),(s,round(oc,3),mu,eq,fl,g),np.round(sc,1).tolist(),round(np.mean([q[1] for q in z]),2),round(np.mean([q[2] for q in z]),1)))
    res.sort(key=lambda x:-(x[0]-.0*x[3]))
    print('best by separation'); [print(round(x[0],2),*x[1:]) for x in res[:12]]
    print('best with col<=.8'); [print(round(x[0],2),*x[1:]) for x in [y for y in res if y[3]<=.8][:12]]
