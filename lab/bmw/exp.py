from palco import *; import pickle
ang=(-42,13,68); MB=[(300,700),(700,1500),(1500,3000),(3000,7000)]
WIDE=(('Sala 30°',(20,.007,.06),.05,None),('Sala máxima',(80,.03,.12),.02,8.))
def base(i,HI=3000,low=None,hiW=None,split=1200,lowcap=None):
    P=[]
    for (n,w,b,cap) in WIDE:
        if n=='Sala máxima' and low: w,b=low
        if n=='Sala máxima' and lowcap: cap=lowcap
        if n=='Sala 30°' and hiW: w,b=hiW
        xtc.HI=HI; A,c=Q.align(xtc.matrix_fdw(I[2*i],I[2*i+1],*w),take=i,d=0.); W=Q.align(S[i],take=i,d=0.)[0]; c1,_=hf(c,W,3000,ang[1]); r=np.clip(20*np.log10(np.abs(c1[:,1,1]/c1[:,0,0])/np.abs(c1[50,1,1]/c1[50,0,0]))/2,-2,2); c=np.zeros_like(c1); c[:,0,0]=np.abs(c1[50,0,0])*10**(-r/20); c[:,1,1]=np.abs(c1[50,1,1])*10**(r/20)
        TT[0]=stage(*ang,0.); xtc.target=target; C=xtc.design(A,c,0,b,xtc.LOW.get(n),cap); xtc.target=orig; P.append((A,C))
    C3=P[0][1]; A,Cm=P[1]; m=np.clip(np.log2(np.maximum(f,1)/split)/np.log2(1.5),0,1); m=(.5-.5*np.cos(np.pi*m))[:,None,None]; return xtc.voice(A,Cm*(1-m)+C3*m)
def tint(C,tk,o=1.,want=None):
    d0=Z.db(sum(Z.mus(S[i]@C) for i in tk)/len(tk),o); w=Z.db(Z.mus(Z.T),1.)+(Z.curve if want is None else want); g,_=Z.eq(d0,w); return C*g[:,None,None]
def balance(C,tk,lim=2.5):                               # level of left and right INPUT by band: moves the centre, not the edges
    x=[]
    for lo,hi in MB:
        w=ild(sph(ang[1]),lo,hi); g=np.arange(-lim,lim+.01,.25); x.append(float(g[int(np.argmin([abs(np.mean([ild((Q.align(S[i],take=i,d=0.)[0]@C)@np.array([10**(-y/20),10**(y/20)]),lo,hi) for i in tk])-w) for y in g]))]))
    y=np.interp(np.log2(np.maximum(f,1)),np.log2([200,450,1000,2100,4600]),[0]+x); return C*np.stack([10**(-y/20),10**(y/20)],1)[:,None,:],x
def summary(name,h):
    dv=(Z.dev(h[0],S[1])+Z.dev(h[1],S[0]))/2; pre=np.mean([xtc.preecho(S[1-i],h[i]) for i in (0,1)]); fits=[]
    for i in (0,1):
        A=Q.align(xtc.matrix_fdw(I[2*(1-i)],I[2*(1-i)+1],20,.007,.06),take=1-i,d=0.)[0]; P=A@h[i]; TT[0]=stage(*ang,0.); T=target(P,0); fits.append([-10*np.log10((np.abs(P-T)[k]**2).sum()/(np.abs(T)[k]**2).sum()) for k in ((f>=a)&(f<b) for a,b in ((150,300),(300,700),(700,1500),(1500,3000),(3000,5000)))])
    print(f'== {name}: desvio {dv:.2f} pre {pre:.1f} proximidade',np.round(np.mean(fits,0),1),'ganho',round(20*np.log10(np.linalg.norm(h[0],2,axis=(1,2)).max()),1),flush=True); report(name,lambda i:h[i])
if __name__=='__main__':
    V={}
    raw={'ref':[base(i) for i in (0,1)],'5k':[base(i,HI=5000) for i in (0,1)],'forte':[base(i,low=((160,.05,.125),.01),hiW=((40,.012,.08),.03),lowcap=10.) for i in (0,1)],'suave':[base(i,low=((40,.015,.12),.05),hiW=((12,.005,.05),.1),lowcap=4.) for i in (0,1)]}
    lf=np.log2(np.maximum(f,20)/1000); warm=np.interp(lf,[np.log2(q/1000) for q in (60,120,1000,8000,20000)],[5,5,0,-4.5,-6.]); flat=np.interp(lf,[np.log2(q/1000) for q in (60,120,1000,8000,20000)],[3.3,3.3,0,-1.,-1.5])
    mk=lambda k,fn:[fn(raw[k][i],[i]) for i in (0,1)]
    H={'ref':mk('ref',tint),'voz':mk('ref',lambda C,t:tint(balance(C,t)[0],t)),'eqfino':mk('ref',lambda C,t:tint(C,t,1/3)),'5k':mk('5k',tint),'forte':mk('forte',tint),'suave':mk('suave',tint)}
    print('balanco',[balance(raw['ref'][i],[i])[1] for i in (0,1)])
    for n,h in H.items(): summary(n,h)
    pickle.dump((raw,warm,flat),open('/tmp/exp.pkl','wb'))
