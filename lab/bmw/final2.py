import numpy as np, tempos as Q, xtc
f=xtc.f; N=xtc.N; I=Q.I; HIS={'Sala 30°':3000,'Sala máxima':1500}
S=[xtc.matrix(I[a],I[a+1],.08) for a in (0,2)]; T=np.stack([xtc.sphere(-30),xtc.sphere(30)],2); lf=np.log2(np.maximum(f,20)/1000)
curve=np.interp(lf,[np.log2(q/1000) for q in (60,120,1000,8000,20000)],[3.3,3.3,0,-3.,-4.]); M=np.array([[1,.5],[.5,1]]); mus=lambda X:np.einsum('fij,jk,fik->f',X,M,X.conj()).real
db=lambda p,o:10*np.log10(xtc.smooth(p,o)); want=db(mus(T),1.)+curve; fq=(120,200,315,500,800,1250,2000,3150,5000,8000)
def minph(g):
    c=np.fft.irfft(np.log(g),N); w=np.zeros(N); w[0]=w[N//2]=1; w[1:N//2]=2; return np.exp(np.fft.rfft(c*w))
def eq(have,want,up=4.,dn=8.):
    d=want-have; k=(f>300)&(f<3000); d=d-(d[k]/f[k]).sum()/(1/f[k]).sum(); d=np.clip(d,-dn,up); lo=np.interp(120,f,d); hi=np.interp(8000,f,d)
    d=np.where(f<120,lo*np.clip(np.log2(np.maximum(f,1)/60),0,1),np.where(f>8000,hi*np.clip(1-np.log2(np.maximum(f,1)/8000)*.5,0,1),d)); return minph(10**(d/20)),d
ROT=0.; sph=xtc.sphere; xtc.sphere=lambda az:sph(az+ROT)
PAN=np.degrees(np.arctan(20/100))
def cancel(n,i,rot=0.):
    global ROT; ROT=rot
    try: return cancel_(n,i,rot)
    finally: ROT=0.
def cancel_(n,i,rot):
    deg,w,b=xtc.VIRT[n]; xtc.HI=HIS[n]; A,c=Q.align(xtc.matrix_fdw(I[2*i],I[2*i+1],*w),take=i,d=0.)
    if rot: c=c*np.stack([10**(-1/20)*np.exp(-xtc.J*1e-4),np.full(len(f),10**(1/20))+0j],1)[:,None,:]
    C=xtc.design(A,c,deg,b,xtc.LOW.get(n),xtc.CAP.get(n)); return xtc.voice(A,C) if n in xtc.VOICE else C
c0=[Q.align(xtc.matrix_fdw(I[2*i],I[2*i+1]),take=i,d=0.)[1] for i in (0,1)]
def build(tk,say=False):
    avg=lambda fn:sum(fn(S[i]) for i in tk)/len(tk); F={}; C0=sum(c0[i] for i in tk)/len(tk); E=np.zeros_like(C0); raw=[]
    for j in (0,1):
        have=db(avg(lambda H:(np.abs(H[:,:,j]*C0[:,j,j,None])**2).sum(1)),1.); w=db((np.abs(T[:,:,j])**2).sum(1),1.)+curve; g,d=eq(have,w); k=(f>300)&(f<3000); raw.append(((have+d)[k]/f[k]).sum()/(1/f[k]).sum()); E[:,j,j]=C0[:,j,j]*g
        if say: print('EQ','ED'[j],dict(zip(fq,np.round(np.interp(fq,f,d),1).tolist())))
    g=10**((min(raw)-np.array(raw))/20); E*=g[None,None,:]; F['Só EQ']=E
    if say: print('ganho total por lado dB',np.round(20*np.log10(np.abs(np.diag(C0[100])))+20*np.log10(g),1))
    for n,rot in [(n,r) for n in HIS for r in (0.,PAN)]:
        C=sum(cancel(n,i,rot) for i in tk)/len(tk); g,d=eq(db(avg(lambda H:mus(H@C)),1.),want); F[n+' curva'+(' +20 cm' if rot else '')]=C*g[:,None,None]
        if say: print(n,rot,'EQ',dict(zip(fq,np.round(np.interp(fq,f,d),1).tolist())))
    return F
def dev(C,H):
    x=np.geomspace(120,8000,60); e=np.interp(x,f,db(mus(H@C),1/3)-db(mus(T),1/3)-curve); return np.sqrt(((e-e.mean())**2).mean())
h=[build([0]),build([1])]; EY=xtc.EYE
print('desvio, gravacao nao vista:',{'Original':round(np.mean([dev(EY,s) for s in S]),1),**{n:round((dev(h[0][n],S[1])+dev(h[1][n],S[0]))/2,1) for n in h[0]}})
for n in HIS:
    w=xtc.VIRT[n][1]; r=lambda mk:np.mean([xtc.fit(Q.align(xtc.matrix_fdw(I[2*j],I[2*j+1],*w),take=j)[0],mk(i),30) for i,j in ((0,1),(1,0))],0).round(1)
    print(n,'proximidade nao vista: Original',r(lambda i:EY),'SoEQ',r(lambda i:h[i]['Só EQ']),'curva',r(lambda i:h[i][n+' curva']),'pre',round(np.mean([xtc.preecho(S[1-i],h[i][n+' curva']) for i in (0,1)]),1))
def where(C,j,lo,hi):
    A=Q.align(xtc.matrix_fdw(I[2*j],I[2*j+1]),take=j,d=0.)[0]; v=(A@C).sum(2); k=(f>lo)&(f<hi); g=np.arange(-60,61); r=[]
    for a in g: q=sph(float(a)); X=(v[:,1]*v[:,0].conj())*(q[:,1]*q[:,0].conj()).conj(); r.append((X[k]/(np.abs(X[k])**.5+1e-30)).real.sum())
    e=lambda q:10*np.log10((np.abs(q[k,1])**2/f[k]).sum()/(np.abs(q[k,0])**2/f[k]).sum()); return int(g[int(np.argmax(r))]),round(float(e(v)),1)
sph11=sph(PAN)
for lo,hi in ((300,700),(700,1500),(1500,3000)): print(lo,hi,'voz: angulo, nivel D-E dB (nao vista) | Original',where(EY,0,lo,hi),where(EY,1,lo,hi),{n:(where(h[0][n],1,lo,hi),where(h[1][n],0,lo,hi)) for n in h[0]})
print('pre SoEQ/Original',round(xtc.preecho(S[0],h[0]['Só EQ']),1),round(xtc.preecho(S[0],EY),1))
F=build([0,1],True); cut=lambda q:q[N//4-xtc.PRE:N//4+xtc.POST]; c={'Original':None}
for n in F: c[n]=cut(xtc.trim(np.roll(np.fft.irfft(F[n],N,axis=0),N//4,axis=0)))
H=np.stack([xtc.window(I[0],.06),xtc.window(I[1],.06)]); xtc.write_json('XTC_BMW2.json','BMW 220d, gravacao 2',c,{k:v*10**(-3/20) for k,v in xtc.level(c,H).items()})
for n in F: print(n,'ganho max dB',round(20*np.log10(np.linalg.norm(np.fft.rfft(c[n],N,axis=0),2,axis=(1,2)).max()),1))
