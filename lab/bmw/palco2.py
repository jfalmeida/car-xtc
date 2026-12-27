from palco import *
def make2(kind,i,ang,mix,lim):
    P={}
    for n in (('Sala 30°',) if kind=='30' else ('Sala 30°','Sala máxima')):
        w,b=xtc.VIRT[n][1:]; xtc.HI=3000; A,c=Q.align(xtc.matrix_fdw(I[2*i],I[2*i+1],*w),take=i,d=0.); W=Q.align(S[i],take=i,d=0.)[0]; c,o=hf(c,W,3000,ang[1])
        c=c.copy(); r=np.clip(20*np.log10(np.abs(c[:,1,1]/c[:,0,0])/np.abs(c[50,1,1]/c[50,0,0]))/2,-lim,lim); b0=c[50]; c=np.zeros_like(c); c[:,0,0]=np.abs(b0[0,0])*10**(-r/20); c[:,1,1]=np.abs(b0[1,1])*10**(r/20)
        TT[0]=stage(*ang,mix); xtc.target=target; C=xtc.design(A,c,0,b,xtc.LOW.get(n),8. if n=='Sala máxima' else None); xtc.target=orig; P[n]=(A,C)
    if kind=='30': return P['Sala 30°'][1]
    A,Cm=P['Sala máxima']; C3=P['Sala 30°'][1]; m=np.clip(np.log2(np.maximum(f,1)/1200)/np.log2(1.5),0,1); m=(.5-.5*np.cos(np.pi*m))[:,None,None]; k=(f>1200)&(f<1800)
    X=(Cm*C3.conj()).sum((1,2))[k]; t=np.arange(-.0005,.0005,5e-6); dt=t[np.argmax((np.exp(np.outer(t,J[k]))@X).real)]; print('   desvio entre metades ms',round(dt*1e3,3)); return xtc.voice(A,Cm*(1-m)+C3*m)
if __name__=='__main__':
    for kind in ('30','max'):
        for ang,mix in (((-40,11,62),0.),((-40,11,55),.0),((-40,11,55),.5),((-50,11,72),0.)):
            C=[make2(kind,i,ang,mix,2.) for i in (0,1)]; print(kind,ang,mix,'pre',round(np.mean([xtc.preecho(S[1-i],C[i]) for i in (0,1)]),1),'ganho',round(20*np.log10(np.linalg.norm(C[0],2,axis=(1,2)).max()),1)); report(kind,lambda i:C[i])
