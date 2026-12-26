from best import *
import bench,time,pickle
from bench import heads,fdw,baseline
KI=(f>=200)&(f<=7000); fk=f[KI]; BC=250*2**(np.arange(1,15)/3); BC=BC[BC<6400]; nb=len(BC)
WB=np.array([((fk>=c*2**(-1/6))&(fk<c*2**(1/6)))/fk for c in BC]); lowb=BC<1400; TAU=np.arange(-1000,1001,20)*1e-6; EX=np.exp(2j*np.pi*np.outer(fk,TAU))
PAN=np.radians(np.linspace(0,90,7)); S=np.stack([np.cos(PAN),np.sin(PAN)]).astype(complex)[None]*np.ones((len(fk),1,1)); d=np.stack([np.ones(len(fk)),np.exp(-2j*np.pi*fk*3e-4)])/2**.5; S=np.concatenate([S,d.T[:,:,None]],2)
KE=np.zeros(len(f)); KE[KI]=1
def early(G):
    F=np.zeros((len(f),2,2),complex); F[KI]=G; h=np.fft.irfft(F,N,axis=0); e=np.abs(h).max((1,2)); k0=int(np.argmax(e>.35*e.max())); k=(np.arange(N)-k0+N//4)%N-N//4
    w=np.where(k<120,1,np.where(k<384,.5+.5*np.cos(np.pi*(k-120)/264),0)); return np.fft.rfft(h*w[:,None,None],axis=0)[KI]
def cues(E):  # E[f,ear,src] -> gamma[band,tau,src], ild[band,src] (right-left), level[band,ear,src]
    P=np.einsum('bf,fes->bes',WB,np.abs(E)**2); X=E[:,0]*E[:,1].conj(); g=np.stack([(WB*x)@EX.conj() for x in X.T],2).real  # peak tau>0: right ear leads
    return g/np.sqrt(P[:,0]*P[:,1])[:,None],10*np.log10(P[:,1]/P[:,0]),10*np.log10(P/WB.sum(1)[:,None,None])
AZ=np.arange(-90,91,2.); TE=np.concatenate([H([src(a)],direct=True)[KI] for a in AZ],2); tg,ti,_=cues(TE); tt=TAU[tg.argmax(1)]  # band,az
ixt=np.abs(tt[:,:,None]-TAU).argmin(2)
def azim(g,i,wl=.7):
    A=np.stack([g[b][ixt[b]] for b in np.nonzero(lowb)[0]]).mean(0); x=np.abs(i[:,None]-ti[:,:,None])/4; B=np.where(x<1,x**2,2*x-1); B=.25*B[lowb].mean(0)+.75*B[~lowb].mean(0)   # az,src
    s=wl*A-(1-wl)*B/2; k=s.argmax(0); k1=np.clip(k,1,len(AZ)-2); r=np.arange(s.shape[1]); u,v,w=s[k1-1,r],s[k1,r],s[k1+1,r]; return AZ[k1]+np.where(k==k1,np.clip((u-w)/(2*(u-2*v+w)-1e-12),-1,1)*2,(k-k1)*2.)
def bandaz(g,i):
    a=np.stack([AZ[g[b][ixt[b]].argmax(0)] for b in np.nonzero(lowb)[0]]); return a
def metrics(G):
    o={}
    for nm,Q in (('e',early(G)),('s',G)):
        g,i,l=cues(Q@S); o['az'+nm]=azim(g,i); o['az5'+nm]=azim(g,i,.5); o['spread'+nm]=bandaz(g,i)[:,:7].std(0); o['ild'+nm]=i; gm=g[lowb].mean(0); o['itd'+nm]=TAU[gm.argmax(0)]*1e6; o['lev'+nm]=10*np.log10((10**(l/10)).mean(1))
        o['levear'+nm]=l
    P=np.einsum('bf,fes->be',WB,np.abs(G)**2); X=(G[:,0]*G[:,1].conj()).sum(1); o['ic']=np.abs((WB*X)@EX.conj()).max(1)/np.sqrt(P[:,0]*P[:,1]); return o
if __name__=='__main__':
    print('model check, az in/out', AZ[::15], azim(tg,ti)[::15].round(1))
    t=time.time(); D={}
    for kd in ('zero','still','normal','loose'):
        L=[{}] if kd=='zero' else heads(kd,24); D[kd]=[(H(**h)[KI],H([src(-30),src(30)],direct=True,**h)[KI]) for h in L]; print(kd,round(time.time()-t,1),flush=True)
    pickle.dump(D,open('heads.pkl','wb'))
    m=metrics(D['zero'][0][1]); print('ref az',m['aze'],'steady',m['azs'],'itd',m['itde'],'ic',m['ic'].round(2))
    Hm=fdw(H()); r=np.random.default_rng(1); w=Hm*np.exp(-J[:,None]*np.array([.0,.0023]))[:,:,None]
    I=H(); td=lambda A:lag(A[:,1,0],A[:,0,0])*1e6
    print('true p',td(I),'est',td(align(w)[0]),td(align(Hm)[0]),'q true',lag(I[:,0,1],I[:,1,1])*1e6,'est',lag(align(w)[0][:,0,1],align(w)[0][:,1,1])*1e6)
    dd=H(direct=True); print('direct p,q',td(dd),lag(dd[:,0,1],dd[:,1,1])*1e6,'sphere 21,48',sphere_itd(21)*1e6,sphere_itd(48)*1e6)
