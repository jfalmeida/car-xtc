from exp import *; import pickle
raw,warm,flat=pickle.load(open('/tmp/exp.pkl','rb')); q=np.maximum(f,1); lq=np.log2(q)
def eqd(C,want,tk):                                      # EQ in dB, as before, but the measured part stops at 120 Hz
    have=Z.db(sum(Z.mus(S[i]@C) for i in tk)/len(tk),1.); d=Z.db(Z.mus(Z.T),1.)+want-have; k=(f>300)&(f<3000); d=np.clip(d-(d[k]/f[k]).sum()/(1/f[k]).sum(),-8,4); hi=np.interp(8000,f,d)
    return np.where(f>8000,hi*np.clip(1-np.log2(q/8000)*.5,0,1),d)
def bass(C,want,amt,tk):                                 # amt: dB at 45-90 Hz against the mids of the car as tuned; high-pass under 40 Hz
    w=want+np.interp(lq,np.log2([90,150,300]),[amt*.75,amt*.45,0]); d=eqd(C,w,tk); m=np.clip(np.log2(q/90)/np.log2(135/90),0,1); d=amt*(1-m)+d*m
    base=20*np.log10(np.abs(np.linalg.det(C))**.5+1e-9); k=(f>300)&(f<3000)
    hp=-10*np.log10(1+(38/q)**8); return C*Z.minph(10**(np.maximum(d+hp,-60)/20))[:,None,None],d+hp
c={'Original':None}; fq=(30,40,50,63,80,100,125,160,200,250,315,500,1000)
L=(('Referência','ref',Z.curve,4.),('Natural, sem reforço','suave',Z.curve,None),('Natural, grave extra','suave',Z.curve,7.),('Natural','suave',Z.curve,4.),('Curva quente','ref',warm,4.),('Curva aberta','ref',flat,4.))
def shown(C): return 10*np.log10(xtc.smooth(Z.mus(C),1/3))
for n,k,w,a in L:
    C=sum(raw[k])/2; F=tint(C,[0,1],1.,w) if a is None else bass(C,w,a,[0,1])[0]
    ear=lambda X:np.mean([Z.db(Z.mus(S[i]@X),1/3) for i in (0,1)],0); r=ear(F)-ear(xtc.EYE); r-=np.interp(1000,f,xtc.smooth(10**(r/10),1.)*0+r); mid=(f>300)&(f<3000); r=ear(F)-ear(xtc.EYE); r-=(r[mid]/f[mid]).sum()/(1/f[mid]).sum()
    e=shown(F)-shown(xtc.EYE); print(f'{n:22s} no filtro',dict(zip(fq,np.round(np.interp(fq,f,e)-0,1).tolist())),'| ouvido face a medios do Original 125-250',np.round(np.interp((125,160,200,250),f,r),1))
    c[n]=Z.cut(xtc.trim(np.roll(np.fft.irfft(F,N,axis=0),N//4,axis=0)))
lv=xtc.level(c,Z.H); xtc.write_json('XTC_BMW2_grave.json','BMW 220d, com grave',c,{k:v*10**(-3/20) for k,v in lv.items()})
