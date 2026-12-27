from exp import *; import pickle
raw,_,_=pickle.load(open('/tmp/exp.pkl','rb')); q=np.maximum(f,1); lq=np.log2(q); C=sum(raw['suave'])/2; B0=tint(C,[0,1]); c={'Original':None}
base=np.zeros(len(f)); e0=10*np.log10(xtc.smooth(Z.mus(B0),1/3))-10*np.log10(xtc.smooth(Z.mus(xtc.EYE),1/3))
FR=(40,50,63,80,100,125,160,200,260)      # wanted level in the filter, dB against the untouched car; 260 Hz up stays as in Natural
V={'Sem reforço':None,'Só kick (80-110)':(-1,-.5,.5,3,3,0,-4,-1.1,None),'Só fundo (45-65)':(3,3,3,.5,-1,-3,-5,-1.1,None),'Largo +3 (o Natural)':(3,3,3,3,2,-2.5,-3.5,-.1,None),'Kick, menos fundo':(-3,-3,-1.5,2.5,3,0,-4,-1.1,None),'Largo +1,5':(1.5,1.5,1.5,1.5,1,-2.5,-4.5,-1.1,None)}
for n,v in V.items():
    if v is None: F=B0
    else:
        tgt=np.array([x if x is not None else np.interp(260,f,e0) for x in v]); y=np.interp(lq,np.log2(FR),tgt-np.interp(FR,f,e0)); y=np.where(f>260,0,y); y=10*np.log10(xtc.smooth(10**(y/10),1/4)); hp=-10*np.log10(1+(38/q)**8); F=B0*Z.minph(10**(np.maximum(y+hp,-60)/20))[:,None,None]
    c[n]=Z.cut(xtc.trim(np.roll(np.fft.irfft(F,N,axis=0),N//4,axis=0))); X=np.fft.rfft(c[n],N,axis=0); e=10*np.log10(xtc.smooth(Z.mus(X),1/6))-10*np.log10(xtc.smooth(Z.mus(xtc.EYE),1/6)); print(f'{n:22s}',dict(zip((30,)+FR,np.round(np.interp((30,)+FR,f,e),1).tolist())))
lv=xtc.level(c,Z.H); xtc.write_json('XTC_BMW2_zonas.json','BMW 220d, grave por zonas',c,{k:v*10**(-3/20) for k,v in lv.items()})
