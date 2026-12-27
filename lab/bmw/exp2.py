from exp import *; import pickle
raw,warm,flat=pickle.load(open('/tmp/exp.pkl','rb'))
b=np.interp(np.log2(np.maximum(f,1)),np.log2([250,600]),[0,1.]); pan=np.stack([10**(-b/20),10**(b/20)],1)[:,None,:]
MK={'Referência (o 6 de antes)':('ref',lambda C,t:tint(C,t)),'Voz mais à direita':('ref',lambda C,t:tint(C*pan,t)),'EQ mais fino':('ref',lambda C,t:tint(C,t,1/3)),'Natural':('suave',lambda C,t:tint(C,t)),'Curva quente':('ref',lambda C,t:tint(C,t,1.,warm)),'Curva aberta':('ref',lambda C,t:tint(C,t,1.,flat))}
summary('voz1dB',[MK['Voz mais à direita'][1](raw['ref'][i],[i]) for i in (0,1)])
c={'Original':None}
for n,(k,fn) in MK.items(): c[n]=Z.cut(xtc.trim(np.roll(np.fft.irfft(fn(sum(raw[k])/2,[0,1]),N,axis=0),N//4,axis=0)))
fq=(60,120,250,500,1000,2000,4000,8000,16000); g=lambda n:20*np.log10(np.linalg.norm(np.fft.rfft(c[n],N,axis=0),2,axis=(1,2)))
d=lambda n:Z.db(Z.mus(np.fft.rfft(c[n],N,axis=0)),1.)-Z.db(Z.mus(np.fft.rfft(c['Referência (o 6 de antes)'],N,axis=0)),1.)
for n in ('Curva quente','Curva aberta'): print(n,'contra a referencia dB',dict(zip(fq,np.round(np.interp(fq,f,d(n)-np.interp(1000,f,d(n))),1).tolist())))
print('alvo atual dB',dict(zip(fq,np.round(np.interp(fq,f,Z.curve),1).tolist())))
lv=xtc.level(c,Z.H); xtc.write_json('XTC_BMW2_exp.json','BMW 220d, experiencias',c,{k:v*10**(-4/20) for k,v in lv.items()})
