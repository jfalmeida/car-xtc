from palco2 import *; import contextlib,io
ang=(-42,13,68); LB={'30':'Sala 30° larga, voz à direita','max':'Sala máxima larga, voz à direita'}
with contextlib.redirect_stdout(io.StringIO()): B={k:[make2(k,i,ang,0.,2.) for i in (0,1)] for k in LB}
def tint(C,tk): g,d=Z.eq(Z.db(sum(Z.mus(S[i]@C) for i in tk)/len(tk),1.),Z.want); return C*g[:,None,None]
for k in LB:
    h=[tint(B[k][i],[i]) for i in (0,1)]; print(k,'desvio nao visto',round((Z.dev(h[0],S[1])+Z.dev(h[1],S[0]))/2,1),'pre',round(np.mean([xtc.preecho(S[1-i],h[i]) for i in (0,1)]),1)); report(k,lambda i:h[i])
c={'Original':None}
def put(n,C): c[n]=Z.cut(xtc.trim(np.roll(np.fft.irfft(C,N,axis=0),N//4,axis=0)))
put('Só EQ',Z.F['Só EQ']); put('Sala 30° curva',Z.F['Sala 30° curva']); put(LB['30'],tint(sum(B['30'])/2,[0,1])); put('Sala máxima curva',Z.F['Sala máxima curva']); put(LB['max'],tint(sum(B['max'])/2,[0,1]))
xtc.write_json('XTC_BMW2.json','BMW 220d, gravacao 2',c,{k:v*10**(-4/20) for k,v in xtc.level(c,Z.H).items()})
