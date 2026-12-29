from sequencia import *
import numpy as np
from scipy.signal import freqz
E=exports();M=[]
for p,r,a,b in E:
    e=next(i for i in range(b,len(r)) if r[i][1]=='->' and r[i][2]==0x3F);s=next(i for i in range(a,-1,-1) if r[i][1]=='->' and r[i][2]==0x39)
    m=mem(r,s,e+1);M.append(m)
f=np.geomspace(20,20000,400);G=[]
for n,m in enumerate(M):
    g=lambda k,c:np.array([struct.unpack('<f',m[k+i][0])[0] for i in range(c)]);row=[]
    print('export',n+1,'zeros block all zero:',all(m[BASE+STEP*c+11+i][0]==b'\0'*4 for c in range(7) for i in range(31)))
    for c in range(7):
        b=BASE+STEP*c;F=g(b+43,640);q=g(b+683,150).reshape(30,5);w=2*np.pi*f/48000
        h=freqz(F,1,w)[1];use=0;rad=0
        for x in q:
            if x.any(): use+=1;h=h+freqz(x[:3],[1,-x[3],-x[4]],w)[1]*np.exp(-640j*w);rad=max(rad,abs(np.roots([1,-x[3],-x[4]])).max())
        gd=20*np.log10(abs(h)+1e-12);row.append(gd);k=abs(F).argmax()
        s=[round(float(np.interp(z,f,gd)),1) for z in(40,63,100,200,400,1000,3000,8000,15000)]
        print(f' D{c+1} tap max {F[k]:.3f} em {k} ({k/48:.1f} ms), IIR usados {use}, raio {rad:.5f}, dB:',s)
    G.append(row)
for i in range(1,4):
    a,b=M[i-1],M[i];print(i,'->',i+1,dict(Counter(where(k) for k in a if a[k][0]!=b[k][0])), 'max dif dB por canal',[round(float(abs(x-y).max()),1) for x,y in zip(G[i-1],G[i])])
