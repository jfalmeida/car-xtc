from exp import *; import pickle,json,base64; from baixo import low
raw,_,_=pickle.load(open('/tmp/exp.pkl','rb')); q=np.maximum(f,1); lq=np.log2(q); lg=np.log2
w=np.ones(9600); w[-2400:]=.5+.5*np.cos(np.pi*np.arange(2400)/2400); w[:480]=np.linspace(0,1,480)
B=[np.stack([np.moveaxis(np.fft.rfft((low(e+t+'.wav')[0].mean(0))*w,N,axis=1),0,1) for e in 'LR'],1) for t in '12']      # [f,ear,speaker]
goal=6*np.clip(lg(150/q)/lg(150/104),0,1); goal=np.where((q>104)&(q<150),6*(.5+.5*np.cos(np.pi*np.clip(lg(q/104)/lg(150/104),0,1))),goal)
def pk(fc,Q_,g): A=10**(g/40); s=1j*q/fc; return 20*np.log10(np.abs((s*s+s*A/Q_+1)/(s*s+s/(A*Q_)+1)))
dip=pk(3000,3,-2); tp=[(np.abs(Z.T[:,:,j])**2).sum(1) for j in (0,1)]
def inp(C,j,tk,o): return Z.db(sum((np.abs(np.einsum('fes,fs->fe',B[i],C[:,:,j]))**2).sum(1) for i in tk)/len(tk),o)-Z.db(tp[j],o)
def mids(x): k=(f>300)&(f<3000); return (x[k]/f[k]).sum()/(1/f[k]).sum()
def build(C,tk):
    have=Z.db(sum(Z.mus(S[i]@C) for i in tk)/len(tk),1.)-Z.db(Z.mus(Z.T),1.); d=-(have-mids(have)); d=np.clip(d,-8,5); hi=np.interp(9000,f,d); d=np.where(f>9000,hi*np.clip(1-lg(q/9000)*.5,0,1),d); d=np.where(f<250,np.interp(250,f,d),d)
    F=C*Z.minph(10**(d/20))[:,None,None]; ref=np.mean([mids(inp(F,j,tk,1.)) for j in (0,1)]); G=[]
    for j in (0,1):
        y=goal-(inp(F,j,tk,1/3)-ref); y=np.clip(y,-13,4); y=np.where(f<88,np.mean(y[(f>=88)&(f<104)]),y); m=np.clip(lg(q/230)/lg(360/230),0,1); y=y*(1-m); G.append(10*np.log10(xtc.smooth(10**(y/10),1/6))-10*np.log10(1+(38/q)**8))
    return np.stack([F[:,:,j]*Z.minph(10**(np.maximum(G[j]+dip,-60)/20))[:,None] for j in (0,1)],2),G,d
fq=(50,63,80,90,100,112,125,140,160,180,200,250,315,500,1000,2000,2500,3000,3600,5000,8000)
if __name__=='__main__':
    C=sum(raw['suave'])/2; F,G,d=build(C,[0,1])
    for j in (0,1): print('EQ grave','ED'[j],dict(zip(fq[:12],np.round(np.interp(fq[:12],f,G[j]),1).tolist())))
    print('EQ comum',dict(zip(fq[11:],np.round(np.interp(fq[11:],f,d+dip),1).tolist())))
    x=np.fft.rfft(Z.cut(xtc.trim(np.roll(np.fft.irfft(F,N,axis=0),N//4,axis=0))),N,axis=0)
    def ear(X,j,tk): r=inp(X,j,tk,1/3); return r
    for lab,X in (('Original',xtc.EYE),('Jorge',x)):
        rf=np.mean([mids(inp(X,j,[0,1],1.)) for j in (0,1)]); 
        for j in (0,1): print(lab,'ED'[j],np.round(np.interp(fq[3:],f,ear(X,j,[0,1])-rf),1).tolist())
        h=Z.db(sum(Z.mus(b@X) for b in B)/2,1/3)-Z.db(Z.mus(Z.T),1/3); print(lab,'juntos',np.round(np.interp(fq[3:],f,h-mids(h)),1).tolist())
    h=[build(raw['suave'][i],[i])[0] for i in (0,1)]; 
    for i in (0,1): r=Z.db(Z.mus(B[1-i]@h[i]),1/3)-Z.db(Z.mus(Z.T),1/3); print('nao vista',np.round(np.interp(fq[3:],f,r-mids(r)),1).tolist())
    print('pre',round(np.mean([xtc.preecho(S[1-i],h[i]) for i in (0,1)]),1)); report('Jorge',lambda i:h[i])
    c={'Original':None,'Jorge':Z.cut(xtc.trim(np.roll(np.fft.irfft(F,N,axis=0),N//4,axis=0)))}; lv=xtc.level(c,Z.H)
    J_=json.load(open('XTC_BMW2_grave.json')); J_['modes']=[m for m in J_['modes'] if m['label']!='Jorge']; o=J_['modes'][0]['gain']
    xtc.write_json('/tmp/j.json','x',c,lv); m=json.load(open('/tmp/j.json'))['modes'][1]; m['gain']=lv['Jorge']/lv['Original']*o; J_['modes'].append(m); json.dump(J_,open('XTC_BMW2_grave.json','w'),ensure_ascii=False); print([(z['label'],round(20*np.log10(z['gain']),1)) for z in J_['modes']])
