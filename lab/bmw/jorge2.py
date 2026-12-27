import jorge as K; from jorge import *; from comp import comp
C=sum(raw['suave'])/2; src=open('jorge.py').read(); exec(src[src.index('def build'):src.index('fq=(50')].replace('y=np.clip(y,-13,4)','y=np.clip(y,-13,10)'))
def setgoal(top,hi=165.):
    global goal; goal=top*(.5+.5*np.cos(np.pi*np.clip(lg(q/100)/lg(hi/100),0,1)))
c={'Original':None}
for n,t_ in (('Jorge',11.5),('Jorge, mais grave',14.)):
    setgoal(t_); F,G,d=build(C,[0,1]); c[n]=Z.cut(xtc.trim(np.roll(np.fft.irfft(F,N,axis=0),N//4,axis=0)))
    for j in (0,1): print(n,'EQ grave','ED'[j],np.round(np.interp((50,80,100,125,160,200),f,G[j]),1).tolist())
    for i in (0,1): h=build(raw['suave'][i],[i])[0]; r=Z.db(Z.mus(B[1-i]@h),1/3)-Z.db(Z.mus(Z.T),1/3); print('nao vista',np.round(np.interp((90,100,112,125,140,160,200,250),f,r-mids(r)),1).tolist())
    X=np.fft.rfft(c[n],N,axis=0)
    for j in (0,1): r=inp(X,j,[0,1],1/3); print('  lado','ED'[j],np.round(np.interp((90,100,112,125,140,160,200,250),f,r-np.mean([mids(inp(X,s,[0,1],1.)) for s in (0,1)])),1).tolist())
lv=xtc.level(c,Z.H); J_=json.load(open('XTC_BMW2_grave.json')); M=J_['modes']; o=M[0]['gain']; xtc.write_json('/tmp/j.json','x',c,lv); new=json.load(open('/tmp/j.json'))['modes']
for z,k in zip(new[1:],(7,3)): z['gain']=lv[z['label']]/lv['Original']*o; M[k]=z
json.dump(J_,open('XTC_BMW2_grave.json','w'),ensure_ascii=False); comp('XTC_BMW2_grave.json')
