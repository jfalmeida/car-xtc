from jorge import *
def comp(path,names=None):
    fr=(45,50,63,80,90,100,112,125,140,160,200,250); print('Hz',fr)
    for m in json.load(open(path))['modes']:
        X=np.tile(np.eye(2,dtype=complex),(len(f),1,1))
        if 'ir' in m:
            h=np.frombuffer(base64.b64decode(m['ir']),'<f4').reshape(4,-1)
            for i in range(2):
                for o in range(2): X[:,o,i]=np.fft.rfft(h[i*2+o],N)
        r=Z.db(sum(Z.mus(b@X) for b in B)/2,1/3)-Z.db(Z.mus(Z.T),1/3); fl=10*np.log10(xtc.smooth(Z.mus(X),1/6)); fl-=10*np.log10(xtc.smooth(Z.mus(xtc.EYE),1/6)); mm=mids(r); r0=Z.db(sum(Z.mus(b) for b in B)/2,1/3)-Z.db(Z.mus(Z.T),1/3); y=fl+(mids(r0)-mm)
        print(f"{m['label']:22s} ouvido face aos medios (>=85)",np.round(np.interp(fr[4:],f,r-mm),1).tolist(),'| filtro face aos medios, contra Original (45-80)',np.round(np.interp(fr[:5],f,y),1).tolist(),'| medios absolutos',round(float(mm+20*np.log10(m['gain'])),1))
if __name__=='__main__': comp('XTC_BMW2_grave.json')
