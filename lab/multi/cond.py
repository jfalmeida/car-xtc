from final import *
print('condition number and gain vs frequency, windowed centre response, 1/6-octave medians/max'); e=np.geomspace(250,6300,17); S=S0
L=['mids','mids+doors','mids+tw','mids+center','mids+rear','mids+doors+tw+center','headrest','headliner','dipole']
X=D['one'][0]; sv={c:np.linalg.svd(X[:,:,idx(c)]*S[:,None,idx(c)],compute_uv=False) for c in L}; ref=np.sqrt((np.abs(X[:,[0,1],[0,1]])**2).mean(1))
print('median over band of cond (worst bin); then dB gain needed for the weakest direction = own-side level / smallest singular value')
print(f"{'Hz':>11s}",' '.join(f'{c[:20]:>20s}' for c in L))
for a,b in zip(e,e[1:]):
    k=(fk>=a)&(fk<b); r=[]
    for c in L:
        s=sv[c][k]; o=ref[k] if c not in WILD else np.sqrt((np.abs(X[k][:,[0,1],ID[c]])**2).mean(1)); r.append(f'{np.median(s[:,0]/s[:,1]):4.1f}({(s[:,0]/s[:,1]).max():5.1f}) {20*np.log10((o/s[:,1]).max()):4.1f}dB')
    print(f'{a:5.0f}-{b:5.0f}',' '.join(f'{x:>20s}' for x in r))
# crosstalk left per third octave on moving heads
print('\nmedian improvement (dB) per band, normal movement'); Bm=np.zeros((len(f),2,2),complex); Bm[K]=X[:,:,:2]; M={'baseline':(B.baseline(Bm)[K],[0,1])}
for c in L[:6]: M[c]=mk(c,cross=3.)
print(f"{'Hz':>11s}",' '.join(f'{c[:20]:>20s}' for c in M)); old=B.BANDS; B.BANDS=tuple(zip(e,e[1:])); R={}
for c,(C,ids) in M.items():
    g=psep(T['te_normal'][:,:,:,ids]@C[None])-psep(T['te_normal'][:,:,:,:2]); R[c]=(np.median(g,(0,2)),np.percentile(g,10,(0,2)))
for i,(a,b) in enumerate(zip(e,e[1:])): print(f'{a:5.0f}-{b:5.0f}',' '.join(f'{R[c][0][i]:14.1f}/{R[c][1][i]:5.1f}' for c in M))
B.BANDS=old
