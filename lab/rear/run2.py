"""What can go wrong: wrong time between front and rear, warm cabin, head far off, the other seat; and how loud before the BMRs run out of travel"""
import sys; sys.argv=['x']; 
from design import *
hs=heads(20,4,10,100); r=np.random.default_rng(1)
for rear in ('panels','shelf'):
    print('==',rear); mh=[{}]+heads(25,3,2,0); Ms=[fdw(car(rear,**h)) for h in mh]; q=goal(Ms[0][:,:,:2])
    F=solve(Ms,mh,q,(55,3000)); R=solve(Ms,mh,q,(55,3000),(90,700))
    def go(n,C,hs=hs,mod=lambda H:H,**k):
        v=[(bass(mod(car(rear,**{**h,**k})),C,q),stage(mod(car(rear,**{**h,**k})),h,C,q)) for h in hs]; print(f'{n:34s} grave rms/queda',np.round(np.mean([a[0] for a,_ in v]),1),np.round(np.mean([a[2] for a,_ in v]),1),' palco',np.round(np.mean([b for _,b in v],0)[:3],1),flush=True)
    go('frente',F); go('com tras',R)
    for ms in (.1,.3,1.,3.): 
        z=np.ones((len(f),4),complex); z[:,2:]=np.exp(-J*ms/1e3)[:,None]; go(f'com tras, relogio errado {ms} ms',R,mod=lambda H:H*z[:,None,:])
    go('frente, +12 C',F,c=350.2); go('com tras, +12 C',R,c=350.2); w=heads(60,15,10,7); go('frente, cabeca +-60 mm',F,hs=w); go('com tras, cabeca +-60 mm',R,hs=w)
    p=[dict(head=(.62+h['head'][0],h['head'][1],h['head'][2]),yaw=h['yaw']) for h in hs[:5]]
    for n,C in (('original',EYE),('frente',F),('com tras',R)):
        e=[]
        for a,b in ((70,180),(200,700)):
            k=(f>a)&(f<b); e.append(10*np.log10(np.mean([(np.abs(car(rear,**h)[k][:,:,:C.shape[1]]@C[k])**2).sum((1,2)).mean() for h in p])/np.mean([(np.abs(car(rear,**h)[k][:,:,:2])**2).sum((1,2)).mean() for h in p])))
        print('  passageiro, nivel face ao original, dB 70-180 / 200-700:',n,np.round(e,1))
    # travel: source strength A (Pa m) -> volume -> cone travel; music = both channels in phase, sine at the frequency
    print('  Hz: dB SPL no ouvido (sinal igual nos 2 canais) quando o BMR chega a 4 mm; nivel dos BMR no ouvido face ao total')
    H=np.mean([np.abs(car(rear,**h)@R).sum(2)*0+np.abs((car(rear,**h)@R).sum(2)) for h in hs[:4]],0).mean(1)
    lone=np.mean([np.abs((car(rear,**h)[:,:,2:]@R[:,2:]).sum(2)) for h in hs[:4]],0).mean(1)
    for fq in (90,100,112,125,140,160,200,300,500):
        k=(f>fq*.944)&(f<fq*1.06); src=(np.abs(R[:,2:].sum(2)).max(1)*np.abs(BMR))[k].mean(); Amax=1.2*(2*np.pi*fq)**2*37e-4*4e-3/(4*np.pi)
        print('  ',fq,round(20*np.log10(H[k].mean()*Amax/max(src,1e-9)/2**.5/2e-5)),round(20*np.log10(lone[k].mean()/H[k].mean()),1))
