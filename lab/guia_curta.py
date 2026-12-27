"""Builds the spoken track. Layout: list of (text, silence after) and sweep groups at whole-sample times."""
import numpy as np, soundfile as sf, glob
from scipy.signal import resample_poly
import xtc
FS=48000; D='/home/claude/voz/vits-piper-pt_PT-tugao-medium'
from piper import PiperVoice, SynthesisConfig
V=PiperVoice.load(glob.glob(D+'/*.onnx')[0])
def say(t):
    c=list(V.synthesize(t,SynthesisConfig(length_scale=1.1))); g=np.zeros(int(.3*c[0].sample_rate))
    y=np.concatenate([np.r_[k.audio_float_array,g] for k in c]); y=resample_poly(y,FS,c[0].sample_rate); y=y/np.abs(y).max()*.3
    return np.repeat(y[:,None],2,1)
def beep(f=880,d=.15): 
    t=np.arange(int(d*FS))/FS; return np.repeat((.12*np.sin(2*np.pi*f*t)*np.hanning(len(t))**.3)[:,None],2,1)
xtc.timing(True); sw=xtc.sweep_file(); out=[]; pos=0; S=[]
def add(x):
    global pos; out.append(x); pos+=len(x)
for t in ('Orelha esquerda. Dez segundos.','Orelha direita. Dez segundos.'):
    v=say(t); add(v); add(np.zeros((10*FS-len(v)-3*24000,2)))
    for _ in range(3): add(beep()); add(np.zeros((24000-len(beep()),2)))
    S.append(pos); add(sw)
add(say('Acabou.')); add(np.zeros((FS//2,2))); x=np.vstack(out); sf.write('XTC_curta.flac',x,FS,subtype='PCM_16'); print(len(x)/FS,S)
c=open('xtc.py').read(); open('xtc.py','w').write(c.replace('SHORT=[0,0]     ','SHORT='+str(S).replace(' ',''),1))
