"""Builds XTC_posicoes.flac: head in the middle, 2 cm left, 2 cm right, and in the middle again, both ears each time.
Run from the repository folder. Prints the starts of the sweep groups, for POSITIONS in xtc.py."""
import sys, glob, os
sys.path.insert(0, os.getcwd())
import numpy as np, soundfile as sf
from scipy.signal import resample_poly
import xtc
from piper import PiperVoice, SynthesisConfig
FS = 48000; V = PiperVoice.load(glob.glob(sys.argv[1] + '/*.onnx')[0])
def say(t):
    c = list(V.synthesize(t, SynthesisConfig(length_scale=1.1))); g = np.zeros(int(.3 * c[0].sample_rate))
    y = resample_poly(np.concatenate([np.r_[k.audio_float_array, g] for k in c]), FS, c[0].sample_rate); return np.repeat((y / np.abs(y).max() * .3)[:, None], 2, 1)
def beep(d=.15, f=880):
    t = np.arange(int(d * FS)) / FS; return np.repeat((.12 * np.sin(2 * np.pi * f * t) * np.hanning(len(t)) ** .3)[:, None], 2, 1)
out, pos, S = [], 0, []
def add(x):
    global pos; out.append(x); pos += len(x)
def quiet(s): add(np.zeros((int(s * FS), 2)))
xtc.timing('short'); sw = xtc.sweep_file()
def step(text, total):
    v = say(text); add(v); quiet(total - len(v) / FS - 1.5)
    for _ in range(3): b = beep(); add(b); quiet(.5 - len(b) / FS)
    S.append(pos); add(sw)
step('Teste de nível. Microfone na orelha esquerda.', 9)
add(say('Se o nível está mal, acerta o ganho e começa a faixa do início. Se está bem, não mexas em mais nada.')); quiet(2)
step('Cabeça ao centro. Microfone na orelha esquerda.', 12); step('Cabeça quieta. Orelha direita.', 11)
step('Cabeça dois centímetros para a esquerda. Orelha esquerda.', 19); step('Cabeça quieta. Orelha direita.', 11)
step('Cabeça dois centímetros para a direita do centro. Orelha esquerda.', 19); step('Cabeça quieta. Orelha direita.', 11)
step('Cabeça outra vez ao centro. Orelha esquerda.', 19); step('Cabeça quieta. Orelha direita.', 11)
add(say('Acabou. Podes parar a gravação.')); quiet(.5)
x = np.vstack(out); sf.write('XTC_posicoes.flac', x, FS, subtype='PCM_16')
print('%.1f s, peak %.2f' % (len(x) / FS, np.abs(x).max())); print('POSITIONS=' + str(S).replace(' ', ''))
