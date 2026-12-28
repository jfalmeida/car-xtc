#!/usr/bin/env python3
"""Three questions for the car, in many made-up cars, all cores:
  1 how many head positions to record, how far apart, and up to which frequency to cross the sides
  2 the crossover between a woofer with its own correction and a mid with the crosstalk filter
  3 virtual centre for two seats with all-pass filters
  python3 sim_noite.py [cars=80] [processes=8]     results in noite/, one file per car; run again to go on; the table is noite/resumo.txt
Runs at 12 kHz: the filters work below 3.6 kHz, so 160 taps here are the 640 of the DSP."""
import os
for v in ('VECLIB_MAXIMUM_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'): os.environ[v] = '1'
import sys, json, time, itertools, glob, traceback
from multiprocessing import get_context
import numpy as np
from scipy.linalg import toeplitz, cho_factor, cho_solve
from scipy.optimize import differential_evolution
FS, N, c = 12000, 4096, 343.
f = np.fft.rfftfreq(N, 1 / FS); TAPS = 160; D = 64; GMAX = 6.
BANDS = ((300, 700), (700, 1500), (1500, 3000))
_n = np.array(list(itertools.product(range(-3, 4), repeat=3))); _p = np.array(list(itertools.product((0, 1), repeat=3)))
_n, _p = np.repeat(_n, 8, 0), np.tile(_p, (343, 1)); _k = (np.abs(_n - _p) + np.abs(_n)).sum(1); _ok = _k <= 6; _n, _p, _k = _n[_ok], _p[_ok], _k[_ok]
SOFT = 1 / np.sqrt(1 + (f / 6000) ** 2)

def ear_paths(im, ear, side, g, k):
    v = im - ear; d = np.linalg.norm(v, axis=1); sh = np.maximum(0, -side * v[:, 0] / d); tau = (d + .0875 * sh * (np.pi / 2 - .4)) / c; fc = 1500 / (sh + 1e-3)
    o = np.zeros(len(f), complex)
    for a in range(0, len(d), 128):
        s = slice(a, a + 128)
        o += (np.exp(-2j * np.pi * f[:, None] * tau[s]) * (g[s] / d[s]) * SOFT[:, None] ** k[s] / np.sqrt(1 + (f[:, None] / fc[s]) ** 2)).sum(1)
    return o
class Car:
    def __init__(self, seed):
        r = self.r = np.random.default_rng(seed)
        self.dim = np.array([1.42, 2.2, 1.1]) * r.uniform(.93, 1.07, 3); self.R = r.uniform(.52, .7); W = self.dim[0]
        self.head = np.array([.27 * W, 1.35, .85]) + r.uniform(-.03, .03, 3); self.pas = self.head * [-1, 1, 1] + [W, 0, 0]
        x, y, z = r.uniform(.09, .18), r.uniform(.4, .55), r.uniform(.55, .68)
        self.mid = [np.array([x, y, z]), np.array([W - x, y, z])]
        x, y, z = r.uniform(.05, .09), r.uniform(.6, .8), r.uniform(.2, .35)
        self.wf = [np.array([x, y, z]), np.array([W - x, y, z])]
        self.vs = [self.head + .8 * np.array([q * .5, -.866, 0]) for q in (-1, 1)]
    def H(self, spk, head):
        o = np.zeros((len(f), 2, 2), complex)
        for s in range(2):
            im = (1 - 2 * _p) * spk[s] + 2 * _n * self.dim
            for e, sd in ((0, -1), (1, 1)): o[:, e, s] = ear_paths(im, head + [sd * .075, 0, 0], sd, self.R ** _k, _k)
        return o
    def T(self, head):
        z = np.zeros(1, int); return np.stack([np.stack([ear_paths(v[None], head + [sd * .075, 0, 0], sd, np.ones(1), z) for v in self.vs], -1) for sd in (-1, 1)], 1)
def align(H, T, lo=300, hi=3000):
    k = (f > lo) & (f < hi); t = np.arange(-.005, .005, 1e-5); E = np.exp(2j * np.pi * f[k][:, None] * t); o = []
    for s in range(2):
        q = t[np.abs((np.conj(H[k, :, s]) * T[k, :, s]).sum(1) @ E).argmax()]
        a = np.sqrt((abs(T[k, :, s]) ** 2).sum() / (abs(H[k, :, s]) ** 2).sum()); x = (np.conj(H[k, :, s]) * T[k, :, s] * np.exp(2j * np.pi * f[k] * q)[:, None]).sum().real
        o.append(a * np.sign(x) * np.exp(-2j * np.pi * f * q))
    return np.stack(o, -1)[:, None, :]
def weight(lo, hi):
    l = np.log2(np.maximum(f, 1)); return np.clip((l - np.log2(lo)) / .3, 0, 1) * np.clip((np.log2(hi) - l) / .3, 0, 1)
def tm(a, L): return toeplitz(a[:L], np.r_[a[0], a[-1:-L:-1]])
def design(Hs, Ts, w, cross=True, fcross=None, L=TAPS, d=D, gmax=GMAX, band=(300, 3000)):
    z = np.exp(-2j * np.pi * f * d / FS); A = B = 0
    for H, T in zip(Hs, Ts): h = np.conj(np.swapaxes(H, 1, 2)); A = A + h @ H * np.maximum(w, .02)[:, None, None]; B = B + h @ ((T - H) * (w * z)[:, None, None])
    a, b = np.fft.irfft(A / len(Hs), N, axis=0), np.fft.irfft(B / len(Hs), N, axis=0)
    M = np.block([[tm(a[:, i, j], L) for j in range(2)] for i in range(2)]); tr = np.trace(M) / (2 * L)
    pen = np.eye(L) if not fcross else np.eye(L) + tm(np.fft.irfft(300. * np.clip((np.log2(np.maximum(f, 1)) - np.log2(fcross)) / .25, 0, 1), N), L)
    k = (f > band[0]) & (f < band[1])
    def go(beta):
        x = np.zeros((L, 2, 2))
        for s in range(2):
            o = 1 - s; ix = np.r_[s * L:(s + 1) * L] if not cross else np.arange(2 * L)
            R = np.zeros((2 * L, 2 * L)); R[s * L:(s + 1) * L, s * L:(s + 1) * L] = np.eye(L); R[o * L:(o + 1) * L, o * L:(o + 1) * L] = pen
            y = np.zeros(2 * L); y[ix] = cho_solve(cho_factor((M + beta * tr * R)[np.ix_(ix, ix)]), np.r_[b[:L, 0, s], b[:L, 1, s]][ix]); x[:, 0, s], x[:, 1, s] = y[:L], y[L:]
        C = np.eye(2) * z[:, None, None] + np.fft.rfft(x, N, axis=0); return C, 20 * np.log10(np.linalg.norm(C[k], 2, axis=(1, 2)).max())
    lo, hi = -2., 2.
    C, g = go(10 ** lo)
    if g > gmax:
        for _ in range(9):
            m = (lo + hi) / 2; C, g = go(10 ** m)
            if g > gmax: lo = m
            else: hi = m
        C, g = go(10 ** hi)
    return C * np.conj(z)[:, None, None]
def score(H, C, T):
    G = H @ C; e = [(abs(G[k] - T[k]) ** 2).sum() / (abs(T[k]) ** 2).sum() for a, b in BANDS for k in [(f > a) & (f < b)]]
    return e + [ripple(G, T, 300, 3000)[0]]
def ripple(G, T, lo, hi):
    o, dip = [], []
    for e in range(2):
        x = [10 * np.log10((abs(G[k, e].sum(-1)) ** 2).sum() / (abs(T[k, e].sum(-1)) ** 2).sum()) for q in lo * 2 ** np.arange(0, np.log2(hi / lo) + .01, 1 / 6) for k in [(f > q * 2 ** (-1 / 12)) & (f < q * 2 ** (1 / 12))]]
        o.append(np.std(x)); dip.append(np.median(x) - np.min(x))
    return float(np.mean(o)), float(max(dip))

SETS = {'1': [(0, 0)]}
for q in (1, 2, 3, 4): SETS['3 a %d cm' % q] = [(0, 0), (q, 0), (-q, 0)]
SETS['5 a 2 cm'] = [(0, 0), (2, 0), (-2, 0), (4, 0), (-4, 0)]
SETS['5 em cruz 2 cm'] = [(0, 0), (2, 0), (-2, 0), (0, 2), (0, -2)]
SETS['5 em cruz 3 cm'] = [(0, 0), (3, 0), (-3, 0), (0, 3), (0, -3)]
TEST = [(x, 0) for x in (-6, -4.5, -3, -1.5, 0, 1.5, 3, 4.5, 6)] + [(0, -4), (0, -2), (0, 2), (0, 4), (2, 2), (-2, -2), (2, -2), (-2, 2)]
def exp1(car):
    at = lambda p, j=0.: car.head + np.array([p[0], p[1], 0]) / 100 + car.r.normal(0, 1, 3) * j
    H0, T0 = car.H(car.mid, car.head), car.T(car.head); ph = align(H0, T0); w = weight(250, 3600)
    tst = [(car.H(car.mid, h) * ph, car.T(h)) for p in TEST for h in [at(p)]]
    seen = {}
    def rec(p):   # a recording: microphone 4 mm off, and the target of the place where one thinks it is
        if p not in seen: seen[p] = (car.H(car.mid, at(p, .004)) * ph, car.T(at(p)))
        return seen[p]
    out = {'alinhado': [score(H, np.tile(np.eye(2), (len(f), 1, 1)), T) for H, T in tst]}
    for n, s in SETS.items():
        d = [rec(p) for p in s]
        for fx in (None, 2000, 1400, 1000):
            C = design([a for a, _ in d], [b for _, b in d], w, fcross=fx); out['%s | cruza ate %s' % (n, fx or 3000)] = [score(H, C, T) for H, T in tst]
        if n in ('1', '3 a 3 cm', '5 em cruz 3 cm'): C = design([a for a, _ in d], [b for _, b in d], w, cross=False); out['sem cruzar, %s' % n] = [score(H, C, T) for H, T in tst]
    return out
def lr(fc, order):
    s = 1j * np.maximum(f, 1e-3) / fc; b = {2: s + 1, 4: s * s + np.sqrt(2) * s + 1, 8: (s * s + .7654 * s + 1) * (s * s + 1.8478 * s + 1)}[order]; lp = 1 / b ** 2; hp = (s ** (order // 2) / b) ** 2
    return lp, hp * (-1 if order == 2 else 1)
def exp2(car):
    Hm, Hw, T = car.H(car.mid, car.head), car.H(car.wf, car.head), car.T(car.head); Hm = Hm * align(Hm, T); Hw = Hw * align(Hw, T, 90, 500); out = {}
    h2 = car.head + [.02, .01, 0]; T2 = car.T(h2); m2 = car.H(car.mid, h2) * align(car.H(car.mid, car.head), T); w2 = car.H(car.wf, h2) * align(car.H(car.wf, car.head), T, 90, 500)
    for fc in (200, 250, 315, 400):
        for od in (4, 8):
            lp, hp = (x[:, None, None] for x in lr(fc, od)); tot = T * (lp + hp)
            Cw = design([Hw * lp], [T * lp], weight(60, fc * 2.2), cross=False, L=512, d=D, band=(80, fc))
            for lo in (200, 250, 350):
                Cm = design([Hm * hp], [T * hp], weight(lo, 3600), band=(lo * 1.2, 3000))
                for ms in (0, .3, 1.):
                    q = np.exp(-2j * np.pi * f * ms / 1000)[:, None, None]; r = []
                    for a, b, t in ((Hw, Hm, T), (w2, m2, T2)):
                        G = a * lp @ Cw * q + b * hp @ Cm; r += list(ripple(G, t * (lp + hp), 130, 700))
                    out['corte %d, %d dB/oit | XTC desde %d | woofer %.1f ms fora' % (fc, od * 6, lo, ms)] = r
    return out
def exp3(car):
    g = f[(f > 180) & (f < 2000)][::4]; k = np.isin(f, g); w = 1 / g; out = {}
    def heads(h): return [car.H(car.mid, h + np.array(o) / 100)[k] for o in ((0, 0, 0), (2, 0, 0), (-2, 0, 0), (0, 3, 0), (0, -3, 0))]
    P = [heads(car.head), heads(car.pas)]
    # agreement between what comes from L and from R at each ear, weighted by level: 1 in phase, -1 opposite
    X = [sum(np.conj(h[:, :, 0]) * h[:, :, 1] for h in s).sum(1) for s in P]; Y = [sum(abs(h[:, :, 0]) * abs(h[:, :, 1]) for h in s).sum(1) for s in P]
    X = [x * car.r.uniform(.999, 1.001) for x in X]
    def agree(q, i, a=180, b=2000): m = (g >= a) & (g < b); return float(((X[i] * q).real * w)[m].sum() / (Y[i] * w)[m].sum())
    def full(q): return [agree(q, i, a, b) for i in (0, 1) for a, b in ((180, 2000), (180, 600), (600, 2000))]
    out['sem nada'] = full(np.ones(len(g)))
    t = np.arange(-.004, .004, 2e-5); best = max(t, key=lambda x: agree(np.exp(-2j * np.pi * g * x), 0)); out['so atraso, para o condutor'] = full(np.exp(-2j * np.pi * g * best))
    def ap(v):
        q = np.ones(len(g), complex)
        for j in range(0, len(v), 2):
            f0, Q = 2 ** v[j], 2 ** v[j + 1]; s = 1j * g / f0; h = (s * s - s / Q + 1) / (s * s + s / Q + 1); q = q * (h if (j // 2) % 2 else np.conj(h))
        return q
    for n in (1, 2, 4, 6, 8):
        def cost(v): q = ap(v); a, b = agree(q, 0), agree(q, 1); return -(min(a, b) + .3 * max(a, b))
        r = differential_evolution(cost, [(np.log2(180), np.log2(2500)), (-1.5, 3.5)] * n, seed=1, maxiter=80 + 90 * n, popsize=12, tol=1e-5, polish=True)
        out['%d passa-tudo no total' % n] = full(ap(r.x))
    return out
def one(a):
    seed, d = a; p = os.path.join(d, 'carro%03d.json' % seed)
    if os.path.exists(p): return seed, 0.
    t = time.time()
    try:
        o = {}
        for i, e in enumerate((exp1, exp2, exp3)): o[str(i + 1)] = e(Car(seed))
        json.dump(o, open(p + '.tmp', 'w')); os.replace(p + '.tmp', p)
    except Exception: traceback.print_exc(); return seed, -1.
    return seed, time.time() - t
def table(d):
    R = [json.load(open(p)) for p in sorted(glob.glob(os.path.join(d, 'carro*.json')))]
    if not R: return
    L = ['%d carros' % len(R)]; db = lambda x: 10 * np.log10(x); T = np.array(TEST); r = np.hypot(T[:, 0], T[:, 1])
    L += ['', '1. ERRO face as colunas ideais, dB (300-700 / 700-1500 / 1500-3000 Hz) e altos e baixos da voz, dB', '%-34s %-30s %-30s %-30s' % ('', 'no sitio', 'ate 3 cm', '4 a 6 cm')]
    for n in R[0]['1']:
        a = np.array([x['1'][n] for x in R]); s = []
        for m in (r < .1, (r > .1) & (r <= 3), r > 3):
            q = a[:, m].mean((0, 1)); s.append('%6.1f %6.1f %6.1f  %4.1f' % (*db(q[:3]), q[3]))
        L.append('%-34s %-30s %-30s %-30s' % (n, *s))
    L += ['', '2. PASSAGEM woofer/medio, 130-700 Hz: altos e baixos e maior buraco, dB; no sitio e 2 cm ao lado']
    q = {n: np.mean([x['2'][n] for x in R], 0) for n in R[0]['2']}
    for n in q: L.append('%-58s %5.1f %5.1f   %5.1f %5.1f' % (n, *q[n]))
    L += ['', '3. DOIS BANCOS: acordo entre L e R (1 = em fase): condutor 180-2000 / 180-600 / 600-2000, depois passageiro; pior dos dois']
    for n in R[0]['3']:
        v = np.array([x['3'][n] for x in R]); m = v.mean(0); L.append('%-30s %5.2f %5.2f %5.2f    %5.2f %5.2f %5.2f    %5.2f' % (n, *m, np.minimum(v[:, 0], v[:, 3]).mean()))
    t = '\n'.join(L); open(os.path.join(d, 'resumo.txt'), 'w').write(t + '\n'); return t
if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 80; p = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'noite'); os.makedirs(d, exist_ok=True); t = time.time(); k = 0
    with get_context('spawn').Pool(p) as P:
        for s, dt in P.imap_unordered(one, [(i, d) for i in range(n)]):
            k += 1; e = time.time() - t; print('carro %3d %s  %d de %d, %.0f min, faltam cerca de %.0f' % (s, 'ERRO' if dt < 0 else 'feito em %.0f s' % dt, k, n, e / 60, e / k * (n - k) / 60), flush=True)
            if k % 8 == 0: table(d)
    print(table(d))
