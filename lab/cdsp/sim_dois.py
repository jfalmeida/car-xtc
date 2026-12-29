#!/usr/bin/env python3
"""Can Dirac stay on the two direct channels, with only the two crossed filters ours? Many made-up cars, all cores.
  python3 sim_dois.py [cars=60] [processes=8]      the table goes to dois/resumo.txt
Dirac here is a stand-in: one minimum-phase EQ per side from the average of nine places of the head, 1/3 octave, plus delay and level."""
import os
for v in ('VECLIB_MAXIMUM_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'): os.environ[v] = '1'
import sys, json, time
from multiprocessing import get_context
import numpy as np
from scipy.linalg import cho_factor, cho_solve
import sim_noite as S
f, FS, N = S.f, S.FS, S.N; L, D = 160, 96                       # 640 taps and 8 ms, at a quarter of the rate
Z = np.exp(-2j * np.pi * f * D / FS); W = S.weight(250, 3600); K = (f > 300) & (f < 3000); LF = np.log2(np.maximum(f, 1))
def smooth(p, w=1 / 3):
    o = np.empty(len(f)); cs = np.r_[0, np.cumsum(p)]
    lo = np.clip((f * 2 ** (-w / 2) / FS * N).astype(int), 0, len(f) - 1); hi = np.clip((f * 2 ** (w / 2) / FS * N).astype(int) + 1, 1, len(f)); return (cs[hi] - cs[lo]) / (hi - lo)
def minphase(db):
    a = db * np.log(10) / 20; q = np.fft.irfft(a, N); q[1:N // 2] *= 2; q[N // 2 + 1:] = 0; return np.exp(np.fft.rfft(q))
def lim(db, lo=-10, hi=6):
    g = np.interp(np.clip(f, 200, 4500), f, db); return np.clip(g, lo, hi)
def fir(X):
    """what 640 taps can do of it"""
    h = np.fft.irfft(X * Z, N)[:L]; n = np.arange(L); h[-16:] *= np.cos(np.pi / 2 * (n[-16:] - L + 16) / 16) ** 2; return np.fft.rfft(h, N) * np.conj(Z)
def crossed(Hs, Ts, P, gmax=6.):
    """P: the direct filters, given. Least squares for the two crossed ones"""
    C = np.zeros((len(f), 2, 2), complex); C[:, 0, 0], C[:, 1, 1] = P[:, 0], P[:, 1]; Q = []
    for s in (0, 1):
        o = 1 - s; a = sum((np.abs(H[:, :, o]) ** 2).sum(1) for H in Hs) / len(Hs) * np.maximum(W, .02); b = sum((np.conj(H[:, :, o]) * (T[:, :, s] - H[:, :, s] * P[:, s:s + 1])).sum(1) for H, T in zip(Hs, Ts)) / len(Hs) * W * Z
        M = S.tm(np.fft.irfft(a, N), L); Q.append((o, s, M, np.trace(M) / L, np.fft.irfft(b, N)[:L]))
    def go(be):
        for o, s, M, tr, b in Q: C[:, o, s] = np.fft.rfft(cho_solve(cho_factor(M + be * tr * np.eye(L)), b), N) * np.conj(Z)
        return 20 * np.log10(np.linalg.norm(C[K], 2, axis=(1, 2)).max())
    lo, hi = -2.5, 2.
    if go(10 ** lo) > gmax:
        for _ in range(9): m = (lo + hi) / 2; lo, hi = (m, hi) if go(10 ** m) > gmax else (lo, m)
        go(10 ** hi)
    return C
def free(Hs, Ts, P, be=.03):
    """the target may change in colour: per frequency, the level and phase of it that the crossed filter reaches best. Smoothed, both sides"""
    out = []
    for s in (0, 1):
        o = 1 - s; A = np.concatenate([np.stack([H[:, :, o], -T[:, :, s]], -1) for H, T in zip(Hs, Ts)], 1); y = np.concatenate([-H[:, :, s] * P[:, s:s + 1] for H in Hs], 1); h = np.conj(np.swapaxes(A, 1, 2)); q = h @ A
        q = q + np.array([[be, 0], [0, 1e-3]]) * np.trace(q, axis1=1, axis2=2).real[:, None, None]; x = np.linalg.solve(q, (h @ y[:, :, None]))[:, :, 0]; out.append(fir(x[:, 1] * np.clip(W, .0, 1) + (1 - np.clip(W, 0, 1))))
    return [T * np.stack(out, -1)[:, None, :] for T in Ts]
def score(H, C, T):
    G = H @ C; e = []; im = []
    for a, b in S.BANDS:
        k = (f > a) & (f < b); e.append((abs(G[k] - T[k]) ** 2).sum() / (abs(T[k]) ** 2).sum())
        x = np.abs((G[k] * np.conj(T[k])).sum(1)) ** 2 / (np.abs(G[k]) ** 2).sum(1) / (np.abs(T[k]) ** 2).sum(1); im.append(float((1 - x).mean()))
    return e + im + [S.ripple(G, T, 300, 3000)[0]]
TEST = [(0, 0), (1.5, 0), (-1.5, 0), (3, 0), (-3, 0), (4.5, 0), (-4.5, 0)]
def one(a):
    seed, d = a; p = os.path.join(d, 'carro%03d.json' % seed)
    if os.path.exists(p): return seed, 0.
    t = time.time(); car = S.Car(seed); at = lambda q, j=0.: car.head + np.array([q[0], q[1], 0]) / 100 + car.r.normal(0, 1, 3) * j
    avg = [at(q) for q in ((0, 0), (3, 0), (-3, 0), (6, 0), (-6, 0), (0, 4), (0, -4), (4, 4), (-4, 4))]; Ha = [car.H(car.mid, h) for h in avg]; Ta = [car.T(h) for h in avg]
    pw = lambda X, s: smooth(sum((np.abs(x[:, :, s]) ** 2).sum(1) for x in X)); m = lambda x: x - x[K].mean(); db = lambda x: 10 * np.log10(x + 1e-12)
    E = np.stack([fir(minphase(lim(m(db(pw(Ta, s))) - m(db(pw(Ha, s)))))) for s in (0, 1)], -1)
    P1 = np.ones((len(f), 2)); I = np.tile(np.eye(2), (len(f), 1, 1)).astype(complex); T0 = car.T(car.head); H0 = car.H(car.mid, car.head)
    pa, pd = S.align(H0, T0), S.align(H0 * E[:, None, :], T0); rec = [(car.H(car.mid, at(q, .004)), car.T(at(q))) for q in ((0, 0), (2, 0), (-2, 0))]; Ts = [x for _, x in rec]
    raw, dir_ = [x * pa for x, _ in rec], [x * pd for x, _ in rec]; tst = [(car.H(car.mid, h), car.T(h)) for q in TEST for h in [at(q)]]
    def eq(Hs, C):   # one EQ, the same on both speakers, so that a centred voice has the level of the target
        g = [smooth(sum((np.abs(Y.sum(-1)) ** 2).sum(1) for Y in V)) for V in ([H @ C for H in Hs], Ts)]
        return C * fir(minphase(lim(db(g[1]) - db(g[0]), -8, 4)))[:, None, None]
    def from_dirac(cap):
        """the four filters, starting from Dirac: what is asked of them is a small change on top of it, and the 640 taps hold both"""
        g = cap; top = 6 + max(0, 20 * np.log10(np.abs(E[K]).max()))      # 6 dB on top of what Dirac already adds
        for _ in range(6):
            q = S.design(dir_, Ts, W, L=L, d=D, gmax=g); X = E[:, :, None] * q; C = np.stack([np.stack([fir(X[:, i, j]) for j in (0, 1)], -1) for i in (0, 1)], 1); m = 20 * np.log10(np.linalg.norm(C[K], 2, axis=(1, 2)).max())
            if m <= top + .1 or g < 1: return C
            g -= m - top
        return C
    c8 = S.design(raw, Ts, W, L=L, d=D); l = LF; w = np.clip((l - np.log2(230)) / .4, 0, 1) * np.clip((np.log2(3700) - l) / .3, 0, 1); q = np.exp(1j * np.angle(pa / pd)) * np.abs(pa / pd)
    mix = np.stack([np.stack([fir(w * q[:, 0, i] * c8[:, i, j] + (1 - w) * E[:, i] * (i == j)) for j in (0, 1)], -1) for i in (0, 1)], 1)
    c1 = crossed(dir_, Ts, E); c2 = crossed(dir_, free(dir_, Ts, E), E); o = {}
    r1 = crossed(raw, Ts, P1)
    way = {'1 so alinhado': (pa, I), '2 Dirac nos dois diretos': (pd, I * E[:, None, :]), '3 Dirac + 2 cruzados nossos': (pd, c1), '4 Dirac + 2 cruzados, cor livre': (pd, c2), '5 como o 4 + EQ comum': (pd, eq(dir_, c2)), '6 como o 3 + EQ comum': (pd, eq(dir_, c1)), '7 so alinhado + 2 cruzados': (pa, r1), '9 os quatro, a partir do Dirac': (pd, from_dirac(6.)), '10 Dirac fora, nossos dentro': (pd, mix), '8 os quatro nossos': (pa, c8)}
    for n, (ph, C) in way.items(): o[n] = [score(H * ph, C, T) for H, T in tst] + [[float(20 * np.log10(np.linalg.norm(C[K], 2, axis=(1, 2)).max())), float(np.sqrt(np.mean([(20 * np.log10(np.abs(C[(f > 4200) & (f < 5200), i, i]) / np.abs(E[(f > 4200) & (f < 5200), i]))) ** 2 for i in (0, 1)])))] + [0] * 5]
    json.dump(o, open(p + '.tmp', 'w')); os.replace(p + '.tmp', p); return seed, time.time() - t
def table(d):
    import glob
    R = [json.load(open(p)) for p in sorted(glob.glob(os.path.join(d, 'carro*.json')))]; db = lambda x: 10 * np.log10(x)
    o = ['%d carros. Erro em dB, 300-700 / 700-1500 / 1500-3000 Hz: mais negativo e melhor' % len(R), 'TUDO = contra as colunas ideais, com a cor do som. SITIO = so a diferenca entre os ouvidos (posicao), sem contar a cor. VOZ = altos e baixos, dB', '%-32s| %-49s| %-49s| %s' % ('', 'no sitio:   TUDO              SITIO          VOZ', '3 cm ao lado: TUDO            SITIO          VOZ', 'ganho')]
    for n in R[0]:
        a = np.array([x[n] for x in R]); s = []
        for ix in ([0], [3, 4]): q = a[:, ix].mean((0, 1)); s.append('%5.1f %5.1f %5.1f   %5.1f %5.1f %5.1f   %4.1f' % (*db(q[:6]), q[6]))
        o.append('%-32s| %-49s| %-49s| %4.1f' % (n, *s, a[:, 7, 0].mean()))
    t = '\n'.join(o); open(os.path.join(d, 'resumo.txt'), 'w').write(t + '\n'); return t
if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 60; p = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'dois'); os.makedirs(d, exist_ok=True); t = time.time(); k = 0
    with get_context('spawn').Pool(p) as P:
        for s, dt in P.imap_unordered(one, [(i, d) for i in range(n)]):
            k += 1; e = time.time() - t
            if k % 5 == 0 or k == n: print('%d de %d, faltam cerca de %.0f s' % (k, n, e / k * (n - k)), flush=True)
    print(table(d))
