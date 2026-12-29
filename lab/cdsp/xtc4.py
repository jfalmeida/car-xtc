#!/usr/bin/env python3
"""Um XTC inventado, de quatro filtros, dentro do C-DSP. SO memoria temporaria: nada fica gravado. Amplificadores desligados.
Cabos como no medir.py: saidas L/R da interface nas entradas 1/2 do DSP, saidas 1/2 do DSP nas entradas L/R da interface. Preset 1, Dirac ligado.
  xtc4.py [N]        N = numero do aparelho na lista do medir.py
  xtc4.py cruzado [N]   so mede, com os dois cabos de entrada da interface trocados: de quem e a amostra de diferenca entre canais?
Entrada 1 -> D1 -> saida 1 e D4 -> saida 2; entrada 2 -> D2 -> saida 2 e D5 -> saida 1. Mede os quatro caminhos, compara com o calculado,
ve se ha estalos ao escrever um filtro com som, e repoe tudo. Fecha antes o dsp_lab.py, o plugin e o Dirac Live."""
import sys, struct, time
import numpy as np
import testar as T, medir as M
FS, FIR, IIR, F, NF = M.FS, M.FIR, M.IIR, M.F, M.NF
CHS = (0, 1, 3, 4)                                         # D1 D2 D4 D5
PATH = {0: (0, 0), 1: (1, 1), 3: (1, 0), 4: (0, 1)}        # channel: (output, input)
at = lambda c: T.BASE + T.STEP * c + 43
RT = [16 + 8 * i + o for i in range(9) for o in CHS]       # routing: inputs 1 to 8 and the bass sum, to our four channels
MX = [392 + 12 * c + o for c in range(8) for o in (0, 1)]  # mixer: the eight channels to outputs 1 and 2
WORDS = [a + k for a in RT for k in (0, 72, 144)] + [a + k for a in MX for k in (0, 96, 192)]
def allowed(f):
    """Reads, and command 13 with A0 (playing memory, not the flash) inside our four filters or on the listed routing and mixer words."""
    c = f[1]
    if c in (0x05, 0x14, 0x38, 0x39, 0x3D): return True
    if c != 0x13 or f[2] != 0xA0 or (f[0] - 5) % 4: return False
    a = f[3] << 8 | f[4]; n = (f[0] - 5) // 4
    return n > 0 and (any(at(c) <= a and a + n <= at(c) + FIR + IIR for c in CHS) or all(x in WORDS for x in range(a, a + n)))
T.allowed = allowed
def onoff(a): return a < 88 or 392 <= a < 488   # the DSP reads these back as 1 whether they are on (2) or off (1): seen on 29 December 2026
def name(a):
    r = a < 392; k, n = divmod(a - (16 if r else 392), 72 if r else 96); i, o = divmod(n, 8 if r else 12)
    return "%d Routing %s %d -> D%d" % (a, ("ligado", "ganho", "polaridade")[k], i + 1, o + 1) if r else "%d Mixer %s D%d -> saida %d" % (a, ("ligado", "ganho", "polaridade")[k], i + 1, o + 1)
class Dsp(M.Dsp):
    def words(self, a, n):
        o = b""
        for i in range(0, n, 14): k = min(14, n - i); b = a + i; o += self.ask([0x14, b >> 8, b & 255, k])[4:4 + 4 * k]
        return o
    def kept(self, a, n):
        x = self.ask([0x38, 0, 0]); p = (x[4] << 16 | x[5] << 8 | x[6]) + 4 * a; o = b""
        for i in range(0, 4 * n, 56): k = min(56, 4 * n - i); q = p + i; o += self.ask([0x3D, q >> 16, q >> 8 & 255, q & 255, k])[5:5 + k]
        return o
    def word(self, a, b): self.ask(bytes([0x13, 0xA0, a >> 8, a & 255]) + b)
    def filt(self, c, v, first=0):
        v = np.asarray(v, "<f4")
        if not np.isfinite(v).all() or np.abs(v).max() > 4: raise T.Stop("Valores fora do razoavel. Nao escrevi.")
        for i in range(0, len(v), 14): a = at(c) + first + i; self.ask(bytes([0x13, 0xA0, a >> 8, a & 255]) + v[i:i + 14].tobytes())

DEL = np.exp(-2j * np.pi * F / FS * 384)
def car():
    """a made-up car, ears by speakers: each side also reaches the other ear, later and weaker"""
    p = lambda db, ms: 10 ** (db / 20) * np.exp(-2j * np.pi * F * ms / 1000)
    return np.stack([np.stack([p(0, 0), p(-5, .22)], -1), np.stack([p(-4, .28), p(0, 0)], -1)], -2)
def design(beta=.06):
    """[640 taps, output, input]: undo that car from 250 to 3000 Hz, a plain delay elsewhere"""
    A = car(); H = np.conj(np.swapaxes(A, 1, 2)); I = np.eye(2); C = H @ np.linalg.inv(A @ H + beta * I)
    x = np.log2(np.maximum(F, 1)); s = lambda e, w: np.clip((x - np.log2(e)) / w + .5, 0, 1); w = np.sin(np.pi / 2 * s(230, .5)) ** 2 * np.cos(np.pi / 2 * s(3300, .5)) ** 2
    C = w[:, None, None] * C + (1 - w)[:, None, None] * I; h = np.fft.irfft(C * DEL[:, None, None], NF, axis=0)[:FIR]
    n = np.arange(FIR); g = np.ones(FIR); g[:96] = np.sin(np.pi / 2 * n[:96] / 96) ** 2; g[-96:] = np.cos(np.pi / 2 * (n[-96:] - (FIR - 96)) / 96) ** 2; return h * g[:, None, None]
GAP = .7
SKEW = 1   # samples, USB Audio CODEC: it plays the left later than the right and records the right later than the left. Measured with crossed cables on 29 December 2026
def take():
    """both sides in one recording, so that all four paths share one clock"""
    s = M.AMP * M.sweep(); p = np.zeros(int(M.PRE * FS)); g = np.zeros(int(GAP * FS)); z = np.zeros(len(s)); y = M.play(np.stack([np.r_[p, s, g, z, g], np.r_[p, z, g, s, g]], 1))
    if np.abs(y).max() > .97: raise T.Stop("A interface esta a saturar. Baixa o ganho de entrada.")
    pk = 20 * np.log10(np.abs(y).max(0) + 1e-12); print("  pico L %.1f R %.1f dBFS" % tuple(pk))
    if (pk < -50).any(): raise T.Stop("Sinal fraco de mais num canal. Ve cabos, volume do DSP e ganho da interface.")
    S = np.fft.rfft(s, NF); inv = np.where((F > 18) & (F < 20000), np.conj(S) / np.maximum(np.abs(S) ** 2, 1e-9), 0); st = len(s) + len(g); H = np.zeros((len(F), 2, 2), complex)
    for j in (0, 1): H[:, :, j] = np.fft.rfft(y[len(p) + j * st:len(p) + (j + 1) * st], NF, axis=0) * inv[:, None]
    return H, y
B = (F > 200) & (F < 10000); WT = 1 / F[B]
def err(a, b, ref=None): r = b if ref is None else ref; return 10 * np.log10((np.abs(a - b)[B] ** 2 * WT).sum() / (np.abs(r)[B] ** 2 * WT).sum() + 1e-12)
def line(G, P):
    """one common delay for the four paths: recordings do not start at the same instant"""
    Z = np.where(B, (G * np.conj(P)).sum((1, 2)), 0) / np.maximum(F, 1); k = int(np.fft.irfft(Z, NF).argmax()); d = k if k < NF // 2 else k - NF
    for w in (1, .05): D = d + np.linspace(-w, w, 41); d = max(D, key=lambda q: (Z[B] @ np.exp(2j * np.pi * F[B] / FS * q)).real)
    return G * np.exp(2j * np.pi * F / FS * d)[:, None, None], d
def sep(E, lo, hi):
    k = (F > lo) & (F < hi); q = lambda a: 10 * np.log10((np.abs(a[k]) ** 2 / F[k]).sum()); return q(E[:, 0, 0]) - q(E[:, 1, 0]), q(E[:, 1, 1]) - q(E[:, 0, 1])
def tone(do, secs):
    """1 kHz on both sides while do() writes. Returns the recording and when the writing began and ended"""
    import sounddevice as sd; n = int(secs * FS); x = M.AMP * np.sin(2 * np.pi * 1000 * np.arange(n) / FS); x[:480] *= np.linspace(0, 1, 480); x[-480:] *= np.linspace(1, 0, 480)
    y = sd.playrec(np.stack([x, x], 1).astype("f4"), FS, channels=2, device=M.pair(sd), dtype="float32"); time.sleep(1.5); t = time.time(); do(); t = time.time() - t; sd.wait(); return np.asarray(y, float), t
def clicks(y):
    """what appears above 3 kHz, against the tone: loudest millisecond, and how it is when nobody writes"""
    q = y[int(.5 * FS):-int(.4 * FS)]; n = len(q); f = np.fft.rfftfreq(n, 1 / FS); Q = np.fft.rfft(q, axis=0); Q[f < 3300] = 0; h = np.fft.irfft(Q, n, axis=0); m = np.abs(h[:n // 48 * 48]).reshape(-1, 48, 2).max(1)
    a = np.sqrt(2 * (q[:FS // 2] ** 2).mean(0)); db = lambda v: float((20 * np.log10(v / a + 1e-12)).max()); return db(m[20:-20].max(0)), db(m[20:500].max(0))
def delay(a, b):
    q = np.where(B, a * np.conj(b), 0) / np.maximum(F, 1); k = int(np.fft.irfft(q, NF).argmax()); d = k if k < NF // 2 else k - NF
    for w in (1, .05): D = d + np.linspace(-w, w, 41); d = max(D, key=lambda v: (q[B] @ np.exp(2j * np.pi * F[B] / FS * v)).real)
    return d
def crossed():
    """no filter of ours: input 1 now ends in the right of the interface and input 2 in the left"""
    with Dsp() as d: d.check()
    H, y = take(); M.save("cruzado", y=y)
    if err(H[:, 0, 0], 0 * F, H[:, 1, 0]) > -20: raise T.Stop("Os cabos nao parecem trocados: a esquerda continua a chegar a esquerda.")
    k = delay(H[:, 1, 0], H[:, 0, 1]); print("  esq -> direita chega %.2f amostras depois de dir -> esquerda" % k)
    print("RESUMO: " + ("a diferenca e da INTERFACE" if abs(k - 2) < .3 else "a diferenca NAO e da interface: e do DSP" if abs(k) < .3 else "sem conclusao"))
def main():
    if input("Amplificadores desligados do DSP? Escreve sim: ").strip().lower() != "sim": sys.exit("Nada feito.")
    h = design(); D = np.fft.rfft(h, NF, axis=0); print("Filtro: ganho maximo %.1f dB" % (20 * np.log10(np.linalg.norm(D[(F > 20) & (F < 20000)], 2, axis=(1, 2)).max())))
    with Dsp() as d:
        d.check()
        if d.dirac == 1: raise T.Stop("O Dirac esta desligado: os FIR nao tocam. Liga-o na app (pagina Dirac) e repete.")
        old = {a: d.kept(a, 1) for a in WORDS}; now = {a: d.words(a, 1) for a in WORDS}; bad = [a for a in WORDS if now[a] != old[a] and not onoff(a)]
        for a in bad: print("  %-34s toca %s | guardado %s" % (name(a), now[a].hex(), old[a].hex()))
        if bad: raise T.Stop("O que toca nao e o que esta guardado. Nao escrevi nada. Desliga e liga a corrente do DSP e repete.")
        f0 = {}
        for c in CHS:
            v = np.frombuffer(d.kept(at(c), FIR + IIR), "<f4"); f0[c] = v; g, = struct.unpack("<f", d.kept(at(c) - 40, 1)); t, = struct.unpack("<i", d.kept(at(c) - 37, 1)); a, b = M.resp(v[:FIR], v[FIR:])
            if g or t or np.abs(20 * np.log10(np.abs(a + b)[(F > 30) & (F < 10000)] + 1e-9)).max() > .3: raise T.Stop("O canal D%d nao esta neutro. Nao escrevi nada." % (c + 1))
            if d.words(at(c), FIR) != v[:FIR].astype("<f4").tobytes(): raise T.Stop("O FIR do D%d a tocar nao e o guardado. Desliga e liga a corrente do DSP e repete." % (c + 1))
        a, b = M.resp(f0[0][:FIR], f0[0][FIR:]); h0 = a + b
        print("0 original"); H0, y0 = take()
        if err(H0[:, 0, 1], 0 * F, H0[:, 1, 1]) > -20 or err(H0[:, 1, 0], 0 * F, H0[:, 0, 0]) > -20: raise T.Stop("Os dois lados ja se misturam no original. Ve os cabos e a monitorizacao direta.")
        R = np.stack([H0[:, 0, 0] / h0, H0[:, 1, 1] / h0], 1)                    # what the interface and the rest of the DSP do to each output
        val = {}; zero = b"\0" * 4; on = struct.pack("<i", 2); off = struct.pack("<i", 1)
        for i in range(9):
            for c in CHS: k = 16 + 8 * i + c; val[k] = on if (i, c) in ((0, 0), (0, 3), (1, 1), (1, 4)) else off; val[k + 72] = val[k + 144] = zero
        for c in range(8):
            for o in (0, 1): k = 392 + 12 * c + o; val[k] = on if PATH.get(c, (9,))[0] == o else off; val[k + 96] = val[k + 192] = zero
        save = dict(y0=y0, h=h)
        try:
            for c in CHS: d.filt(c, np.zeros(IIR), FIR); d.filt(c, h[:, PATH[c][0], PATH[c][1]])
            for a in WORDS:
                if val[a] != old[a]: d.word(a, val[a])
            ok = all(onoff(a) or d.words(a, 1) == val[a] for a in WORDS) and all(d.words(at(c), FIR) == h[:, PATH[c][0], PATH[c][1]].astype("<f4").tobytes() for c in CHS)
            print("Quatro filtros, Routing e Mixer escritos: %s" % ("lidos iguais" if ok else "LIDOS DIFERENTES")); time.sleep(.3)
            print("1 XTC de quatro filtros"); H1, save["y1"] = take(); G = H1 / np.where(np.abs(R) > 1e-6, R, 1)[:, :, None]; k = np.exp(2j * np.pi * F / FS * SKEW); G[:, 1, 0] *= k; G[:, 0, 1] /= k; G, dl = line(G, D)
            print("  caminho                 dB em 300/1000/2000/5000 Hz: medido | calculado        diferenca"); good = []
            for n, c in (("esq -> esq (D1)", 0), ("esq -> dir (D4)", 3), ("dir -> esq (D5)", 4), ("dir -> dir (D2)", 1)):
                o, i = PATH[c]; e = err(G[:, o, i], D[:, o, i], D[:, i, i]); good.append(e); print("  %-20s %s | %s   %.0f dB" % (n, M.at(G[:, o, i], (300, 1000, 2000, 5000)), M.at(D[:, o, i], (300, 1000, 2000, 5000)), e))
            A = car(); print("  Separacao nos ouvidos do carro inventado, esq / dir em dB:")
            for lo, hi in ((300, 700), (700, 1500), (1500, 3000)): print("    %4d-%4d Hz: sem filtro %4.1f / %4.1f | calculado %4.1f / %4.1f | medido no DSP %4.1f / %4.1f" % (lo, hi, *sep(A, lo, hi), *sep(A @ D, lo, hi), *sep(A @ G, lo, hi)))
            flat = np.zeros((FIR, 2, 2)); flat[384] = np.eye(2)
            def put(q): [d.filt(c, q[:, PATH[c][0], PATH[c][1]]) for c in CHS]
            print("2 Escrever com um tom de 1 kHz a tocar"); r = []
            for n, q in (("os mesmos filtros outra vez", h), ("trocar o XTC por so atraso", flat), ("voltar ao XTC", h)):
                y, t = tone(lambda: put(q), 9); a, b = clicks(y); r.append(a - b); save["t%d" % len(r)] = y; print("  %-28s %.1f s a escrever; acima de 3 kHz: %.0f dB do tom a escrever, %.0f dB em repouso" % (n, t, a, b))
        finally:
            try:
                for a in WORDS:
                    if val[a] != old[a]: d.word(a, old[a])
                for c in CHS: d.filt(c, f0[c][FIR:], FIR); d.filt(c, f0[c][:FIR])
                back = all(onoff(a) or d.words(a, 1) == old[a] for a in WORDS) and all(d.words(at(c), FIR) == f0[c][:FIR].tobytes() for c in CHS); print("Reposto: %s" % ("escrito o que esta guardado" if back else "LIDO DIFERENTE: desliga e liga a corrente do DSP"))
            except T.Stop as e: print("NAO CONSEGUI REPOR (%s). Desliga e liga a corrente do DSP." % e)
        time.sleep(.3); print("3 reposto"); H2, save["y2"] = take(); G2, _ = line(H2, H0); e = [err(G2[:, i, i], H0[:, i, i]) for i in (0, 1)]; print("  contra o original: %.0f / %.0f dB" % tuple(e))
        M.save("xtc4", **save)
        print("\nRESUMO: " + ("os quatro caminhos BATEM CERTO" if max(good) < -15 else "ha caminhos que NAO batem certo") + "; original %s; " % ("reposto" if max(e) < -30 else "NAO REPOSTO") + ("estalos ao trocar de filtro com som" if max(r[1:]) > 10 else "sem estalos ao trocar"))
        print("No fim, desliga e liga a corrente do DSP.")
if __name__ == "__main__":
    a = sys.argv[1:]; x = "cruzado" in a; a = [v for v in a if v != "cruzado"]
    if a: M.DEV = int(a[0])
    try: crossed() if x else main()
    except T.Stop as e: sys.exit("\nPAROU: %s" % e)
