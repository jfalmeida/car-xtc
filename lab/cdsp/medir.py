#!/usr/bin/env python3
"""Mede o C-DSP com a interface de audio: saidas L/R da interface nas entradas 1/2 do DSP, saidas 1/2 do DSP nas entradas L/R da interface.
Amplificadores desligados. Monitorizacao direta da interface desligada (senao faz realimentacao).
  medir.py lista           os aparelhos de audio
  medir.py filtro          so le do DSP: os filtros Dirac do preset ativo estao neutros?
  medir.py mem             so le do DSP: tudo o que esta a tocar e tudo o que esta guardado no preset ativo
  medir.py ref  [N]        so mede: nivel, resposta e passagem entre canais. N = numero do aparelho na lista
  medir.py fir  [N]        poe filtros nossos no D1 (SO memoria temporaria), mede o que muda e repoe
Fecha antes o dsp_lab.py, o plugin e o Dirac Live. Resultados em gravacoes/medir_*.npz"""
import os, sys, struct, time
import numpy as np
import testar as T
FS = 48000; HERE = T.HERE
CH = 0; START = T.BASE + T.STEP * CH + 43; FIR, IIR = 640, 150
def allowed(f):
    """Reads, and command 13 with A0 (playing memory, not the flash) inside the filter of D1."""
    c = f[1]
    if c in (0x05, 0x14, 0x38, 0x39, 0x3D): return True
    if c != 0x13 or f[2] != 0xA0 or (f[0] - 5) % 4: return False
    a = f[3] << 8 | f[4]; return START <= a and a + (f[0] - 5) // 4 <= START + FIR + IIR
T.allowed = allowed
class Dsp(T.Dsp):
    def check(self):
        p = self.reg(0xFFD8)
        if p: raise T.Stop("O preset ativo e o %d. Escolhe o 1." % (p + 1))
        x = self.ask([0x39, CH]); got = struct.unpack(">4H", x[2:10])
        if got != (FIR, START, 30, START + FIR): raise T.Stop("Filtro do D1 noutro sitio: %s" % (got,))
        x = self.ask([0x38, 0, 0]); base = x[4] << 16 | x[5] << 8 | x[6]
        for a in (714, 721, 818, 825):   # gain and delay of outputs 1 and 2: playing against kept
            q = base + 4 * a; v = self.ask([0x14, a >> 8, a & 255, 1])[4:8]; k = self.ask([0x3D, q >> 16, q >> 8 & 255, q & 255, 4])[5:9]
            if v != k: raise T.Stop("O DSP diz preset 1 mas esta a tocar outra afinacao. Desliga e liga a corrente do DSP e repete.")
        self.dirac = self.reg(0xFFE0); print("Preset 1. Dirac: %s. Volume geral: %.1f dB. Mute: %d." % ({0: "ligado", 1: "desligado"}.get(self.dirac, self.dirac), -self.reg(0xFFDA) / 2, self.reg(0xFFDB)))
    def fir(self):
        o = b""
        for a in range(START, START + FIR, 14): n = min(14, START + FIR - a); o += self.ask([0x14, a >> 8, a & 255, n])[4:4 + 4 * n]
        return np.frombuffer(o, "<f4")
    def saved(self):
        x = self.ask([0x38, START >> 8, START & 255]); p = x[4] << 16 | x[5] << 8 | x[6]; o = b""
        for k in range(0, 4 * (FIR + IIR), 56):
            n = min(56, 4 * (FIR + IIR) - k); q = p + k; o += self.ask([0x3D, q >> 16, q >> 8 & 255, q & 255, n])[5:5 + n]
        return np.frombuffer(o, "<f4")
    def put(self, at, v):
        v = np.asarray(v, "<f4")
        if not np.isfinite(v).all() or np.abs(v).max() > 4: raise T.Stop("Valores fora do razoavel. Nao escrevi.")
        for i in range(0, len(v), 14): a = START + at + i; self.ask(bytes([0x13, 0xA0, a >> 8, a & 255]) + v[i:i + 14].tobytes())

TS, AMP, PRE, POST = 3., .25, .3, .7
def sweep():
    t = np.arange(int(TS * FS)) / FS; a, b = 15., 22000.; k = np.log(b / a); s = np.sin(2 * np.pi * a * TS / k * (np.exp(t * k / TS) - 1)); n = int(.03 * FS); m = int(.003 * FS)
    s[:n] *= .5 - .5 * np.cos(np.pi * np.arange(n) / n); s[-m:] *= .5 + .5 * np.cos(np.pi * np.arange(m) / m); return s
def pair(sd):
    """input and output of the same interface. macOS may list them as two devices with one name"""
    q = list(sd.query_devices()); inp, out = sd.default.device if DEV is None else (DEV, DEV)
    if DEV is not None:
        name = q[DEV]["name"]
        for i, d in enumerate(q):
            if d["name"] == name:
                if q[inp]["max_input_channels"] < 2 and d["max_input_channels"] >= 2: inp = i
                if q[out]["max_output_channels"] < 2 and d["max_output_channels"] >= 2: out = i
    if min(inp, out) < 0 or q[inp]["max_input_channels"] < 2 or q[out]["max_output_channels"] < 2: raise T.Stop("Esse aparelho nao tem 2 entradas e 2 saidas. Ve a lista.")
    if not pair.said: print("Entrada: %d %s | saida: %d %s" % (inp, q[inp]["name"], out, q[out]["name"])); pair.said = True
    return inp, out
pair.said = False
def play(x):
    import sounddevice as sd
    y = sd.playrec(x.astype("f4"), FS, channels=2, device=pair(sd), blocking=True, dtype="float32"); return np.asarray(y, float)
DEV = None
def take(l, r):
    s = np.r_[np.zeros(int(PRE * FS)), AMP * sweep(), np.zeros(int(POST * FS))]; return play(np.stack([s * l, s * r], 1))
NF = 1 << 18; F = np.fft.rfftfreq(NF, 1 / FS)
def spec(y): return np.fft.rfft(y, NF, axis=0)
def warn(y):
    pk = np.abs(y).max(0); rms = np.sqrt((y[:int(.2 * FS)] ** 2).mean(0)) + 1e-12; db = lambda v: 20 * np.log10(v + 1e-12)
    print("  pico L %.1f R %.1f dBFS, silencio L %.0f R %.0f dBFS" % (*db(pk), *db(rms)))
    if pk.max() > .97: raise T.Stop("A interface esta a saturar. Baixa o ganho de entrada e repete.")
    if (pk < 1e-5).any(): raise T.Stop("Um canal esta mudo. Se for a primeira vez: Definicoes do Sistema > Privacidade > Microfone > Terminal. Se nao, ve os cabos.")
    if (db(pk) < -50).any(): raise T.Stop("Sinal fraco de mais num canal. Ve cabos, volume do DSP e ganho da interface.")
def at(H, q): return [round(float(20 * np.log10(np.sqrt((np.abs(H[(F > z / 1.06) & (F < z * 1.06)]) ** 2).mean()) + 1e-12)), 1) for z in q]
Q = (20, 40, 100, 300, 1000, 3000, 10000, 18000)
def ref():
    with Dsp() as d: d.check()
    S = np.fft.rfft(np.r_[np.zeros(int(PRE * FS)), AMP * sweep()], NF); k = (F > 18) & (F < 20000); inv = np.where(k, np.conj(S) / np.maximum(np.abs(S) ** 2, 1e-9), 0); o = {}
    for n, l, r in (("L", 1, 0), ("R", 0, 1)):
        print("Lado", n); y = take(l, r); pk = 20 * np.log10(np.abs(y).max(0) + 1e-12); print("  pico L %.1f R %.1f dBFS" % tuple(pk))
        if np.abs(y).max() > .97: raise T.Stop("A interface esta a saturar. Baixa o ganho de entrada.")
        o[n] = y; H = spec(y) * inv[:, None]
        for i, c in enumerate("LR"):
            h = np.fft.irfft(H[:, i], NF); print("  chega a %s: dB em %s Hz: %s, atraso %.2f ms" % (c, "/".join(map(str, Q)), at(H[:, i], Q), np.abs(h).argmax() / FS * 1000))
    save("ref", **o)
def look():
    global START
    with Dsp() as d:
        p = d.reg(0xFFD8) + 1; print("Preset %d. Volume %.1f dB." % (p, -d.reg(0xFFDA) / 2))
        for c in range(8):
            START = T.BASE + T.STEP * c + 43; v = d.saved(); g = d.ask([0x14, (START - 40) >> 8, (START - 40) & 255, 1])[4:8]; t = d.ask([0x14, (START - 37) >> 8, (START - 37) & 255, 1])[4:8]
            A, B = resp(v[:FIR], v[FIR:]); h = 20 * np.log10(np.abs(A + B)[(F > 20) & (F < 20000)] + 1e-9); live = d.fir()
            print("  D%d: %s (%.1f a %.1f dB), ganho %.1f dB, atraso %d amostras, FIR a tocar %s" % (c + 1, "NEUTRO" if np.abs(h).max() < .1 else "COM FILTRO", h.min(), h.max(), struct.unpack("<f", g)[0], struct.unpack("<i", t)[0], "igual" if np.array_equal(live, v[:FIR]) else "DIFERENTE"))
def mem():
    with Dsp() as d:
        live = b""
        for a in range(0, 1976, 14): n = min(14, 1976 - a); live += d.ask([0x14, a >> 8, a & 255, n])[4:4 + 4 * n]
        x = d.ask([0x38, 0, 0]); p = x[4] << 16 | x[5] << 8 | x[6]; kept = b""
        for k in range(0, 4 * 1976, 56): n = min(56, 4 * 1976 - k); q = p + k; kept += d.ask([0x3D, q >> 16, q >> 8 & 255, q & 255, n])[5:5 + n]
        r = {"%04X" % a: d.reg(a) for a in (0xFFD8, 0xFFD9, 0xFFA9, 0xFFDA, 0xFFDB, 0xFFE0, 0xFFE5, 0xFFE7, 0xFFE9)}
        import json; json.dump({"live": live.hex(), "kept": kept.hex(), "at": p, "regs": r}, open(os.path.join(HERE, "gravacoes", "memoria.json"), "w")); print("Lido e guardado. Nao escrevi nada.", r)
def save(n, **o):
    p = os.path.join(HERE, "gravacoes", "medir_%s_%s.npz" % (n, time.strftime("%H%M%S"))); np.savez_compressed(p, **{k: np.asarray(v, "f4") for k, v in o.items()}); print("Guardado:", os.path.basename(p))
def resp(fir, iir):
    """what a stored filter does: 640 FIR taps, first tap first, and the 30 biquads that carry on from there: they hear the input 640 samples later.
    Measured on 29 December 2026, and in all the filters of Dirac the end of the FIR meets the start of the biquads"""
    z = np.exp(-2j * np.pi * F / FS); A = np.fft.rfft(np.asarray(fir, float), NF); B = np.zeros(len(F), complex)
    for b0, b1, b2, a1, a2 in np.asarray(iir, float).reshape(30, 5):
        if b0 or b1 or b2: B += (b0 + b1 * z + b2 * z * z) / (1 - a1 * z - a2 * z * z)
    return A, B * z ** FIR
K = (F > 30) & (F < 18000)
def ratio(y):
    """left over right: the right side is not touched, so it takes away the delay and the level of everything else"""
    Y = spec(y); return Y[:, 0] * np.conj(Y[:, 1]) / np.maximum(np.abs(Y[:, 1]) ** 2, 1e-12)
def miss(a, b):
    w = 1 / F[K]; return 10 * np.log10((np.abs(a - b)[K] ** 2 * w).sum() / (np.abs(b)[K] ** 2 * w).sum() + 1e-12)
def fir():
    if input("Amplificadores desligados do DSP? Escreve sim: ").strip().lower() != "sim": sys.exit("Nada feito.")
    with Dsp() as d:
        d.check()
        if d.dirac == 1: raise T.Stop("O Dirac esta desligado: os FIR nao tocam. Liga-o na app (pagina Dirac) e repete.")
        f0, s = d.fir(), d.saved(); i0 = s[FIR:]; print("FIR a tocar igual ao guardado:", bool(np.array_equal(f0, s[:FIR])), "| IIR guardados em uso:", int(np.any(i0.reshape(30, 5)[:, :3], 1).sum()))
        A0, B0 = resp(f0, i0); h0 = A0 + B0; rec = {}
        def m(n): print(n); y = take(1, 1); warn(y); rec[n] = y; return ratio(y)
        r0 = m("0 original"); r00 = m("0 original, outra vez"); print("  repetibilidade: %.0f dB" % miss(r00, r0))
        t = np.zeros(FIR); t[384] = .4; t[408] = .25; flat = np.zeros(FIR); flat[384] = .5; none = np.zeros(IIR)
        def judge(r, new, what):
            A, _ = resp(new, none); g = r / r0 * h0; c = {"nada mudou": h0, "FIR novo + IIR antigos": A + B0, "so o FIR novo": A}; e = {k: miss(g, v) for k, v in c.items()}; b = min(e, key=e.get)
            print("  %s -> %s  (%s)" % (what, b.upper() if e[b] < -15 else "NAO BATE CERTO COM NADA", ", ".join("%s %.0f dB" % x for x in e.items()))); return b if e[b] < -15 else None
        out = []
        try:
            d.put(0, t); print("FIR de teste escrito:", "lido igual" if np.array_equal(d.fir(), t.astype("f4")) else "LIDO DIFERENTE"); time.sleep(.3)
            out.append(judge(m("1 FIR com pente"), t, "FIR com pente"))
            d.put(FIR, none); time.sleep(.3); out.append(judge(m("2 IIR a zero em A0"), t, "IIR a zero"))
            d.put(0, flat); time.sleep(.3); out.append(judge(m("3 so atraso, -6 dB"), flat, "so atraso, -6 dB"))
        finally:
            d.put(FIR, i0); d.put(0, f0); time.sleep(.3)
        r4 = m("4 reposto"); print("  reposto, contra o original: %.0f dB" % miss(r4, r0))
        save("fir", f0=f0, i0=i0, **{"m" + k[0] + ("b" if "vez" in k else ""): v for k, v in rec.items()})
        print("\nRESUMO: " + ("o som MUDA com o nosso FIR" if out[0] in ("FIR novo + IIR antigos", "so o FIR novo") else "o som NAO muda" if out[0] == "nada mudou" else "o som muda, mas NAO como previsto") + "; " + ("os IIR DESLIGAM-SE em A0" if out[1] == "so o FIR novo" else "os IIR NAO se desligam em A0" if out[1] else "IIR: sem conclusao") + "; " + ("so atraso bate certo" if out[2] == "so o FIR novo" else "so atraso NAO bate certo"))
        print("No fim, desliga e liga a corrente do DSP para ter a certeza de que fica o original.")
if __name__ == "__main__":
    a = sys.argv[1:] or [""]
    if len(a) > 1: DEV = int(a[1])
    try:
        if a[0] == "lista": import sounddevice as sd; print(sd.query_devices())
        elif a[0] == "filtro": look()
        elif a[0] == "mem": mem()
        elif a[0] == "ref": ref()
        elif a[0] == "fir": fir()
        else: print(__doc__)
    except T.Stop as e: sys.exit("\nPAROU: %s" % e)
