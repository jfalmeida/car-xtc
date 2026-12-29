#!/usr/bin/env python3
"""Falta-nos alguma coisa nos filtros do Dirac? Poe no D1, um de cada vez, os sete filtros verdadeiros do ODR (FIR, 30 IIR, ganho e atraso), mede a saida 1
e compara com o que calculamos a partir dos coeficientes. SO memoria temporaria: nada fica gravado. Amplificadores desligados.
  dirac_real.py [N]     N = numero do aparelho na lista do medir.py. Cabos direitos, preset 1, Dirac ligado. Fecha antes o dsp_lab.py, o plugin e o Dirac Live."""
import json, os, struct, sys, time
import numpy as np
import testar as T, medir as M, xtc4 as X
FS, FIR, IIR, F, NF = X.FS, X.FIR, X.IIR, X.F, X.NF
A = X.at(0); GAIN, DELAY = A - 40, A - 37
def allowed(f):
    """Reads, and command 13 with A0 (playing memory, not the flash) inside the filter of D1, its gain and its delay."""
    c = f[1]
    if c in (0x05, 0x14, 0x38, 0x39, 0x3D): return True
    if c != 0x13 or f[2] != 0xA0 or (f[0] - 5) % 4: return False
    a = f[3] << 8 | f[4]; n = (f[0] - 5) // 4
    return n > 0 and (A <= a and a + n <= A + FIR + IIR or n == 1 and a in (GAIN, DELAY))
T.allowed = allowed
K = (F > 25) & (F < 18000); WT = 1 / F[K]
def miss(a, b): return 10 * np.log10((np.abs(a - b)[K] ** 2 * WT).sum() / (np.abs(b)[K] ** 2 * WT).sum() + 1e-12)
def calc(v, g, t): a, b = M.resp(v[:FIR], v[FIR:]); return (a + b) * 10 ** (g / 20) * np.exp(-2j * np.pi * F / FS * t)
def side():
    """left over right. Each sweeps alone, in one recording: the right does not leak into the left, and gives the time"""
    H, y = X.take(); return H[:, 0, 0] * np.conj(H[:, 1, 1]) / np.maximum(np.abs(H[:, 1, 1]) ** 2, 1e-12), y
def main():
    if input("Amplificadores desligados do DSP? Escreve sim: ").strip().lower() != "sim": sys.exit("Nada feito.")
    j = json.load(open(os.path.join(T.HERE, "..", "backup", "dirac_filters_2026-12-29.json")))["odr_export_2026-12-28_0225"]; save = {}; e = []
    with X.Dsp() as d:
        d.check()
        if d.dirac == 1: raise T.Stop("O Dirac esta desligado: os FIR nao tocam. Liga-o na app (pagina Dirac) e repete.")
        v0 = np.frombuffer(d.kept(A, FIR + IIR), "<f4"); g0, t0 = d.kept(GAIN, 1), d.kept(DELAY, 1); h0 = calc(v0, struct.unpack("<f", g0)[0], struct.unpack("<i", t0)[0])
        if np.abs(20 * np.log10(np.abs(h0[(F > 30) & (F < 10000)]) + 1e-9)).max() > .3: raise T.Stop("O D1 nao esta neutro. Nao escrevi nada.")
        print("Original"); r0, save["y0"] = side()
        try:
            for i, c in enumerate(j):
                v = np.frombuffer(bytes.fromhex(c["filter"]), "<f4"); g, t = c["gain_db"], c["delay_samples"]
                d.filt(0, v[FIR:], FIR); d.filt(0, v[:FIR]); d.word(GAIN, struct.pack("<f", g)); d.word(DELAY, struct.pack("<i", t)); time.sleep(.4)
                print("Filtro ODR D%d: %d IIR em uso, ganho %.1f dB, atraso %d amostras" % (i + 1, np.any(v[FIR:].reshape(30, 5)[:, :3], 1).sum(), g, t)); r, save["y%d" % (i + 1)] = side(); G = r / r0 * h0; P = calc(v, g, t); k = X.delay(G, P); e.append(miss(G, P))
                q = (30, 60, 120, 500, 2000, 8000, 15000); print("  dB em %s Hz\n    medido    %s\n    calculado %s\n    diferenca total %.0f dB, no tempo %.2f amostras" % ("/".join(map(str, q)), M.at(G, q), M.at(P, q), e[-1], k), flush=True)
        finally:
            try: d.filt(0, v0[FIR:], FIR); d.filt(0, v0[:FIR]); d.word(GAIN, g0); d.word(DELAY, t0); print("Reposto.")
            except T.Stop as x: print("NAO CONSEGUI REPOR (%s). Desliga e liga a corrente do DSP." % x)
        time.sleep(.4); r, save["yf"] = side(); print("  contra o original: %.0f dB" % miss(r, r0)); M.save("dirac_real", **save)
        print("\nRESUMO: " + ("NAO NOS ESCAPA NADA: os %d filtros do Dirac soam como calculamos" % len(e) if max(e) < -25 else "HA DIFERENCAS nos filtros %s" % ["D%d" % (i + 1) for i, x in enumerate(e) if x >= -25])); print("No fim, desliga e liga a corrente do DSP.")
if __name__ == "__main__":
    if len(sys.argv) > 1: M.DEV = int(sys.argv[1])
    try: main()
    except T.Stop as e: sys.exit("\nPAROU: %s" % e)
