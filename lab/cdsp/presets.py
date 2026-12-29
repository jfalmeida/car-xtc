#!/usr/bin/env python3
"""Muda mesmo o som quando se muda de preset? Amplificadores desligados. Nao grava nada: so le e envia o comando 25 (mudar de preset).
  python3 presets.py             ordem 02 00 01 00 02: a primeira nao e a 00, e a 00 aparece duas vezes, em posicoes diferentes
  python3 presets.py 1 0 2       outra ordem qualquer
Compara os atrasos e polaridades das 12 saidas que estao a tocar com os guardados em cada preset. Acaba no preset em que comecou."""
import sys, time
import testar as T
BASES = (0x32007, 0x4E207, 0x67507, 0x80807)
D8 = [T.BASE + T.STEP * 7 + 43 + i for i in range(0, 640, 40)] + [T.BASE + T.STEP * 7 + 682]   # some taps of the Dirac filter of channel 8
WORDS = [712 + 104 * o + k for o in range(12) for k in (9, 13)]
def allowed(f): return f[1] in (0x05, 0x14, 0x38, 0x3D) or (f[1] == 0x25 and f[0] == 4 and f[2] < 4 and f[3] in (0, 1, 2))
T.allowed = allowed
class Dsp(T.Dsp):
    def playing(self, words=WORDS): return [self.ask([0x14, a >> 8, a & 255, 1])[4:8] for a in words]
    def kept(self, p, words=WORDS):
        o = []
        for a in words: q = BASES[p] + 4 * a; o.append(self.ask([0x3D, q >> 16, q >> 8 & 255, q & 255, 4])[5:9])
        return o
    def change(self, p, how):
        f = T.seal([0x25, p, how])
        if not allowed(f): raise T.Stop("Recusado")
        while not self.q.empty(): self.q.get()
        t = time.time(); self.s.sendall(f.ljust(64, b"\0")); got = []
        while time.time() - t < 5:
            try: x = self.q.get(timeout=.2)
            except T.queue.Empty: continue
            if x is None: raise T.Stop("A ligacao fechou.")
            if x[0] == 1 or x[:2] == b"\2\xab": got.append("%s aos %.1f s" % ("01" if x[0] == 1 else "02 AB", time.time() - t))
            if x[:2] == b"\2\xab": break
        return ", ".join(got) or "sem resposta"
def main():
    order = [int(x) for x in sys.argv[1:]] or [2, 0, 1, 0, 2]
    if set(order) - {0, 1, 2}: sys.exit("So 0, 1 e 2.")
    if input("Amplificadores desligados do DSP? Escreve sim: ").strip().lower() != "sim": sys.exit("Nada feito.")
    with Dsp() as d:
        k = [d.kept(p) for p in range(4)]; g = [d.kept(p, D8) for p in range(4)]; start = d.reg(0xFFD8); v = d.playing()
        which = lambda v: [p + 1 for p in range(4) if v == k[p]] or "nenhum"
        print("Ativo: preset %d. A tocar: %s" % (start + 1, which(v))); same = [(a + 1, b + 1) for a in range(4) for b in range(a) if k[a] == k[b]]
        if same: print("Presets que nao se distinguem:", same)
        print("Filtro Dirac do D8 a tocar: preset", [p + 1 for p in range(4) if d.playing(D8) == g[p]] or "nenhum", "| guardados iguais entre si:", [(a + 1, b + 1) for a in range(4) for b in range(a) if g[a] == g[b]])
        if v != k[start]: raise T.Stop("Ja comeca trocado. Desliga e liga a corrente do DSP e repete.")
        o = [p for p in (3, 1, 2, 0) if p != start and k[p] != k[start]]
        if not o: raise T.Stop("Os quatro presets sao iguais: nao ha como distinguir.")
        o = next((p for p in o if g[p] != g[start]), o[0]); res = []; dirac = []
        try:
            for n, how in enumerate(order):
                good = right = 0; print("%d.a: variante %02X" % (n + 1, how))
                for p in (o, start):
                    a = d.change(p, how); time.sleep(1.5); r, v = d.reg(0xFFD8), d.playing(); ok = v == k[p]; q = d.playing(D8) == g[p]; right += q; good += ok and r == p
                    print("  25 %02X %02X -> resposta: %s | diz preset %d | toca %s | %s" % (p, how, a, r + 1, which(v), "BEM" if ok and r == p else "ERRADO") + (" | Dirac " + ("BEM" if q else "ERRADO") if g[o] != g[start] else ""))
                res.append((n + 1, how, good)); dirac.append((n + 1, how, right))
                if d.playing() != k[start]: d.change(start, 2); time.sleep(1.5)
                if d.playing() != k[start]: raise T.Stop("Nao consegui voltar ao preset inicial. Desliga e liga a corrente do DSP.")
        finally: pass
        print("\nRESUMO (posicao, variante, vezes em que o som mudou como devia)")
        for (n, how, good), (_, _, right) in zip(res, dirac): print("  %d.a  %02X  %d de 2" % (n, how, good) + ("   filtro do Dirac %d de 2" % right if g[o] != g[start] else ""))
if __name__ == "__main__":
    try: main()
    except T.Stop as e: sys.exit("\nPAROU: %s" % e)
