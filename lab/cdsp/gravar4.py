#!/usr/bin/env python3
"""Grava no PRESET 1 o XTC inventado do xtc4.py: quatro filtros, Routing e Mixer. Isto FICA GRAVADO ate ao 'repor'. Amplificadores desligados.
  gravar4.py gravar [N]   copia a memoria dos quatro presets, grava, recarrega, mede, vai ao preset 2 e volta, e mede outra vez
  gravar4.py depois [N]   a seguir a desligar e ligar a corrente do DSP: ficou tudo? Mede outra vez
  gravar4.py trocas [N]   repete so as trocas de preset, com o XTC ja gravado, e mede outra vez
  gravar4.py repor [N]    volta a gravar o preset 1 como estava, a partir da copia, e confirma
N = numero do aparelho na lista do medir.py. Cabos direitos. Fecha antes o dsp_lab.py, o plugin e o Dirac Live.
Escreve como o Dirac Live: comando 13 so para a flash (40), e no fim 25 00 02 para recarregar. Nunca 11, 24, 3A, 3C, 06 ou 49."""
import glob, hashlib, json, os, struct, sys, time
import numpy as np
import testar as T, medir as M, xtc4 as X
FS, FIR, IIR, F, NF = X.FS, X.FIR, X.IIR, X.F, X.NF
BASES = (0x32007, 0x4E207, 0x67507, 0x80807); ALL = 1976 + 8 * T.STEP       # words of a preset: the tuning and the eight Dirac filters
STATE = os.path.join(T.HERE, "gravacoes", "antes_gravar4.json")
def allowed(f):
    """Reads; 13 to the flash only (40) inside our four filters or the listed routing and mixer words; 25 to load preset 1 or 2; 04 for the stamp of preset 1."""
    c = f[1]
    if c in (0x05, 0x14, 0x38, 0x39, 0x3D): return True
    if c == 0x25: return f[0] == 4 and f[2] in (0, 1) and f[3] == 2
    if c == 0x04: return f[0] == 8 and f[2:4] == b"\xff\xc8"
    if c != 0x13 or f[2] != 0x40 or (f[0] - 5) % 4: return False
    a = f[3] << 8 | f[4]; n = (f[0] - 5) // 4
    return n > 0 and (any(X.at(c) <= a and a + n <= X.at(c) + FIR + IIR for c in X.CHS) or all(x in X.WORDS for x in range(a, a + n)))
T.allowed = allowed
class Dsp(X.Dsp):
    def order(self, b, wait):
        """for the commands whose answer does not repeat the command"""
        f = T.seal(b)
        if not allowed(f): raise T.Stop("Recusado pelo programa: " + f.hex())
        while not self.q.empty(): self.q.get()
        self.s.sendall(f.ljust(64, b"\0")); end = time.time() + wait
        while True:
            try: x = self.q.get(timeout=max(.001, end - time.time()))
            except T.queue.Empty: raise T.Stop("O DSP nao respondeu ao comando %02X." % f[1])
            if x is None: raise T.Stop("A ligacao ao DSP fechou.")
            if x[0] in (0, 255): raise T.Stop("O DSP recusou o comando %02X (%02X)." % (f[1], x[0]))
            if x[:2] == b"\2\xab" if f[1] == 0x25 else x[0] == 1: return x
    def load(self, p):
        self.order([0x25, p, 2], 6)
        if self.reg(0xFFD8) != p: raise T.Stop("O DSP nao ficou no preset %d." % (p + 1))
    def stamp(self): self.order(bytes([4, 0xFF, 0xC8]) + struct.pack(">I", int.from_bytes(os.urandom(4), "big") & 0x7FFFFFFF | 1), 2)
    def preset(self, p):
        o = b""
        for i in range(0, 4 * ALL, 56): k = min(56, 4 * ALL - i); q = BASES[p] + i; o += self.ask([0x3D, q >> 16, q >> 8 & 255, q & 255, k])[5:5 + k]
        return o
    def store(self, a, b):
        """flash only, 14 words at a time"""
        for i in range(0, len(b), 56): q = a + i // 4; self.ask(bytes([0x13, 0x40, q >> 8, q & 255]) + b[i:i + 56])
    def ready(self):
        self.check(); x = self.ask([0x38, 0, 0])
        if (x[4] << 16 | x[5] << 8 | x[6]) != BASES[0]: raise T.Stop("O preset 1 nao esta no sitio esperado da flash. Nao escrevi nada.")
        if self.dirac == 1: raise T.Stop("O Dirac esta desligado: os FIR nao tocam. Liga-o na app (pagina Dirac) e repete.")
def put(img, h):
    """the image of preset 1 with our filters, routing and mixer"""
    b = bytearray(img); w = lambda a, v: b.__setitem__(slice(4 * a, 4 * a + 4), v); on, off = struct.pack("<i", 2), struct.pack("<i", 1)
    for i in range(9):
        for c in X.CHS: k = 16 + 8 * i + c; w(k, on if (i, c) in ((0, 0), (0, 3), (1, 1), (1, 4)) else off); w(k + 72, bytes(4)); w(k + 144, bytes(4))
    for c in range(8):
        for o in (0, 1): k = 392 + 12 * c + o; w(k, on if X.PATH.get(c, (9,))[0] == o else off); w(k + 96, bytes(4)); w(k + 192, bytes(4))
    for c in X.CHS: a = 4 * X.at(c); b[a:a + 4 * (FIR + IIR)] = h[:, X.PATH[c][0], X.PATH[c][1]].astype("<f4").tobytes() + bytes(4 * IIR)
    return bytes(b)
def diff(a, b): return [i for i in range(len(a) // 4) if a[4 * i:4 * i + 4] != b[4 * i:4 * i + 4]]
def write(d, new, now):
    for a in X.WORDS:
        if new[4 * a:4 * a + 4] != now[4 * a:4 * a + 4]: d.store(a, new[4 * a:4 * a + 4])
    for c in X.CHS: a = X.at(c); d.store(a, new[4 * a:4 * (a + FIR + IIR)])
    k = diff(d.preset(0), new); print("  flash do preset 1: %s" % ("como devia" if not k else "DIFERENTE em %d valores, a comecar em %s" % (len(k), k[:5]))); return not k
def outside(img, new):
    k = [i for i in diff(img, new) if i not in X.WORDS and not any(X.at(c) <= i < X.at(c) + FIR + IIR for c in X.CHS)]
    if k: raise T.Stop("A copia e o novo diferem fora dos sitios previstos. Nao escrevi nada.")
def judge(H, H0, h, img):
    """the four paths against the calculation"""
    v = np.frombuffer(img[4 * X.at(0):4 * (X.at(0) + FIR + IIR)], "<f4"); h0 = sum(M.resp(v[:FIR], v[FIR:])); D = np.fft.rfft(h, NF, axis=0)
    R = np.stack([H0[:, 0, 0] / h0, H0[:, 1, 1] / h0], 1); G = H / np.where(np.abs(R) > 1e-6, R, 1)[:, :, None]; k = np.exp(2j * np.pi * F / FS * X.SKEW); G[:, 1, 0] *= k; G[:, 0, 1] /= k; G, _ = X.line(G, D)
    e = [X.err(G[:, o, i], D[:, o, i], D[:, i, i]) for o, i in ((0, 0), (1, 0), (0, 1), (1, 1))]; print("  D1 %.0f, D4 %.0f, D5 %.0f, D2 %.0f dB de diferenca para o calculado -> %s" % (*e, "BATE CERTO" if max(e) < -30 else "NAO BATE CERTO")); return max(e) < -30
def others(d, was):
    k = [p + 1 for p in (1, 2, 3) if hashlib.sha256(d.preset(p)).hexdigest() != was[p]]; print("Presets 2, 3 e 4: %s" % ("iguais ao que eram" if not k else "MUDOU o %s" % k)); return not k
def done(sd, secs):
    """sd.wait() with a limit: the interface can stop for good"""
    end = time.time() + secs
    while sd.get_stream().active:
        if time.time() > end: print("  A interface de audio parou: %s" % (sd.get_status(),), flush=True); os._exit(3)   # leaving PortAudio by the front door can hang as well. The DSP link closes by itself
        time.sleep(.1)
def switch(d, amp, what):
    """records the outputs while the preset goes 1 -> 2 -> 1"""
    import sounddevice as sd; n = 10 * FS; x = amp * np.sin(2 * np.pi * 1000 * np.arange(n) / FS); x[:480] *= np.linspace(0, 1, 480); x[-480:] *= np.linspace(1, 0, 480)
    y = sd.playrec(np.stack([x, x], 1).astype("f4"), FS, channels=2, device=M.pair(sd), dtype="float32"); t = time.time(); time.sleep(1.5); d.load(1); print("    no preset 2 aos %.1f s" % (time.time() - t), flush=True); time.sleep(1); d.load(0); print("    de volta ao 1 aos %.1f s" % (time.time() - t), flush=True); done(sd, 15); y = np.asarray(y, float); return y, look(y, amp, what)
def look(y, amp, what):
    f = np.fft.rfftfreq(len(y), 1 / FS); Q = np.fft.rfft(y, axis=0); r = []
    for lo in (20, 3300): q = Q.copy(); q[f < lo] = 0; h = np.abs(np.fft.irfft(q, len(y), axis=0))[int(.1 * FS):-int(.1 * FS)]; m = h[:len(h) // 48 * 48].reshape(-1, 48, 2).max(1).max(1); db = 20 * np.log10(m + 1e-9); r += [db.max(), np.median(db[:1000]), db.argmax() / 1000 + .1]
    print("  %-10s maximo %.0f dBFS (antes da troca %.0f) aos %.1f s | acima de 3,3 kHz %.0f dBFS (antes %.0f) aos %.1f s" % (what, *r)); return r
def last():
    if not os.path.exists(STATE): raise T.Stop("Nao ha copia do 'gravar'. Nada feito.")
    j = json.load(open(STATE)); j["img"] = bytes.fromhex(j["preset1"]); return j
def main(what):
    if what not in ("gravar", "depois", "trocas", "repor"): sys.exit(__doc__)
    if what == "gravar" and os.path.exists(STATE) and not json.load(open(STATE)).get("reposto"): raise T.Stop("Ha um 'gravar' por repor. Corre primeiro: gravar4.py repor")
    if input("Amplificadores desligados do DSP? Escreve sim: ").strip().lower() != "sim": sys.exit("Nada feito.")
    h = X.design(); z = os.path.join(T.HERE, "gravacoes", "gravar4_original.npz")
    with Dsp() as d:
        d.ready()
        if what == "gravar":
            print("A copiar os quatro presets..."); img = [d.preset(p) for p in range(4)]; fn = os.path.join(T.HERE, "..", "backup", time.strftime("flash_4_presets_%Y-%m-%d_%H%M%S.json"))
            if d.preset(0) != img[0]: raise T.Stop("Duas leituras do preset 1 nao dao o mesmo. Nao escrevi nada.")
            json.dump({"when": time.ctime(), "layout": "per preset: 1976 tuning words, then 8 x 833 of Dirac, 4 bytes each, little-endian", "presets": {p + 1: b.hex() for p, b in enumerate(img)}}, open(fn, "w")); print("  copia em backup/" + os.path.basename(fn))
            new = put(img[0], h); outside(img[0], new); json.dump({"preset1": img[0].hex(), "sha": [hashlib.sha256(b).hexdigest() for b in img], "copia": os.path.basename(fn), "reposto": False}, open(STATE, "w"))
            print("Original"); H0, y0 = X.take(); np.savez_compressed(z, y=y0.astype("f4"), H=H0.astype("c8"))
            if X.err(H0[:, 0, 1], 0 * F, H0[:, 1, 1]) > -20: json.dump({"reposto": True}, open(STATE, "w")); raise T.Stop("Os dois lados ja se misturam no original. Ve os cabos. Nao escrevi nada.")
            print("A gravar no preset 1..."); a = write(d, new, img[0]); d.stamp(); d.load(0); time.sleep(.5)
            print("1 recarregado"); H1, y1 = X.take(); b = judge(H1, H0, h, img[0])
            print("2 trocas de preset 1 -> 2 -> 1, a gravar a saida (0 dBFS aqui e quase o maximo que o DSP da)"); s0, _ = switch(d, 0, "silencio"); s1, _ = switch(d, M.AMP, "tom 1 kHz"); time.sleep(.5)
            print("3 depois das trocas"); H2, y2 = X.take(); c = judge(H2, H0, h, img[0]); o = others(d, last()["sha"]); M.save("gravar4", y1=y1, y2=y2, silencio=s0, tom=s1)
            print("\nRESUMO: " + ("GRAVADO E CERTO" if a and b and c and o else "ALGO NAO BATE CERTO") + ". O preset 1 tem agora o XTC inventado.\nDesliga e liga a corrente do DSP e corre: gravar4.py depois")
            return
        j = last(); H0 = np.load(z)["H"].astype(complex)
        if what == "trocas":
            s0, _ = switch(d, 0, "silencio"); s1, _ = switch(d, M.AMP, "tom 1 kHz"); time.sleep(.5); H, y = X.take(); a = judge(H, H0, h, j["img"]); o = others(d, j["sha"]); M.save("gravar4_trocas", y=y, silencio=s0, tom=s1)
            print("\nRESUMO: " + ("o XTC VOLTA CERTO depois de trocar de preset" if a and o else "ALGO NAO BATE CERTO depois das trocas")); return
        if what == "depois":
            k = diff(d.preset(0), put(j["img"], h)); print("Flash do preset 1: %s" % ("como ficou gravada" if not k else "DIFERENTE em %d valores" % len(k))); H, y = X.take(); a = judge(H, H0, h, j["img"]); a = others(d, j["sha"]) and a; M.save("gravar4_depois", y=y)
            print("\nRESUMO: " + ("SOBREVIVE A FALTA DE CORRENTE" if a and not k else "NAO ficou como devia") + ". Para voltar ao que era: gravar4.py repor"); return
        now = d.preset(0); outside(j["img"], now); print("A repor o preset 1..."); a = write(d, j["img"], now); d.stamp(); d.load(0); time.sleep(.5); H, y = X.take(); G, _ = X.line(H, H0)
        e = max(X.err(G[:, i, i], H0[:, i, i]) for i in (0, 1)); x = max(X.err(H[:, 1, 0], 0 * F, H[:, 0, 0]), X.err(H[:, 0, 1], 0 * F, H[:, 1, 1])); print("  som contra o original: %.0f dB; passagem entre lados: %.0f dB" % (e, x)); o = others(d, j["sha"])
        if a: j.pop("img"); j["reposto"] = True; json.dump(j, open(STATE, "w"))
        print("\nRESUMO: " + ("PRESET 1 REPOSTO, igual ao que era" if a and o and e < -30 and x < -20 else "NAO ficou igual. A copia esta em backup/%s" % j["copia"]))
if __name__ == "__main__":
    a = sys.argv[1:] or [""]
    if len(a) > 1: M.DEV = int(a[1])
    try: main(a[0])
    except T.Stop as e: sys.exit("\nPAROU: %s%s" % (e, "\nSe ja tinha comecado a gravar, corre: gravar4.py repor" if os.path.exists(STATE) and not json.load(open(STATE)).get("reposto") else ""))
