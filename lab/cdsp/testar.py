#!/usr/bin/env python3
"""Teste de escrita de um filtro no C-DSP, SO na memoria temporaria. Amplificadores desligados.
  python3 testar.py          le o canal D7, reenvia o mesmo filtro, poe um FIR nosso (-6 dB) e confirma
  python3 testar.py ler      so le, tres vezes, e guarda em gravacoes/leitura.json
  python3 testar.py depois   a seguir a desligar e ligar a corrente do DSP: ve se voltou ao original
  python3 testar.py repor    volta a por o filtro original na memoria temporaria, sem desligar
Nao grava nada na memoria permanente. Para ao primeiro resultado inesperado."""
import glob, json, os, queue, socket, struct, subprocess, sys, threading, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analisar import load, BASE, STEP
CH, FIR, IIR = 6, 640, 150                       # D7, o do sub: igual em todos os exports, e um export normal repoe-no
START = BASE + STEP * CH + 43
N = FIR + IIR
SAVED = os.path.join(HERE, "gravacoes", "d7_original.json")
class Stop(Exception): pass

def seal(b):
    b = bytes([len(b) + 1]) + bytes(b)
    return b + bytes([sum(b) & 255])
def allowed(f):
    """The only things that ever go to the DSP: reads, and command 13 with A0 (playing memory, not the flash) inside the FIR of D7."""
    c = f[1]
    if c in (0x05, 0x14, 0x38, 0x39, 0x3D): return True
    if c != 0x13 or f[2] != 0xA0 or (f[0] - 5) % 4: return False
    a = f[3] << 8 | f[4]
    return START <= a and a + (f[0] - 5) // 4 <= START + FIR

class Dsp:
    def __enter__(self):
        port = int(os.environ.get("TESTAR_PORTA", 0)); self.p = None
        if not port:
            port = 5334; exe = os.path.join(HERE, "build", "usbhost")
            if not os.path.exists(exe): raise Stop("Falta build/usbhost: corre antes ./dirac.sh usb open.")
            self.p = subprocess.Popen([exe], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            time.sleep(1)
            if self.p.poll() is not None: raise Stop("A porta 5334 esta ocupada. Fecha o Dirac Live, o plugin e o dsp_lab.py.")
        try:
            self.s = socket.create_connection(("127.0.0.1", port), 5); self.s.sendall(b"CDSP-USB 1\n"); l = b""
            while not l.endswith(b"\n"):
                x = self.s.recv(1)
                if not x: break
                l += x
            if l != b"OK\n": raise Stop("Nao consegui o DSP: " + l.decode("ascii", "replace").strip())
            self.s.settimeout(None)
        except (OSError, Stop) as e:
            self.__exit__(); raise Stop(str(e))
        self.q = queue.Queue(); threading.Thread(target=self.read, daemon=True).start()
        return self
    def __exit__(self, *a):
        try: self.s.shutdown(socket.SHUT_RDWR); self.s.close()
        except (AttributeError, OSError): pass
        time.sleep(.7)
        if self.p: self.p.terminate()
    def read(self):                              # always reading: the DSP can hang if nobody does
        b = b""
        while True:
            try: x = self.s.recv(4096)
            except OSError: x = b""
            if not x: return self.q.put(None)
            b += x
            while len(b) >= 64: self.q.put(b[:64]); b = b[64:]
    def ask(self, b, wait=1.5):
        f = seal(b)
        if not allowed(f): raise Stop("Recusado pelo programa: " + f.hex())
        while not self.q.empty(): self.q.get()
        self.s.sendall(f.ljust(64, b"\0")); end = time.time() + wait; c = f[1]
        while True:
            try: x = self.q.get(timeout=max(.001, end - time.time()))
            except queue.Empty: raise Stop("O DSP nao respondeu ao comando %02X. Parei." % c)
            if x is None: raise Stop("A ligacao ao DSP fechou.")
            if c == 0x13:
                if x[0] == 1: return x
                if x[0] in (0, 255): raise Stop("O DSP recusou a escrita (%02X). Parei." % x[0])
            elif x[1] == c and (c not in (5, 0x14, 0x38) or x[2:4] == f[2:4]) and (c != 0x3D or x[2:5] == f[2:5]): return x
    def reg(self, a): return self.ask([5, a >> 8, a & 255, 1])[4]
    def check(self):
        p = self.reg(0xFFD8)
        if p != 0: raise Stop("O preset ativo e o %d. Este teste so mexe no 1: escolhe-o e volta a correr." % (p + 1))
        x = self.ask([0x39, CH]); got = struct.unpack(">4H", x[2:10])
        if got != (FIR, START, 30, START + FIR): raise Stop("O DSP diz que o filtro esta noutro sitio: %s. Nao escrevi nada." % (got,))
        print("Preset 1, Dirac %s. Filtro do D7 no sitio esperado." % ("ligado" if self.reg(0xFFE0) == 0 else "com estado %d" % self.reg(0xFFE0)))
    def live(self):
        o = b""
        for a in range(START, START + FIR, 14):   # the biquads read as zeros here (28/12/2026), so only the FIR can be compared
            n = min(14, START + FIR - a); o += self.ask([0x14, a >> 8, a & 255, n])[4:4 + 4 * n]
        return o
    def flash(self):
        x = self.ask([0x38, START >> 8, START & 255]); p = x[4] << 16 | x[5] << 8 | x[6]; o = b""
        for k in range(0, 4 * N, 56):
            n = min(56, 4 * N - k); q = p + k; o += self.ask([0x3D, q >> 16, q >> 8 & 255, q & 255, n])[5:5 + n]
        return o
    def write(self, d):
        parts = [(i, min(14, FIR - i)) for i in range(0, FIR, 14)]
        for i, n in parts:
            a = START + i; self.ask(bytes([0x13, 0xA0, a >> 8, a & 255]) + d[4 * i:4 * (i + n)])

def differ(a, b):
    k = min(len(a), len(b)) // 4                  # playing: 640 values, the FIR. In the flash: all 790
    x, y = (struct.unpack("<%df" % k, q[:4 * k]) for q in (a, b))
    return sum(not abs(p - q) <= 1e-6 * max(1, abs(p)) for p, q in zip(x, y))
def tell(what, n): print("  %-58s %s" % (what, "IGUAL" if not n else "DIFERENTE em %d" % n))
def recorded():
    m = {}
    for p in sorted(glob.glob(os.path.join(HERE, "gravacoes", "20*.txt"))):
        for t, d, c, n, x in load(p):
            if d == "->" and c == 0x13 and x:
                a = x[3] << 8 | x[4]
                for i in range((n - 5) // 4): m[a + i] = x[5 + 4 * i:9 + 4 * i]
    return b"".join(m.get(START + i, b"\0" * 4) for i in range(N))
def ours():
    t = [0.0] * FIR; t[FIR - 1 - 255] = 0.5       # delay of 255 samples, like Dirac, and -6 dB. Kept from the last tap to the first
    return struct.pack("<%df" % N, *t, *[0.0] * IIR)

def main(what):
    if what not in ("", "ler", "depois", "repor"): sys.exit(__doc__)
    if input("Amplificadores desligados do DSP? Escreve sim: ").strip().lower() != "sim": sys.exit("Nada feito.")
    with Dsp() as d:
        d.check()
        if what == "ler":
            r = {"live": [d.live().hex() for _ in range(3)], "flash": d.flash().hex()}
            json.dump(r, open(os.path.join(HERE, "gravacoes", "leitura.json"), "w"))
            print("Lido e guardado. Nao escrevi nada no DSP. Diz ao Claude: feito."); return
        if what:
            if not os.path.exists(SAVED): raise Stop("Corre primeiro python3 testar.py")
            old = bytes.fromhex(json.load(open(SAVED))["filter"])
        if what == "repor":
            d.write(old); tell("a tocar, contra o original", differ(d.live(), old)); return
        a, f = d.live(), d.flash()
        if what == "depois":
            tell("a tocar, contra o original do Dirac", differ(a, old)); tell("a tocar, contra o nosso", differ(a, ours()))
            tell("permanente, contra o original do Dirac", differ(f, old))
            print("\nVOLTOU AO ORIGINAL." if not differ(a, old) and not differ(f, old) else "\nNAO voltou ao original. Nao ligues amplificadores e diz-me."); return
        rec = recorded()
        print("1. Ler"); tell("permanente, contra o que o Dirac exportou", differ(f, rec)); tell("a tocar, contra o permanente", differ(a, f))
        if differ(f, rec): raise Stop("O que esta no DSP nao e o ultimo export. Nao escrevi nada.")
        if differ(a, f): raise Stop("Nao leio a memoria a tocar como esperava. Nao escrevi nada.\n  tocar:      %s\n  permanente: %s" % (a[:64].hex(), f[:64].hex()))
        json.dump({"filter": f.hex()}, open(SAVED, "w"))
        print("2. Reenviar o mesmo filtro"); d.write(f); a = d.live(); tell("a tocar, contra o original", differ(a, f))
        if differ(a, f): raise Stop("Reenviar o mesmo deu outra coisa. Desliga a corrente do DSP e diz-me.")
        print("3. Por o nosso FIR (-6 dB). Os 30 IIR ficam como estao"); d.write(ours()); time.sleep(1); a, g = d.live(), d.flash()
        tell("a tocar, contra o nosso", differ(a, ours())); tell("permanente, contra o original (nao pode mudar)", differ(g, f))
        ok = not differ(a, ours()) and not differ(g, f)
        print("\n" + ("O DSP ACEITOU o nosso FIR, e a memoria permanente nao mudou." if ok else "Resultado inesperado. Copia-me isto."))
        print("\nAgora: desliga a corrente do DSP, espera 10 segundos, liga, espera 15 e corre\n  python3 testar.py depois")
if __name__ == "__main__":
    try: main(" ".join(sys.argv[1:]))
    except Stop as e: sys.exit("\nPAROU: %s" % e)
