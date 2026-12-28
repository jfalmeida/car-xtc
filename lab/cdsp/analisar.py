#!/usr/bin/env python3
"""Reads recordings of Dirac Live exports. Only reads files: it does not talk to the DSP.
  python3 analisar.py                 the last recording
  python3 analisar.py A.txt B.txt     what each one writes, and what differs between them"""
import sys, glob, os, struct
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
BASE, STEP = 1976, 833
def where(a):
    if BASE <= a < BASE + 8 * STEP:
        c, r = divmod(a - BASE, STEP)
        return "D%d %s" % (c + 1, "biquads" if r >= 683 else "FIR" if r >= 43 else "zeros" if r >= 11 else "header+%d" % r)
    return "preset" if a < BASE else "%04X" % a
def load(p):
    out = []
    for l in open(p):
        h, _, x = l.partition(" | ")
        w = h.split()
        out.append((float(w[0]), w[1], int(w[3].rstrip(","), 16), int(w[4]), bytes.fromhex(x.strip()) if x else None))
    return out
def study(p):
    r = load(p); mem = {}; flags = Counter(); bad = 0; other = Counter(); order = []
    print("\n=== %s: %d reports" % (os.path.basename(p), len(r)))
    for t, d, c, n, x in r:
        if d != "->": continue
        if x is None or c != 0x13: other[c] += 1
        if x and (len(x) != n + 1 or sum(x[:n]) & 255 != x[n]): bad += 1
        if x and c == 0x13:
            a = x[3] << 8 | x[4]; v = x[5:n]; flags["%02X" % x[2]] += 1
            if len(v) % 4: print("  odd size:", x.hex())
            for i in range(len(v) // 4): mem[a + i] = v[4 * i:4 * i + 4]
            order.append((a, len(v) // 4))
    print("writes 13:", len(order), " flags:", dict(flags), " values:", len(mem), " words per write:", dict(Counter(k for _, k in order)))
    print("wrong checksum:", bad, " other commands sent:", {"%02X" % k: v for k, v in sorted(other.items())})
    g = Counter(where(a) for a in mem)
    for k in sorted(g): print("  %-14s %4d values" % (k, g[k]))
    for t, d, c, n, x in r:
        if d == "->" and x and c in (0x04, 0x06, 0x07, 0x12, 0x24, 0x25, 0x30, 0x3A, 0x3C, 0x3F): print("  sent:", x.hex())
    for c in range(8):
        f = [mem.get(BASE + STEP * c + 43 + i) for i in range(640)]
        if any(f):
            v = [struct.unpack("<f", q)[0] if q else 0. for q in f]; k = max(range(640), key=lambda i: abs(v[i]))
            print("  D%d FIR: %d values, largest %.4f at tap %d (time order)" % (c + 1, sum(q is not None for q in f), v[k], 639 - k))
    return mem
if __name__ == "__main__":
    a = sys.argv[1:] or sorted(glob.glob(os.path.join(HERE, "gravacoes", "*.txt")))[-1:]
    if not a: sys.exit(__doc__)
    m = [study(p) for p in a]
    if len(m) == 2:
        k = [x for x in sorted(set(m[0]) | set(m[1])) if m[0].get(x) != m[1].get(x)]
        print("\n=== different: %d of %d values" % (len(k), len(set(m[0]) | set(m[1]))))
        for w, n in sorted(Counter(where(x) for x in k).items()): print("  %-14s %4d" % (w, n))
        for x in k:
            w = where(x)
            if "FIR" not in w and "biquads" not in w:
                f = lambda q: "-" if q is None else "%s float %.5g int %d" % (q.hex(), *struct.unpack("<f", q), *struct.unpack("<i", q))
                print("  %d %s: %s  ->  %s" % (x, w, f(m[0].get(x)), f(m[1].get(x))))
