#!/usr/bin/env python3
"""Symbolise an sprof dump: flat profile + caller attribution for library frames."""
import struct, subprocess, sys, bisect, collections
out, exe = sys.argv[1], sys.argv[2]
topn = int(sys.argv[3]) if len(sys.argv) > 3 else 45
d = open(out, 'rb').read()
magic, rec, base, ns = struct.unpack_from('<4Q', d, 0)
vals = struct.unpack_from('<%dQ' % (rec * ns), d, 32)
syms = []
for l in subprocess.run(['nm', '-n', '--defined-only', exe], capture_output=True, text=True).stdout.splitlines():
    p = l.split()
    if len(p) == 3 and p[1] in 'tTwW':
        syms.append((int(p[0], 16), p[2]))
syms.sort(); addrs = [a for a, _ in syms]
# text range from the symbol table
lo, hi = addrs[0], addrs[-1] + 4096
def sym(a):
    off = a - base
    if off < lo or off >= hi: return None
    i = bisect.bisect_right(addrs, off) - 1
    return syms[i][1] if i >= 0 else None
flat = collections.Counter(); incl_lib = collections.Counter(); libcaller = collections.Counter()
for i in range(ns):
    rip = vals[i * rec]
    s = sym(rip)
    if s is None:
        c = None
        for k in range(1, rec):
            v = vals[i * rec + k]
            if v:
                c = sym(v)
                if c: break
        flat['<lib>'] += 1
        libcaller[c or '?'] += 1
    else:
        flat[s] += 1
print(f"samples: {ns}")
print("--- flat (self) ---")
for s, c in flat.most_common(topn):
    print(f"{c:9d} {100.0*c/ns:6.2f}%  {s}")
print("--- library time attributed to nearest ngspice caller on stack ---")
tot = sum(libcaller.values())
for s, c in libcaller.most_common(25):
    print(f"{c:9d} {100.0*c/ns:6.2f}%  {s}")
print("--- self + attributed library ---")
comb = collections.Counter(flat); del comb['<lib>']
for s, c in libcaller.items(): comb[s] += c
for s, c in comb.most_common(topn):
    print(f"{c:9d} {100.0*c/ns:6.2f}%  {s}")
