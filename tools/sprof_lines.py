#!/usr/bin/env python3
"""sprof_lines.py <dump> <exe> <function> [topn] -- per-line / per-insn samples inside one function."""
import struct, subprocess, sys, bisect, collections
out, exe, fn = sys.argv[1], sys.argv[2], sys.argv[3]
topn = int(sys.argv[4]) if len(sys.argv) > 4 else 25
d = open(out, 'rb').read()
magic, rec, base, ns = struct.unpack_from('<4Q', d, 0)
vals = struct.unpack_from('<%dQ' % (rec * ns), d, 32)
syms = []
for l in subprocess.run(['nm', '-n', '--defined-only', exe], capture_output=True, text=True).stdout.splitlines():
    p = l.split()
    if len(p) == 3 and p[1] in 'tTwW':
        syms.append((int(p[0], 16), p[2]))
syms.sort(); addrs = [a for a, _ in syms]
i = [k for k, (a, s) in enumerate(syms) if s == fn]
if not i: sys.exit("no such function")
lo = syms[i[0]][0]; hi = syms[i[0] + 1][0]
cnt = collections.Counter()
for k in range(ns):
    off = vals[k * rec] - base
    if lo <= off < hi: cnt[off] += 1
tot = sum(cnt.values())
print(f"{fn}: {tot} samples ({100.0*tot/ns:.2f}% of {ns})")
alist = sorted(cnt)
res = subprocess.run(['addr2line', '-e', exe] + [hex(a) for a in alist], capture_output=True, text=True).stdout.splitlines()
lines = collections.Counter()
for a, l in zip(alist, res):
    l = l.split(' ')[0]
    l = '/'.join(l.split('/')[-2:])
    lines[l] += cnt[a]
print("--- by source line ---")
for l, c in lines.most_common(topn):
    print(f"{c:7d} {100.0*c/tot:6.2f}%  {l}")
if len(sys.argv) > 5:
    print("--- by instruction ---")
    dis = subprocess.run(['objdump', '-d', '--no-show-raw-insn', f'--start-address={hex(lo)}', f'--stop-address={hex(hi)}', exe], capture_output=True, text=True).stdout.splitlines()
    for l in dis:
        p = l.split(':', 1)
        try: a = int(p[0].strip(), 16)
        except ValueError: continue
        c = cnt.get(a, 0)
        print(f"{c:6d}  {l}")
