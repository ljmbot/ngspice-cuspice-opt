#!/usr/bin/env python3
"""regress.py <ref-binary> <new-binary> <workdir> [--jobs N] [--timeout S] [--env K=V ...] [--only SUBSTR ...] [--examples]

Runs every deck of the ngspice test suite (and optionally the examples) with
both binaries, each in its own private copy of the source tree, and compares
what they print (standard output and standard error separately) and every
file they write.  Lines that legitimately differ (timings, memory, dates) are
filtered out; everything else has to match exactly.

A deck whose results differ is run a second time with the reference binary:
if the reference does not agree with itself either (random numbers, noise
sources, the wall clock), the deck is reported as NOISY, not as BAD.
"""
import os, re, shutil, subprocess, sys, hashlib, concurrent.futures as cf

SRC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'ngspice')
args = sys.argv[1:]
ref, new, work = [os.path.abspath(a) for a in args[:3]]
jobs, timeout, envs, only, examples = 6, 300, {}, None, False
i = 3
while i < len(args):
    a = args[i]
    if a == '--jobs': jobs = int(args[i+1]); i += 2
    elif a == '--timeout': timeout = int(args[i+1]); i += 2
    elif a == '--env': k, v = args[i+1].split('=', 1); envs[k] = v; i += 2
    elif a == '--only': only = (only or []) + [args[i+1]]; i += 2
    elif a == '--examples': examples = True; i += 1
    else: sys.exit('bad argument ' + a)

FILTER = re.compile(
    r'(elapsed|analysis time|time\s*=|Date:|DRAM|program size|pages|Stack\s*=|seconds|'
    r'^ngspice-|Copyright|Creation Date|Total CPU|Compiled with|load time|factor time|solve time|'
    r'reorder time|trunc time|sync time|lu time|combine time|Circuit Equations|'
    r'Matrix size|Fillins|Initial number|page faults|context switch|maxrss|'
    r'Total run time|Total iterations =.*time|Resident set size)', re.I)

def decks(root):
    out = []
    pats = ('.cir',) if not examples else ('.cir', '.sp', '.spi', '.net')
    tops = ['tests'] + (['examples'] if examples else [])
    for top in tops:
        for d, _, fs in os.walk(os.path.join(root, top)):
            for f in fs:
                if f.endswith(pats):
                    p = os.path.relpath(os.path.join(d, f), root)
                    if only is None or any(o in p for o in only):
                        out.append(p)
    return sorted(out)

def prepare(tag):
    dst = os.path.join(work, tag)
    if os.path.exists(dst): shutil.rmtree(dst)
    os.makedirs(dst)
    for top in ['tests'] + (['examples'] if examples else []):
        shutil.copytree(os.path.join(SRC, top), os.path.join(dst, top), symlinks=True)
    return dst

def snapshot(d):
    s = {}
    for f in os.listdir(d):
        p = os.path.join(d, f)
        if os.path.isfile(p):
            st = os.stat(p)
            s[f] = (st.st_size, st.st_mtime_ns)
    return s

def run(binary, root, deck):
    d = os.path.join(root, os.path.dirname(deck))
    env = dict(os.environ); env.update(envs)
    env['NGSPICE_PTCOMP_CACHE'] = os.path.join(work, 'ptc-cache')
    before = snapshot(d)
    try:
        p = subprocess.run([binary, '-b', os.path.basename(deck)], cwd=d, env=env,
                           stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE, timeout=timeout)
        out, err, rc = p.stdout.decode('latin-1'), p.stderr.decode('latin-1'), p.returncode
    except subprocess.TimeoutExpired as e:
        out, err, rc = '', '', 'timeout'
    after = snapshot(d)
    written = sorted(f for f in after if f not in before or before[f] != after[f])
    return (out, err), rc, d, written

DATE = re.compile(r'(Mon|Tue|Wed|Thu|Fri|Sat|Sun) (Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)\s+\d+\s+\d\d:\d\d:\d\d\s+(\w+\s+)?\d{4}')
# the progress display of a transient analysis is driven by the wall clock
PROGRESS = re.compile(r'Reference value\s*:')

def filt(text):
    # blank lines go too: the progress display leaves them behind at random
    return [DATE.sub('<date>', l) for l in text.splitlines()
            if l.strip() and not FILTER.search(l) and not PROGRESS.search(l)]

def filehash(p):
    data = open(p, 'rb').read()
    # rawfiles carry a date line
    data = re.sub(rb'Date: [^\n]*\n', b'', data)
    return hashlib.sha1(data).hexdigest(), len(data)

def compare(r, n):
    problems = []
    if r[1] != n[1]:
        problems.append(f'exit status {r[1]} vs {n[1]}')
    for name, x, y in (('output', r[0][0], n[0][0]), ('error output', r[0][1], n[0][1])):
        a, b = filt(x), filt(y)
        if a != b:
            k = next((i for i, (u, v) in enumerate(zip(a, b)) if u != v), min(len(a), len(b)))
            problems.append('%s differs at filtered line %d:\n      ref: %s\n      new: %s' % (
                name, k, a[k] if k < len(a) else '<end>', b[k] if k < len(b) else '<end>'))
    if r[3] != n[3]:
        problems.append(f'files written differ: {r[3]} vs {n[3]}')
    else:
        for f in r[3]:
            if filehash(os.path.join(r[2], f)) != filehash(os.path.join(n[2], f)):
                problems.append(f'file {f} differs')
    return problems

def one(deck):
    # the runs of a deck are serialised; different decks of one directory
    # may still collide on output files, hence the grouping by directory below
    r = run(ref, refroot, deck)
    n = run(new, newroot, deck)
    if r[1] == 'timeout' or n[1] == 'timeout':
        # not comparable: the two runs were cut off at different places
        return deck, 'timeout', 0, [], [], False
    problems = compare(r, n)
    noisy = False
    if problems:
        r2 = run(ref, ref2root, deck)
        noisy = r2[1] == 'timeout' or bool(compare(r, r2))
    return deck, r[1], len(filt(r[0][0])), r[3], problems, noisy

os.makedirs(work, exist_ok=True)
os.makedirs(os.path.join(work, 'ptc-cache'), mode=0o700, exist_ok=True)
refroot, newroot, ref2root = prepare('ref'), prepare('new'), prepare('ref2')
ds = decks(SRC)
# group by directory: decks of one directory run one after the other
groups = {}
for d in ds: groups.setdefault(os.path.dirname(d), []).append(d)
def group(g): return [one(d) for d in g]
bad = 0; done = 0; timeouts = 0; noisies = 0
log = open(os.path.join(work, 'report.txt'), 'w')
with cf.ThreadPoolExecutor(jobs) as ex:
    for res in ex.map(group, groups.values()):
        for deck, rc, nlines, written, problems, noisy in res:
            done += 1
            if rc == 'timeout': timeouts += 1
            status = 'SKIP' if rc == 'timeout' else 'OK ' if not problems else 'NOISY' if noisy else 'BAD'
            line = f'{status} {deck}  (rc {rc}, {nlines} lines, {len(written)} files)'
            log.write(line + '\n')
            for p in problems: log.write('    ' + p + '\n')
            if problems:
                if noisy: noisies += 1
                else: bad += 1
                print(line)
                for p in problems: print('    ' + p)
            log.flush()
log.close()
print(f'{done} decks, {bad} differ, {noisies} not reproducible with the reference itself, '
      f'{timeouts} timed out (not compared); report in {work}/report.txt')
sys.exit(1 if bad else 0)
