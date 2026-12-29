"""Netlist preparation: includes, models and libraries."""
import os, re
from ltspice import convert

MAIN = 'netlist.cir'
AUTO = '_models_from_library.lib'
SAFE = re.compile(r'[^A-Za-z0-9._+-]+')


def decode(data):
    """Text of a netlist or library: UTF-8, UTF-16 (LTspice) or Windows-1252."""
    if data[:2] in (b'\xff\xfe', b'\xfe\xff'):
        t = data.decode('utf-16', 'replace')
    elif data[:400].count(b'\0') > len(data[:400]) // 4:
        t = data.decode('utf-16-le', 'replace')
    else:
        try:
            t = data.decode('utf-8-sig')
        except UnicodeDecodeError:
            t = data.decode('cp1252', 'replace')
    t = t.replace('\r\n', '\n').replace('\r', '\n').replace('\0', '')
    return t.replace('\u00b5', 'u').replace('\u03bc', 'u')      # micro signs


def safe_name(name):
    name = SAFE.sub('_', re.split(r'[\\/]', name.strip().strip('"\''))[-1]).lstrip('.')
    return name or 'file'


def logical(text):
    """[(first line index, last line index, joined line)] without comments."""
    out = []
    for i, raw in enumerate(text.split('\n')):
        s = raw.strip()
        if not s or s[0] in '*$':
            continue
        s = re.split(r'\s*;', s)[0]
        if s.startswith('+') and out:
            a, _, t = out[-1]
            out[-1] = (a, i, t + ' ' + s[1:])
        elif s:
            out.append((i, i, s))
    return out


def tokens(line):
    line = re.sub(r'\{[^}]*\}|\'[^\']*\'', lambda m: m.group(0).replace(' ', ''), line)
    line = re.sub(r'\s*=\s*', '=', line)
    return line.replace('(', ' ').replace(')', ' ').replace(',', ' ').split()


def reference(line):
    """(kind, candidate names, best guess) of the model an element uses."""
    t = tokens(line)
    k = t[0][0].lower()
    plain = []
    for x in t[1:]:
        if '=' in x or x.lower() == 'params:':
            break
        plain.append(x.lower())
    if k == 'x':
        return ('subckt', plain[-1:], plain[-1]) if len(plain) > 1 else None
    span = {'d': (2, 3), 'j': (3, 4), 'z': (3, 4), 'q': (3, 5), 'm': (3, 5),
            's': (4, 5), 'w': (3, 4), 'o': (4, 5), 'u': (3, 4)}.get(k)
    if not span:
        return None
    c = [x for x in plain[span[0]:span[1]] if x[0] not in '{\'"']
    guess = [x for x in c if x[0].isalpha()]
    if not c:
        return None
    return 'model', c, (guess[-1] if k in 'qm' and guess else c[0])


class Scan:
    """Definitions, references and trouble in one text."""

    def __init__(self, text):
        self.lines = text.split('\n')
        self.defs = {}          # name -> dict, top level only
        self.all = set()        # every name defined anywhere in the text
        self.refs = []          # (line number, kind, candidates, guess, element)
        self.globals = []       # file level .param/.func blocks
        self.problems = []      # (line number, message)
        self.encrypted = bool(re.search(r'LTspice Encrypted File|\$CDNENCSTART|\.prot\b', text, re.I))
        stack, control, section = [], False, 0
        for a, b, s in logical(text):
            low = s.lower()
            w = low.split()[0]
            if w == '.control':
                control = True
            elif w == '.endc':
                control = False
            if control or w == '.endc':
                continue
            if w == '.lib' and len(low.split()) == 2 and '.' not in low.split()[1]:
                section += 1
            elif w == '.endl':
                section = max(0, section - 1)
            elif w in ('.subckt', '.macro'):
                p = tokens(low)
                if len(p) > 1:
                    self.all.add(p[1])
                    stack.append((p[1], a))
            elif w in ('.ends', '.eom'):
                if stack:
                    name, start = stack.pop()
                    if not stack and not section:
                        self.defs.setdefault(name, {'kind': 'subckt', 'type': 'subckt', 'a': start, 'b': b})
            elif w == '.model':
                p = tokens(low)
                if len(p) > 2:
                    self.all.add(p[1])
                    typ = re.split(r'[^a-z0-9_:]', p[2])[0]
                    if not stack and not section:
                        self.defs.setdefault(p[1], {'kind': 'model', 'type': typ, 'a': a, 'b': b})
                    if typ == 'vdmos':
                        self.problems.append((a + 1, f'model {p[1]}: VDMOS is an LTspice model type this engine '
                                              'does not have (use an NMOS/PMOS model or a manufacturer .subckt)'))
                    elif typ.startswith('ako:'):
                        self.problems.append((a + 1, f'model {p[1]}: "ako:" is not supported, write the model out'))
            elif w in ('.param', '.func') and not stack:
                self.globals.append((a, b))
            elif low[0] == 'a':
                self.problems.append((a + 1, f'{s.split()[0]}: LTspice "A" devices (gates, Schmitt triggers, flip-flops) '
                                      'do not exist in this engine: use the LT_* parts of the library, see /guide'))
            elif low[0] in 'lc' and re.search(r'\b(rlshunt|flux|q)\s*=', low):
                self.problems.append((a + 1, f'{s.split()[0]}: flux or charge expressions (Flux=, Q=) on L and C '
                                      'are LTspice only, use a constant value or a behavioural model'))
            elif low[0].isalpha():
                r = reference(s)
                if r:
                    self.refs.append((a + 1, *r, s.split()[0]))

    def slice(self, a, b):
        return '\n'.join(self.lines[a:b + 1])


class Library:
    """The shared model files on the server."""

    def __init__(self, root):
        self.root = root
        os.makedirs(root, exist_ok=True)
        self.cache = {}

    def files(self):
        return sorted((f for f in os.listdir(self.root) if not f.startswith('.')), key=str.lower)

    def scan(self, f):
        p = os.path.join(self.root, f)
        st = os.stat(p)
        key = (st.st_mtime_ns, st.st_size)
        c = self.cache.get(f)
        if not c or c[0] != key:
            with open(p, 'rb') as h:
                c = self.cache[f] = (key, Scan(decode(h.read())))
        return c[1]

    def text(self, f):
        with open(os.path.join(self.root, f), 'rb') as h:
            return decode(h.read())

    def find_file(self, name):
        n = safe_name(name).lower()
        return next((f for f in self.files() if f.lower() == n), None)

    def find(self, name, kind):
        return [f for f in self.files()
                if self.scan(f).defs.get(name, {}).get('kind') == kind]

    def search(self, q, limit=200):
        q, out = q.lower(), []
        for f in self.files():
            for n, d in self.scan(f).defs.items():
                if q in n:
                    out.append({'name': n, 'kind': d['kind'], 'type': d['type'], 'file': f, 'line': d['a'] + 1})
                    if len(out) >= limit:
                        return out
        return out


INC = re.compile(r'^(\s*)\.(include|incl|inc|lib)\s+("[^"]*"|\'[^\']*\'|.+?)\s*$', re.I)


def prepare(main, extra, library, auto=True, choose=None):
    """main: netlist text; extra: {name: text} sent along.
    Returns (files {name: text}, report)."""
    choose = {k.lower(): v for k, v in (choose or {}).items()}
    files, used, missing_files, converted = {}, [], [], []
    warnings, problems = [], []
    given = {safe_name(k).lower(): (safe_name(k), v) for k, v in extra.items()}
    given.pop(MAIN, None)
    names = {MAIN: 'netlist'}

    if re.match(r'Version 4\b', main) and re.search(r'^SHEET ', main, re.M):
        return {}, {'ok': False, 'missing_files': [], 'missing_models': [], 'from_library': [], 'converted': [], 'warnings': [],
                    'problems': ['This is an LTspice schematic (.asc). Export the netlist first: in LTspice, '
                                 'View > SPICE Netlist, and submit that.']}

    def fetch(arg):
        """local name of an included file, or None"""
        n = safe_name(arg).lower()
        if n in given:
            name, text = given[n]
        else:
            f = library.find_file(arg)
            if not f:
                return None
            name, text = f, library.text(f)
            if f not in files:
                used.append({'file': f, 'for': 'include'})
        if name not in files:
            files[name] = ''
            files[name] = rewrite(name, translate(name, text))
        return name

    def translate(name, text):
        text, done = convert(text, name == MAIN)
        converted.extend(f'{names.get(name, name)}, line {l}: {m}' for l, m in done)
        return text

    def rewrite(where, text):
        out, control = [], False
        for i, l in enumerate(text.split('\n')):
            low = l.strip().lower()
            if low.startswith('.control'):
                control = True
            elif low.startswith('.endc'):
                control = False
            m = None if control or (where == MAIN and i == 0) else INC.match(re.split(r'\s;', l)[0])
            if m:
                word, arg = m.group(2).lower(), m.group(3)
                section = None
                if word == 'lib' and arg[0] not in '"\'':
                    p = arg.split()
                    if len(p) >= 2 and ('.' in p[0] or fetchable(p[0])):
                        arg, section = p[0], p[1]
                    elif len(p) == 1 and '.' not in p[0] and not fetchable(p[0]):
                        out.append(l)               # start of a library section
                        continue
                elif word == 'lib':
                    pass
                name = fetch(arg)
                if not name and re.fullmatch(r'standard\.(dio|bjt|mos|jft|res|cap|ind|bead)', safe_name(arg), re.I):
                    # LTspice adds these to every netlist; what is really used is checked model by model
                    l = '* ' + l
                elif not name:
                    missing_files.append({'file': safe_name(arg), 'in': names.get(where, where), 'line': i + 1})
                elif section:
                    l = f'.lib "{name}" {section}'
                else:
                    l = f'.include "{name}"'
            elif low.startswith(('.backanno', '.step')):
                l = '* ' + l
            out.append(l)
            if low.startswith('.step'):
                problems.append(f'{names.get(where, where)}, line {i + 1}: .step is LTspice only: submit one job per '
                                'value (simclient.py sweep does that)')
        return '\n'.join(out)

    def fetchable(a):
        return safe_name(a).lower() in given or library.find_file(a) is not None

    first = main.split('\n')[0].strip()
    if first and first[0] != '*' and (re.match(r'\.(tran|ac|dc|op|model|include|lib|param|subckt|options?)\b', first, re.I)
                                      or re.match(r'[RCLVIDQMXB]\w*\s+\S+\s+\S+\s+\S+', first, re.I)):
        warnings.append(f'The first line of a netlist is its title and is not simulated: "{first[:60]}"')

    warnings.extend(step_warning(main))
    files[MAIN] = ''
    files[MAIN] = rewrite(MAIN, translate(MAIN, main))
    # files sent along that no line includes: include them when they have a model that is needed
    added = []
    while True:
        scans = [Scan(t) for t in files.values()]
        known = set().union(*(s.all for s in scans))
        need = {c for s in scans for r in s.refs if not any(c in known for c in r[2]) for c in [r[3], *r[2]]}
        name = next((name for name, text in given.values() if name not in files and need & set(Scan(text).defs)), None)
        if not name:
            break
        fetch(name)
        added.append(name)
        converted.append(f'{name}: included, because it has a model the netlist needs')

    for n, (name, text) in given.items():       # also keep files only used by .control or wave sources
        if name not in files:
            files[name] = text

    scans = {n: Scan(t) for n, t in files.items() if n == MAIN or n in added or included(n, files)}
    known = set().union(*(s.all for s in scans.values()))
    missing, extracts, order = {}, {}, []

    def resolve(refs, where, prefer=None):
        for line, kind, cands, guess, elem in refs:
            if any(c in known for c in cands):
                continue
            hit = None
            for c in ([guess] + [c for c in cands if c != guess]) if auto else []:
                fs = [f for f in library.find(c, kind)]
                if kind == 'model' and not fs and elem[0].lower() in 'mqdj':
                    fs = library.find(c, 'subckt')
                    if fs:
                        missing.setdefault(c, {'name': c, 'kind': kind, 'element': elem, 'in': where, 'line': line,
                                               'hint': f'{fs[0]} has it as a .subckt: use an X element instead of {elem}'})
                        break
                if fs:
                    hit = c, fs
                    break
            if hit:
                c, fs = hit
                if c in extracts:
                    continue
                if choose.get(c) in fs:
                    f = choose[c]
                elif prefer in fs:
                    f = prefer
                elif len({re.sub(r'\s+', ' ', block(x, c)).lower() for x in fs}) == 1:
                    f = fs[0]
                else:
                    missing.setdefault(c, {'name': c, 'kind': kind, 'element': elem, 'in': where, 'line': line, 'choices': fs})
                    continue
                extracts[c] = f
                order.append(c)
                used.append({'file': f, 'for': c})
                part = Scan(block(f, c))
                problems.extend(f'{f}, {c}: {m}' for _, m in part.problems)
                local = part.all
                resolve([r for r in part.refs if not any(x in local for x in r[2])], f, f)
            elif guess not in missing:
                missing[guess] = {'name': guess, 'kind': kind, 'element': elem, 'in': where, 'line': line}

    def block(f, name):
        s = library.scan(f)
        d = s.defs[name]
        return s.slice(d['a'], d['b'])

    for n, s in scans.items():
        where = names.get(n, n)
        if s.encrypted:
            problems.append(f'{where}: contains encrypted models, which only the program they were made for can read')
        problems.extend(f'{where}, line {l}: {m}' for l, m in s.problems)
        resolve(s.refs, where)

    if order:
        out = ['* taken from the model library of the server']
        for f in dict.fromkeys(extracts.values()):
            s = library.scan(f)
            out += [f'* {f}'] + [s.slice(a, b) for a, b in s.globals]
            out += [block(f, c) for c in order if extracts[c] == f]
        files[AUTO] = translate(AUTO, '\n'.join(out) + '\n')
        head, _, tail = files[MAIN].partition('\n')
        files[MAIN] = f'{head}\n.include "{AUTO}"\n{tail}'

    if added:
        head, _, tail = files[MAIN].partition('\n')
        files[MAIN] = head + '\n' + ''.join(f'.include "{n}"\n' for n in added) + tail

    report = {'missing_files': missing_files, 'missing_models': list(missing.values()), 'from_library': used,
              'converted': converted, 'warnings': warnings, 'problems': problems}
    report['ok'] = not (missing_files or missing or problems)
    return files, report


def step_warning(text):
    """A switching circuit without a small enough maximum time step gives wrong duty cycles without an error."""
    period, pulse, tran = None, False, None
    for _, _, s in logical(text):
        m = re.search(r'\bpulse\s*\(([^)]*)\)', s, re.I)
        if m and s[0] not in '*.':
            pulse = True
            v = m.group(1).replace(',', ' ').split()
            p = number(v[6]) if len(v) > 6 else None
            if p and (period is None or p < period):
                period = p
        elif s.lower().startswith('.tran'):
            tran = [w for w in s.split()[1:] if re.match(r'[\d.{+]', w)]
    if not pulse or tran is None:
        return []
    step = number(tran[3]) if len(tran) > 3 else None
    if len(tran) > 3 and (step is None or period is None or step <= period / 100):
        return []
    want = f'{period / 200:.3g}' if period else '1/200 of the switching period'
    return [f'.tran: {"no maximum time step" if len(tran) < 4 else "the maximum time step is large"} for a circuit with '
            f'PULSE sources. Comparator and PWM edges may be hit late, which changes duty cycles without an error. '
            f'Set the fourth value of .tran to about {want} s, and halve it once to see that the result stays the same.']


def included(name, files):
    pat = f'"{name}"'
    return any(pat in t for t in files.values())


UNIT = {'t': 1e12, 'g': 1e9, 'meg': 1e6, 'k': 1e3, 'm': 1e-3, 'u': 1e-6, 'n': 1e-9, 'p': 1e-12, 'f': 1e-15}


def number(s):
    m = re.fullmatch(r'([-+]?[\d.]+(?:e[-+]?\d+)?)(meg|[tgkmunpf])?[a-z]*', s.strip().lower())
    return float(m.group(1)) * UNIT.get(m.group(2), 1.0) if m else None


def stop_time(text):
    """stop time of the .tran line when it is a number or a simple parameter"""
    params, tran = {}, None
    for _, _, s in logical(text):
        t = tokens(s)
        if t[0].lower() == '.param':
            params.update(p.lower().split('=', 1) for p in t[1:] if '=' in p)
        elif t[0].lower() == '.tran' and len(t) > 1:
            tran = t[2] if len(t) > 2 else t[1]
    try:
        for _ in range(5):
            if tran and tran.strip('{}').lower() in params:
                tran = params[tran.strip('{}').lower()]
        return number(tran.strip('{}')) if tran else None
    except (ValueError, AttributeError):
        return None
