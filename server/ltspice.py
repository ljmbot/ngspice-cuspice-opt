"""The mechanical part of turning LTspice netlists into ngspice ones."""
import re


def call(text, name, fn):
    """replace name(a, b, ...) by fn([a, b, ...]), innermost arguments first"""
    pat, pos = re.compile(r'(?<![\w.])' + name + r'\s*\(', re.I), 0
    while True:
        m = pat.search(text, pos)
        if not m:
            return text
        depth, args, start, i = 1, [], m.end(), m.end()
        while i < len(text) and depth:
            c = text[i]
            if c in '({[':
                depth += 1
            elif c in ')}]':
                depth -= 1
            if (c == ',' and depth == 1) or depth == 0:
                args.append(text[start:i].strip())
                start = i + 1
            i += 1
        if depth:
            return text
        new = fn([call(a, name, fn) for a in args])
        if new is None:
            pos = m.end()
            continue
        text = text[:m.start()] + new + text[i:]
        pos = m.start() + len(new)


def f_if(a):
    return f'(({a[0]}) ? ({a[1]}) : ({a[2]}))' if len(a) == 3 else None


def f_limit(a):
    return f'min(max({a[0]},min({a[1]},{a[2]})),max({a[1]},{a[2]}))' if len(a) == 3 else None


def braces(t):
    """.param values with parentheses: no blanks inside, and in braces"""
    out, depth = '', 0
    for c in t:
        depth += (c in '({') - (c in ')}')
        if not (c == ' ' and depth):
            out += c
    return re.sub(r'=\s*([^\s{\'"]*\(\S*)', r'={\1}', out)


PAR = re.compile(r'\b(rser|lser|rpar|cpar|rlshunt)\s*=\s*(\{[^}]*\}|\S+)', re.I)


def convert(text, main=False):
    """returns (text, [(line, what was done)])"""
    done, out, control = [], [], False
    lines = text.split('\n')
    i = 0
    while i < len(lines):
        first, line = i, lines[i]
        i += 1
        low = line.strip().lower()
        if low.startswith('.control'):
            control = True
        elif low.startswith('.endc'):
            control = False
        if control or not low or low[0] in '*+$' or (main and first == 0):
            out.append(line)
            continue
        block = [line]                      # with its continuation lines
        while i < len(lines) and lines[i].lstrip().startswith('+'):
            block.append(lines[i])
            i += 1
        s = re.sub(r'\s*;.*$', '', line).rstrip()
        s += ''.join(' ' + re.sub(r'\s*;.*$', '', b).strip()[1:] for b in block[1:])
        t, extra = s, []
        low = s.strip().lower()
        if low[0] == 'b' or low.startswith(('.func', '.param')) or '{' in low:
            t = call(call(t, 'if', f_if), 'limit', f_limit)
            if t != s:
                done.append((first + 1, 'if()/limit() rewritten'))
            if t != s and low.startswith('.param'):
                t = braces(t)
        if low[0] in 'lc' and PAR.search(t) and not re.search(r'\bflux\s*=|\bq\s*=', low):
            val = {k.lower(): v for k, v in PAR.findall(t)}
            t = PAR.sub('', t).rstrip()
            w = t.split(None, 3)
            if len(w) >= 4 and 'rlshunt' not in val:
                name, p, n, rest = w
                node = p
                if 'rser' in val and val['rser'] not in ('0', '0.0'):
                    extra.append(f'R{name}_ser {node} {name}_s1 {val["rser"]}')
                    node = f'{name}_s1'
                if 'lser' in val:
                    extra.append(f'L{name}_ser {node} {name}_s2 {val["lser"]}')
                    node = f'{name}_s2'
                if 'rpar' in val:
                    extra.append(f'R{name}_par {p} {n} {val["rpar"]}')
                if 'cpar' in val:
                    extra.append(f'C{name}_par {p} {n} {val["cpar"]}')
                t = f'{name} {node} {n} {rest}'
                done.append((first + 1, f'{name}: {", ".join(k.capitalize() for k in val)} added as separate parts'))
            else:
                t, extra = s, []
        if low.startswith('.tran'):
            w = t.split()
            nums = [x for x in w[1:] if not x.lower() in ('uic', 'startup', 'steady', 'nodiscard', 'step')]
            flags = [x for x in w[1:] if x.lower() == 'uic']
            lost = [x for x in w[1:] if x.lower() in ('startup', 'steady', 'nodiscard', 'step')]
            step = None
            if len(nums) == 1:                                  # .tran <stop>
                step, nums = f'{{({nums[0].strip("{}")})/1000}}', ['', nums[0]]
            elif len(nums) > 1 and re.fullmatch(r'\{?0(\.0*)?[a-z]*\}?', nums[0], re.I):
                step = nums[3] if len(nums) > 3 else f'{{({nums[1].strip("{}")})/1000}}'
            if step:
                nums[0] = step
                done.append((first + 1, f'.tran: print step set to {step}'))
            if lost:
                done.append((first + 1, f'.tran: "{" ".join(lost)}" is LTspice only and was ignored'))
            if step or lost:
                t = ' '.join(['.tran'] + nums + flags)
        if low.startswith('.meas'):
            w = t.split(None, 2)
            if len(w) > 2 and w[1].lower() not in ('tran', 'ac', 'dc', 'sp', 'op', 'noise', 'tf'):
                t = f'{w[0]} tran {w[1]} {w[2]}'
            t = re.sub(r'\b(from|to|val|td|rise|fall|cross|at)\s+(?=[-+.\d{])', r'\1=', t, flags=re.I)
            t = re.sub(r'\b(trig|targ)\s+(\S+?\))\s*=\s*(\S+)', r'\1 \2 val=\3', t, flags=re.I)
            if t != s:
                done.append((first + 1, '.meas rewritten'))
        if low.startswith('.backanno'):
            t = '* .backanno'
        if t != s:
            out.append(t)
            out.extend(extra)
        else:
            out.extend(block)
    return '\n'.join(out), done
