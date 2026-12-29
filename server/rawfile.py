"""Reading ngspice rawfiles without loading them into memory."""
import math, mmap, os
from array import array


class Plot:
    def __init__(self, title, names, types, points, cplx, data):
        self.title, self.names, self.types = title, names, types
        self.points, self.complex, self.data = points, cplx, data
        self.width = len(names) * (2 if cplx else 1)

    def column(self, k, a=0, b=None, imag=False):
        b = self.points if b is None else b
        c = k * 2 + imag if self.complex else k
        return self.data[a * self.width + c:b * self.width:self.width]

    def x(self, i):
        return self.data[i * self.width]

    def info(self):
        n = self.points
        return {'title': self.title, 'points': n, 'complex': self.complex,
                'variables': [{'name': a, 'type': t} for a, t in zip(self.names, self.types)],
                'from': self.x(0) if n else None, 'to': self.x(n - 1) if n else None}

    def monotonic(self):
        n = self.points
        step = max(1, n // 500)
        v = [self.x(i) for i in range(0, n, step)]
        return all(p <= q for p, q in zip(v, v[1:]))

    def bisect(self, x):
        lo, hi = 0, self.points
        while lo < hi:
            m = (lo + hi) // 2
            if self.x(m) < x:
                lo = m + 1
            else:
                hi = m
        return lo

    def window(self, lo, hi):
        if lo is None and hi is None or not self.points or not self.monotonic():
            return 0, self.points
        a = 0 if lo is None else max(0, self.bisect(lo) - 1)
        b = self.points if hi is None else min(self.points, self.bisect(hi) + 1)
        return a, max(b, a)

    def series(self, ks, lo, hi, buckets):
        """x and, per variable, y -- or the minimum and maximum per bucket"""
        a, b = self.window(lo, hi)
        n = b - a
        if n <= 2 * buckets:
            out = {'x': clean(self.column(0, a, b).tolist()), 'reduced': False, 'y': []}
            for k in ks:
                if self.complex:
                    re_, im = self.column(k, a, b).tolist(), self.column(k, a, b, True).tolist()
                    out['y'].append({'y': clean([math.hypot(p, q) for p, q in zip(re_, im)]),
                                     'phase': clean([math.degrees(math.atan2(q, p)) for p, q in zip(re_, im)])})
                else:
                    out['y'].append({'y': clean(self.column(k, a, b).tolist())})
            return out
        edges = [a + n * i // buckets for i in range(buckets + 1)]
        out = {'x': clean([self.x(e) for e in edges[:-1]]), 'reduced': True, 'y': []}
        for k in ks:
            lows, highs = [], []
            for p, q in zip(edges, edges[1:]):
                if self.complex:
                    v = [math.hypot(r, i) for r, i in zip(self.column(k, p, q).tolist(), self.column(k, p, q, True).tolist())]
                else:
                    v = self.column(k, p, q).tolist()
                lows.append(min(v))
                highs.append(max(v))
            out['y'].append({'min': clean(lows), 'max': clean(highs)})
        return out


    def measure(self, k, lo, hi):
        """minimum, maximum, average and RMS (weighted by the x axis)"""
        a, b = self.window(lo, hi)
        if lo is not None and a < b and self.x(a) < lo:
            a += 1
        if hi is not None and b > a and self.x(b - 1) > hi:
            b -= 1
        if a >= b:
            return None
        low, high, area, sq, xp, yp = math.inf, -math.inf, 0.0, 0.0, None, None
        t_low = t_high = first = last = None
        for p in range(a, b, 65536):
            q = min(p + 65536, b)
            ys = self.column(k, p, q).tolist()
            if self.complex:
                ys = [math.hypot(r, i) for r, i in zip(ys, self.column(k, p, q, True).tolist())]
            xs = self.column(0, p, q).tolist()
            m = min(ys)
            if m < low:
                low, t_low = m, xs[ys.index(m)]
            m = max(ys)
            if m > high:
                high, t_high = m, xs[ys.index(m)]
            if xp is not None:
                xs.insert(0, xp)
                ys.insert(0, yp)
            else:
                first = ys[0]
            for x0, x1, y0, y1 in zip(xs, xs[1:], ys, ys[1:]):
                d = x1 - x0
                area += d * (y0 + y1)
                sq += d * (y0 * y0 + y0 * y1 + y1 * y1)
            xp, yp = xs[-1], ys[-1]
        last, x0 = yp, self.x(a)
        span = xp - x0
        return {'from': x0, 'to': xp, 'points': b - a, 'min': low, 'at_min': t_low, 'max': high, 'at_max': t_high,
                'pp': high - low, 'first': first, 'last': last,
                'avg': area / 2 / span if span else first, 'rms': math.sqrt(max(sq / 3 / span, 0)) if span else abs(first)}


def clean(v):
    return [x if math.isfinite(x) else None for x in v]


def load(path):
    """the plots of a rawfile; raises ValueError when it is not one"""
    size = os.path.getsize(path)
    if size == 0:
        raise ValueError('empty')
    with open(path, 'rb') as f:
        mm = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
    view, pos, plots = memoryview(mm), 0, []
    while pos < size and mm[pos:pos + 6].lower() == b'title:':
        names, types, head, points, cplx = [], [], {}, 0, False
        while True:
            end = mm.find(b'\n', pos)
            if end < 0:
                return plots
            line = mm[pos:end].decode('utf-8', 'replace')
            pos = end + 1
            low = line.strip().lower()
            if low in ('binary:', 'values:'):
                break
            if line.startswith('\t') or line.startswith(' '):
                p = line.split()
                if len(p) >= 3 and p[0].isdigit():
                    v = p[2] == 'voltage' and '(' not in p[1]       # "write" leaves the v() out
                    names.append(f'v({p[1]})' if v else p[1])
                    types.append(p[2])
                continue
            key, _, val = line.partition(':')
            head[key.lower()] = val.strip()
        points = int((head.get('no. points') or '0').split()[0])
        cplx = 'complex' in head.get('flags', '')
        width = len(names) * (2 if cplx else 1)
        if not width:
            raise ValueError('no variables')
        if low == 'binary:':
            room = (size - pos) // (8 * width)
            points = min(points, room) if points else room      # 0: the run was cut short
            data = view[pos:pos + points * width * 8].cast('d')
            pos += points * width * 8
        else:
            if size > 64 << 20:
                raise ValueError('text rawfile too large to display')
            nxt = mm.find(b'\nTitle:', pos)
            words = mm[pos:nxt if nxt > 0 else size].split()
            pos = nxt + 1 if nxt > 0 else size
            step = len(names) + 1
            points = len(words) // step
            data = array('d')
            for i in range(points):
                for w in words[i * step + 1:(i + 1) * step]:
                    data.extend(float(v) for v in w.split(b','))
            data = memoryview(data)
        plots.append(Plot(head.get('plotname', 'Plot'), names, types, points, cplx, data))
    if not plots:
        raise ValueError('not a rawfile')
    return plots
