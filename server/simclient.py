#!/usr/bin/env python3
"""Command line client for the simulation server. Python 3.8+, no packages needed.

  export SIM_URL=http://127.0.0.1:8090  SIM_KEY=...  SIM_CLIENT=my-name
  simclient.py info
  simclient.py check  x.net [model files...]             what is missing or unsupported
  simclient.py run    x.net [model files...] [options]   submit, wait, print the result
  simclient.py sweep  x.net [model files...] --param RL=2,4,8 [--param VIN=12,24] [options]
  simclient.py wait   ID...                              wait for submitted jobs
  simclient.py log    ID
  simclient.py measure ID --vars "v(out),i(l1)" --from 4m --to 5m
  simclient.py csv    ID --vars "v(out)" --from 4m --to 5m [--every 10] > out.csv
  simclient.py raw    ID [-o result.raw]
  simclient.py cancel ID...
  simclient.py delete ID...
  simclient.py lib                                       list the shared library
  simclient.py lib-search NAME
  simclient.py lib-add FILES... [--note "where they are from"] [--replace]
  simclient.py lib-get FILE [-o file]

run/sweep options:
  --vars, --from, --to   also measure these signals (min, max, avg, rms, pp, ...) in this window
  --name N  --timeout S  --compat all|hs|ps|spice3  --use MODEL=LIBFILE  --force  --no-wait  --delete
Output is JSON, for sweep one JSON object per line. Exit code 0: all jobs done, 1: a job failed, 2: other error.
"""
import argparse, concurrent.futures as cf, itertools, json, os, re, shutil, sys, time, urllib.error, urllib.parse, urllib.request, uuid

URL = os.environ.get('SIM_URL', 'http://127.0.0.1:8090').rstrip('/')
KEY = os.environ.get('SIM_KEY', '')
CLIENT = os.environ.get('SIM_CLIENT', '')
UNIT = {'t': 1e12, 'g': 1e9, 'meg': 1e6, 'k': 1e3, 'm': 1e-3, 'u': 1e-6, 'n': 1e-9, 'p': 1e-12, 'f': 1e-15}


class Failed(Exception):
    pass


def num(s):
    m = re.fullmatch(r'([-+]?[\d.]+(?:e[-+]?\d+)?)(meg|[tgkmunpf])?s?', str(s).lower())
    if not m:
        raise Failed(f'not a number: {s}')
    return float(m.group(1)) * UNIT.get(m.group(2), 1)


def open_url(method, path, query=None, fields=None, files=None):
    url = f'{URL}/api/{path}'
    if query:
        url += '?' + urllib.parse.urlencode({k: v for k, v in query.items() if v is not None})
    data, head = None, {'Authorization': 'Bearer ' + KEY}
    if fields is not None or files is not None:
        b, parts = uuid.uuid4().hex, []
        for k, v in fields or []:
            if v is not None:
                parts.append((f'--{b}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n').encode() + str(v).encode() + b'\r\n')
        for k, n, d in files or []:
            n = n.replace('"', '_')
            parts.append((f'--{b}\r\nContent-Disposition: form-data; name="{k}"; filename="{n}"\r\n\r\n').encode() + d + b'\r\n')
        data = b''.join(parts) + f'--{b}--\r\n'.encode()
        head['Content-Type'] = 'multipart/form-data; boundary=' + b
    try:
        return urllib.request.urlopen(urllib.request.Request(url, data, head, method=method), timeout=300)
    except urllib.error.HTTPError as e:
        try:
            body = json.load(e)
        except ValueError:
            body = {'error': str(e)}
        raise Failed(json.dumps(body, indent=1))
    except urllib.error.URLError as e:
        raise Failed(f'cannot reach {URL}: {e.reason}')


def api(*a, **k):
    with open_url(*a, **k) as r:
        return json.load(r)


def upload(field, path):
    with open(path, 'rb') as f:
        return field, os.path.basename(path), f.read()


def q(j):
    return urllib.parse.quote(j)


def submit(o, netlist, name=None):
    files = [('netlist', os.path.basename(o.netlist), netlist)] + [upload('files', m) for m in o.models]
    fields = [('name', name or o.name), ('client', CLIENT), ('timeout', o.timeout), ('compat', o.compat),
              ('force', '1' if o.force else None)] + [('use', u) for u in o.use]
    while True:
        try:
            return api('POST', 'jobs', fields=fields, files=files)
        except Failed as e:
            if '"the queue is full"' not in str(e):
                raise
            time.sleep(5)


def wait(i):
    while True:
        j = api('GET', f'jobs/{q(i)}', {'wait': 30})
        if j['status'] not in ('queued', 'running'):
            return j


def finish(o, i, params=None):
    j = wait(i)
    r = {'id': i, 'name': j['name'], 'status': j['status'], 'message': j['message'], 'seconds': j['seconds']}
    if params is not None:
        r['params'] = params
    if j['errors']:
        r['errors'] = j['errors']
    if (j.get('report') or {}).get('warnings'):
        r['warnings'] = j['report']['warnings']
    if j['measurements']:
        r['measurements'] = j['measurements']
    if o.vars and j['status'] == 'done':
        r['signals'] = measure(i, o)
    if o.delete and j['status'] == 'done':
        api('DELETE', f'jobs/{q(i)}')
    return r


def measure(i, o):
    return api('GET', f'jobs/{q(i)}/measure', window(o))


def window(o):
    return {'vars': o.vars, 'from': num(o.start) if o.start else None, 'to': num(o.stop) if o.stop else None}


def decode(d):
    if d[:2] in (b'\xff\xfe', b'\xfe\xff'):
        return d.decode('utf-16')
    if d[:400].count(b'\0') > len(d[:400]) // 4:
        return d.decode('utf-16-le')
    try:
        return d.decode('utf-8-sig')
    except UnicodeDecodeError:
        return d.decode('cp1252')


def with_params(text, values):
    lines = text.replace('\r\n', '\n').split('\n')
    lines = [l for i, l in enumerate(lines) if i == 0 or not l.strip().lower().startswith('.step')]
    for k, v in values.items():
        pat, n, inside = re.compile(r'(?<![\w.])(' + re.escape(k) + r'\s*=\s*)(\{[^}]*\}|\'[^\']*\'|[^\s,]+)', re.I), 0, False
        for i, l in enumerate(lines):
            if not l.lstrip().startswith('+'):
                inside = l.strip().lower().startswith('.param')
            if inside:
                lines[i], c = pat.subn(lambda m: m.group(1) + v, l)
                n += c
        if n == 0:                                  # LTspice allows .step param X without a .param line
            lines.insert(1, f'.param {k}={v}')
        elif n > 1:
            raise Failed(f'{k} is defined {n} times in .param lines')
    return '\n'.join(lines).encode()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command')
    ap.add_argument('args', nargs='*')
    for a in ('--name', '--timeout', '--compat', '--vars', '--note', '--every', '-o'):
        ap.add_argument(a)
    ap.add_argument('--from', dest='start')
    ap.add_argument('--to', dest='stop')
    ap.add_argument('--param', action='append', default=[])
    ap.add_argument('--use', action='append', default=[])
    for a in ('--force', '--no-wait', '--delete', '--replace'):
        ap.add_argument(a, action='store_true')
    o = ap.parse_args()
    c, a = o.command, o.args

    def show(v):
        print(json.dumps(v, indent=1))

    def save(r, default=None):
        with r:
            if o.o or default:
                with open(o.o or default, 'wb') as f:
                    shutil.copyfileobj(r, f)
                print(o.o or default)
            else:
                shutil.copyfileobj(r, sys.stdout.buffer)
    if c in ('check', 'run', 'sweep'):
        if not a:
            raise Failed('which netlist?')
        o.netlist, o.models = a[0], a[1:]
        with open(o.netlist, 'rb') as f:
            text = f.read()
    if c == 'info':
        show(api('GET', 'info'))
    elif c == 'check':
        r = api('POST', 'check', fields=[('use', u) for u in o.use],
                files=[('netlist', 'x', text)] + [upload('files', m) for m in o.models])
        show(r)
        return 0 if r['ok'] else 1
    elif c == 'run':
        j = submit(o, text)
        if o.no_wait:
            show({'id': j['id'], 'status': j['status']})
        else:
            r = finish(o, j['id'])
            show(r)
            return 0 if r['status'] == 'done' else 1
    elif c == 'sweep':
        if not o.param:
            raise Failed('sweep needs --param NAME=v1,v2,...')
        names = [p.split('=', 1)[0] for p in o.param]
        combos = [dict(zip(names, v)) for v in itertools.product(*(p.split('=', 1)[1].split(',') for p in o.param))]
        base = o.name or os.path.basename(o.netlist)
        sent = []
        for v in combos:
            i = submit(o, with_params(decode(text), v), base + ' ' + ' '.join(f'{k}={x}' for k, x in v.items()))['id']
            sent.append((i, v))
            if o.no_wait:
                print(json.dumps({'id': i, 'params': v}), flush=True)
        bad = 0
        if not o.no_wait:
            with cf.ThreadPoolExecutor(4) as ex:
                for f in [ex.submit(finish, o, i, v) for i, v in sent]:
                    r = f.result()
                    bad += r['status'] != 'done'
                    print(json.dumps(r), flush=True)
        return 1 if bad else 0
    elif c == 'wait':
        rs = [finish(o, i) for i in a]
        for r in rs:
            print(json.dumps(r))
        return 1 if any(r['status'] != 'done' for r in rs) else 0
    elif c == 'log':
        save(open_url('GET', f'jobs/{q(a[0])}/log'))
    elif c == 'measure':
        show(measure(a[0], o))
    elif c == 'csv':
        save(open_url('GET', f'jobs/{q(a[0])}/csv', {**window(o), 'every': o.every}))
    elif c == 'raw':
        save(open_url('GET', f'jobs/{q(a[0])}/files/result.raw'), 'result.raw')
    elif c == 'cancel':
        show([api('POST', f'jobs/{q(i)}/cancel', fields=[]) for i in a])
    elif c == 'delete':
        show([api('DELETE', f'jobs/{q(i)}') for i in a])
    elif c == 'lib':
        show(api('GET', 'library'))
    elif c == 'lib-search':
        show(api('GET', 'library/search', {'q': a[0] if a else ''}))
    elif c == 'lib-add':
        show(api('POST', 'library', fields=[('client', CLIENT), ('note', o.note), ('replace', '1' if o.replace else None)],
                 files=[upload('files', f) for f in a]))
    elif c == 'lib-get':
        save(open_url('GET', f'library/{q(a[0])}'))
    else:
        raise Failed(f'unknown command {c}, see --help')
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (Failed, OSError, IndexError) as e:
        print('error:', e, file=sys.stderr)
        sys.exit(2)
