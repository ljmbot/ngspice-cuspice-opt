#!/usr/bin/env python3
"""Network simulation server for the optimised ngspice engine.

    simserver.py [--host 127.0.0.1] [--port 8090] [--workers 2] ...

Web page at /, HTTP API under /api (see AGENT_GUIDE.md). Python standard
library only. Jobs run through ./jail, see jail.c.
"""
import argparse, collections, hmac, http.cookies, http.server, json, os, re, secrets, shutil
import contextlib, fcntl, signal, stat, subprocess, sys, threading, time, urllib.parse, zipfile, io

import netlist, rawfile

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument('--host', default='127.0.0.1', help='0.0.0.0 for the whole network')
ap.add_argument('--port', type=int, default=8090)
ap.add_argument('--workers', type=int, default=2, help='simulations at the same time')
ap.add_argument('--data', default=os.path.join(HERE, 'data'))
ap.add_argument('--shared', help='folder with the access key and the model library, to share them with '
                'another server on this machine (default: the data folder)')
ap.add_argument('--engine', default=os.path.join(HERE, '..', 'bin', 'ngspice-opt'))
ap.add_argument('--timeout', type=int, default=3600, help='longest run time of a job in seconds')
ap.add_argument('--max-output-mb', type=int, default=4096, help='output limit per job')
ap.add_argument('--memory-mb', type=int, default=4096, help='memory limit per process')
ap.add_argument('--min-free-mb', type=int, default=2048, help='disk space that is left alone')
ap.add_argument('--max-queue', type=int, default=500)
ap.add_argument('--keep-days', type=float, default=0, help='delete finished jobs after this many days (0: never)')
cfg = ap.parse_args()

DATA = os.path.abspath(cfg.data)
SHARED = os.path.abspath(cfg.shared or cfg.data)
JOBS = os.path.join(DATA, 'jobs')
ENGINE = os.path.realpath(cfg.engine)
JAIL = os.path.join(HERE, 'jail')
TMPFILE = os.path.join(HERE, 'tmpfile.so')
MAX_BODY = 64 << 20
os.makedirs(JOBS, exist_ok=True)
os.makedirs(SHARED, exist_ok=True)
os.chmod(DATA, 0o700)
os.chmod(SHARED, 0o700)
LIB = netlist.Library(os.path.join(SHARED, 'library'))
LIBMETA = os.path.join(SHARED, 'library.json')
OLD = os.path.join(SHARED, 'library-old')
lock = threading.RLock()
wake = threading.Condition(lock)
jobs, queue, running = {}, collections.deque(), {}
FATAL = re.compile(r'^.*(simulation\(s\) aborted|timestep too small|no simulation run!|aren\'t any circuits loaded|'
                   r'unknown subckt|unable to find definition|fatal error|must be greater than zero|circuit not parsed).*$', re.I | re.M)
ERROR = re.compile(r'^\s*(error|.*\berror on line|.*expression err|closing|unknown parameter|.*unrecognized parameter|.*unknown model type|.*could not find a valid modelname).*$', re.I | re.M)


class Problem(Exception):
    def __init__(self, code, message, **more):
        self.code, self.body = code, {'error': message, **more}


@contextlib.contextmanager
def library_lock():
    """one change at a time, also between servers that share the library"""
    with lock, open(os.path.join(SHARED, '.lock'), 'w') as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        yield


def token():
    p = os.path.join(SHARED, 'token')
    if not os.path.exists(p):
        with os.fdopen(os.open(p, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600), 'w') as f:
            f.write(secrets.token_urlsafe(24) + '\n')
    return open(p).read().strip()


TOKEN = token()


def write_json(path, value):
    with open(path + '.tmp', 'w') as f:
        json.dump(value, f, indent=1)
    os.replace(path + '.tmp', path)


def jobdir(j):
    return os.path.join(JOBS, j['id'])


def save(j):
    with lock:
        if os.path.isdir(jobdir(j)):
            write_json(os.path.join(jobdir(j), 'job.json'), j)


def free_mb():
    return shutil.disk_usage(DATA).free >> 20


def outputs(j):
    """regular files a job has written; never follows links"""
    out, top = [], os.path.join(jobdir(j), 'work')
    for d, subs, fs in os.walk(top, followlinks=False):
        subs[:] = [s for s in subs if not s.startswith('.')]
        for f in fs:
            rel = os.path.relpath(os.path.join(d, f), top)
            try:
                st = os.lstat(os.path.join(d, f))
            except OSError:
                continue
            if stat.S_ISREG(st.st_mode) and not f.startswith('.'):
                out.append({'name': rel, 'size': st.st_size, 'input': rel in j['inputs']})
    return sorted(out, key=lambda x: (x['input'], x['name']))[:500]


def log_text(j, limit=None):
    try:
        with open(os.path.join(jobdir(j), 'log.txt'), 'rb') as f:
            if limit:
                f.seek(max(0, os.fstat(f.fileno()).st_size - limit))
            t = f.read().decode('utf-8', 'replace')
    except OSError:
        return ''
    t = re.sub(r'fopen\("/proc/[^\n]*\n', '', t)
    return re.sub(r'[^\n\r]*Reference value :[^\r\n]*\r?', '', t)


def progress(j):
    if j['status'] != 'running' or not j.get('stop_time'):
        return None
    try:
        with open(os.path.join(jobdir(j), 'log.txt'), 'rb') as f:
            f.seek(max(0, os.fstat(f.fileno()).st_size - 400))
            v = re.findall(rb'Reference value :\s*([-+.\deE]+)', f.read())
        return round(min(1.0, float(v[-1]) / j['stop_time']), 4) if v else 0.0
    except (OSError, ValueError):
        return None


def public(j, detail=False):
    keys = ('id', 'name', 'client', 'status', 'created', 'started', 'finished', 'seconds', 'message')
    o = {k: j.get(k) for k in keys}
    o['progress'] = progress(j)
    if j['status'] == 'queued':
        with lock:
            o['queue_position'] = queue.index(j['id']) + 1 if j['id'] in queue else None
    if detail:
        o['files'] = outputs(j)
        o['report'] = j.get('report')
        o['errors'] = j.get('errors', [])
        o['measurements'] = j.get('measurements', {})
    return o


def dirsize(d):
    n = 0
    for p, _, fs in os.walk(d):
        for f in fs:
            try:
                n += os.lstat(os.path.join(p, f)).st_blocks * 512
            except OSError:
                pass
    return n


def run(j):
    d = jobdir(j)
    work = os.path.join(d, 'work')
    raw = os.path.join(work, 'result.raw')
    cmd = [JAIL, work, str(j['timeout'] + 60), str(cfg.max_output_mb), str(cfg.memory_mb), ENGINE, '-b']
    if j['mode'] == 'raw':
        cmd += ['-r', 'result.raw']
    cmd.append(netlist.MAIN)
    env = {'PATH': '/usr/bin:/bin', 'HOME': work, 'TMPDIR': os.path.join(work, '.tmp'), 'LANG': 'C.UTF-8',
           'LD_PRELOAD': TMPFILE}
    os.makedirs(env['TMPDIR'], exist_ok=True)
    why = None
    with open(os.path.join(d, 'log.txt'), 'wb') as log:
        t0 = time.monotonic()
        p = subprocess.Popen(cmd, cwd=work, env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                             start_new_session=True)
        with lock:
            running[j['id']] = p
            if j.get('cancel'):
                p.terminate()
        while True:
            try:
                rc = p.wait(1)
                break
            except subprocess.TimeoutExpired:
                pass
            if why:
                continue
            if time.monotonic() - t0 > j['timeout']:
                why = f'stopped: time limit of {j["timeout"]} s reached'
            elif dirsize(d) > cfg.max_output_mb << 20:
                why = f'stopped: output limit of {cfg.max_output_mb} MB reached'
            elif free_mb() < cfg.min_free_mb // 2:
                why = 'stopped: the disk of the server is nearly full'
            if why:
                p.terminate()
        seconds = time.monotonic() - t0
    shutil.rmtree(os.path.join(work, '.tmp'), ignore_errors=True)
    shutil.rmtree(os.path.join(work, '.cache'), ignore_errors=True)
    text = log_text(j)
    made = [f for f in outputs(j) if not f['input'] and f['size']]
    fatal = FATAL.search(text)
    with lock:
        running.pop(j['id'], None)
        j['seconds'] = round(seconds, 3)
        j['finished'] = time.time()
        j['errors'] = [re.sub(r'\s*\n\s*', ' | ', m.group(0).strip())[:300] for m in
                       re.finditer(r'^\s*Error on line \d+ :\s*\n[^\n]*\n[^\n]*', text, re.M)]
        j['errors'] += [e for e in (m.group(0).strip()[:300] for m in ERROR.finditer(text))
                        if not re.match(r'Error on line \d+ :$', e)]
        j['errors'] = [e for e in j['errors'][:20] if 'fatal error in ngspice' not in e] or j['errors'][:1]
        j['measurements'] = {a: float(b) for a, b in
                             re.findall(r'^([a-z_]\w*)\s+=\s+([-+]?\d\.\d+e[-+]\d+)(?:\s|$)', text, re.M)}
        if j.get('cancel'):
            j['status'], j['message'] = 'cancelled', 'cancelled'
        elif why or fatal or rc >= 125 or not made:
            j['status'] = 'failed'
            j['message'] = why or (fatal.group(0).strip()[:300] if fatal and not j['errors'] else None) or \
                (j['errors'][0] if j['errors'] else f'no output was written (exit code {rc}), see the log')
        else:
            j['status'], j['message'] = 'done', None
        save(j)


def worker():
    while True:
        with wake:
            while not queue:
                wake.wait()
            j = jobs.get(queue.popleft())
            if not j or j['status'] != 'queued':
                continue
            j['status'], j['started'] = 'running', time.time()
            save(j)
        try:
            if free_mb() < cfg.min_free_mb:
                raise RuntimeError('the disk of the server is nearly full: delete old jobs')
            run(j)
        except Exception as e:                      # the worker has to survive
            with lock:
                running.pop(j['id'], None)
                j.update(status='failed', message=str(e), finished=time.time())
                save(j)


def cleaner():
    while cfg.keep_days:
        limit = time.time() - cfg.keep_days * 86400
        for j in list(jobs.values()):
            if j.get('finished') and j['finished'] < limit:
                remove(j)
        time.sleep(600)


def restore():
    for i in sorted(os.listdir(JOBS)):
        try:
            j = json.load(open(os.path.join(JOBS, i, 'job.json')))
        except (OSError, ValueError):
            continue
        jobs[i] = j
        if j['status'] == 'running':
            j.update(status='failed', message='interrupted by a restart of the server', finished=time.time())
            save(j)
    for j in sorted(jobs.values(), key=lambda j: j['created']):
        if j['status'] == 'queued':
            queue.append(j['id'])


def remove(j):
    with lock:
        if j['status'] == 'running':
            raise Problem(409, 'the job is running, cancel it first')
        if j['id'] in queue:
            queue.remove(j['id'])
        jobs.pop(j['id'], None)
    shutil.rmtree(jobdir(j), ignore_errors=True)


def text_field(form, key, default=''):
    v = form.get(key)
    return v[0][1].decode('utf-8', 'replace').strip() if v else default


def assemble(form):
    """netlist and extra files of a submission, resolved"""
    main = form.get('netlist')
    if not main or not main[0][1].strip():
        raise Problem(400, 'send the netlist in the form field "netlist" (text or file)')
    extra = {}
    for name, data in form.get('files', []):
        if not name:
            continue
        if name.lower().endswith('.zip'):
            for n, d in unzip(data):
                extra[n] = netlist.decode(d)
        else:
            extra[name] = netlist.decode(data)
    choose = dict(p.split('=', 1) for p in (v[1].decode() for v in form.get('use', [])) if '=' in p)
    text = netlist.decode(main[0][1])
    with lock:
        files, report = netlist.prepare(text, extra, LIB, text_field(form, 'auto_models', '1') != '0', choose)
    return main[0][0], text, files, report


def unzip(data):
    try:
        z = zipfile.ZipFile(io.BytesIO(data))
        infos = [i for i in z.infolist() if not i.is_dir()]
        if len(infos) > 2000 or sum(i.file_size for i in infos) > 256 << 20:
            raise Problem(413, 'the zip file unpacks to too much')
        return [(i.filename, z.read(i)) for i in infos]
    except (zipfile.BadZipFile, RuntimeError, NotImplementedError) as e:
        raise Problem(400, f'cannot read the zip file: {e}')


def submit(form):
    given, text, files, report = assemble(form)
    force = text_field(form, 'force') == '1'
    if not files or (not report['ok'] and not force):
        raise Problem(422, 'the netlist cannot be simulated as it is, see "report"', report=report)
    compat = text_field(form, 'compat', 'all')
    if compat not in ('all', 'hs', 'ps', 'spice3'):
        raise Problem(400, 'compat is one of all, hs, ps, spice3')
    try:
        timeout = min(cfg.timeout, max(1, int(text_field(form, 'timeout') or cfg.timeout)))
    except ValueError:
        raise Problem(400, 'timeout is a number of seconds')
    if free_mb() < cfg.min_free_mb:
        raise Problem(507, 'the disk of the server is nearly full: delete old jobs')
    main = files[netlist.MAIN]
    if re.search(r'^\s*\.control\b', main, re.I | re.M):
        mode = 'control'
    elif re.search(r'^\s*\.meas', main, re.I | re.M):
        mode = 'meas'                   # .meas only works from a control block
        body = re.sub(r'^\s*\.end\s*$', '', main, flags=re.I | re.M)
        body = re.sub(r'^(\s*\.(print|plot|four)\w*\b)', r'* \1', body, flags=re.I | re.M)
        files[netlist.MAIN] = body.rstrip('\n') + '\n.control\nrun\nwrite result.raw\nquit 0\n.endc\n.end\n'
    else:
        mode = 'raw'
    i = time.strftime('%Y%m%d-%H%M%S-') + secrets.token_hex(3)
    title = text.split('\n')[0].strip(' *')
    j = {'id': i, 'name': (text_field(form, 'name') or given or title or i)[:120],
         'client': text_field(form, 'client')[:60], 'status': 'queued', 'created': time.time(), 'timeout': timeout,
         'mode': mode, 'compat': compat, 'report': report, 'inputs': sorted(files),
         'stop_time': netlist.stop_time(text)}
    work = os.path.join(jobdir(j), 'work')
    os.makedirs(work)
    for n, t in files.items():
        with open(os.path.join(work, n), 'w', encoding='utf-8') as f:
            f.write(t)
    if compat != 'all':
        with open(os.path.join(work, '.spiceinit'), 'w') as f:
            f.write(f'set ngbehavior={compat}\n')
    with wake:
        if len(queue) >= cfg.max_queue:
            shutil.rmtree(jobdir(j), ignore_errors=True)
            raise Problem(503, 'the queue is full')
        jobs[i] = j
        save(j)
        queue.append(i)
        wake.notify()
    return j


def libmeta():
    try:
        return json.load(open(LIBMETA))
    except (OSError, ValueError):
        return {}


def library_list():
    with lock:
        meta, out = libmeta(), []
        for f in LIB.files():
            s = LIB.scan(f)
            st = os.stat(os.path.join(LIB.root, f))
            kinds = collections.Counter(d['kind'] for d in s.defs.values())
            out.append({'file': f, 'size': st.st_size, 'models': kinds['model'], 'subckts': kinds['subckt'],
                        'added': st.st_mtime, 'encrypted': s.encrypted,
                        'unsupported': [f'line {a}: {m}' for a, m in s.problems][:20],
                        **{k: meta.get(f, {}).get(k, '') for k in ('client', 'note')}})
        return out


def library_add(form):
    replace = text_field(form, 'replace') == '1'
    new = {}
    for name, data in form.get('files', []):
        if name.lower().endswith('.zip'):
            for n, d in unzip(data):
                if re.search(r'\.(lib|mod|inc|sub|sp|cir|model|mdl|txt|dio|bjt|mos|jft|ckt|spi)$', n, re.I):
                    new[netlist.safe_name(n)] = d
        elif name:
            new[netlist.safe_name(name)] = data
    if not new:
        raise Problem(400, 'send model files in the form field "files"')
    with library_lock():
        taken, same = [], []
        for n in list(new):
            old = LIB.find_file(n)
            if old and netlist.decode(new[n]) == LIB.text(old):
                same.append(old)
                del new[n]
            elif old and not replace:
                taken.append(old)
        if taken:
            raise Problem(409, 'the library already has different files with these names: rename yours, '
                          'or send replace=1 (the old version is kept)', files=taken)
        meta = libmeta()
        for n, d in new.items():
            old = LIB.find_file(n)
            if old:
                keep(old)
            text = netlist.decode(d)
            path = os.path.join(LIB.root, n)
            with open(os.path.join(LIB.root, '.new'), 'w', encoding='utf-8') as f:
                f.write(text)
            os.replace(os.path.join(LIB.root, '.new'), path)
            meta[n] = {'client': text_field(form, 'client')[:60], 'note': text_field(form, 'note')[:300]}
        write_json(LIBMETA, meta)
    listing = {x['file']: x for x in library_list()}
    return {'added': [listing[n] for n in new], 'unchanged': same}


def keep(f):
    """old versions of library files are moved away, not deleted"""
    os.makedirs(OLD, exist_ok=True)
    os.replace(os.path.join(LIB.root, f), os.path.join(OLD, time.strftime('%Y%m%d-%H%M%S-') + secrets.token_hex(2) + '-' + f))


plots_cache = collections.OrderedDict()


def plots(j, name):
    path = open_path(j, name)
    st = os.stat(path)
    key = (path, st.st_size, st.st_mtime_ns)
    with lock:
        if key in plots_cache:
            plots_cache.move_to_end(key)
            return plots_cache[key]
    try:
        p = rawfile.load(path)
    except ValueError as e:
        raise Problem(400, f'{name}: {e}')
    with lock:
        plots_cache[key] = p
        while len(plots_cache) > 8:
            plots_cache.popitem(last=False)
    return p


def open_path(j, name):
    if not any(f['name'] == name for f in outputs(j)):
        raise Problem(404, 'no such file')
    return os.path.join(jobdir(j), 'work', name)


class Handler(http.server.BaseHTTPRequestHandler):
    protocol_version = 'HTTP/1.1'
    server_version = 'simserver'
    sys_version = ''
    timeout = 120

    def log_message(self, fmt, *a):
        sys.stderr.write('%s %s %s\n' % (time.strftime('%H:%M:%S'), self.client_address[0], fmt % a))

    def authorised(self):
        h = self.headers.get('Authorization', '')
        t = h[7:].strip() if h.startswith('Bearer ') else ''
        if not t:
            try:
                c = http.cookies.SimpleCookie(self.headers.get('Cookie', '')).get('simtoken')
            except http.cookies.CookieError:
                c = None
            t = c.value if c else ''
        return hmac.compare_digest(t.encode(), TOKEN.encode())

    def reply(self, value, code=200, headers=()):
        self.data(json.dumps(value).encode(), 'application/json', code, headers)

    def data(self, body, ctype, code=200, headers=()):
        self.send_response(code)
        self.send_header('Content-Type', ctype)
        self.send_header('Content-Length', str(len(body)))
        self.common()
        for k, v in headers:
            self.send_header(k, v)
        self.end_headers()
        self.wfile.write(body)

    def common(self):
        self.send_header('Cache-Control', 'no-store')
        self.send_header('X-Content-Type-Options', 'nosniff')
        self.send_header('X-Frame-Options', 'DENY')
        self.send_header('Content-Security-Policy',
                         "default-src 'self'; style-src 'self' 'unsafe-inline'; script-src 'self' 'unsafe-inline'; "
                         "frame-ancestors 'none'")

    def body(self):
        try:
            n = int(self.headers.get('Content-Length', ''))
        except ValueError:
            self.close_connection = True
            raise Problem(411, 'Content-Length is missing')
        if n < 0 or n > MAX_BODY:
            self.close_connection = True
            raise Problem(413, f'at most {MAX_BODY >> 20} MB per request')
        return self.rfile.read(n)

    def form(self):
        """{field: [(file name or None, bytes)]}"""
        data, ctype, out = self.body(), self.headers.get('Content-Type', ''), {}
        if ctype.startswith('application/json'):
            try:
                v = json.loads(data)
                for k, x in v.items():
                    if k == 'files':
                        out[k] = [(str(n), str(t).encode()) for n, t in x.items()]
                    elif k == 'use':
                        out[k] = [(None, f'{a}={b}'.encode()) for a, b in x.items()]
                    else:
                        out[k] = [(None, (str(int(x)) if isinstance(x, bool) else str(x)).encode())]
            except (ValueError, AttributeError):
                raise Problem(400, 'cannot read the JSON body')
            return out
        m = re.search(r'boundary="?([^";]+)"?', ctype)
        if not ctype.startswith('multipart/form-data') or not m:
            raise Problem(415, 'send multipart/form-data (curl -F) or application/json')
        for part in (b'\r\n' + data).split(b'\r\n--' + m.group(1).encode())[1:-1]:
            head, sep, content = part.partition(b'\r\n\r\n')
            h = head.decode('utf-8', 'replace')
            n = re.search(r'[; ]name="([^"]*)"', h)
            f = re.search(r'filename="([^"]*)"', h)
            if sep and n:
                out.setdefault(n.group(1), []).append((f.group(1) if f else None, content))
        return out

    def handle_all(self):
        try:
            u = urllib.parse.urlsplit(self.path)
            q = dict(urllib.parse.parse_qsl(u.query))
            path = [urllib.parse.unquote(x) for x in u.path.strip('/').split('/')]
            self.route(self.command, path, q)
        except Problem as p:
            if self.command == 'POST' and p.code in (401, 404, 405):
                self.close_connection = True
            self.reply(p.body, p.code)
        except (BrokenPipeError, ConnectionResetError, TimeoutError):
            self.close_connection = True
        except Exception as e:
            sys.stderr.write(f'{type(e).__name__}: {e}\n')
            self.close_connection = True
            try:
                self.reply({'error': f'server error: {type(e).__name__}: {e}'}, 500)
            except OSError:
                pass

    do_GET = do_POST = do_DELETE = handle_all

    def route(self, method, path, q):
        if method == 'GET' and path == ['']:
            return self.data(open(os.path.join(HERE, 'index.html'), 'rb').read(), 'text/html; charset=utf-8')
        if method == 'GET' and path == ['guide']:
            return self.data(open(os.path.join(HERE, 'AGENT_GUIDE.md'), 'rb').read(), 'text/plain; charset=utf-8')
        if method == 'GET' and path == ['simclient.py']:
            return self.data(open(os.path.join(HERE, 'simclient.py'), 'rb').read(), 'text/plain; charset=utf-8')
        if path[0] != 'api':
            raise Problem(404, 'not found')
        if method == 'POST' and path == ['api', 'login']:
            t = text_field(self.form(), 'token')
            if not hmac.compare_digest(t.encode(), TOKEN.encode()):
                time.sleep(0.5)
                raise Problem(401, 'wrong access key')
            return self.reply({'ok': True}, 200, [('Set-Cookie',
                              f'simtoken={TOKEN}; HttpOnly; SameSite=Strict; Path=/; Max-Age=31536000')])
        if not self.authorised():
            raise Problem(401, 'access key needed: Authorization: Bearer <key>')
        p = path[1:]
        if method == 'GET' and p == ['info']:
            with lock:
                return self.reply({'workers': cfg.workers, 'running': len(running), 'queued': len(queue),
                                   'max_queue': cfg.max_queue, 'max_seconds': cfg.timeout,
                                   'max_output_mb': cfg.max_output_mb, 'max_upload_mb': MAX_BODY >> 20,
                                   'free_disk_mb': free_mb(), 'library_files': len(LIB.files())})
        if method == 'POST' and p == ['check']:
            return self.reply(assemble(self.form())[3])
        if p == ['jobs']:
            if method == 'POST':
                return self.reply(public(submit(self.form()), True), 201)
            if method == 'GET':
                with lock:
                    js = sorted(jobs.values(), key=lambda j: j['created'], reverse=True)
                if q.get('client'):
                    js = [j for j in js if j.get('client') == q['client']]
                if q.get('ids'):
                    js = [j for j in js if j['id'] in q['ids'].split(',')]
                return self.reply([public(j) for j in js[:int(q.get('limit', 200))]])
        if p[0] == 'jobs' and len(p) > 1:
            j = jobs.get(p[1])
            if not j:
                raise Problem(404, 'no such job')
            return self.job(method, j, p[2:], q)
        if p[0] == 'library':
            return self.library(method, p[1:], q)
        raise Problem(404, 'not found')

    def job(self, method, j, p, q):
        if not p:
            if method == 'DELETE':
                remove(j)
                return self.reply({'deleted': j['id']})
            wait = min(60.0, float(q.get('wait', 0)))
            end = time.monotonic() + wait
            while j['status'] in ('queued', 'running') and time.monotonic() < end:
                time.sleep(0.2)
            return self.reply(public(j, True))
        if method == 'POST' and p == ['cancel']:
            with lock:
                if j['status'] == 'queued':
                    if j['id'] in queue:
                        queue.remove(j['id'])
                    j.update(status='cancelled', message='cancelled', finished=time.time())
                elif j['status'] == 'running':
                    j['cancel'] = True
                    if j['id'] in running:
                        running[j['id']].terminate()
                save(j)
            return self.reply(public(j))
        if method != 'GET':
            raise Problem(405, 'not possible')
        if p == ['log']:
            return self.data(log_text(j, 2 << 20).encode(), 'text/plain; charset=utf-8')
        if p[0] == 'files' and len(p) > 1:
            return self.send_file(open_path(j, '/'.join(p[1:])))
        if j['status'] in ('queued', 'running'):
            raise Problem(409, f'the job is {j["status"]}')
        raws = [f['name'] for f in outputs(j) if not f['input'] and f['size'] and self.is_raw(j, f['name'])]
        if p == ['plots']:
            return self.reply([{'file': f, 'plot': i, **x.info()} for f in raws for i, x in enumerate(plots(j, f))])
        name = q.get('file') or (raws[0] if raws else '')
        if not name:
            raise Problem(404, 'the job has written no waveforms')
        ps = plots(j, name)
        n = int(q.get('plot', 0))
        if not 0 <= n < len(ps):
            raise Problem(404, 'no such plot')
        plot = ps[n]
        low = [x.lower() for x in plot.names]
        want = [v.strip().lower() for v in re.split(r';|,(?![^(]*\))', q.get('vars', '')) if v.strip()]
        bad = [v for v in want if v not in low]
        if bad:
            raise Problem(404, 'no such variable: ' + ', '.join(bad), variables=plot.names)
        ks = [low.index(v) for v in want] or list(range(1, len(low)))
        lo, hi = (float(q[k]) if q.get(k) else None for k in ('from', 'to'))
        if p == ['data']:
            s = plot.series(ks, lo, hi, max(10, min(20000, int(q.get('points', 1000)))))
            s['y'] = [{'name': plot.names[k], 'type': plot.types[k], **y} for k, y in zip(ks, s['y'])]
            return self.reply({'xname': plot.names[0], **s})
        if p == ['measure']:
            return self.reply({plot.names[k]: plot.measure(k, lo, hi) for k in ks})
        if p == ['csv']:
            return self.csv(plot, ks, lo, hi, max(1, int(q.get('every', 1))))
        raise Problem(404, 'not found')

    @staticmethod
    def is_raw(j, name):
        with open(os.path.join(jobdir(j), 'work', name), 'rb') as f:
            return f.read(6).lower() == b'title:'

    def csv(self, plot, ks, lo, hi, every):
        a, b = plot.window(lo, hi)
        self.send_response(200)
        self.send_header('Content-Type', 'text/csv')
        self.send_header('Content-Disposition', 'attachment; filename="waveforms.csv"')
        self.send_header('Transfer-Encoding', 'chunked')
        self.common()
        self.end_headers()

        def chunk(t):
            d = t.encode()
            self.wfile.write(b'%x\r\n%s\r\n' % (len(d), d))
        heads, cols = [plot.names[0]], [(0, False)]
        for k in ks:
            heads += [plot.names[k] + '.re', plot.names[k] + '.im'] if plot.complex else [plot.names[k]]
            cols += [(k, False), (k, True)] if plot.complex else [(k, False)]
        chunk(','.join(f'"{h}"' for h in heads) + '\n')
        for p in range(a, b, 20000 * every):
            e = min(p + 20000 * every, b)
            columns = [plot.column(k, p, e, im)[::every].tolist() for k, im in cols]
            chunk('\n'.join(','.join(map(repr, r)) for r in zip(*columns)) + '\n')
        self.wfile.write(b'0\r\n\r\n')

    def send_file(self, path):
        fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
        with os.fdopen(fd, 'rb') as f:
            st = os.fstat(f.fileno())
            if not stat.S_ISREG(st.st_mode):
                raise Problem(404, 'no such file')
            self.send_response(200)
            self.send_header('Content-Type', 'application/octet-stream')
            self.send_header('Content-Length', str(st.st_size))
            self.send_header('Content-Disposition', f'attachment; filename="{netlist.safe_name(path)}"')
            self.common()
            self.end_headers()
            left = st.st_size
            while left:
                b = f.read(min(1 << 20, left))
                if not b:
                    self.close_connection = True
                    break
                self.wfile.write(b)
                left -= len(b)

    def library(self, method, p, q):
        if not p and method == 'GET':
            return self.reply(library_list())
        if not p and method == 'POST':
            return self.reply(library_add(self.form()), 201)
        if p == ['search'] and method == 'GET':
            with lock:
                return self.reply(LIB.search(q.get('q', '')))
        if len(p) in (1, 2):
            f = LIB.find_file(p[0])
            if not f:
                raise Problem(404, 'no such library file')
            if len(p) == 1 and method == 'GET':
                return self.data(LIB.text(f).encode(), 'text/plain; charset=utf-8')
            if len(p) == 1 and method == 'DELETE':
                with library_lock():
                    keep(f)
                return self.reply({'deleted': f, 'note': 'an old version is kept on the server'})
            if len(p) == 2 and method == 'GET':
                s = LIB.scan(f)
                d = s.defs.get(p[1].lower())
                if not d:
                    raise Problem(404, 'no such model in this file')
                return self.data(s.slice(d['a'], d['b']).encode(), 'text/plain; charset=utf-8')
        raise Problem(404, 'not found')


class Server(http.server.ThreadingHTTPServer):
    def handle_error(self, request, client_address):
        if not isinstance(sys.exc_info()[1], ConnectionError):      # a client that hangs up is normal
            super().handle_error(request, client_address)

    daemon_threads = True
    request_queue_size = 64


def main():
    if not os.path.exists(ENGINE):
        sys.exit(f'engine not found: {ENGINE}')
    for out, src, opts in ((JAIL, 'jail.c', []), (TMPFILE, 'tmpfile.c', ['-shared', '-fPIC'])):
        src = os.path.join(HERE, src)
        if not os.path.exists(out) or os.path.getmtime(out) < os.path.getmtime(src):
            subprocess.run(['cc', '-O2', *opts, '-o', out, src], check=True)
    t = subprocess.run([JAIL, DATA, '10', '10', '1000', '/bin/true'], capture_output=True, text=True)
    if t.returncode:
        sys.exit('job isolation does not work on this machine, not starting: ' + t.stderr.strip())
    global own
    own = open(os.path.join(DATA, '.server'), 'w')
    try:
        fcntl.flock(own, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        sys.exit(f'another server is using {DATA}: give this one its own --data folder')
    if not LIB.files():
        for f in os.listdir(os.path.join(HERE, 'library-seed')):
            shutil.copy(os.path.join(HERE, 'library-seed', f), LIB.root)
    restore()
    srv = Server((cfg.host, cfg.port), Handler)
    for f in [worker] * cfg.workers + [cleaner]:
        threading.Thread(target=f, daemon=True).start()
    host = 'localhost' if cfg.host in ('127.0.0.1', '0.0.0.0') else cfg.host
    print(f'simulation server on http://{host}:{cfg.port}  ({cfg.workers} jobs at a time)', flush=True)
    print(f'access key: in {SHARED}/token', flush=True)

    def bye(*_):
        with lock:
            for p in running.values():
                p.terminate()
        os._exit(0)
    signal.signal(signal.SIGTERM, bye)
    signal.signal(signal.SIGINT, bye)
    srv.serve_forever()


main()
