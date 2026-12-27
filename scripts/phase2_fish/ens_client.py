"""Ensembl REST client: short timeouts, persistent retries (server is intermittently flaky), disk cache.
HTTP 200 and 404 are cached. 5xx / timeouts / connection errors are retried until budget runs out."""
import os, json, time, hashlib, urllib.request, urllib.error, random, threading

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE_DIR = os.path.join(BASE_DIR, 'data', 'cache')
os.makedirs(CACHE_DIR, exist_ok=True)
_lock = threading.Lock()
_last = [0.0]
STATS = {'calls': 0, 'ok': 0, '404': 0, 'fail': 0, 'cache': 0}

def _throttle(min_interval=0.08):
    with _lock:
        dt = time.time() - _last[0]
        if dt < min_interval:
            time.sleep(min_interval - dt)
        _last[0] = time.time()

def get(path, params=None, ctype='application/json', raw=False, budget_s=45, timeout=8, max_attempts=60):
    """Fetch URL; retry until success or budget_s elapsed. Returns (status, body). status 0 = failed."""
    qs = []
    if ctype:
        qs.append('content-type=' + ctype)
    if params:
        for k, v in params.items():
            qs.append(f'{k}={v}')
    url = 'https://rest.ensembl.org' + path + ('?' + '&'.join(qs) if qs else '')
    key = hashlib.sha1(url.encode()).hexdigest()[:20]
    fn = os.path.join(CACHE_DIR, f'{key}.json' if not raw else f'{key}.txt')
    meta_fn = fn + '.meta'
    if os.path.exists(fn) and os.path.exists(meta_fn):
        with _lock: STATS['cache'] += 1
        return int(open(meta_fn).read().strip() or '200'), open(fn, encoding='utf-8', errors='replace').read()
    t0 = time.time()
    attempt = 0
    while attempt < max_attempts and time.time() - t0 < budget_s:
        attempt += 1
        _throttle()
        with _lock: STATS['calls'] += 1
        try:
            req = urllib.request.Request(url, headers={
                'Accept': 'application/json' if ctype == 'application/json' else 'text/plain',
                'User-Agent': 'linc03112-fish-audit/1.0'})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                body = r.read().decode('utf-8', errors='replace')
                st = r.status
                open(fn, 'w', encoding='utf-8').write(body)
                open(meta_fn, 'w').write(str(st))
                with _lock: STATS['ok'] += 1
                return st, body
        except urllib.error.HTTPError as e:
            if e.code == 404:
                body = e.read().decode('utf-8', errors='replace')
                open(fn, 'w', encoding='utf-8').write(body); open(meta_fn, 'w').write('404')
                with _lock: STATS['404'] += 1
                return 404, body
            time.sleep(0.25 + random.random() * 0.5)
        except Exception:
            time.sleep(0.25 + random.random() * 0.5)
    with _lock: STATS['fail'] += 1
    return 0, ''
