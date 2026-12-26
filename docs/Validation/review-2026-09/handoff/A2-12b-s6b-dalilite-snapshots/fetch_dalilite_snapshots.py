#!/usr/bin/env python3
"""RUN 3 (B09 WP87, F378). Probes Internet Archive SNAPSHOTS for older DaliLite releases, keeps what is a real gzip / zip / compress / bzip2 archive (magic bytes), reads CHANGES / README / INSTALL / LICENCE / COPYING / the `DaliLite` script and the
Perl scripts as TEXT ONLY (python tarfile / zipfile in memory: nothing is extracted to disk, compiled or run) and reports whether any release prints `Query` / `Sbjct` to standard output.

History. Run 1 (F371) was defective (parallel requests -> HTTP 429 / refused connections counted as "not archived"). Run 2 asked politely and answered stage C completely (1539 HEAD probes = 404 for 77 release names x 20 bases; kept DaliLite_3.3 and
DaliLite.v4.1) but was stopped by the user after ~17 h: the candidate filter admitted every archive under the bases (7 multi-GB DALI database files, 0.35 MB/s, 900 s timeouts retried six times), the years of one URL resolved to the same capture,
the CDX of ekhidna.../dali/ was cut at limit=5000, nothing reached the console and no summary was written on interruption (returned/A2-12b-s6b-run2-STOPPED-notes.md, defects 1 - 9). Run 3 repairs all nine:
 1 candidate filter: the BASENAME must look like a DaliLite release (`dali.?lite` + archive extension; a looser `^dali...` + archive extension only if the size is known to be small); every rejected URL is logged once (REJECT);
 2 size guard: `--max-filesize 20M` (curl rc 63) AND a poll of the growing file (kills the GET above 20 MB even when the server sends no length), HEAD Content-Length above the cap skips the GET; final status TOO-LARGE, never retried;
 3 a timeout with data flowing (rc 28, HTTP 2xx, bytes > 0) is slow/huge, not unreachable: final status TIMEOUT, no retry; HEAD rc 28: at most one retry; other partial transfers (rc 92 / 56 / 18): at most one retry;
 4 stage D only for URLs whose probe KEPT an archive;
 5 captures are de-duplicated: stage D asks the CDX for the distinct content digests of the exact URL and fetches each distinct capture once (by its timestamp); without CDX rows the years are swept but a capture timestamp already fetched is skipped;
 6 CDX with showResumeKey / resumeKey pagination (limit 5000 per page), two queries per base (everything except 404 / query strings, and archive extensions only), `TRUNCATED` in the log if the page cap is reached;
 7 progress: every log line goes to the console (in_container.sh tees it to out/fetch.log) and a PROGRESS line every 25 requests;
 8 summary: report.txt / summary.json (SUMMARY line) rewritten after every stage, every 25 requests and after every kept archive; each kept archive is inspected the moment it is kept; SIGTERM / SIGINT write the summary and exit (run.sh uses `docker run --init`);
 9 run.sh packs out/ without out/found (third-party archives: academic licence, public repository, GitHub 100 MB limit) and without .tmp files.
New in run 3 (what the run-2 data shows is still missing): (a) PAGE LEADS: the 200 text pages that the CDX lists under the bases and whose path names DaliLite / download / licence / README (e.g. `~holm/DaliLite/dalilicence` 2001, `dali_lite/downloads` 2005,
`downloads/download.html` 2017) are fetched at their exact capture and their links followed one level (they may name release archives the name list does not know); (b) the Helsinki directory layout `dali_lite/downloads/v1 ... v5/`, `old/`, `/downloads/`,
`/software/` as extra bases and the release names 4.0 / 4.1 / 5.0, `DaliLite.v1` / `.v5`; (c) the 1539 (base, name) pairs that run 2 answered 404 are not asked again (run2_known_404.txt; DALI_REPROBE=1 asks them again).
RUN 5 (B09 WP92, DALI_MODE=run5): the two DaliLite.pdf that run 4 downloaded but could not read (pdftotext + an own decoder; run5_pdfs.tsv) and the hosts that the pages of runs 3 / 4 link to and no run asked (run5_bases.tsv: CDX prefixes + name matrix).
Requests are serial, >= DALI_DELAY seconds apart (default 2.5), retried with back-off 30 s ... 15 min on 429 / 5xx / connection faults; every request is OK / NOT-FOUND / FAILED / TOO-LARGE / TIMEOUT and FAILED is never read as "not archived".
RUN 6 REPAIRS (B09 WP94, F385; found in the user's run 6, which spent ~33 min on each malformed link such as `.../casp5.html ` and `.../Andreas Heger`: curl answers rc=3 at once, the old code retried every rc != 0 seven
times with pauses 30 ... 900 s): (1) every href is NORMALISED before it is queued (whitespace / control / no-break space stripped, spaces and other illegal characters percent-encoded, valid %XX kept, fragment dropped, scheme / host /
port kept; the raw href stays in the log: `LINK-NORMALISED` / `BADHREF` / `CANDIDATE ... (href '...')`); (2) curl return codes are CLASSIFIED: rc 1 / 3 / 4 (bad URL, unsupported protocol) = final `BADURL` at once; rc 5 / 6 (cannot resolve):
2 retries, then `UNRESOLVED`; every other transient answer (5xx, 429, 000, rc 7 / 28 / 35 / 52 / 55 / 56 ...) at most 3 retries (30 / 60 / 120 s, about 3.5 min of back-off) and then `GIVEUP`; GIVEUP and UNRESOLVED are UNANSWERED items: counted in the
SUMMARY (`gaveup= unresolved= badurl=`), listed in out/run6_gaveup.txt, never read as "not archived" and re-asked by the resume; 8 GIVEUPs in a row stop the run (network down; `./run.sh run6 resume` continues);
(3) RESUME (`DALI_RESUME=1`, `./run.sh run6 resume`): the previous run's logs / pages / CDX files are read from out/prev_run*/, every request that has a FINAL answer there (200 page whose text was saved, 404, BADURL, TOO-LARGE, ...) is not asked
again (`RESUMED-SKIP`), the links of saved pages are followed again from their saved text, only unanswered / GIVEUP / 000 / 5xx requests are asked; (4) a crash of the script is logged (`CRASH`) and the summary written, so that the zip is complete.
RUN 7 (B09 WP95, DALI_MODE=run7): asks ONLY what run 6 left unanswered or unasked (run7_pages.tsv, derived from the returned run-6 archive by analyse_dalilite_snapshots_run4.py --run6-full --emit-run7): part `u` = the NORMALISED
form of the link that curl refused in run 6 and that no run asked repaired (`.../templates/tuomas/Andreas Heger`; the other refused link `.../~holm/casp5.html ` was asked and read by run 4; the old script never sent either), part `f` = the links of run-6 pages that name the Holm group hosts or a Dali / Holm / FSSP path and that
no run asked (the frontier); then the links of every NEWLY read page that pass the same filter, to a fixed point (rounds, URLs known to runs 2 - 6 in run7_asked.txt.gz are skipped, no cap below 3000: `CAPPED` would be logged and counted);
archive-looking links are probed by HEAD as in run 6; pages are saved as out/pages/r6_7r<round><part>*.txt. SUMMARY carries `run7_listed= run7_read= run7_not_read= run7_rounds= run7_capped=`.
Neutral User-Agent `Seqeron-review/1.0`; no account data. Usage: fetch_dalilite_snapshots.py OUTDIR"""
import hashlib, io, json, os, re, signal, subprocess, sys, tarfile, time, urllib.parse, zipfile

UA = 'Seqeron-review/1.0'
out = sys.argv[1]
for d in ('found', 'inspect', 'listings', 'cdx', 'pages'):
    os.makedirs(f'{out}/{d}', exist_ok=True)
logf = open(f'{out}/requests.log', 'a')
DELAY = float(os.environ.get('DALI_DELAY', '2.5'))
SCALE = float(os.environ.get('DALI_BACKOFF_SCALE', '1'))     # 1 in the package; the self-test uses a small number
MAX_RETRIES = int(os.environ.get('DALI_MAX_RETRIES', '3'))                                # transient answers: at most 3 retries (30 + 60 + 120 s of back-off), then GIVEUP
BACKOFF = [30 * SCALE, 60 * SCALE, 120 * SCALE]
URL_BUDGET = 420 * SCALE                                                                  # no URL may cost more than this many seconds (requests + back-off) before GIVEUP
ABORT_STREAK = int(os.environ.get('DALI_ABORT_STREAK', '8'))                              # this many GIVEUP / UNRESOLVED in a row = the network is down: stop (resume continues)
RESUME = bool(os.environ.get('DALI_RESUME'))
ARCHIVE = os.environ.get('DALI_ARCHIVE_HOST', 'https://web.archive.org')       # self-test only: a local mock of the archive
CAP = int(os.environ.get('DALI_MAX_BYTES', str(20 * 1024 * 1024)))               # largest file that is downloaded (the real releases are 0.8 - 1.4 MB)
CDX_LIMIT = int(os.environ.get('DALI_CDX_LIMIT', '5000'))
CDX_MAX_PAGES = int(os.environ.get('DALI_CDX_PAGES', '12'))
GET_TIME = int(os.environ.get('DALI_GET_TIME', '600'))
KNOWN_404 = os.environ.get('DALI_KNOWN_404', os.path.join(os.path.dirname(os.path.abspath(out)), 'run2_known_404.txt'))
T0 = time.time()
counter = [0]
stats = {'ok': 0, 'notfound': 0, 'failed': 0, 'toolarge': 0, 'timeout': 0, 'badurl': 0, 'gaveup': 0, 'unresolved': 0}
gaveup_list = []      # (status, url, rc, http, stage): unanswered items, listed in out/run6_gaveup.txt
last_request = [0.0]
giveup_streak = [0]
stage = ['init']
report_lines = {}     # archive name -> report line
state = {'cdx_truncated': [], 'rejected': 0, 'pages': 0, 'skipped_known': 0, 'same_capture': 0, 'external_dali_links': []}
kept = {}             # sha256 -> (name, snap, final, magic, size)
tried = set()
captures_done = {}    # (url, ts) -> result
candidates = {}       # url -> why
cdx_ok = [False]      # did the last CDX query get an answer
rejected = set()
pages_seen = {}       # (url, ts) -> text
version_mentions = {}


class Stopped(BaseException):
    pass


def on_signal(signum, _frame):
    raise Stopped(signal.Signals(signum).name)


signal.signal(signal.SIGTERM, on_signal)
signal.signal(signal.SIGINT, on_signal)


def log(msg):
    logf.write(msg + '\n')
    logf.flush()
    print(msg, flush=True)


# ---- URL hygiene (WP94): normalise every href before it is queued; never let a malformed URL reach the retry loop -----------------------------------------------------------------------------------
_EDGE = ''.join(chr(c) for c in list(range(0, 33)) + list(range(127, 161))) + '​‌‍‎‏    　﻿'
_SAFE = set('ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789-._~:/?&=+,;@!$\'()*')
_AUTH_OK = re.compile(r"^[A-Za-z0-9._~%!$&'()*+,;=:@\[\]-]*$")


def _pct(c):
    try:
        b = c.encode('latin-1') if ord(c) < 256 else c.encode('utf-8')
    except UnicodeError:
        b = c.encode('utf-8', 'replace')
    return ''.join('%%%02X' % x for x in b)


def normalize_url(raw):
    """A URL that curl accepts, or None when it cannot be repaired. Strips surrounding whitespace / control / no-break-space characters, drops the fragment and inner tabs / newlines, percent-encodes spaces and
    every other illegal character of the path / query (a valid %XX escape is kept, a lone % becomes %25), keeps scheme, host and port; an authority with an illegal character or a port above 65535 is not repairable (None)."""
    if raw is None:
        return None
    s = raw.strip(_EDGE).split('#', 1)[0]
    s = re.sub(r'[\t\r\n]', '', s)
    if not s:
        return None
    m = re.match(r'^([A-Za-z][A-Za-z0-9+.-]*):(//)?([^/?]*)(.*)$', s, re.S)
    if m and m.group(2):
        scheme, auth, rest = m.group(1), m.group(3), m.group(4)
        hostport = auth.rsplit('@', 1)[-1]
        pm = re.search(r':(\d*)$', hostport) if not hostport.endswith(']') else None
        if not auth or not _AUTH_OK.match(auth) or not hostport.strip(':') or (pm and pm.group(1) and int(pm.group(1)) > 65535):
            return None
        head = f'{scheme}://{auth}'
    else:
        head, rest = '', s
    out_ = []
    i = 0
    while i < len(rest):
        c = rest[i]
        if c == '%' and re.fullmatch(r'%[0-9A-Fa-f]{2}', rest[i:i + 3]):
            out_.append(rest[i:i + 3])
            i += 3
            continue
        out_.append(c if c in _SAFE else _pct(c))
        i += 1
    return head + ''.join(out_)


def uparse(u):
    """urllib.parse.urlparse that never raises (a malformed IPv6 host raised ValueError and would have killed the run)."""
    try:
        return urllib.parse.urlparse(u)
    except ValueError:
        return urllib.parse.ParseResult('', '', '', '', '', '')


def safe_name(s, n=80):
    """A file-name part: unusual characters -> _, at most n characters (a long link must not raise `File name too long`)."""
    return re.sub(r'[^A-Za-z0-9._-]', '_', s)[:n]


BADURL_RC = {1, 3, 4, 43}          # curl: unsupported protocol / URL malformed / feature not built in / bad function argument: retrying cannot help
UNRESOLVED_RC = {5, 6}             # could not resolve proxy / host
HTTP_TRANSIENT = ('429', '000', '')


def decide(rc, http, size, head):
    """The FINAL status of one curl attempt, or None when the answer is transient (to be retried within the cap): TOO-LARGE (rc 63), TIMEOUT (rc 28 with data flowing), BADURL, OK (2xx / 3xx), NOT-FOUND (4xx)."""
    data_flowing = (not head) and http.startswith('2') and size > 0
    if rc == 63:
        return 'TOO-LARGE'
    if rc == 28 and data_flowing:
        return 'TIMEOUT'
    if rc in BADURL_RC or rc == -2:
        return 'BADURL'
    if rc != 0:
        return None
    if http.startswith('5') or http in HTTP_TRANSIENT:
        return None
    return 'OK' if http[:1] in ('2', '3') else 'NOT-FOUND'


def retry_cap(rc, http, size, head):
    """How many retries this kind of failure gets before GIVEUP (UNRESOLVED for an unresolvable host)."""
    if rc in UNRESOLVED_RC:
        return 2
    if rc == 2:
        return 1
    if (rc not in (0, 28) and (not head) and http.startswith('2') and size > 0) or (rc == 28 and head):
        return 1                                                  # the connection broke with data flowing / a HEAD timed out on a redirect: one more try
    return MAX_RETRIES


# ---- RESUME: what the previous run(s) already answered (out/prev_run*/ built by run.sh from the previous ./out) ------------------------------------------------------------------------------------
resume = {'final': {}, 'pages': {}, 'data': set(), 'cdx_done': set(), 'dirs': [], 'prev_requests': 0, 'skipped': 0}


def rkey(url):
    """Resume key of a request URL: an archive URL without its scheme / host (`/web/<when>id_/<url>`, `/cdx/...`), so that a resume keeps working when the archive is reached by another name (the self-test uses a different local port)."""
    return re.sub(r'^https?://[^/]+(?=/(?:web|cdx)/)', '', url)


def load_resume():
    import glob
    dirs = sorted(glob.glob(os.path.join(out, 'prev_run*')), key=lambda d: int(re.sub(r'\D', '', os.path.basename(d)) or 0))
    resume['dirs'] = dirs
    last = None
    for d in dirs:
        rl = os.path.join(d, 'requests.log')
        if os.path.exists(rl):
            for line in open(rl, errors='replace'):
                line = line.rstrip('\n')
                if line.startswith('REQ '):
                    p = line.split('\t')
                    if len(p) < 8:
                        continue
                    kv = dict(x.split('=', 1) for x in p[3:] if '=' in x)
                    try:
                        rc, size = int(kv.get('rc', '-1')), int(kv.get('bytes', '0') or 0)
                    except ValueError:
                        continue
                    resume['prev_requests'] += 1
                    key = (p[1], rkey(p[2]))
                    st = decide(rc, kv.get('http', ''), size, p[1] == 'HEAD')
                    resume['final'][key] = dict(status=st, http=kv.get('http', ''), final=kv.get('final', ''), ctype=kv.get('type', ''), size=size) if st else None
                    last = key
                elif line.startswith('RESULT ') and last:
                    m = re.match(r'^RESULT (\S+) (.*?) rc=(-?\d+) http=(\S*)', line)
                    if m and rkey(m.group(2)) == last[1]:
                        if m.group(1) in ('TOO-LARGE', 'TIMEOUT', 'BADURL'):
                            prev = resume['final'].get(last) or dict(http=m.group(4), final='', ctype='', size=0)
                            resume['final'][last] = dict(prev, status=m.group(1))
                        else:
                            resume['final'][last] = None                       # FAILED / GIVEUP / UNRESOLVED: asked again
                elif line.startswith('PAGE-DATA '):
                    m = re.match(r'^PAGE-DATA (\S+) (\S+) sha256=', line)
                    if m:
                        resume['data'].add((m.group(1), m.group(2)))
                elif line.startswith('CDX '):
                    m = re.match(r'^CDX (.*): (\d+) rows(?: \(resumed[^)]*\))?$', line)
                    if m:
                        resume['cdx_done'].add(m.group(1))
        for fn in glob.glob(os.path.join(d, 'pages', '*.txt')):
            try:
                with open(fn, errors='replace') as f:
                    h = f.readline().rstrip('\n').split('\t')
            except OSError:
                continue
            if len(h) >= 2:
                resume['pages'][(h[0], h[1])] = fn
    answered = sum(1 for v in resume['final'].values() if v)
    log(f'RESUME {len(dirs)} previous part(s) {[os.path.basename(d) for d in dirs]}: {resume["prev_requests"]} requests read, {answered} URLs with a final answer, {len(resume["pages"])} saved pages, {len(resume["data"])} PAGE-DATA, '
        f'{len(resume["cdx_done"])} complete CDX queries; everything else is asked again')


def resume_answer(method, url):
    return resume['final'].get((method, rkey(url))) if RESUME else None


def write_summary(final=False):
    """report.txt (SUMMARY line + one line per kept archive), summary.json, found_index.tsv: rewritten as things happen."""
    head = (f'SUMMARY{" FINAL" if final else " (in progress)"} stage={stage[0]} elapsed_s={int(time.time() - T0)} requests={counter[0]} ok={stats["ok"]} notfound={stats["notfound"]} failed={stats["failed"]} '
            f'toolarge={stats["toolarge"]} timeout={stats["timeout"]} archives_kept={len(kept)} rejected_candidates={state["rejected"]} text_pages={state["pages"]} skipped_known_404={state["skipped_known"]} '
            f'same_capture_skips={state["same_capture"]} cdx_truncated={len(state["cdx_truncated"])} run4_not_read={state.get("run4_not_read", 0)} run4_capped={state.get("run4_capped", 0)} '
            f'run5_pdfs={state.get("run5_pdfs", 0)} run5_pdfs_read={state.get("run5_pdfs_read", 0)} run5_capped={state.get("run5_capped", 0)} '
            f'run6_listed={state.get("run6_listed", 0)} run6_read={state.get("run6_read", 0)} run6_not_read={state.get("run6_not_read", 0)} run6_capped={state.get("run6_capped", 0)} run6_parts={",".join(state.get("run6_parts", [])) or "-"} '
            f'run7_listed={state.get("run7_listed", 0)} run7_read={state.get("run7_read", 0)} run7_not_read={state.get("run7_not_read", 0)} run7_rounds={state.get("run7_rounds", 0)} run7_capped={state.get("run7_capped", 0)} '
            f'badurl={stats["badurl"]} gaveup={stats["gaveup"]} unresolved={stats["unresolved"]} resumed_skipped={resume["skipped"]} prev_parts={len(resume["dirs"])} prev_requests={resume["prev_requests"]}')
    with open(f'{out}/report.txt', 'w') as f:
        f.write(head + '\n')
        for n in sorted(report_lines):
            f.write(report_lines[n] + '\n')
    with open(f'{out}/summary.json', 'w') as f:
        json.dump({'final': final, 'stage': stage[0], 'elapsed_s': int(time.time() - T0), 'requests': counter[0], **stats, **{k: v for k, v in state.items()}, 'kept': len(kept), 'candidates': candidates,
                   'version_mentions': {k: sorted(v) for k, v in version_mentions.items()}}, f, indent=1)
    with open(f'{out}/run6_gaveup.txt', 'w') as f:       # unanswered items (no answer after the capped retries): NOT evidence of absence; `./run.sh run6 resume` asks them again
        f.write('# status\turl\trc\thttp\tstage\n')
        for g in gaveup_list:
            f.write('\t'.join(str(x) for x in g) + '\n')
    with open(f'{out}/found_index.tsv', 'w') as f:
        f.write('name\tsha256\tbytes\tmagic\tsnapshot\tfinal\n')
        for sha, (name, snap, final_url, m, size) in sorted(kept.items(), key=lambda kv: kv[1][0]):
            f.write(f'{name}\t{sha}\t{size}\t{m}\t{snap}\t{final_url}\n')


def pace():
    wait = DELAY - (time.time() - last_request[0])
    if wait > 0:
        time.sleep(wait)
    last_request[0] = time.time()


def once(url, dest=None, head=False, max_time=240, cap=None):
    """One curl attempt (follows redirects). Returns dict(rc, http, final, ctype, size, retry_after, clen, err, killed). A GET is polled: it is killed when the file grows above `cap`."""
    nu = normalize_url(url) if re.search(r'[^A-Za-z0-9\-._~:/?&=+,;@!$\'()*%]', url) else url      # only a URL with an illegal character is rewritten (valid ones, e.g. the CDX queries, are sent as they are)
    if nu is None:
        return dict(rc=3, http='000', final='', ctype='', size=0, retry_after=0, clen=0, err='URL cannot be normalised: not requested', killed=None)
    url = nu
    pace()
    cmd = ['curl', '-sS', '-g', '-L', '-A', UA, '--connect-timeout', '25', '--max-time', str(max_time), '--max-redirs', '8', '-D', '-', '-w', '\n@@%{http_code}|%{url_effective}|%{content_type}|%{size_download}']
    if head:
        cmd.insert(1, '-I')
    else:
        cmd += ['--max-filesize', str(cap or CAP), '-o', dest or '/dev/null']
    cmd.append(url)
    killed = None
    so = se = ''
    p = None
    try:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, errors='replace')
        t0 = time.time()
        while True:
            try:
                so, se = p.communicate(timeout=0.5)
                break
            except subprocess.TimeoutExpired:
                if not head and dest and os.path.exists(dest) and os.path.getsize(dest) > (cap or CAP):
                    killed = 'TOO-LARGE'
                elif time.time() - t0 > max_time + 20:
                    killed = 'TIMEOUT'
                if killed:
                    p.kill()
                    so, se = p.communicate()
                    break
    except (OSError, ValueError) as e:      # ValueError: an embedded NUL in the argument; OSError: curl cannot be started
        return dict(rc=-2 if isinstance(e, ValueError) else -1, http='000', final='', ctype='', size=0, retry_after=0, clen=0, err=f'EXCEPTION {type(e).__name__} {e}', killed=None)
    finally:
        if p is not None and p.poll() is None:
            p.kill()
            p.wait()
    so = so or ''
    tail = so.split('@@')[-1] if '@@' in so else ''
    parts = (tail.split('|') + ['', '', '', ''])[:4]
    http = parts[0] if parts[0].strip() else (re.findall(r'(?m)^HTTP/\S+ (\d{3})', so) or ['000'])[-1]
    size = int(parts[3]) if parts[3].strip().isdigit() else (os.path.getsize(dest) if dest and os.path.exists(dest) else 0)
    ra = re.findall(r'(?im)^retry-after:\s*(\d+)', so)
    cl = re.findall(r'(?im)^content-length:\s*(\d+)', so)
    rc = p.returncode if p is not None else -1
    if killed == 'TOO-LARGE':
        rc = 63
    elif killed == 'TIMEOUT':
        rc = 28
    return dict(rc=rc, http=http, final=parts[1], ctype=parts[2], size=size, retry_after=int(ra[-1]) if ra else 0, clen=int(cl[-1]) if cl else 0, err=(se or '').strip()[:120], killed=killed)


def fetch(url, dest=None, head=False, max_time=240, cap=None):
    """Polite request: serial, delayed, retried with a CAPPED back-off. Returns dict(status, http, final, ctype, size, clen, ts); status is OK (2xx / 3xx resolved), NOT-FOUND (4xx), BADURL (curl rc 1 / 3 / 4: final at once),
    TOO-LARGE (above the cap, final), TIMEOUT (rc 28 with data flowing, final), UNRESOLVED (rc 5 / 6 after 2 retries) or GIVEUP (transient answers after 3 retries: 30 / 60 / 120 s). UNRESOLVED / GIVEUP are NOT answers."""
    ans = resume_answer('HEAD' if head else 'GET', url)
    if ans and (ans['status'] == 'BADURL' or (head and (ans['status'] in ('NOT-FOUND', 'TOO-LARGE', 'TIMEOUT') or (ans['status'] == 'OK' and 'html' in ans['ctype'].lower())))):
        resume['skipped'] += 1
        log(f'RESUMED-SKIP {"HEAD" if head else "GET"} {url} status={ans["status"]} http={ans["http"]} (final answer of a previous part)')
        ts = (re.search(r'/web/(\d{14})id_/', ans['final'] or '') or [None, ''])[1]
        return dict(status=ans['status'], http=ans['http'], final=ans['final'], ctype=ans['ctype'], size=ans['size'], clen=0, ts=ts)
    r = None
    t_start = time.time()
    for attempt in range(MAX_RETRIES + 2):
        counter[0] += 1
        rid = counter[0]
        r = once(url, dest, head, max_time, cap)
        log(f'REQ {rid}\t{"HEAD" if head else "GET"}\t{url}\trc={r["rc"]}\thttp={r["http"]}\tfinal={r["final"]}\ttype={r["ctype"]}\tbytes={r["size"]}\tattempt={attempt}\t{r["err"]}')
        if counter[0] % 25 == 0:
            log(f'PROGRESS stage={stage[0]} requests={counter[0]} elapsed={int(time.time() - T0)}s ok={stats["ok"]} notfound={stats["notfound"]} failed={stats["failed"]} kept={len(kept)}')
            write_summary()
        ts = (re.search(r'/web/(\d{14})id_/', r['final'] or '') or [None, ''])[1]
        res = dict(status='', http=r['http'], final=r['final'], ctype=r['ctype'], size=r['size'], clen=r['clen'], ts=ts)
        st = decide(r['rc'], r['http'], r['size'], head)
        if st:
            res['status'] = st
            giveup_streak[0] = 0
            stats[{'OK': 'ok', 'NOT-FOUND': 'notfound', 'TOO-LARGE': 'toolarge', 'TIMEOUT': 'timeout', 'BADURL': 'badurl'}[st]] += 1
            if st in ('TOO-LARGE', 'TIMEOUT', 'BADURL'):
                log(f'RESULT {st} {url} rc={r["rc"]} http={r["http"]} bytes={r["size"]}')
            return res
        pause = BACKOFF[min(attempt, len(BACKOFF) - 1)]
        if r['retry_after']:
            pause = max(pause, min(r['retry_after'], BACKOFF[-1]))           # Retry-After is honoured up to the largest back-off step: a stuck URL never costs more than a few minutes
        if attempt >= retry_cap(r['rc'], r['http'], r['size'], head) or time.time() - t_start + pause > URL_BUDGET:
            break
        log(f'BACKOFF {pause}s after rc={r["rc"]} http={r["http"]} (retry {attempt + 1} of at most {retry_cap(r["rc"], r["http"], r["size"], head)})')
        time.sleep(pause)
    final_status = 'UNRESOLVED' if r['rc'] in UNRESOLVED_RC else 'GIVEUP'
    stats['failed'] += 1
    stats['unresolved' if final_status == 'UNRESOLVED' else 'gaveup'] += 1
    gaveup_list.append((final_status, url, r['rc'], r['http'], stage[0]))
    res = dict(status=final_status, http=r['http'], final=r['final'], ctype=r['ctype'], size=r['size'], clen=r['clen'], ts='')
    log(f'RESULT {final_status} {url} rc={r["rc"]} http={r["http"]} (UNANSWERED: listed in run6_gaveup.txt, asked again by `run.sh run6 resume`)')
    write_summary()
    giveup_streak[0] += 1
    if giveup_streak[0] >= ABORT_STREAK:
        raise Stopped('NETWORK-DOWN')
    return res


def magic(path):
    try:
        b = open(path, 'rb').read(512)
    except OSError:
        return 'none'
    if b[:2] == b'\x1f\x8b': return 'gzip'
    if b[:4] == b'PK\x03\x04': return 'zip'
    if b[:2] == b'\x1f\x9d': return 'compress'
    if b[:3] == b'BZh': return 'bzip2'
    if b[257:262] == b'ustar': return 'tar'
    if re.match(rb'\s*<', b) or b'<html' in b.lower(): return 'html'
    return 'other'


VERSIONS = ['1.0', '1.1', '1.2', '2.0', '2.1', '2.2', '2.3', '2.4', '2.4.1', '2.4.2', '2.4.3', '2.4.4', '2.4.5', '3.0', '3.1', '3.2', '3.3']
NAMES = []
for v in VERSIONS:
    NAMES += [f'DaliLite_{v}.tar.gz', f'DaliLite.v{v}.tar.gz', f'DaliLite-{v}.tar.gz', f'DaliLite_{v}.tgz']
NAMES += ['DaliLite.tar.gz', 'DaliLite.zip', 'DaliLite.tgz', 'DaliLite.tar.Z', 'dalilite.tar.gz', 'DaliLite_old.tar.gz', 'DaliLite.v2.tar.gz', 'DaliLite.v3.tar.gz', 'DaliLite.v4.tar.gz']
NEW_NAMES = []         # run 3: the releases after 3.3 and the major-version names
for v in ('4.0', '4.1', '5.0'):
    NEW_NAMES += [f'DaliLite_{v}.tar.gz', f'DaliLite.v{v}.tar.gz', f'DaliLite-{v}.tar.gz', f'DaliLite_{v}.tgz']
NEW_NAMES += ['DaliLite.v1.tar.gz', 'DaliLite.v5.tar.gz']
OLD_BASES = ['http://www.ebi.ac.uk/~holm/DaliLite/', 'http://www.ebi.ac.uk/~holm/', 'http://www.ebi.ac.uk/dali/DaliLite/', 'http://www.ebi.ac.uk/DaliLite/', 'http://www.ebi.ac.uk/dali/', 'http://ekhidna.biocenter.helsinki.fi/dali_lite/downloads/',
             'http://ekhidna.biocenter.helsinki.fi/dali_lite/', 'http://ekhidna.biocenter.helsinki.fi/dali/', 'http://ekhidna.biocenter.helsinki.fi/dali/DaliLite/', 'http://ekhidna.biocenter.helsinki.fi/DaliLite/',
             'http://ekhidna2.biocenter.helsinki.fi/dali/', 'http://ekhidna2.biocenter.helsinki.fi/dali/downloads/', 'http://ekhidna2.biocenter.helsinki.fi/dali_lite/downloads/', 'http://www.bioinformatics.org/dali/',
             'http://www.bioinformatics.org/project/', 'ftp://ftp.ebi.ac.uk/pub/databases/dali/', 'http://ftp.ebi.ac.uk/pub/databases/dali/', 'ftp://ftp.ebi.ac.uk/pub/software/dali/', 'http://ftp.ebi.ac.uk/pub/software/dali/', 'http://www.embl-ebi.ac.uk/DaliLite/']
# run 2 found the release at ekhidna.../dali_lite/downloads/v3/DaliLite.tar.gz: the version directories were not probed
NEW_BASES = [f'http://ekhidna.biocenter.helsinki.fi/dali_lite/downloads/{d}/' for d in ('v1', 'v2', 'v3', 'v4', 'v5', 'old')] + ['http://ekhidna.biocenter.helsinki.fi/downloads/', 'http://ekhidna.biocenter.helsinki.fi/software/']
BASES = OLD_BASES + NEW_BASES
YEARS = list(range(2002, 2014))
LEADS = ['http://www.ebi.ac.uk/~holm/DaliLite', 'http://www.ebi.ac.uk/~holm/DaliLite/', 'http://www.ebi.ac.uk/dali/DaliLite/', 'http://www.ebi.ac.uk/DaliLite/', 'http://www.ebi.ac.uk/~holm/',
         'http://ekhidna.biocenter.helsinki.fi/dali_lite/', 'http://ekhidna.biocenter.helsinki.fi/dali_lite/downloads/', 'http://ekhidna.biocenter.helsinki.fi/downloads', 'http://ekhidna.biocenter.helsinki.fi/software']
if os.environ.get('DALI_QUICK'):                       # self-test only
    NAMES, NEW_NAMES, BASES, OLD_BASES, NEW_BASES, YEARS, LEADS = NAMES[:2], NEW_NAMES[:1], BASES[:3] + BASES[5:6], BASES[:3], BASES[5:6], YEARS[:2], LEADS[:2]

ARCHIVE_EXT = re.compile(r'\.(tar\.gz|tgz|tar|zip|tar\.Z|Z|gz|tar\.bz2|bz2)$', re.I)
STRICT_NAME = re.compile(r'dali.?lite', re.I)
LOOSE_NAME = re.compile(r'^dali', re.I)
KNOWN_DB = re.compile(r'^(DAT|dump|GTG|AF-Digest|benchmark|pdb_and_scope|pdb90|DaliQuiz|dalicon)\b', re.I)       # database / data files of the DALI server: never a release
TEXT_EXT = re.compile(r'\.(gif|png|jpe?g|ico|css|js|pdf|ps|pdb|brk|swf|xml|tar|gz|tgz|zip|Z|bz2)$', re.I)
PAGE_PATH = re.compile(r'dali.?lite|download|licen[cs]e|readme|install|software|dali_lite', re.I)
print_plan = (f'PLAN run 3: delay {DELAY}s, cap {CAP} bytes, bases={len(BASES)} ({len(NEW_BASES)} new), names={len(NAMES)} (+{len(NEW_NAMES)} new), years={len(YEARS)}, '
              f'CDX limit {CDX_LIMIT} x {CDX_MAX_PAGES} pages, known 404 file {KNOWN_404}')


def candidate_kind(url):
    """'strict' (DaliLite release name), 'loose' (starts with dali) or None; logs every rejected archive-like URL once."""
    path = urllib.parse.unquote(url.split('?')[0].split('#')[0])
    base = os.path.basename(path.rstrip('/'))
    if not ARCHIVE_EXT.search(base):
        return None
    if STRICT_NAME.search(base):
        return 'strict'
    if LOOSE_NAME.search(base) and not KNOWN_DB.search(base):
        return 'loose'
    if url not in rejected:
        rejected.add(url)
        state['rejected'] += 1
        log(f'REJECT {url} (basename {base!r} is not a DaliLite release name)')
    return None


def snap_url(when, url):
    return f'{ARCHIVE}/web/{when}id_/{normalize_url(url) or url}'


def fetch_text(url, tag, cap=5_000_000):
    dest = f'{out}/listings/{hashlib.sha1(url.encode()).hexdigest()[:10]}_{tag}.html'
    r = fetch(url, dest=dest, max_time=120, cap=cap)
    text = ''
    if r['status'] == 'OK':
        try:
            text = open(dest, 'rb').read(2_000_000).decode('latin-1')
        except OSError:
            pass
    return r, text


RAW_HREF = {}          # normalised link -> the raw href as written on the page (the log keeps both: the proof stays traceable)


def links_of(text, base_final):
    """The links of a page, NORMALISED (see normalize_url): surrounding whitespace stripped, spaces / illegal characters percent-encoded, fragment dropped. The raw href is logged when it differs (`LINK-NORMALISED`),
    one that cannot be repaired is logged (`BADHREF`) and dropped from the queue, never retried."""
    res = []
    m = re.search(r'/web/\d+id_/(https?://[^ ]+)$', base_final or '')
    origin = m.group(1) if m else ''
    for raw in re.findall(r'(?:href|src)\s*=\s*["\']([^"\']+)["\']', text, re.I):
        h = raw.strip(_EDGE).split('#')[0]
        if not h or h.startswith(('mailto:', 'javascript:', 'data:', 'tel:')):
            continue
        h = re.sub(r'^(?:https?://web\.archive\.org)?/web/\d+(?:id_|if_|im_)?/', '', h)
        try:
            joined = urllib.parse.urljoin(origin, h) if origin and not re.match(r'^[a-z]+://', h) else h
        except ValueError:
            joined = h
        n = normalize_url(joined)
        if n is None:
            state['badhref'] = state.get('badhref', 0) + 1
            log(f'BADHREF {raw!r} (cannot be normalised: not queued) on {origin}')
            continue
        if n != joined or raw != raw.strip():
            if n not in RAW_HREF:
                state['href_normalised'] = state.get('href_normalised', 0) + 1
                log(f'LINK-NORMALISED {raw!r} -> {n} (on {origin})')
        RAW_HREF.setdefault(n, raw)
        res.append(n)
    return res


def raw_note(h):
    r = RAW_HREF.get(h)
    return f' (raw href {r!r})' if r is not None and r != h else ''


def note_versions(src, text):
    vs = set(re.findall(r'DaliLite[ _.-]*v?\.?\s*(\d+(?:\.\d+)+)', text))
    if vs:
        version_mentions[src] = vs


def follow_links(text, final, why, page_queue):
    for h in links_of(text, final):
        if candidate_kind(h):
            if candidates.setdefault(h, why) is why:
                log(f'CANDIDATE {h} <- {why}{raw_note(h)}')
        elif page_queue is not None and not TEXT_EXT.search(h.split('?')[0]) and '?' not in h and PAGE_PATH.search(h) and re.match(r'https?://', h):
            page_queue.setdefault(h, why)


# ---- CDX (resumeKey pagination) -----------------------------------------------------------------------------------------------------------------------------------------------------------------
def flt(field, regex):
    return 'filter=' + urllib.parse.quote(f'{field}:{regex}', safe='')


def cdx(params, tag, label):
    """All rows (timestamp, statuscode, mimetype, digest, original) of a CDX query, paginated by resumeKey; TRUNCATED when the page cap stops it. Raw text saved as cdx/<tag>.txt."""
    rows = []
    key = ''
    if RESUME and label in resume['cdx_done']:                        # a complete CDX query of a previous part: its rows are read from the saved file, nothing is asked
        for d in reversed(resume['dirs']):
            fn = f'{d}/cdx/{tag}.txt'
            if os.path.exists(fn):
                lines_ = open(fn, errors='replace').read().split('\n')
                for line in lines_:
                    f_ = line.split(None, 4)
                    if len(f_) == 5:
                        rows.append(tuple(f_))
                open(f'{out}/cdx/{tag}.txt', 'w').write('\n'.join(l for l in lines_ if l.strip()) + '\n')
                cdx_ok[0] = True
                resume['skipped'] += 1
                log(f'CDX {label}: {len(rows)} rows (resumed from {os.path.basename(d)}: not asked again)')
                return rows
        rows = []
    raw = open(f'{out}/cdx/{tag}.txt', 'w')
    ok = False
    cdx_ok[0] = False
    for page in range(CDX_MAX_PAGES):
        q = f'{ARCHIVE}/cdx/search/cdx?{params}&output=txt&fl=timestamp,statuscode,mimetype,digest,original&limit={CDX_LIMIT}&showResumeKey=true'
        if key:
            q += '&resumeKey=' + urllib.parse.quote(key, safe='')
        dest = f'{out}/cdx/.page'
        r = fetch(q, dest=dest, max_time=180, cap=60_000_000)
        if r['status'] != 'OK':
            log(f'CDX {label}: page {page + 1} {r["status"]}')
            break
        ok = True
        cdx_ok[0] = True
        text = open(dest, errors='replace').read()
        lines = text.split('\n')
        nxt = ''
        if '' in lines:                                  # rows, an empty line, the resume key
            i = lines.index('')
            rest = [x for x in lines[i + 1:] if x.strip()]
            nxt = rest[0].strip() if rest else ''
            lines = lines[:i]
        n = 0
        for line in lines:
            f = line.split(None, 4)
            if len(f) == 5:
                rows.append((f[0], f[1], f[2], f[3], f[4]))
                raw.write(line + '\n')
                n += 1
        if not nxt or n == 0:
            key = ''
            break
        key = nxt
    raw.close()
    if os.path.exists(f'{out}/cdx/.page'):
        os.remove(f'{out}/cdx/.page')
    if key:
        state['cdx_truncated'].append(label)
        log(f'CDX {label}: TRUNCATED after {CDX_MAX_PAGES} pages ({len(rows)} rows; resumeKey still returned): entries beyond the cap were NOT seen')
    else:
        log(f'CDX {label}: {len(rows)} rows{"" if ok else " (NO ANSWER: not evidence of absence)"}')
    return rows


def get_capture(url, when):
    """GET one capture (`when` = 14-digit timestamp or a year); the body is kept only if its magic bytes are an archive's and the size is within the cap."""
    snap = snap_url(when, url)
    tmp = f'{out}/found/.tmp'
    r = fetch(snap, dest=tmp, max_time=GET_TIME)
    m = magic(tmp)
    result = r['status'] if r['status'] != 'OK' else r['http']
    if r['status'] == 'OK' and r['http'].startswith('2') and r['size'] > 0 and m in ('gzip', 'zip', 'compress', 'bzip2', 'tar'):
        sha = hashlib.sha256(open(tmp, 'rb').read()).hexdigest()
        fresh = sha not in kept
        if fresh:
            name = f'{len(kept) + 1:02d}_{safe_name(os.path.basename(uparse(url).path))}'
            os.replace(tmp, f'{out}/found/{name}')
            kept[sha] = (name, snap, r['final'], m, r['size'])
        log(f'KEPT\t{"new" if fresh else "duplicate"}\t{snap}\tfinal={r["final"]}\t{m}\t{r["size"]}\tsha256={sha}')
        if fresh:
            inspect_kept(sha)
            write_summary()
        result = 'KEPT'
    elif os.path.exists(tmp):
        os.remove(tmp)
    if r['ts']:
        captures_done[(url, r['ts'])] = result
    return result, r


def probe(url, year):
    """HEAD at web/<year>id_/<url> (the archive answers with the nearest capture of the exact URL); the body only after a 2xx that is not HTML, within the cap, and for a capture not yet fetched."""
    key = (url, year)
    if key in tried:
        return None
    tried.add(key)
    r = fetch(snap_url(year, url), head=True, max_time=90)
    if r['status'] != 'OK':
        return r['status']
    if not r['http'].startswith('2'):
        return r['http']
    if 'html' in r['ctype'].lower():
        return 'HTML'
    if r['clen'] > CAP:
        stats['toolarge'] += 1
        log(f'RESULT TOO-LARGE {url} (HEAD content-length {r["clen"]} > {CAP})')
        return 'TOO-LARGE'
    if r['ts'] and (url, r['ts']) in captures_done:
        state['same_capture'] += 1
        log(f'SAME-CAPTURE {url} year {year} -> {r["ts"]} already fetched: skipped')
        return captures_done[(url, r['ts'])]
    result, _ = get_capture(url, r['ts'] or year)
    return result


# ---- inspection (as TEXT, in memory) ---------------------------------------------------------------------------------------------------------------------------------------------------------------
TEXT_MEMBER = re.compile(r'(^|/)(CHANGES|README[^/]*|INSTALL|Makefile|DaliLite|LICEN[CS]E|COPYING|COPYRIGHT|[^/]*\.pl)$', re.I)


def members_of(path, m):
    data = open(path, 'rb').read()
    if m == 'compress':
        p = subprocess.Popen(['gzip', '-dc'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        data = p.communicate(data)[0][:400_000_000]
        m = 'tar'
    if m == 'bzip2':
        import bz2
        data = bz2.BZ2Decompressor().decompress(data, 400_000_000)
        m = 'tar'
    names, texts, hits = [], {}, []
    if m in ('gzip', 'tar'):
        with tarfile.open(fileobj=io.BytesIO(data), mode='r:*') as t:
            for mem in t:
                names.append(f'{mem.size}\t{mem.name}')
                if mem.isfile() and mem.size < 3_000_000:
                    raw = t.extractfile(mem).read()
                    if TEXT_MEMBER.search(mem.name):
                        texts[mem.name] = raw.decode('latin-1')
                    if b'\x00' not in raw[:4096]:
                        hits += [f'{mem.name}:{i}: {l.strip()[:140]}' for i, l in enumerate(raw.decode('latin-1').splitlines(), 1) if re.search(r'\b(Query|Sbjct)\b', l)]
    elif m == 'zip':
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for mem in z.namelist():
                info = z.getinfo(mem)
                names.append(f'{info.file_size}\t{mem}')
                if info.file_size < 3_000_000:
                    raw = z.read(mem)
                    if TEXT_MEMBER.search(mem):
                        texts[mem] = raw.decode('latin-1')
                    if b'\x00' not in raw[:4096]:
                        hits += [f'{mem}:{i}: {l.strip()[:140]}' for i, l in enumerate(raw.decode('latin-1').splitlines(), 1) if re.search(r'\b(Query|Sbjct)\b', l)]
    return names, texts, hits


def inspect_kept(sha):
    name, snap, final, m, size = kept[sha]
    line = f'{name}\t{snap}\tfinal={final}\t{m}\tbytes={size}\tsha256={sha}'
    try:
        names, texts, hits = members_of(f'{out}/found/{name}', m)
        d = f'{out}/inspect/{name}'
        os.makedirs(d, exist_ok=True)
        open(d + '/members.txt', 'w').write('\n'.join(names))
        for k, v in texts.items():
            open(d + '/' + safe_name(k), 'w').write(v)
        script = [v for k, v in texts.items() if re.search(r'(^|/)DaliLite$', k)]
        chg = '\n'.join(v for k, v in texts.items() if k.endswith('CHANGES'))
        vers = re.findall(r'(?:Changes in )?DaliLite v\.?\s*([0-9.]+)', chg)
        top = sorted({n.split('\t')[1].split('/')[0] for n in names})[:3]
        lic = [k for k in texts if re.search(r'(LICEN[CS]E|COPYING|COPYRIGHT)', k, re.I)]
        lic_head = ' | '.join(re.sub(r'\s+', ' ', texts[lic[0]]).strip()[:160].split('|')) if lic else ''
        line += f'\ttop_dirs={",".join(top)}\tmembers={len(names)}\tCHANGES_versions={",".join(vers) if vers else "?"}\tlicence_file={lic[0] if lic else "-"}\tlicence_head={lic_head!r}'
        line += '\tscript_has_Query=%s\tscript_has_Sbjct=%s' % tuple(str(any(s in sc for sc in script)) for s in ('Query', 'Sbjct'))
        line += f'\tQuery_Sbjct_lines_in_text_members={len(hits)}'
        pr = [l.strip() for sc in script for l in sc.splitlines() if re.search(r'Query|Sbjct|print\s+STDOUT|print\s+"|echo\s+"|\bcat\b|-pairwise', l)][:60]
        open(d + '/pairwise_print_lines.txt', 'w').write('\n'.join(pr))
        open(d + '/Query_Sbjct_hits.txt', 'w').write('\n'.join(hits[:200]))
    except Exception as e:  # noqa: BLE001
        line += f'\tUNREADABLE {type(e).__name__} {e}'
    report_lines[name] = line
    log('INSPECTED ' + line)


def stage_d(kept_urls, failed):
    # (D) only for the URLs that kept an archive: every DISTINCT capture (by CDX content digest) once; the FAILED ones are asked once more
    stage[0] = 'D distinct captures'
    for u in kept_urls[:40]:
        rows = cdx(f'url={urllib.parse.quote(u, safe=":/~")}&matchType=exact&{flt("statuscode", "2..")}', hashlib.sha1(u.encode()).hexdigest()[:10] + '_exact', f'{u} (exact, 2xx)')
        done_digests = {dg for (ts, st, mi, dg, o) in rows if (u, ts) in captures_done}
        if not rows:
            for y in YEARS:                                   # CDX gave nothing: years, but a capture timestamp already fetched is skipped (probe)
                probe(u, y)
            continue
        for ts, st, mi, dg, o in rows:
            if dg in done_digests or (u, ts) in captures_done:
                continue
            done_digests.add(dg)
            get_capture(u, ts)
    stage[0] = 'D2 failed asked again'
    for u in failed:
        tried.discard((u, 2008))
        probe(u, 2008)


# ---- main -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
def run():
    log(print_plan)
    known = set()
    if os.path.exists(KNOWN_404) and not os.environ.get('DALI_REPROBE'):
        known = {l.strip() for l in open(KNOWN_404) if l.strip()}
        log(f'KNOWN-404 {len(known)} (base, name) URLs that run 2 answered 404 are not asked again (DALI_REPROBE=1 asks them)')
    write_summary()

    # (A) the leads: pages that were captured; links followed one level
    stage[0] = 'A leads'
    page_queue = {}
    pages = {}
    for u in LEADS:
        for y in YEARS:
            r, text = fetch_text(snap_url(y, u), f'{y}')
            key = (u, r['final'])
            if r['status'] == 'OK' and key not in pages:
                pages[key] = text
                log(f'LEAD-PAGE {u} year {y} -> {r["final"]} ({len(text)} bytes)')
                note_versions(r['final'], text)
                follow_links(text, r['final'], f'link on {u} ({y})', page_queue)
    log(f'LEADS: {len(pages)} distinct captured pages, {len(candidates)} candidate links, {len(page_queue)} page leads: {sorted(candidates)[:30]}')
    write_summary()

    # (B) CDX of every base: (1) everything except 404 and query strings, (2) archive extensions only (a 3xx capture of an archive too); resumeKey pagination
    stage[0] = 'B cdx'
    cdx_pages = {}
    for b in BASES:
        q = urllib.parse.quote(b, safe=':/~')
        tag = hashlib.sha1(b.encode()).hexdigest()[:10]
        rows1 = cdx(f'url={q}&matchType=prefix&collapse=urlkey&{flt("!statuscode", "404")}&{flt("!original", r".*(\?|daliquery).*")}', f'{tag}_all', f'{b} (all, no 404, no query strings)')
        ok1 = cdx_ok[0]
        rows2 = cdx(f'url={q}&matchType=prefix&collapse=urlkey&{flt("original", r".*\.(tar\.gz|tgz|tar|zip|Z|gz|bz2)")}', f'{tag}_archives', f'{b} (archive extensions)')
        if not (ok1 and cdx_ok[0]):   # the filter syntax was refused (HTTP 400) or a query failed: the plain query of run 2, paginated
            rows1 = cdx(f'url={q}&matchType=prefix&collapse=urlkey', f'{tag}_plain', f'{b} (fallback: no filters)')
        for ts, status, mime, digest, orig in rows1 + rows2:
            if candidate_kind(orig):
                candidates.setdefault(orig, f'CDX {b} {ts} {status}')
            if status == '200' and re.match(r'text/(html|plain)', mime) and not TEXT_EXT.search(orig.split('?')[0]) and '?' not in orig and PAGE_PATH.search(uparse(orig).path):
                cdx_pages.setdefault((orig, ts), b)
    write_summary()

    # (B2) page leads from the CDX (exact capture) and the pages their links name; saved as text under pages/
    stage[0] = 'B2 pages'
    todo = [(u, ts) for (u, ts) in sorted(cdx_pages)][:150]
    seen_p = set()
    n_pages = 0
    for round_ in range(2):
        nxt = []
        for u, ts in todo:
            if (u, ts) in seen_p:
                continue
            seen_p.add((u, ts))
            r, text = fetch_text(snap_url(ts, u), f'p{ts}')
            if r['status'] != 'OK' or not text:
                continue
            n_pages += 1
            state['pages'] = n_pages
            fn = f'{out}/pages/{n_pages:03d}_{ts}_{safe_name(os.path.basename(uparse(u).path) or "index")}.txt'
            open(fn, 'w').write(f'{u}\t{ts}\t{r["final"]}\n' + text)
            log(f'PAGE {u} {ts} ({len(text)} bytes) -> {os.path.basename(fn)}')
            note_versions(u, text)
            q2 = {}
            follow_links(text, r['final'], f'link on page {u} {ts}', q2 if round_ == 0 else None)
            nxt += [(h, '2008') for h in q2 if len(nxt) < 60]
        todo = nxt
        if not todo:
            break
    # also the lead-page links (A) as pages, one level
    for h in list(page_queue)[:40]:
        if (h, '2008') in seen_p:
            continue
        seen_p.add((h, '2008'))
        r, text = fetch_text(snap_url('2008', h), 'pl')
        if r['status'] == 'OK' and text:
            n_pages += 1
            state['pages'] = n_pages
            open(f'{out}/pages/{n_pages:03d}_lead_{safe_name(os.path.basename(uparse(h).path) or "index")}.txt', 'w').write(f'{h}\t2008\t{r["final"]}\n' + text)
            log(f'PAGE {h} lead ({len(text)} bytes)')
            note_versions(h, text)
            follow_links(text, r['final'], f'link on lead page {h}', None)
    write_summary()

    # (C) one HEAD probe per (base, name) that run 2 did not answer, plus every candidate
    stage[0] = 'C probes'
    matrix = [b + n for b in OLD_BASES for n in NEW_NAMES] + [b + n for b in NEW_BASES for n in NAMES + NEW_NAMES]
    if os.environ.get('DALI_REPROBE'):
        matrix += [b + n for b in OLD_BASES for n in NAMES]
    skipped = [u for u in list(candidates) + matrix if u in known]
    state['skipped_known'] = len(skipped)
    urls = [u for u in dict.fromkeys(list(candidates) + matrix) if u not in known]
    log(f'STAGE C: {len(urls)} URLs to probe ({len(candidates)} candidates, {len(skipped)} (base, name) pairs skipped as answered 404 in run 2)')
    answers = {}
    for i, u in enumerate(urls, 1):
        answers[u] = probe(u, 2008)
    kept_urls = [u for u in urls if answers.get(u) == 'KEPT']
    failed = [u for u in urls if answers.get(u) in ('GIVEUP', 'UNRESOLVED')]
    toolarge = [u for u in urls if answers.get(u) in ('TOO-LARGE', 'TIMEOUT')]
    log(f'STAGE C {len(urls)} URLs: {len(kept_urls)} kept an archive, {len(toolarge)} too large / timed out, {len(failed)} GIVEUP / UNRESOLVED (no answer even after the retries: NOT evidence of absence; re-asked by `run.sh run6 resume`)')
    write_summary()

    stage_d(kept_urls, failed)
    log(f'KEPT {len(kept)} distinct archives')



# ---- RUN 4 (WP90): the pages run 3 never fetched ------------------------------------------------------------------------------------------------------------------------------------------------
# Run 3 fetched only the first 150 of the 189 CDX-listed text pages (a silent cap in stage B2: `[:150]`; TRUNCATED was never logged for it) and only the pages whose path matches PAGE_PATH. Run 4 reads
# `run4_pages.tsv` (url, timestamp, mime: every CDX row of the run-3 CDX files that is a captured text / HTML / PDF page not fetched in run 3, made by make_run4_pages.py), fetches each at its exact capture
# (no cap), follows the links of every page ONE level (archive-looking links -> candidates; in-scope page links -> a second round, no cap, `CAPPED` logged if more than 600), probes the candidates by HEAD
# (stage C) and keeps / inspects real archives (stage D). PDFs are read as strings only (zlib-inflated streams + raw text: URLs, archive names, version words); nothing is run.
RUN4_PAGES = os.environ.get('DALI_RUN4_PAGES', os.path.join(os.path.dirname(os.path.abspath(out)), 'run4_pages.tsv'))
SCOPE_HOST = re.compile(r'(^|\.)(ebi\.ac\.uk|embl-ebi\.ac\.uk|helsinki\.fi|bioinformatics\.org)(:\d+)?$', re.I)
ASSET_EXT = re.compile(r'\.(gif|png|jpe?g|ico|css|js|ps|pdb|brk|swf|xml|mol|ent|cif)$', re.I)
MAX_ROUND2 = int(os.environ.get('DALI_MAX_ROUND2', '600'))


def pdf_strings(path):
    """Printable strings of a PDF (raw + zlib-inflated streams) that look like a URL, an archive name or a DaliLite version: text only, nothing is rendered or run."""
    import zlib
    raw = open(path, 'rb').read(30_000_000)
    chunks = [raw]
    for m in re.finditer(rb'stream\r?\n(.*?)endstream', raw, re.S):
        try:
            chunks.append(zlib.decompress(m.group(1)))
        except Exception:
            pass
    keep = re.compile(r'(?i)(https?://|ftp://|www\.|\.tar|\.tgz|\.zip|dali.?lite|download|version|release|licen[cs]e)')
    lines = []
    for c in chunks:
        for t in re.findall(rb'[ -~]{6,}', c):
            t = t.decode('latin-1')
            if keep.search(t):
                lines.append(t[:300])
    return '\n'.join(dict.fromkeys(lines))


def mention_names(src, ts, text):
    """Every archive-looking DaliLite name written in the text of a page (also without a link): logged; the matrix of names (stage C of run 2 / 3) is compared with them at integration."""
    for nme in sorted(set(re.findall(r'(?i)dali[ _.-]?lite[A-Za-z0-9_.-]*\.(?:tar\.gz|tgz|zip|tar\.Z|tar|gz)', text))):
        state.setdefault('mentioned_names', {}).setdefault(nme, []).append(src)
        log(f'MENTION {nme} on {src} {ts}')


def follow_links4(text, final, why, queue2):
    for h in links_of(text, final):
        if candidate_kind(h):
            if candidates.setdefault(h, why) is why:
                log(f'CANDIDATE {h} <- {why}{raw_note(h)}')
        elif re.match(r'(https?|ftp)://' if os.environ.get('DALI_MODE') == 'run7' else r'https?://', h) and '?' not in h and not TEXT_EXT.search(h.split('#')[0]) and not ASSET_EXT.search(h):
            if SCOPE_HOST.search(uparse(h).netloc):
                queue2.setdefault(h, why)
            elif re.search(r'(?i)dali', h):
                state['external_dali_links'].append(h)
                log(f'EXTERNAL-LINK {h} <- {why} (host outside the scope; named dali: listed, not fetched)')


def run4():
    log(f'PLAN run 4: pages list {RUN4_PAGES}, delay {DELAY}s, cap {CAP} bytes')
    state['external_dali_links'] = []
    rows = [l.rstrip('\n').split('\t') for l in open(RUN4_PAGES) if l.strip() and not l.startswith('#')]
    log(f'RUN4 {len(rows)} captured pages to fetch (no cap)')
    write_summary()
    stage[0] = 'P pages (run 4)'
    queue2 = {}
    seen_p = set()
    n_pages = 0
    bad = []
    for u, ts, mime in rows:
        if (u, ts) in seen_p:
            continue
        seen_p.add((u, ts))
        if mime.startswith('application/pdf'):
            tmp = f'{out}/pages/.pdf'
            r = fetch(snap_url(ts, u), dest=tmp, max_time=180, cap=30_000_000)
            text = pdf_strings(tmp) if r['status'] == 'OK' and os.path.exists(tmp) else ''
            if os.path.exists(tmp):
                os.remove(tmp)
        else:
            r, text = fetch_text(snap_url(ts, u), f'r4_{ts}')
        if r['status'] != 'OK' or not text:
            bad.append((u, ts, r['status'], r['http']))
            log(f'PAGE-NOT-READ {u} {ts} status={r["status"]} http={r["http"]}')
            continue
        n_pages += 1
        state['pages'] = n_pages
        fn = f'{out}/pages/r4_{n_pages:03d}_{ts}_{safe_name(os.path.basename(uparse(u).path) or "index")}.txt'
        open(fn, 'w').write(f'{u}\t{ts}\t{r["final"]}\n' + text)
        log(f'PAGE {u} {ts} ({len(text)} bytes) -> {os.path.basename(fn)}')
        note_versions(u, text)
        link_text = text if not mime.startswith('application/pdf') else ''.join(f'<a href="{x}">' for x in re.findall(r'(?:https?|ftp)://[^\s"<>()\\]+', text))
        mention_names(u, ts, text)
        follow_links4(link_text, r['final'], f'link on page {u} {ts}', queue2)
    state['run4_listed'], state['run4_not_read'] = len(rows), len(bad)
    # second round: the in-scope pages the first-round pages link to (at the nearest capture), no cap
    todo = [h for h in queue2 if (h, '2008') not in seen_p]
    state['run4_round2'] = len(todo)
    if len(todo) > MAX_ROUND2:
        log(f'CAPPED round 2: {len(todo)} linked pages, only the first {MAX_ROUND2} are fetched (the rest is LISTED in out/round2_unfetched.txt)')
        open(f'{out}/round2_unfetched.txt', 'w').write('\n'.join(todo[MAX_ROUND2:]) + '\n')
        state['run4_capped'] = len(todo) - MAX_ROUND2
        todo = todo[:MAX_ROUND2]
    stage[0] = 'P2 linked pages (run 4)'
    for h in todo:
        seen_p.add((h, '2008'))
        r, text = fetch_text(snap_url('2008', h), 'r4l')
        if r['status'] == 'OK' and text and not r['http'].startswith('4'):
            n_pages += 1
            state['pages'] = n_pages
            open(f'{out}/pages/r4_{n_pages:03d}_lead_{safe_name(os.path.basename(uparse(h).path) or "index")}.txt', 'w').write(f'{h}\t2008\t{r["final"]}\n' + text)
            log(f'PAGE {h} lead ({len(text)} bytes)')
            note_versions(h, text)
            mention_names(h, '2008', text)
            follow_links4(text, r['final'], f'link on linked page {h}', {})
    write_summary()
    stage[0] = 'C probes (run 4)'
    urls = list(candidates)
    log(f'STAGE C (run 4): {len(urls)} candidate links to probe')
    answers = {u: probe(u, 2008) for u in urls}
    kept_urls = [u for u in urls if answers.get(u) == 'KEPT']
    failed = [u for u in urls if answers.get(u) in ('GIVEUP', 'UNRESOLVED')]
    log(f'STAGE C (run 4) {len(urls)} URLs: {len(kept_urls)} kept an archive, {len(failed)} GIVEUP / UNRESOLVED; answers: ' + str({u: answers[u] for u in urls}))
    write_summary()
    stage_d(kept_urls, failed)
    log(f'RUN4 pages listed={len(rows)} read={n_pages} not_read={len(bad)} round2={state["run4_round2"]} candidates={len(urls)} kept={len(kept)} external_dali_links={len(state["external_dali_links"])}')


# ---- RUN 5 (WP92): what run 4 could not show -----------------------------------------------------------------------------------------------------------------------------------------------------
# Run 4 (519 requests, failed 0) left two things: (1) the two `DaliLite.pdf` (2003-03-15 `~holm/DaliLite/`, 2005-02-19 `DaliLite/`, 87 998 bytes each, HTTP 200) were downloaded but `pdf_strings` found no string in them
# (only zlib streams were inflated; the file was deleted afterwards, so its content is NOT in the returned archive); the five DaliTutorial PDFs were read with the same keep-filter only; (2) the pages of run 4 link to
# hosts that no earlier run asked: `www.bioinfo.biocenter.helsinki.fi:8080` (the Feb 2004 download page of DaliLite 2.1 lives there), `www2.ebi.ac.uk`, `www2.embl-ebi.ac.uk`, `ekhidna.biocenter.helsinki.fi:9801`,
# `jura.ebi.ac.uk:8181`. Run 5: (a) the 7 PDFs of `run5_pdfs.tsv` are downloaded to `out/found/pdf5/` (never zipped) and read with `pdftotext -layout` (poppler, in the image) AND with a pure-python decoder
# (Flate / LZW / ASCII85 / ASCIIHex / RunLength + the text operators); the full text goes to `out/pages/r5_*.txt`, the facts (sha256, size, pages, producer, filters, characters, archive names, versions) to the log line
# `PDF5`; (b) for every `cdx` line of `run5_bases.txt` the CDX of the prefix (archive extensions; HTTP 200 text pages, optionally filtered by a regex on the URL), its pages read at their exact capture (no cap, `CAPPED`
# logged above DALI_MAX_P5 = 800) and their links followed one level; (c) every `matrix` base x every release name (91) by HEAD; candidates by HEAD; kept archives inspected as text (stage D). Nothing is run or compiled.
RUN5_PDFS = os.environ.get('DALI_RUN5_PDFS', os.path.join(os.path.dirname(os.path.abspath(out)), 'run5_pdfs.tsv'))
RUN5_BASES = os.environ.get('DALI_RUN5_BASES', os.path.join(os.path.dirname(os.path.abspath(out)), 'run5_bases.tsv'))
MAX_P5 = int(os.environ.get('DALI_MAX_P5', '800'))


def lzw_decode(data, early=1):
    """PDF LZWDecode (MSB-first codes of 9 - 12 bits, 256 = clear, 257 = end, EarlyChange 1)."""
    out_b = bytearray()
    table = {}
    nbits, buf, nbuf, prev = 9, 0, 0, None
    nxt = 258
    i = 0
    while True:
        while nbuf < nbits and i < len(data):
            buf = (buf << 8) | data[i]
            i += 1
            nbuf += 8
        if nbuf < nbits:
            break
        code = (buf >> (nbuf - nbits)) & ((1 << nbits) - 1)
        nbuf -= nbits
        buf &= (1 << nbuf) - 1
        if code == 256:
            table, nxt, nbits, prev = {}, 258, 9, None
            continue
        if code == 257:
            break
        if code < 256:
            entry = bytes([code])
        elif code in table:
            entry = table[code]
        elif prev is not None and code == nxt:
            entry = prev + prev[:1]
        else:
            break
        out_b += entry
        if prev is not None:
            table[nxt] = prev + entry[:1]
            nxt += 1
        prev = entry
        if nxt + early >= (1 << nbits) and nbits < 12:
            nbits += 1
    return bytes(out_b)


def pdf_filters(dict_bytes):
    m = re.search(rb'/Filter\s*(\[[^\]]*\]|/\w+)', dict_bytes)
    return re.findall(rb'/(\w+)', m.group(1)) if m else []


def pdf_apply_filters(data, filters):
    import base64, zlib
    for f in filters:
        if f in (b'FlateDecode', b'Fl'):
            try:
                data = zlib.decompressobj().decompress(data)
            except Exception:
                return None
        elif f in (b'LZWDecode', b'LZW'):
            data = lzw_decode(data)
        elif f in (b'ASCII85Decode', b'A85'):
            d = data.strip()
            d = d[2:] if d.startswith(b'<~') else d
            d = d[:-2] if d.endswith(b'~>') else d
            try:
                data = base64.a85decode(d, ignorechars=b' \t\n\r\v\f')
            except Exception:
                return None
        elif f in (b'ASCIIHexDecode', b'AHx'):
            h = re.sub(rb'[^0-9A-Fa-f]', b'', data.split(b'>')[0])
            data = bytes.fromhex((h + b'0' * (len(h) % 2)).decode())
        elif f in (b'RunLengthDecode', b'RL'):
            o, i = bytearray(), 0
            while i < len(data) and data[i] != 128:
                n = data[i]
                if n < 128:
                    o += data[i + 1:i + 2 + n]
                    i += 2 + n
                else:
                    o += data[i + 1:i + 2] * (257 - n)
                    i += 2
            data = bytes(o)
        else:
            return None                      # image / crypt filters: not text
    return data


def pdf_text_fallback(raw):
    """Pure-python text of a PDF: every stream decoded through its /Filter chain, the string operands of Tj / TJ / ' / " collected (simple fonts); text only, nothing is rendered or run."""
    lines = []
    for m in re.finditer(rb'<<((?:(?!obj).)*?)>>\s*stream\r?\n', raw, re.S):
        d = m.group(1)
        start = m.end()
        end = raw.find(b'endstream', start)
        if end < 0:
            continue
        dec = pdf_apply_filters(raw[start:end], pdf_filters(d))
        if not dec or b'BT' not in dec:
            continue
        cur = []
        for tm in re.finditer(rb'\((?:\\.|[^\\()])*\)|<[0-9A-Fa-f\s]+>|\bT\*|\bET\b|\bTd\b|\bTD\b|\bTm\b', dec, re.S):
            t = tm.group(0)
            if t.startswith(b'('):
                body = t[1:-1]
                body = re.sub(rb'\\([0-7]{1,3})', lambda x: bytes([int(x.group(1), 8) & 255]), body)
                body = re.sub(rb'\\(.)', lambda x: {b'n': b'\n', b'r': b'\r', b't': b'\t', b'b': b'', b'f': b''}.get(x.group(1), x.group(1)), body, flags=re.S)
                cur.append(body.decode('latin-1'))
            elif t.startswith(b'<'):
                h = re.sub(rb'\s', b'', t[1:-1])
                try:
                    cur.append(bytes.fromhex((h + b'0' * (len(h) % 2)).decode()).decode('latin-1'))
                except ValueError:
                    pass
            else:
                if cur:
                    lines.append(''.join(cur))
                    cur = []
        if cur:
            lines.append(''.join(cur))
    return '\n'.join(lines)


def read_pdfs(rows, prefix, subdir, tag, key):
    """rows = (url, timestamp | 'live', mime). Each PDF is downloaded to out/found/<subdir>/ (never zipped) and read with pdfinfo / pdftotext -layout AND the own decoder; text -> out/pages/<prefix>_*.txt, one `<tag>` fact line each."""
    os.makedirs(f'{out}/found/{subdir}', exist_ok=True)
    n_read = 0
    for i, (u, ts, mime) in enumerate(rows, 1):
        name = safe_name(os.path.basename(uparse(u).path) or 'x.pdf')
        dest = f'{out}/found/{subdir}/{i:02d}_{ts}_{name}'
        r = fetch(u if ts == 'live' else snap_url(ts, u), dest=dest, max_time=180, cap=30_000_000)
        if r['status'] != 'OK' or not os.path.exists(dest):
            log(f'{tag}-NOT-READ {u} {ts} status={r["status"]} http={r["http"]}')
            continue
        raw = open(dest, 'rb').read()
        sha = hashlib.sha256(raw).hexdigest()
        info = ''
        try:
            info = subprocess.run(['pdfinfo', dest], capture_output=True, text=True, timeout=120).stdout
        except Exception as e:
            info = f'pdfinfo failed: {e}'
        pages = (re.search(r'^Pages:\s*(\d+)', info, re.M) or [None, '?'])[1]
        producer = ((re.search(r'^Producer:\s*(.*)$', info, re.M) or [None, ''])[1]).replace(' ', '_')
        t1 = ''
        try:
            t1 = subprocess.run(['pdftotext', '-layout', dest, '-'], capture_output=True, text=True, timeout=180, errors='replace').stdout
        except Exception as e:
            t1 = ''
            log(f'{tag} pdftotext failed on {u}: {e}')
        t2 = pdf_text_fallback(raw)
        filters = sorted({f.decode() for m in re.finditer(rb'<<((?:(?!obj).)*?)>>\s*stream', raw, re.S) for f in pdf_filters(m.group(1))})
        text = t1 if len(t1.strip()) >= len(t2.strip()) else t2
        names = sorted(set(re.findall(r'(?i)dali[ _.-]?lite[A-Za-z0-9_.-]*\.(?:tar\.gz|tgz|zip|tar\.Z|tar|gz)', text)))
        vers = sorted(set(re.findall(r'DaliLite[ _.-]*v?\.?\s*(\d+(?:\.\d+)+)', text)))
        log(f'{tag} {u} {ts} sha256={sha} bytes={len(raw)} pages={pages} chars_pdftotext={len(t1.strip())} chars_fallback={len(t2.strip())} archive_names={",".join(names)} versions={",".join(vers)} '
            f'producer={producer or "?"} filters={",".join(filters) or "none"}')
        if not text.strip():
            log(f'{tag}-NOT-READ {u} {ts} no text from pdftotext nor from the fallback decoder (a scanned image?)')
            continue
        n_read += 1
        state[key] = n_read
        open(f'{out}/pages/{prefix}_{i:02d}_{ts}_{name}.txt', 'w').write(f'{u}\t{ts}\t{r["final"]}\n' + text)
        note_versions(u, text)
        mention_names(u, ts, text)
        follow_links4(''.join(f'<a href="{x}">' for x in re.findall(r'(?:https?|ftp)://[^\s"<>()\\]+', text)), r['final'], f'link in PDF {u} {ts}', {})
        write_summary()
    return n_read


def run5_pdfs():
    rows = [l.rstrip('\n').split('\t') for l in open(RUN5_PDFS) if l.strip() and not l.startswith('#')]
    state['run5_pdfs'] = len(rows)
    stage[0] = 'P5 pdfs (run 5)'
    read_pdfs(rows, 'r5', 'pdf5', 'PDF5', 'run5_pdfs_read')


def cdx_pages(cdx_specs, tagp='r5'):
    """For every `cdx` line (kind, prefix URL, [regex on the original URL]): the CDX of the prefix (1) archive extensions, (2) HTTP 200 text pages (no query strings; optionally filtered by the regex). Archive-looking names
    become candidates; returns {(url, timestamp): prefix} of the pages (not images / data files)."""
    pages5 = {}
    for sp in cdx_specs:
        b = sp[1]
        pat = sp[2] if len(sp) > 2 and sp[2] else ''
        q = urllib.parse.quote(b, safe=':/~')
        tag = tagp + '_' + hashlib.sha1(b.encode()).hexdigest()[:10]
        rows2 = cdx(f'url={q}&matchType=prefix&collapse=urlkey&{flt("original", r".*\.(tar\.gz|tgz|tar|zip|Z|gz|bz2)")}', f'{tag}_archives', f'{b} (archive extensions)')
        extra = f'&{flt("original", pat)}' if pat else ''
        rows1 = cdx(f'url={q}&matchType=prefix&collapse=urlkey&{flt("statuscode", "200")}&{flt("mimetype", "text/.*")}&{flt("!original", r".*(\?|daliquery).*")}{extra}', f'{tag}_pages', f'{b} (HTTP 200 text pages{" matching " + pat if pat else ""})')
        for ts, status, mime, digest, orig in rows1 + rows2:
            if candidate_kind(orig):
                candidates.setdefault(orig, f'CDX {b} {ts} {status}')
        for ts, status, mime, digest, orig in rows1:
            if status == '200' and '?' not in orig and not TEXT_EXT.search(orig.split('?')[0]):
                pages5.setdefault((orig, ts), b)
    return pages5


def run5():
    log(f'PLAN run 5: pdfs {RUN5_PDFS}, bases {RUN5_BASES}, delay {DELAY}s, cap {CAP} bytes')
    write_summary()
    run5_pdfs()

    specs = [l.rstrip('\n').split('\t') for l in open(RUN5_BASES) if l.strip() and not l.startswith('#')]
    cdx_specs = [x for x in specs if x[0] == 'cdx']
    matrix_bases = [x[1] for x in specs if x[0] == 'matrix']
    stage[0] = 'B5 cdx (run 5)'
    pages5 = cdx_pages(cdx_specs)
    write_summary()

    stage[0] = 'P5 pages (run 5)'
    todo = sorted(pages5)
    if len(todo) > MAX_P5:
        log(f'CAPPED run 5 pages: {len(todo)} CDX-listed pages, only the first {MAX_P5} are fetched (the rest is LISTED in out/run5_unfetched.txt)')
        open(f'{out}/run5_unfetched.txt', 'w').write('\n'.join(f'{u}\t{ts}' for u, ts in todo[MAX_P5:]) + '\n')
        state['run5_capped'] = len(todo) - MAX_P5
        todo = todo[:MAX_P5]
    n_pages = state['pages']
    for u, ts in todo:
        r, text = fetch_text(snap_url(ts, u), f'r5p{ts}')
        if r['status'] != 'OK' or not text:
            log(f'PAGE-NOT-READ {u} {ts} status={r["status"]} http={r["http"]}')
            continue
        n_pages += 1
        state['pages'] = n_pages
        open(f'{out}/pages/r5_{n_pages:03d}_{ts}_{safe_name(os.path.basename(uparse(u).path) or "index")}.txt', 'w').write(f'{u}\t{ts}\t{r["final"]}\n' + text)
        log(f'PAGE {u} {ts} ({len(text)} bytes)')
        note_versions(u, text)
        mention_names(u, ts, text)
        follow_links4(text, r['final'], f'link on page {u} {ts}', {})
    write_summary()

    stage[0] = 'C probes (run 5)'
    matrix = [b + n for b in matrix_bases for n in NAMES + NEW_NAMES]
    urls = list(dict.fromkeys(list(candidates) + matrix))
    log(f'STAGE C (run 5): {len(urls)} URLs to probe ({len(candidates)} candidates + {len(matrix)} (base, name) pairs of {len(matrix_bases)} bases)')
    answers = {u: probe(u, 2008) for u in urls}
    kept_urls = [u for u in urls if answers.get(u) == 'KEPT']
    failed = [u for u in urls if answers.get(u) in ('GIVEUP', 'UNRESOLVED')]
    toolarge = [u for u in urls if answers.get(u) in ('TOO-LARGE', 'TIMEOUT')]
    log(f'STAGE C (run 5) {len(urls)} URLs: {len(kept_urls)} kept an archive, {len(toolarge)} too large / timed out, {len(failed)} GIVEUP / UNRESOLVED (not evidence of absence); answers of the candidates: '
        + str({u: answers[u] for u in candidates}))
    write_summary()
    stage_d(kept_urls, failed)
    log(f'RUN5 pdfs={state.get("run5_pdfs", 0)} read={state.get("run5_pdfs_read", 0)} cdx_prefixes={len(cdx_specs)} pages={len(todo)} candidates={len(candidates)} kept={len(kept)} cdx_truncated={len(state["cdx_truncated"])}')


# ---- RUN 6 (WP93): the 888 CDX-listed pages that run 5 did not read (its cap of 800) + what run 5 showed is still unasked ------------------------------------------------------------------------------
# Run 5 (1743 requests, failed 0): 910 name probes = 404, no archive under any of 9 CDX prefixes, 800 of 1688 listed pages read, the 7 PDFs read; the other 888 pages (run5_unfetched.txt) were NOT read. Run 6 reads ALL of them
# (no cap), in this order, so that a Ctrl-C after a part leaves a complete zip for that part (run.sh packs out/ also on Ctrl-C; the script writes report.txt / summary.json on SIGINT / SIGTERM; `PART-DONE` lines in
# fetch.log):  part a / l = the pages that can matter (`run6_pages.tsv`, kinds `a` = CDX-listed non-chain pages incl. every `/downloads/dalilite/`, `/downloads/dalitest/` and `DaliLite/` page, `l` = pages that run-5 pages link to and no
# run asked, `p` = the one live PDF) + the in-scope pages THEY link to (round 2, no cap; known URLs of runs 3 - 5 in run6_asked.txt.gz are skipped); part c = the CDX of the new prefixes of `run6_bases.tsv`
# (ftp.embl-ebi.ac.uk, the Helsinki `downloads/` directories), their pages, the name matrix of the new bases and the candidate links; part b = the 689 per-chain result pages `.../dali/HTML/*.html` (the same Dali
# server template: 770 of 770 already read pages have no link at all, yet every page is read), then the candidates found there. A page that answers 200 but is not text (a binary, a presentation) is logged as PAGE-DATA with its sha256,
# its body is not kept. Pages are saved under out/pages/r6_*.txt only (no copy in out/listings).
RUN6_PAGES = os.environ.get('DALI_RUN6_PAGES', os.path.join(os.path.dirname(os.path.abspath(out)), 'run6_pages.tsv'))
RUN6_BASES = os.environ.get('DALI_RUN6_BASES', os.path.join(os.path.dirname(os.path.abspath(out)), 'run6_bases.tsv'))
RUN6_ASKED = os.environ.get('DALI_RUN6_ASKED', os.path.join(os.path.dirname(os.path.abspath(out)), 'run6_asked.txt.gz'))
RUN6_PARTS = set(os.environ.get('DALI_RUN6_PARTS', 'a,c,b').split(','))                # a restart can ask for the parts that are still missing, e.g. DALI_RUN6_PARTS=b
MAX_ROUND2_6 = int(os.environ.get('DALI_MAX_R6_ROUND2', '1000000'))        # no practical cap; CAPPED is logged and counted if it is ever reached


def norm_asked(u):
    u = normalize_url(u) or u
    return re.sub(r'^(https?://[^/:]+):80(?=/|$)', r'\1', u).rstrip('/')


def page6(u, ts, part, n, queue2):
    """page6_inner, but an unexpected exception on one page (a bad file name, a decoder error) is logged as PAGE-ERROR and the page counts as not read; it never kills the run."""
    try:
        return page6_inner(u, ts, part, n, queue2)
    except Exception as e:  # noqa: BLE001
        log(f'PAGE-ERROR {u} {ts} {type(e).__name__}: {str(e)[:200]} (counted as not read; asked again by the resume)')
        for t_ in (f'{out}/listings/.r6tmp', f'{out}/pages/.r6.pdf'):
            if os.path.exists(t_):
                os.remove(t_)
        return 'not-read'


def page6_inner(u, ts, part, n, queue2):
    """Read one page at its capture (ts '-' = nearest capture). Returns `read` | `data` | `not-read`; text pages are saved as out/pages/r6_<part><n>_*.txt, their links followed one level. With the resume, a page that a
    previous part answered finally (404, BADURL, PAGE-DATA) or read (its text was saved under prev_run*/pages) is not asked again: its links are followed again from the saved text."""
    when = ts if re.fullmatch(r'\d{14}', ts) else '2008'
    dest = f'{out}/listings/.r6tmp'
    if RESUME:
        ans = resume_answer('GET', snap_url(when, u))
        if (u, ts) in resume['data']:
            resume['skipped'] += 1
            log(f'RESUMED-SKIP PAGE-DATA {u} {ts} (a previous part logged it as data, not text)')
            state['run6_data'] = state.get('run6_data', 0) + 1
            return 'data'
        if ans and ans['status'] in ('NOT-FOUND', 'BADURL', 'TOO-LARGE', 'TIMEOUT'):
            resume['skipped'] += 1
            log(f'RESUMED-SKIP PAGE-NOT-READ {u} {ts} status={ans["status"]} http={ans["http"]} (final answer of a previous part)')
            return 'not-read'
        if ans and ans['status'] == 'OK' and (u, ts) in resume['pages']:
            txt = open(resume['pages'][(u, ts)], errors='replace').read().split('\n', 1)
            text = txt[1] if len(txt) > 1 else ''
            if text.strip():
                resume['skipped'] += 1
                state['pages'] += 1
                log(f'RESUMED-SKIP PAGE {u} {ts} ({len(text)} bytes read from the saved text of a previous part; its links are followed again)')
                note_versions(u, text)
                link_text = ''.join(f'<a href="{x}">' for x in re.findall(r'(?:https?|ftp)://[^\s"<>()\\]+', text)) if uparse(u).path.lower().endswith('.pdf') else text
                follow_links4(link_text, (txt[0].split('\t') + ['', '', ''])[2], f'link on page {u} {ts}', queue2)
                return 'read'
    r = fetch(snap_url(when, u), dest=dest, max_time=180, cap=CAP)
    if r['status'] != 'OK' or not r['http'].startswith('2') or not os.path.exists(dest):
        if os.path.exists(dest):
            os.remove(dest)
        log(f'PAGE-NOT-READ {u} {ts} status={r["status"]} http={r["http"]}')
        return 'not-read'
    raw = open(dest, 'rb').read()
    os.remove(dest)
    ctype = (r['ctype'] or '').lower()
    name = safe_name(os.path.basename(uparse(u).path.rstrip('/')) or 'index')
    if raw[:5] == b'%PDF-' or 'pdf' in ctype:
        tmp = f'{out}/pages/.r6.pdf'
        open(tmp, 'wb').write(raw)
        t1 = ''
        try:
            t1 = subprocess.run(['pdftotext', '-layout', tmp, '-'], capture_output=True, text=True, timeout=180, errors='replace').stdout
        except Exception as e:
            log(f'PDF6 pdftotext failed on {u}: {e}')
        os.remove(tmp)
        t2 = pdf_text_fallback(raw)
        text = t1 if len(t1.strip()) >= len(t2.strip()) else t2
        log(f'PDF6 {u} {ts} sha256={hashlib.sha256(raw).hexdigest()} bytes={len(raw)} chars_pdftotext={len(t1.strip())} chars_fallback={len(t2.strip())}')
        link_text = ''.join(f'<a href="{x}">' for x in re.findall(r'(?:https?|ftp)://[^\s"<>()\\]+', text))
    else:
        text_like = ctype.startswith('text/') or 'html' in ctype or 'xml' in ctype or (not ctype.startswith(('application/octet', 'application/zip', 'application/x-')) and b'\0' not in raw[:2048])
        if not text_like or b'\0' in raw[:2048]:
            mg = 'gzip' if raw[:2] == b'\x1f\x8b' else 'zip' if raw[:4] == b'PK\x03\x04' else 'elf' if raw[:4] == b'\x7fELF' else 'other'
            log(f'PAGE-DATA {u} {ts} sha256={hashlib.sha256(raw).hexdigest()} bytes={len(raw)} type={ctype} magic={mg} (not text: body not kept)')
            state['run6_data'] = state.get('run6_data', 0) + 1
            return 'data'
        text = raw[:2_000_000].decode('latin-1')
        link_text = text
    if not text.strip():
        log(f'PAGE-NOT-READ {u} {ts} status=EMPTY http={r["http"]}')
        return 'not-read'
    state['pages'] += 1
    open(f'{out}/pages/r6_{part}{n:04d}_{when}_{name}.txt', 'w').write(f'{u}\t{ts}\t{r["final"]}\n' + text)
    log(f'PAGE {u} {ts} ({len(text)} bytes)')
    note_versions(u, text)
    mention_names(u, ts, text)
    follow_links4(link_text, r['final'], f'link on page {u} {ts}', queue2)
    return 'read'


def run6():
    log(f'PLAN run 6: pages {RUN6_PAGES}, bases {RUN6_BASES}, asked {RUN6_ASKED}, delay {DELAY}s, cap {CAP} bytes')
    state['external_dali_links'] = []
    state['run6_parts'] = []
    rows = [l.rstrip('\n').split('\t') for l in open(RUN6_PAGES) if l.strip() and not l.startswith('#')]
    rows = [(r + ['', '', ''])[:4] for r in rows]
    import gzip
    asked = set()
    if os.path.exists(RUN6_ASKED):
        asked = {norm_asked(l.strip()) for l in gzip.open(RUN6_ASKED, 'rt', errors='replace') if l.strip()}
    part_a = [r for r in rows if r[0] in ('a', 'l')]
    part_b = [r for r in rows if r[0] == 'b']
    live = [(r[1], 'live', 'application/pdf') for r in rows if r[0] == 'p']
    state['run6_listed'] = len(rows)
    state['run6_read'] = 0
    state['run6_not_read'] = 0
    log(f'RUN6 {len(rows)} listed: {len(part_a)} in part a/l, {len(part_b)} per-chain pages in part b, {len(live)} live PDF(s); {len(asked)} URLs of runs 3 - 5 known (not re-read in round 2)')
    write_summary()
    seen = {(r[1], r[2]) for r in rows}
    listed_norm = {norm_asked(r[1]) for r in rows}
    queue2 = {}
    counts = {'read': 0, 'data': 0, 'not-read': 0}

    def go(chunk, part, label):
        for k, (kind, u, ts, note) in enumerate(chunk, 1):
            res = page6(u, ts, kind, k, queue2)
            counts[res] += 1
            state['run6_read'] = counts['read'] + counts['data']
            state['run6_not_read'] = counts['not-read']
            if k % 50 == 0:
                log(f'PROGRESS6 {label} {k}/{len(chunk)} read={counts["read"]} data={counts["data"]} not_read={counts["not-read"]} requests={counter[0]} elapsed={int(time.time() - T0)}s')

    def probe_candidates(label):
        urls = [u for u in candidates if (u, 2008) not in tried]
        log(f'STAGE C ({label}): {len(urls)} new candidate links to probe')
        answers = {u: probe(u, 2008) for u in urls}
        kept_urls = [u for u in urls if answers.get(u) == 'KEPT']
        failed = [u for u in urls if answers.get(u) in ('GIVEUP', 'UNRESOLVED')]
        log(f'STAGE C ({label}) {len(urls)} URLs: {len(kept_urls)} kept an archive, {len(failed)} GIVEUP / UNRESOLVED; answers: ' + str({u: answers[u] for u in urls}))
        write_summary()
        stage_d(kept_urls, failed)

    # ---- part a / l -------------------------------------------------------------------------------
    if 'a' in RUN6_PARTS:
        stage[0] = 'A6 interesting pages (run 6)'
        go(part_a, 'a', 'part a/l')
        todo = [h for h in queue2 if norm_asked(h) not in asked and norm_asked(h) not in listed_norm and (h, '2008') not in seen]
        log(f'ROUND2 {len(queue2)} in-scope pages linked from part a/l, {len(todo)} not known to runs 3 - 5 / not listed')
        if len(todo) > MAX_ROUND2_6:
            log(f'CAPPED round 2 (run 6): {len(todo)} linked pages, only the first {MAX_ROUND2_6} are fetched (the rest is LISTED in out/run6_round2_unfetched.txt)')
            open(f'{out}/run6_round2_unfetched.txt', 'w').write('\n'.join(todo[MAX_ROUND2_6:]) + '\n')
            state['run6_capped'] = len(todo) - MAX_ROUND2_6
            todo = todo[:MAX_ROUND2_6]
        stage[0] = 'A6 linked pages (run 6 round 2)'
        q3 = {}
        for k, h in enumerate(todo, 1):
            seen.add((h, '2008'))
            res = page6(h, '-', 'l2', k, q3)
            counts[res] += 1
            state['run6_read'] = counts['read'] + counts['data']
            state['run6_not_read'] = counts['not-read']
        stage[0] = 'L6 live PDF (run 6)'
        if live:
            read_pdfs(live, 'r6', 'pdf6', 'PDF6', 'run6_live_pdfs_read')
        probe_candidates('run 6 part a')
        state['run6_parts'].append('a')
        write_summary()
        log(f'PART-DONE a read={counts["read"]} data={counts["data"]} not_read={counts["not-read"]} round2={len(todo)} requests={counter[0]} elapsed={int(time.time() - T0)}s')

    # ---- part c: new prefixes, their pages, the name matrix of the new bases ------------------------
    if 'c' in RUN6_PARTS:
        stage[0] = 'C6 cdx of the new prefixes (run 6)'
        specs = [l.rstrip('\n').split('\t') for l in open(RUN6_BASES) if l.strip() and not l.startswith('#')]
        cdx_specs = [x for x in specs if x[0] == 'cdx']
        matrix_bases = [x[1] for x in specs if x[0] == 'matrix']
        pages6 = cdx_pages(cdx_specs, 'r6')
        cpages = [('c', u, ts, 'cdx') for (u, ts) in sorted(pages6) if (u, ts) not in seen and norm_asked(u) not in asked]
        for u, ts in sorted(pages6):
            seen.add((u, ts))
        log(f'PART c: {len(pages6)} CDX-listed pages of the new prefixes, {len(cpages)} not known / not listed')
        write_summary()
        stage[0] = 'C6 pages of the new prefixes (run 6)'
        go(cpages, 'c', 'part c pages')
        stage[0] = 'C6 probes (run 6)'
        matrix = [b + n for b in matrix_bases for n in NAMES + NEW_NAMES]
        urls = list(dict.fromkeys([u for u in candidates if (u, 2008) not in tried] + matrix))
        log(f'STAGE C (run 6 part c): {len(urls)} URLs to probe ({len(matrix)} (base, name) pairs of {len(matrix_bases)} bases + candidates)')
        answers = {u: probe(u, 2008) for u in urls}
        kept_urls = [u for u in urls if answers.get(u) == 'KEPT']
        failed = [u for u in urls if answers.get(u) in ('GIVEUP', 'UNRESOLVED')]
        toolarge = [u for u in urls if answers.get(u) in ('TOO-LARGE', 'TIMEOUT')]
        log(f'STAGE C (run 6 part c) {len(urls)} URLs: {len(kept_urls)} kept an archive, {len(toolarge)} too large / timed out, {len(failed)} GIVEUP / UNRESOLVED (not evidence of absence)')
        write_summary()
        stage_d(kept_urls, failed)
        state['run6_parts'].append('c')
        write_summary()
        log(f'PART-DONE c pages={len(cpages)} probes={len(urls)} kept={len(kept_urls)} requests={counter[0]} elapsed={int(time.time() - T0)}s')

    # ---- part b: the per-chain result pages --------------------------------------------------------
    if 'b' in RUN6_PARTS:
        stage[0] = 'B6 per-chain pages (run 6)'
        go(part_b, 'b', 'part b')
        probe_candidates('run 6 part b')
        state['run6_parts'].append('b')
        write_summary()
        log(f'PART-DONE b read={counts["read"]} data={counts["data"]} not_read={counts["not-read"]} requests={counter[0]} elapsed={int(time.time() - T0)}s')
    log(f'RUN6 listed={len(rows)} read={counts["read"]} data={counts["data"]} not_read={counts["not-read"]} candidates={len(candidates)} kept={len(kept)} external_dali_links={len(state["external_dali_links"])} cdx_truncated={len(state["cdx_truncated"])}')

# ---- RUN 7 (B09 WP95) -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
RUN7_PAGES = os.environ.get('DALI_RUN7_PAGES', os.path.join(os.path.dirname(os.path.abspath(out)), 'run7_pages.tsv'))
RUN7_ASKED = os.environ.get('DALI_RUN7_ASKED', os.path.join(os.path.dirname(os.path.abspath(out)), 'run7_asked.txt.gz'))
MAX_ROUND7 = int(os.environ.get('DALI_MAX_R7', '3000'))
R7_HOST = re.compile(r'(^|\.)(ekhidna2?\.biocenter\.helsinki\.fi|bioinfo\.biocenter\.helsinki\.fi|jura\.ebi\.ac\.uk|www2\.ebi\.ac\.uk|www2\.embl-ebi\.ac\.uk)(:\d+)?$', re.I)      # hosts of the Holm group / the old Dali server
R7_DATA = re.compile(r'\.(gif|png|jpe?g|ico|css|js|pdf|ps|pdb|brk|swf|xml|tar|gz|tgz|zip|Z|bz2|mol|ent|cif|avi|mpe?g|mov|ppt|doc|xls|sxi|bmp|wav|mp3)$', re.I)
R7_PATH = re.compile(r'(?i)dali|holm|fssp')                                                                                                                 # or any in-scope host with such a path


def r7_wanted(h):
    """The link filter of run 7 (the same text is in analyse_dalilite_snapshots_run4.py, which derives run7_pages.tsv with it): an in-scope page that is on a Holm-group host or whose path names dali / holm / fssp."""
    pu = uparse(h)
    return (pu.scheme in ('http', 'https', 'ftp') and '?' not in h and not R7_DATA.search(pu.path) and bool(SCOPE_HOST.search(pu.netloc))
            and (bool(R7_HOST.search(pu.netloc)) or bool(R7_PATH.search(pu.path))))


def run7():
    log(f'PLAN run 7: pages {RUN7_PAGES}, asked {RUN7_ASKED}, delay {DELAY}s, cap {CAP} bytes')
    state['external_dali_links'] = []
    rows = [(l.rstrip('\n').split('\t') + ['', '', ''])[:4] for l in open(RUN7_PAGES) if l.strip() and not l.startswith('#')]
    import gzip
    asked = set()
    if os.path.exists(RUN7_ASKED):
        asked = {norm_asked(l.strip()) for l in gzip.open(RUN7_ASKED, 'rt', errors='replace') if l.strip()}
    state['run7_listed'], state['run7_read'], state['run7_not_read'], state['run7_rounds'] = len(rows), 0, 0, 0
    log(f'RUN7 {len(rows)} listed ({sum(1 for r in rows if r[0] == "u")} part u = unanswered of run 6, {sum(1 for r in rows if r[0] == "f")} part f = frontier of run-6 pages); {len(asked)} URLs of runs 2 - 6 known (not asked again)')
    write_summary()
    seen = {norm_asked(r[1]) for r in rows}
    queue = [(r[0], r[1], r[2] if r[2] else '-') for r in rows]
    counts = {'read': 0, 'data': 0, 'not-read': 0}
    total = 0
    rnd = 0
    while queue:
        rnd += 1
        state['run7_rounds'] = rnd
        stage[0] = f'R7 round {rnd}'
        q = {}
        for k, (kind, u, ts) in enumerate(queue, 1):
            total += 1
            res = page6(u, ts, f'7r{rnd}{kind}', k, q)
            counts[res] += 1
            state['run7_read'] = counts['read'] + counts['data']
            state['run7_not_read'] = counts['not-read']
        nxt = []
        for h in q:
            n = norm_asked(h)
            if r7_wanted(h) and n not in asked and n not in seen:
                seen.add(n)
                nxt.append(('g', h, '-'))
        log(f'ROUND7 {rnd}: {len(queue)} pages asked (read={counts["read"]} data={counts["data"]} not_read={counts["not-read"]}), {len(q)} in-scope links found, {len(nxt)} new ones pass the filter and are unasked')
        if total + len(nxt) > MAX_ROUND7:
            keep = max(0, MAX_ROUND7 - total)
            log(f'CAPPED run 7: {len(nxt)} new pages, only {keep} are fetched (the rest is LISTED in out/run7_unfetched.txt)')
            open(f'{out}/run7_unfetched.txt', 'w').write('\n'.join(u for _, u, _ in nxt[keep:]) + '\n')
            state['run7_capped'] = len(nxt) - keep
            nxt = nxt[:keep]
        queue = nxt
        write_summary()
    stage[0] = 'C7 candidates (run 7)'
    urls = [u for u in candidates if (u, 2008) not in tried]
    log(f'STAGE C (run 7): {len(urls)} new candidate links to probe')
    answers = {u: probe(u, 2008) for u in urls}
    kept_urls = [u for u in urls if answers.get(u) == 'KEPT']
    failed = [u for u in urls if answers.get(u) in ('GIVEUP', 'UNRESOLVED')]
    log(f'STAGE C (run 7) {len(urls)} URLs: {len(kept_urls)} kept an archive, {len(failed)} GIVEUP / UNRESOLVED; answers: ' + str({u: answers[u] for u in urls}))
    write_summary()
    stage_d(kept_urls, failed)
    log(f'RUN7 listed={len(rows)} rounds={rnd} read={counts["read"]} data={counts["data"]} not_read={counts["not-read"]} candidates={len(candidates)} kept={len(kept)}')
    log(f'PART-DONE 7 read={counts["read"]} data={counts["data"]} not_read={counts["not-read"]} rounds={rnd} requests={counter[0]} elapsed={int(time.time() - T0)}s')



try:
    if RESUME:
        load_resume()
    {'run4': run4, 'run5': run5, 'run6': run6, 'run7': run7}.get(os.environ.get('DALI_MODE'), run)()
    stage[0] = 'done'
    write_summary(final=True)
    log(f'DONE requests={counter[0]} kept={len(kept)} stats={stats}')
except Stopped as e:
    stage[0] += ' (STOPPED)'
    log(f'STOPPED by {e} in stage {stage[0]} after {counter[0]} requests: summary written (everything above is real answers; the stage was not finished)'
        + (' The network seems down (8 unanswered URLs in a row): run `./run.sh run6 resume` when it is back.' if str(e) == 'NETWORK-DOWN' else ''))
    write_summary(final=True)
    for tmp in (f'{out}/found/.tmp', f'{out}/cdx/.page'):
        if os.path.exists(tmp):
            os.remove(tmp)
    sys.exit(143 if str(e) == 'SIGTERM' else 4 if str(e) == 'NETWORK-DOWN' else 130)
except Exception as e:  # noqa: BLE001  (a bug must not lose the run: the summary is written, the zip is complete, `run.sh run6 resume` continues)
    import traceback
    stage[0] += ' (CRASH)'
    log(f'CRASH {type(e).__name__}: {e} in stage {stage[0]} after {counter[0]} requests: summary written; `./run.sh run6 resume` continues. ' + traceback.format_exc().replace('\n', ' | ')[-1500:])
    write_summary(final=True)
    sys.exit(1)
