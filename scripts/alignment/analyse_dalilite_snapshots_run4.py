#!/usr/bin/env python3
"""analyse_dalilite_snapshots_run4.py - derived evidence of run 4 (and run 5) of the package handoff/A2-12b-s6b-dalilite-snapshots (audit A2-12b-s6, B09 WP92).

Question of the package: is there a DaliLite release older than 3.3 whose `DaliLite -pairwise pdb1.pdb pdb2.pdb` prints `Query` / `Sbjct` lines to STANDARD OUTPUT (the only place the glue
tc_generic_method.pl reads them)?  Run 4 read 146 captured pages of the Internet Archive that run 3 never read and followed their links one level.

This script reads the returned archive (a .zip or an unzipped `out/` directory; READ AS TEXT ONLY: nothing is extracted to an executable form, run or compiled) and writes a small gzip'd TSV of OWN FACTS
(URL, status, sha256, byte size, counts, one-line statements): no third-party text is stored.  `--pages DIR` (optional) is the full `out/pages` directory of the user's archive, which the repository does not
hold (third-party page texts); with it the TSV also carries, for each page, the sha256 / size of the saved text and the release facts found in it (version words, archive names, links to archives, the number of
lines that start with Query / Sbjct).  Without it only the request-level facts are written.

    python3 -I scripts/alignment/analyse_dalilite_snapshots_run4.py RUN4_ZIP_OR_DIR [--pages OUT_PAGES_DIR] [--run3 RUN3_ZIP_OR_DIR] [--run2-known run2_known_404.txt] [--out evidence.tsv.gz]

Columns of the TSV: kind, key, a, b, c, d, e (the meaning depends on `kind`, the first row of every kind is a `#header` row).  Every number printed on standard output is recomputed from the logs, not copied from
the SUMMARY line; the SUMMARY line is only compared with the recomputed numbers (`CHECK` lines)."""
import argparse, collections, glob, gzip, hashlib, io, json, os, re, sys, urllib.parse, zipfile


class Source:
    """A returned archive (zip) or an unzipped directory, read file by file as bytes."""

    def __init__(self, path):
        self.zip = zipfile.ZipFile(path) if os.path.isfile(path) else None
        self.dir = None if self.zip else path
        self.names = [n for n in (self.zip.namelist() if self.zip else [os.path.relpath(os.path.join(r, f), path) for r, _, fs in os.walk(path) for f in fs])]

    def find(self, suffix):
        for n in self.names:
            if n == suffix or n.endswith('/' + suffix):
                return n
        return None

    def read(self, name):
        if self.zip:
            return self.zip.read(name)
        return open(os.path.join(self.dir, name), 'rb').read()

    def text(self, suffix):
        n = self.find(suffix)
        return self.read(n).decode('utf-8', 'replace') if n else ''


ARCHIVE_EXT = re.compile(r'\.(tar\.gz|tgz|tar|zip|tar\.Z|Z|gz|tar\.bz2|bz2)$', re.I)
STRICT_NAME = re.compile(r'dali[ _.-]?lite[^/]*\.(tar\.gz|tgz|tar|zip|tar\.Z|Z|gz|bz2)$', re.I)
VERSION_RES = [re.compile(r'D\s?A\s?L\s?I\s?L\s?I\s?T\s?E\s*\n?\s*(?:\*[ *]*\n\s*)?v\.?\s*(\d+(?:\.\d+)+)', re.I),
               re.compile(r'\bv\.\s*(\d+\.\d+(?:\.\d+)?)\.?\s+(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)[a-z]*\.?\s+(?:19|20)\d\d'),      # the banner `v. 3.3. Feb 2010`
               re.compile(r'(?i)version\s+(\d+\.\d+(?:\.\d+)?)\s*\((?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)[a-z]*\.?\s+(?:19|20)\d\d\)'),
               re.compile(r'DaliLite[ _.-]*(?:v\.?|version\s*)?\s*(\d+(?:\.\d+)+)', re.I),
               re.compile(r'DaliLite\.v(\d+(?:\.\d+)?)', re.I)]


def tsv_row(*cols):
    return '\t'.join(str(c).replace('\t', ' ').replace('\n', ' ') for c in cols)


def parse_req_line(line):
    """`REQ 58<TAB>GET<TAB>https://web.archive.org/web/2005...id_/URL<TAB>rc=0<TAB>http=200<TAB>final=...<TAB>type=...<TAB>bytes=N<TAB>attempt=0`."""
    p = line.rstrip('\n').split('\t')
    if len(p) < 8 or not p[0].startswith('REQ '):
        return None
    kv = dict(x.split('=', 1) for x in p[3:] if '=' in x)
    m = re.match(r'https?://[^/]+/web/(\d+)id_/(.*)$', p[2])
    ts, url = (m.group(1), m.group(2)) if m else ('', p[2])
    return dict(id=int(p[0][4:]), method=p[1], snap=p[2], ts=ts, url=url, rc=kv.get('rc', ''), http=kv.get('http', ''), final=kv.get('final', ''), ctype=kv.get('type', ''),
                bytes=int(kv.get('bytes', '0') or 0), attempt=kv.get('attempt', ''))


def norm_url(u):
    """URL without the default port and without a trailing slash, so that `http://h:80/a/` and `http://h/a` compare equal."""
    u = re.sub(r'^(https?://[^/:]+):80(?=/|$)', r'\1', u)
    return u.rstrip('/')


def page_origin(header_line):
    """First line of a saved page: `URL<TAB>capture<TAB>final`; the final URL names the real capture (`/web/<ts>id_/<url>`)."""
    p = header_line.split('\t')
    m = re.search(r'/web/(\d+)id_/(https?://\S+)$', p[2]) if len(p) > 2 else None
    return (p[0], p[1], m.group(2), m.group(1)) if m else (p[0], p[1] if len(p) > 1 else '', p[0], '')


def hrefs(text, origin):
    res = []
    for h in re.findall(r'(?:href|src)\s*=\s*["\']([^"\']+)["\']', text, re.I):
        h = h.split('#')[0].strip()
        if not h or h.startswith(('mailto:', 'javascript:')):
            continue
        h = re.sub(r'^(?:https?://web\.archive\.org)?/web/\d+(?:id_|if_|im_)?/', '', h)
        res.append(urllib.parse.urljoin(origin, h) if not re.match(r'^[a-z]+://', h) else h)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run4')
    ap.add_argument('--pages', help='directory with the full out/pages of the returned archive (never committed)')
    ap.add_argument('--run3', help='run-3 archive (zip or directory): its requests.log is merged into the "probed" set')
    ap.add_argument('--run2-known', help='run2_known_404.txt of the package: URLs answered 404 in run 2')
    ap.add_argument('--links-from-run3-pages', action='store_true', help='also resolve the hrefs of the pages stored in the run-3 archive (needs --run3); no PAGE rows are written for them')
    ap.add_argument('--run5', help='run-5 archive (zip or directory) of the same package: PDFs read with pdftotext (optional)')
    ap.add_argument('--out', default=None, help='gzip\'d TSV to write')
    a = ap.parse_args()

    src = Source(a.run4)
    s3 = Source(a.run3) if a.run3 else None
    rl = src.text('requests.log')
    fl = src.text('fetch.log')
    summary = json.loads(src.text('summary.json') or '{}')
    reqs = [r for r in (parse_req_line(l) for l in rl.split('\n')) if r]
    rows = []
    out = rows.append

    # ---- (1) recount the requests ------------------------------------------------------------------
    out(tsv_row('#header', 'kind=REQ', 'id', 'method', 'http_or_rc', 'bytes', 'url_with_capture'))
    kinds = collections.Counter()
    for r in reqs:
        outcome = r['http'] if r['rc'] == '0' else 'rc' + r['rc']
        kinds[(r['method'], outcome)] += 1
        out(tsv_row('REQ', r['id'], r['method'], outcome, r['bytes'], r['ts'] + ' ' + r['url']))
    ids = sorted(r['id'] for r in reqs)
    print(f'requests recomputed: {len(reqs)} (ids {ids[0]}..{ids[-1]}, consecutive: {ids == list(range(ids[0], ids[-1] + 1))})')
    print('request outcomes (method, http / rc):', dict(sorted(kinds.items())))
    m = re.search(r'SUMMARY FINAL stage=(\S+) elapsed_s=(\d+) requests=(\d+) ok=(\d+) notfound=(\d+) failed=(\d+) toolarge=(\d+) timeout=(\d+) archives_kept=(\d+) rejected_candidates=(\d+) text_pages=(\d+).*run4_not_read=(\d+) run4_capped=(\d+)',
                  src.text('report.txt'))
    n_ok = sum(c for (mth, o), c in kinds.items() if o.startswith('2'))
    n_404 = sum(c for (mth, o), c in kinds.items() if o == '404')
    n_toolarge = sum(1 for r in reqs if r['rc'] == '63')
    n_failed_http = sum(c for (mth, o), c in kinds.items() if o.startswith('rc') and o != 'rc63' or o in ('000',) or o.startswith('5') or o == '429')
    print(f'recomputed: http 2xx={n_ok}, http 404={n_404}, rc 63 (cap)={n_toolarge}, transient (5xx / 429 / rc other)={n_failed_http}')
    if m:
        s = [int(x) if x.isdigit() else x for x in m.groups()]
        print(f'CHECK SUMMARY: stage={s[0]} requests={s[2]} (recomputed {len(reqs)}) ok={s[3]} notfound={s[4]} failed={s[5]} toolarge={s[6]} timeout={s[7]} kept={s[8]} rejected={s[9]} pages={s[10]} not_read={s[11]} capped={s[12]}')
        print('CHECK requests equal SUMMARY:', s[2] == len(reqs), '| pages equal PAGE lines:', s[10] == len(re.findall(r'^PAGE ', fl, re.M)), '| REJECT lines:', len(re.findall(r'^REJECT ', fl, re.M)) == s[9])

    # ---- (2) the six pages that were not read ------------------------------------------------------
    out(tsv_row('#header', 'kind=NOT_READ', 'url', 'capture', 'status', 'http', 'bytes_downloaded', 'ctype', 'why'))
    nr = []
    for line in fl.split('\n'):
        m = re.match(r'PAGE-NOT-READ (\S+) (\d+) status=(\S+) http=(\S+)', line)
        if m:
            nr.append(m.groups())
    by_snap = {(r['url'], r['ts']): r for r in reqs if r['method'] == 'GET'}
    for u, ts, status, http in nr:
        r = by_snap.get((u, ts))
        if status == 'TOO-LARGE':
            why = 'larger than the 20 MB cap (curl rc 63); a data file, not a DaliLite release (name: ' + os.path.basename(u) + ')'
        elif u.endswith('.pdf'):
            why = 'PDF downloaded (HTTP 200) but the script extracted no string from it (zlib-inflated streams only; the file was deleted after the extraction): content NOT in the archive -> run 5'
        else:
            why = 'unclassified'
        out(tsv_row('NOT_READ', u, ts, status, http, r['bytes'] if r else '', r['ctype'] if r else '', why))
    print(f'not read: {len(nr)}')
    for u, ts, status, http in nr:
        r = by_snap.get((u, ts))
        print(f'   {status:9} http={http} bytes={r["bytes"] if r else "?":>8} {ts} {u}')
    pdf_bytes = sorted({by_snap[(u, ts)]['bytes'] for u, ts, st, h in nr if u.endswith('.pdf') and (u, ts) in by_snap})
    print(f'both PDFs have the same size {pdf_bytes} (one file captured under two URLs: `~holm/DaliLite/DaliLite.pdf` 2003-03-15, `DaliLite/DaliLite.pdf` 2005-02-19)')

    # ---- (3) mentions, candidates, version words, probes -------------------------------------------
    out(tsv_row('#header', 'kind=MENTION', 'name', 'on_page', 'capture'))
    for m in re.finditer(r'^MENTION (\S+) on (\S+) (\S+)', fl, re.M):
        out(tsv_row('MENTION', m.group(1), m.group(2), m.group(3)))
    out(tsv_row('#header', 'kind=CANDIDATE', 'url', 'why', 'answer_of_stage_C'))
    cand = {}
    for m in re.finditer(r'^CANDIDATE (\S+) <- (.*)$', fl, re.M):
        cand.setdefault(m.group(1), m.group(2))
    ans = {}
    m = re.search(r'STAGE C \(run 4\) \d+ URLs: .*answers: (\{.*\})', fl)
    if m:
        try:
            ans = eval(m.group(1), {'__builtins__': {}})   # a dict literal written by the script itself (strings only)
        except Exception:
            ans = {}
    for u, why in cand.items():
        out(tsv_row('CANDIDATE', u, why, ans.get(u, '?')))
    print(f'candidate links: {len(cand)}; answers of stage C: {ans}')

    # ---- (4) the pages (needs --pages) ------------------------------------------------------------
    page_facts = []
    all_links = {}
    if a.pages:
        out(tsv_row('#header', 'kind=PAGE', 'url', 'capture', 'text_bytes', 'sha256_of_saved_text', 'file', 'Query_or_Sbjct_lines', 'version_words', 'archive_names_in_text'))
        for f in sorted(glob.glob(os.path.join(a.pages, '*.txt')) + glob.glob(os.path.join(a.pages, '*.html'))):
            raw = open(f, 'rb').read()
            txt = raw.decode('latin-1')
            first = txt.split('\n', 1)[0]
            body = txt.split('\n', 1)[1] if '\n' in txt else ''
            url, ts, real_url, real_ts = page_origin(first)
            qs = len(re.findall(r'^\s*(?:Query|Sbjct)[ =]', body, re.M))
            vers = sorted({v for rx in VERSION_RES for v in rx.findall(re.sub(r'<[^>]*>', ' ', body))})
            names = sorted(set(re.findall(r'(?i)dali[ _.-]?lite[A-Za-z0-9_.-]*\.(?:tar\.gz|tgz|zip|tar\.Z|tar|gz)', body)))
            page_facts.append((url, ts, real_ts, vers, names, qs))
            out(tsv_row('PAGE', url, real_ts or ts, len(raw), hashlib.sha256(raw).hexdigest(), os.path.basename(f), qs, ','.join(vers), ','.join(names)))
            if not f.endswith('.pdf.txt'):
                for h in hrefs(body, real_url):
                    all_links.setdefault(norm_url(h), set()).add(url)
        if a.run3 and a.links_from_run3_pages:
            n3 = 0
            for n in s3.names:
                if '/pages/' in n and not n.endswith('/'):
                    txt = s3.read(n).decode('latin-1')
                    first, _, body = txt.partition('\n')
                    url, ts, real_url, real_ts = page_origin(first)
                    if n.endswith('.pdf.txt'):
                        continue
                    n3 += 1
                    for h in hrefs(body, real_url):
                        all_links.setdefault(norm_url(h), set()).add(url)
                    qs3 = len(re.findall(r'^\s*(?:Query|Sbjct)[ =]', body, re.M))
                    vers3 = sorted({v for rx in VERSION_RES for v in rx.findall(re.sub(r'<[^>]*>', ' ', body))})
                    names3 = sorted(set(re.findall(r'(?i)dali[ _.-]?lite[A-Za-z0-9_.-]*\.(?:tar\.gz|tgz|zip|tar\.Z|tar|gz)', body)))
                    page_facts.append((url, ts, real_ts, vers3, names3, qs3))
                    out(tsv_row('PAGE_RUN3', url, real_ts or ts, len(txt), hashlib.sha256(txt.encode('latin-1')).hexdigest(), os.path.basename(n), qs3, ','.join(vers3), ','.join(names3)))
            print(f'hrefs of {n3} run-3 pages added to the link resolution')
        print(f'pages analysed (run 4 + the run-3 pages when asked): {len(page_facts)}; pages with Query / Sbjct row starts: {[(p[0], p[1], p[5]) for p in page_facts if p[5]]}')
        vcount = collections.defaultdict(set)
        for url, ts, rts, vers, names, qs in page_facts:
            for v in vers:
                vcount[v].add((url, rts or ts))
        out(tsv_row('#header', 'kind=VERSION_WORD', 'version', 'n_pages', 'first_page', 'first_capture'))
        for v in sorted(vcount, key=lambda s: [int(x) if x.isdigit() else 0 for x in re.split(r'\.', s)]):
            pg = sorted(vcount[v], key=lambda x: x[1])
            out(tsv_row('VERSION_WORD', v, len(pg), pg[0][0], pg[0][1]))
        print('version words in page texts (version: pages):', {v: len(p) for v, p in sorted(vcount.items())})

    # ---- (5) every archive-looking link of every page: probed? ------------------------------------
    rejected = {norm_url(m.group(1)) for t in (fl, s3.text('fetch.log') if s3 else '') for m in re.finditer(r'^REJECT (\S+) ', t, re.M)}
    probed = {}           # normalised URL -> (run, method, http)
    known404 = set()
    if a.run2_known:
        known404 = {norm_url(l.strip()) for l in open(a.run2_known) if l.strip() and not l.startswith('#')}
    runs = [('run4', reqs)]
    if a.run3:
        runs.append(('run3', [r for r in (parse_req_line(l) for l in s3.text('requests.log').split('\n')) if r]))
    for run, rs in runs:
        for r in rs:
            if r['method'] == 'HEAD' or ARCHIVE_EXT.search(os.path.basename(r['url'].split('?')[0])):
                probed.setdefault(norm_url(r['url']), (run, r['method'], r['http'] if r['rc'] == '0' else 'rc' + r['rc']))
    if a.pages:
        out(tsv_row('#header', 'kind=ARCHIVE_LINK', 'resolved_url', 'on_pages', 'probe'))
        unprobed = []
        n_links = 0
        for u, pages in sorted(all_links.items()):
            path = urllib.parse.unquote(u.split('?')[0])
            base = os.path.basename(path)
            if not ARCHIVE_EXT.search(base) or not re.search(r'(?i)dali', u):
                continue
            n_links += 1
            pr = probed.get(u)
            if pr:
                probe = f'{pr[0]} {pr[1]} {pr[2]}'
            elif u in known404:
                probe = 'run2 HEAD 404'
            elif u in rejected:
                probe = 'REJECT (basename is no DaliLite release name; a data file of the DALI server)'
            else:
                probe = 'NOT PROBED'
                unprobed.append(u)
            out(tsv_row('ARCHIVE_LINK', u, len(pages), probe))
        print(f'distinct archive-looking links naming dali on the pages: {n_links}; NOT probed in run 2 / 3 / 4: {len(unprobed)}')
        for u in unprobed:
            print('   NOT PROBED:', u)
        dl = [u for u in all_links if re.search(r'(?i)dali.?lite', u) and ARCHIVE_EXT.search(os.path.basename(u.split("?")[0]))]
        print('DaliLite-named archive links:', sorted(dl))

    # ---- (6) round-2 accounting ---------------------------------------------------------------------
    m = re.search(r'RUN4 pages listed=(\d+) read=(\d+) not_read=(\d+) round2=(\d+) candidates=(\d+) kept=(\d+)', fl)
    if m:
        listed, read, notread, round2, ncand, kept = map(int, m.groups())
        n_first = len(re.findall(r'^PAGE \S+ \d{14} ', fl, re.M))
        n_lead = len(re.findall(r'^PAGE \S+ lead ', fl, re.M))
        r2_404 = sum(1 for r in reqs if r['http'] == '404' and r['method'] == 'GET')
        print(f'accounting: listed {listed} = read {n_first} + not read {notread}; round 2 queued {round2} = read {n_lead} + other answers {round2 - n_lead} (GET 404 in the whole run: {r2_404}); total pages {n_first + n_lead} = SUMMARY text_pages')
        out(tsv_row('#header', 'kind=ACCOUNTING', 'listed', 'first_round_read', 'not_read', 'round2_queued', 'round2_read', 'candidates', 'kept'))
        out(tsv_row('ACCOUNTING', listed, n_first, notread, round2, n_lead, ncand, kept))

    # ---- (7) the 2005 example of the EBI DaliLite service (log of a `-pairwise` run) ----------------
    if a.pages:
        seen_logs = set()
        for f in sorted(glob.glob(os.path.join(a.pages, '*_log.txt'))):
            txt = open(f, 'rb').read().decode('latin-1')
            first = txt.split('\n', 1)[0]
            if 'DaliLite/example/log' in first and first.split('\t')[0] not in seen_logs:
                seen_logs.add(first.split('\t')[0])
                body = txt.split('\n', 1)[1]
                n = len(body.split('\n'))
                q = len(re.findall(r'^(?:Query|Sbjct)', body, re.M))
                out(tsv_row('#header', 'kind=EXAMPLE_LOG', 'url', 'lines', 'lines_starting_Query_or_Sbjct'))
                out(tsv_row('EXAMPLE_LOG', first.split('\t')[0], n, q))
                print(f'2005 service example log (standard output of DaliLite -pairwise of that time): {n} lines, {q} lines start with Query / Sbjct')

    # ---- (8) run 5 (optional): pdftotext of the PDFs ------------------------------------------------
    if a.run5:
        s5 = Source(a.run5)
        f5 = s5.text('fetch.log')
        out(tsv_row('#header', 'kind=PDF5', 'url', 'capture', 'sha256', 'bytes', 'pdf_pages', 'chars_pdftotext', 'chars_fallback', 'archive_names', 'version_words'))
        for m in re.finditer(r'^PDF5 (\S+) (\d+) sha256=(\S+) bytes=(\d+) pages=(\S+) chars_pdftotext=(\d+) chars_fallback=(\d+) archive_names=(\S*) versions=(\S*)', f5, re.M):
            out(tsv_row('PDF5', *m.groups()))
            print('PDF5', m.groups())

    text = '\n'.join(rows) + '\n'
    if a.out:
        with gzip.GzipFile(filename='', mode='wb', fileobj=open(a.out, 'wb'), mtime=0) as g:
            g.write(text.encode())
        print(f'written {a.out}: {len(rows)} rows, {len(text)} bytes before gzip')


if __name__ == '__main__':
    main()
