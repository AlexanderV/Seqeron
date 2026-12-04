#!/usr/bin/env python3
"""analyse_dalilite_snapshots_run4.py - derived evidence of run 4 (and run 5) of the package handoff/A2-12b-s6b-dalilite-snapshots (audit A2-12b-s6, B09 WP92).

Question of the package: is there a DaliLite release older than 3.3 whose `DaliLite -pairwise pdb1.pdb pdb2.pdb` prints `Query` / `Sbjct` lines to STANDARD OUTPUT (the only place the glue
tc_generic_method.pl reads them)?  Run 4 read 146 captured pages of the Internet Archive that run 3 never read and followed their links one level.

This script reads the returned archive (a .zip or an unzipped `out/` directory; READ AS TEXT ONLY: nothing is extracted to an executable form, run or compiled) and writes a small gzip'd TSV of OWN FACTS
(URL, status, sha256, byte size, counts, one-line statements): no third-party text is stored.  `--pages DIR` (optional) is the full `out/pages` directory of the user's archive, which the repository does not
hold (third-party page texts); with it the TSV also carries, for each page, the sha256 / size of the saved text and the release facts found in it (version words, archive names, links to archives, the number of
lines that start with Query / Sbjct).  Without it only the request-level facts are written.

    python3 -I scripts/alignment/analyse_dalilite_snapshots_run4.py RUN4_ZIP_OR_DIR [--pages OUT_PAGES_DIR] [--run3 RUN3_ZIP_OR_DIR] [--run2-known run2_known_404.txt] [--out evidence.tsv.gz]

RUN 5 (B09 WP93):  `--run5-full RUN5_ZIP_OR_DIR --run5-pages OUT_PAGES_DIR [--run3 ...] [--run4 ...] [--emit-run6 PACKAGE_DIR] --out returned/A2-12b-s6b-run5-derived-evidence.tsv.gz` analyses run 5 (1743 requests: 7 PDFs, the CDX of
9 prefixes, 800 pages of the 1688 listed, 910 name probes) and, with `--emit-run6`, writes the own input data of run 6 (`run6_pages.tsv`: the 888 unread URLs + the unasked links; `run6_asked.txt.gz`: every URL that runs 2 - 5 asked).

RUN 6 (B09 WP94):  `--run6 ZIP_OR_DIR [ZIP_OR_DIR ...] [--out evidence.tsv.gz]` analyses a run 6 that may consist of SEVERAL PARTS: an interrupted run (part A) and the resumed run(s) (`./run.sh run6 resume`, whose zip holds the earlier part(s)
under `out/prev_run1/`, `out/prev_run2/` ... and the resumed part in `out/`), or several zips given one after the other (oldest first). Every part's `requests.log` is read in order; the LAST record of a request wins (a GIVEUP of part A that part B
answered is answered); the script prints the per-part numbers, the union of the final answers, the items that are still UNANSWERED (GIVEUP / UNRESOLVED / 000 / 5xx never answered: A2-12b-s6 cannot be closed while there are any), the BADURL
ones, the pages read, the MENTION / CANDIDATE / KEPT lines; every number is recomputed from the logs.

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


SCOPE_HOST = re.compile(r'(^|\.)(ebi\.ac\.uk|embl-ebi\.ac\.uk|helsinki\.fi|bioinformatics\.org)(:\d+)?$', re.I)
ASSET_EXT = re.compile(r'\.(gif|png|jpe?g|ico|css|js|ps|pdb|brk|swf|xml|mol|ent|cif|avi|tgz|gz|zip|Z|tar|bz2|pdf)$', re.I)
VERSION_PROSE = re.compile(r'(?i)dali\s*lite[^.\n]{0,60}?\(?version\s+(\d+(?:\.\d+)+)|version\s+(\d+(?:\.\d+)+)\s+(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)[a-z]*\.?\s*(?:19|20)\d\d')
TIER0 = re.compile(r'(?i)dali.?lite|dali_lite|licen[cs]e|dalitest')
# own one-line statements about the seven PDFs, keyed by the sha256 of the file (verified by reading the extracted texts; no quotation)
PDF_STATEMENTS = {
    'e5e06ef572a84709959ca0b046c25f4eb8f7ca066b9099ffde03d0f39f9b4c85': 'DaliLite.pdf (2 pages, Acrobat Distiller 4.0; the same file under ~holm/DaliLite 2003-03-15 and DaliLite 2005-02-19) is the 2000 Bioinformatics application note: DaliLite = Perl + Fortran77 '
        'package, two alignment options (pairwise, database search), output as FSSP file, results viewed through a web interface; it names no release number, no option such as -pairwise and no standard-output format; databases are on '
        'ftp.embl-ebi.ac.uk/pub/databases/dali (new host spelling, asked in run 6)',
    '6ec714f1f6c70b58e024aedde92bed3a323117000c3c0c3a53e68f6a0ae468f6': 'DaliTutorial2022.pdf (Dali server tutorial, AlphaFold era): exactly 1 048 576 bytes in both captures (pdftotext reads 0 characters: the file is cut; the own decoder reads 468 790 characters of mixed text); '
        'mentions a local DaliLite installation (see the Download tab) only; no release number, no command-line option, no output format of DaliLite; run 6 asks the live copy once',
    'e1e8231fa140a5ef40517377f7b22b6c0df4218fcd42403423cd228e6f73b293': 'DaliTutorial.pdf 2017 / 2019 (19 pages): tutorial of the Dali web server (summary lists, pairwise comparison through the server, results page); DaliLite appears once, as available for academic use from the '
        'download page; no release number, no option, no stdout statement',
    '756b9deb7210ff5ef9e72b262aa4254f3a51299c2f9ff5735feee3fb40c48201': 'DaliTutorial.pdf 2010 (37 pages): tutorial of the Dali web server; result files are index.html, summary.txt (parseable data), pdb90.html and one match list per chain (HTML); DaliLite appears once, '
        'as available for academic use from the download page; no release number, no option, no stdout statement',
}


def analyse_run5(a):
    s5 = Source(a.run5_full)
    rl = s5.text('requests.log')
    fl = s5.text('fetch.log')
    summ = json.loads(s5.text('summary.json') or '{}')
    reqs = [r for r in (parse_req_line(l) for l in rl.split('\n')) if r]
    rows = []
    out = rows.append
    # ---- (1) requests
    out(tsv_row('#header', 'kind=REQ5', 'id', 'method', 'http_or_rc', 'bytes', 'attempt', 'url_with_capture_or_cdx_query'))
    kinds = collections.Counter()
    for r in reqs:
        o = r['http'] if r['rc'] == '0' else 'rc' + r['rc']
        kinds[(r['method'], o)] += 1
        out(tsv_row('REQ5', r['id'], r['method'], o, r['bytes'], r['attempt'], (r['ts'] + ' ' + r['url']) if r['ts'] else r['url'][:200]))
    ids = sorted(r['id'] for r in reqs)
    print(f'run 5 requests recomputed: {len(reqs)} (ids {ids[0]}..{ids[-1]}, consecutive: {ids == list(range(ids[0], ids[-1] + 1))}); outcomes {dict(sorted(kinds.items()))}')
    m = re.search(r'SUMMARY FINAL stage=(\S+) elapsed_s=(\d+) requests=(\d+) ok=(\d+) notfound=(\d+) failed=(\d+) toolarge=(\d+) timeout=(\d+) archives_kept=(\d+) rejected_candidates=(\d+) text_pages=(\d+).*run5_pdfs=(\d+) run5_pdfs_read=(\d+) run5_capped=(\d+)', s5.text('report.txt'))
    n_ok = sum(c for (mm, o), c in kinds.items() if o.startswith('2'))
    n_404 = sum(c for (mm, o), c in kinds.items() if o == '404')
    n_transient = sum(c for (mm, o), c in kinds.items() if o in ('503', '504', '429') or (o.startswith('rc') and o != 'rc0'))
    print(f'recomputed: http 2xx={n_ok}, 404={n_404}, transient answers that were retried (503 / 504)={n_transient}')
    if m:
        g = [int(x) if x.isdigit() else x for x in m.groups()]
        print(f'CHECK SUMMARY: requests={g[2]} (recomputed {len(reqs)}: {g[2] == len(reqs)}) ok={g[3]} (recomputed 2xx {n_ok}: {g[3] == n_ok}) notfound={g[4]} (recomputed 404 {n_404}: {g[4] == n_404}) failed={g[5]} toolarge={g[6]} timeout={g[7]} '
              f'kept={g[8]} rejected={g[9]} pages={g[10]} pdfs={g[11]} read={g[12]} capped={g[13]} elapsed_s={g[1]} -> {g[1] / g[2]:.2f} s per request')
        out(tsv_row('#header', 'kind=SUMMARY5', 'requests', 'ok', 'notfound', 'failed', 'toolarge', 'timeout', 'archives_kept', 'rejected', 'pages', 'pdfs', 'pdfs_read', 'capped', 'elapsed_s'))
        out(tsv_row('SUMMARY5', g[2], g[3], g[4], g[5], g[6], g[7], g[8], g[9], g[10], g[11], g[12], g[13], g[1]))
    # ---- (2) the name probes by base
    head404 = collections.defaultdict(collections.Counter)
    for r in reqs:
        if r['method'] == 'HEAD':
            head404[r['url'].rsplit('/', 1)[0] + '/'][r['http'] if r['rc'] == '0' else 'rc' + r['rc']] += 1
    out(tsv_row('#header', 'kind=PROBE_BASE', 'base', 'head_requests', 'outcomes'))
    for b, c in sorted(head404.items()):
        out(tsv_row('PROBE_BASE', b, sum(c.values()), dict(c)))
    n_probe_urls = len({r['url'] for r in reqs if r['method'] == 'HEAD'})
    print(f'distinct HEAD URLs probed: {n_probe_urls} over {len(head404)} bases; outcomes {sum((c for c in head404.values()), collections.Counter())}')
    # ---- (3) CDX
    out(tsv_row('#header', 'kind=CDX5', 'query_label', 'rows'))
    for mm in re.finditer(r'^CDX (.*): (\d+) rows', fl, re.M):
        out(tsv_row('CDX5', mm.group(1), mm.group(2)))
    arch = [(mm.group(1), int(mm.group(2))) for mm in re.finditer(r'^CDX (.*\(archive extensions\)): (\d+) rows', fl, re.M)]
    print(f'CDX archive-extension queries: {len(arch)}, rows: {[n for _, n in arch]} (total {sum(n for _, n in arch)})')
    # ---- (4) the pages
    pages = sorted(glob.glob(os.path.join(a.run5_pages, '*.txt')) + glob.glob(os.path.join(a.run5_pages, '*.html')))
    out(tsv_row('#header', 'kind=PAGE5', 'url', 'capture', 'text_bytes', 'sha256_of_saved_text', 'file', 'category', 'n_links', 'Query_or_Sbjct_lines', 'version_words', 'archive_names_in_text'))
    chain = collections.Counter()
    ext_links = collections.defaultdict(set)
    n_pages = 0
    q_pages = []
    vers_pages = collections.defaultdict(set)
    chain_months = collections.Counter()
    for f in pages:
        raw = open(f, 'rb').read()
        txt = raw.decode('latin-1')
        first, _, body = txt.partition('\n')
        url, ts, real_url, real_ts = page_origin(first)
        isp = f.endswith('.pdf.txt')
        is_chain = '/dali/HTML/' in url and ':8080' in url
        hs = [] if isp else hrefs(body, real_url)
        qs = len(re.findall(r'^\s*(?:Query|Sbjct)[ =]', body, re.M))
        plain = re.sub(r'<[^>]*>', ' ', body)
        vers = sorted({v for rx in VERSION_RES for v in rx.findall(plain)} | {x for t in VERSION_PROSE.findall(plain) for x in t if x})
        names = sorted(set(re.findall(r'(?i)dali[ _.-]?lite[A-Za-z0-9_.-]*\.(?:tar\.gz|tgz|zip|tar\.Z|tar|gz)', body)))
        cat = 'pdf' if isp else ('chain' if is_chain else 'other')
        out(tsv_row('PAGE5', url, real_ts or ts, len(raw), hashlib.sha256(raw).hexdigest(), os.path.basename(f), cat, len(hs), qs, ','.join(vers), ','.join(names)))
        n_pages += 0 if isp else 1
        if qs:
            q_pages.append((url, ts, qs))
        for v in vers:
            vers_pages[v].add((url, real_ts or ts))
        if is_chain:
            chain['pages'] += 1
            chain['with_zero_links'] += 0 if hs else 1
            chain['with_query_sbjct_lines'] += 1 if qs else 0
            chain['archive_names'] += len(names)
            chain_months[(real_ts or ts)[:6]] += 1
        elif not isp:
            for h in hs:
                ext_links[norm_url(h)].add(url)
        else:
            for x in re.findall(r'(?:https?|ftp)://[^\s"<>()\\]+', body):
                ext_links[norm_url(x)].add(url)
    print(f'pages read (text pages, not PDFs): {n_pages}; per-chain result pages: {chain["pages"]}, of them with zero href/src: {chain["with_zero_links"]}, with Query/Sbjct line starts: {chain["with_query_sbjct_lines"]}, archive names: {chain["archive_names"]}')
    print(f'pages (not chain) with Query / Sbjct row starts: {q_pages}')
    out(tsv_row('#header', 'kind=CHAIN_TEMPLATE', 'read_chain_pages', 'with_zero_links', 'with_Query_Sbjct_lines', 'archive_names_in_text', 'capture_months'))
    out(tsv_row('CHAIN_TEMPLATE', chain['pages'], chain['with_zero_links'], chain['with_query_sbjct_lines'], chain['archive_names'], dict(sorted(chain_months.items()))))
    out(tsv_row('#header', 'kind=VERSION_WORD5', 'version', 'n_pages', 'first_page', 'first_capture'))
    for v in sorted(vers_pages, key=lambda x: [int(t) if t.isdigit() else 0 for t in x.split('.')]):
        pg = sorted(vers_pages[v], key=lambda x: x[1])
        out(tsv_row('VERSION_WORD5', v, len(pg), pg[0][0], pg[0][1]))
    print('version words in the run-5 pages:', {v: len(p) for v, p in sorted(vers_pages.items())})
    # ---- (5) the PDFs
    out(tsv_row('#header', 'kind=PDF5', 'url', 'capture', 'sha256', 'bytes', 'pdf_pages', 'chars_pdftotext', 'chars_fallback', 'producer', 'filters', 'n_dalilite', 'n_pairwise', 'n_stdout_words', 'n_tar_gz', 'statement'))
    for mm in re.finditer(r'^PDF5 (\S+) (\d+) sha256=(\S+) bytes=(\d+) pages=(\S+) chars_pdftotext=(\d+) chars_fallback=(\d+) archive_names=(\S*) versions=(\S*) producer=(\S*) filters=(\S*)', fl, re.M):
        u, ts, sha, nb, npg, c1, c2, an, vs, prod, flt_ = mm.groups()
        ptxt = [f for f in pages if f.endswith('.pdf.txt') and os.path.basename(f).split('_')[2] == ts]
        body = open(ptxt[0], 'rb').read().decode('latin-1') if ptxt else ''
        cnt = (len(re.findall(r'(?i)dali\s*lite', body)), len(re.findall(r'(?i)pairwise', body)), len(re.findall(r'(?i)standard output|stdout', body)), len(re.findall(r'(?i)tar\.gz', body)))
        out(tsv_row('PDF5', u, ts, sha, nb, npg, c1, c2, prod, flt_, *cnt, PDF_STATEMENTS.get(sha, '?')))
        print(f'PDF5 {u.split("/")[-1]:24} {ts} sha {sha[:10]} bytes {nb:>8} pages {npg:>2} chars {c1:>6}/{c2:>6} DaliLite x{cnt[0]} pairwise x{cnt[1]} stdout x{cnt[2]} tar.gz x{cnt[3]}  statement known: {sha in PDF_STATEMENTS}')
    # ---- (6) the mentions / candidates
    out(tsv_row('#header', 'kind=MENTION5', 'name', 'on_page', 'capture'))
    for mm in re.finditer(r'^MENTION (\S+) on (\S+) (\S+)', fl, re.M):
        out(tsv_row('MENTION5', mm.group(1), mm.group(2), mm.group(3)))
    out(tsv_row('#header', 'kind=CANDIDATE5', 'url', 'why', 'answer'))
    ansm = re.search(r'STAGE C \(run 5\) \d+ URLs: .*answers of the candidates: (\{.*\})', fl)
    ans = {}
    if ansm:
        try:
            ans = eval(ansm.group(1), {'__builtins__': {}})
        except Exception:
            ans = {}
    for mm in re.finditer(r'^CANDIDATE (\S+) <- (.*)$', fl, re.M):
        out(tsv_row('CANDIDATE5', mm.group(1), mm.group(2), ans.get(mm.group(1), '?')))
    print('candidates and their answers:', ans)
    # ---- (7) the links of the 30 non-chain pages and the PDFs: hosts, unasked
    asked = set()
    for sx in [s5] + [Source(x) for x in (a.run3, a.run4_src) if x]:
        for l in sx.text('requests.log').split('\n'):
            r = parse_req_line(l)
            if r:
                asked.add(norm_url(r['url']))
    if a.run2_known:
        asked |= {norm_url(l.strip()) for l in open(a.run2_known) if l.strip() and not l.startswith('#')}
    hosts = collections.Counter(urllib.parse.urlparse(u).netloc for u in ext_links)
    out(tsv_row('#header', 'kind=LINK_HOST', 'host', 'distinct_links', 'in_scope_family', 'asked_links'))
    for h, n in hosts.most_common():
        out(tsv_row('LINK_HOST', h, n, bool(SCOPE_HOST.search(h)), sum(1 for u in ext_links if urllib.parse.urlparse(u).netloc == h and u in asked)))
    unasked = sorted(u for u in ext_links if u not in asked and not ASSET_EXT.search(u.split('?')[0]) and '?' not in u and re.match(r'(https?|ftp)://', u))
    inscope = [u for u in unasked if SCOPE_HOST.search(urllib.parse.urlparse(u).netloc)]
    out(tsv_row('#header', 'kind=LINK_UNASKED', 'url', 'in_scope_family', 'on_pages'))
    for u in unasked:
        out(tsv_row('LINK_UNASKED', u, u in inscope, len(ext_links[u])))
    print(f'distinct links on the non-chain pages / PDFs: {len(ext_links)} on {len(hosts)} hosts; unasked, not an asset: {len(unasked)}, of them in the Helsinki / EBI family: {len(inscope)}')
    print('links naming DaliLite:', sorted(u for u in ext_links if re.search(r'(?i)dali.?lite', u)))
    # ---- (8) the 888 unfetched URLs
    unf = [l.rstrip('\n').split('\t') for l in s5.text('run5_unfetched.txt').split('\n') if l.strip()]
    out(tsv_row('#header', 'kind=UNFETCHED', 'url', 'capture', 'category'))
    cats = collections.Counter()
    plan_a, plan_b = [], []
    for u, ts in unf:
        c = 'chain' if '/dali/HTML/' in u and ':8080' in u else ('a-tier0' if TIER0.search(u) else 'a-tier1')
        cats[c] += 1
        out(tsv_row('UNFETCHED', u, ts, c))
        (plan_b if c == 'chain' else plan_a).append((c, u, ts))
    print(f'unfetched URLs of run 5: {len(unf)} = {dict(cats)}; the run summary says capped={summ.get("run5_capped")}')
    unf_norm = {norm_url(u) for u, ts in unf}
    # ---- (9) run 6 input
    plan_a.sort(key=lambda x: (0 if x[0] == 'a-tier0' else 1, x[1], x[2]))
    extra = [u for u in inscope if norm_url(u) not in unf_norm] + ['ftp://ftp.embl-ebi.ac.uk/pub/databases/dali/', 'http://www.holmgroup.org/']
    extra = list(dict.fromkeys(extra))
    out(tsv_row('#header', 'kind=RUN6_PLAN', 'part', 'n'))
    out(tsv_row('RUN6_PLAN', 'a (CDX-listed non-chain pages: tier 0 = DaliLite / licence / dalitest paths first)', len(plan_a)))
    out(tsv_row('RUN6_PLAN', 'l (links of run-5 pages that no run asked)', len(extra)))
    out(tsv_row('RUN6_PLAN', 'p (live PDF)', 1))
    out(tsv_row('RUN6_PLAN', 'b (per-chain result pages)', len(plan_b)))
    print(f'run 6 plan: a={len(plan_a)} (tier0 {cats["a-tier0"]}), l={len(extra)}, p=1, b={len(plan_b)}')
    if a.emit_run6:
        with open(os.path.join(a.emit_run6, 'run6_pages.tsv'), 'w') as f:
            f.write('# run6_pages.tsv: the pages run 6 reads (B09 WP93). Columns: part, url, capture timestamp (`-` = nearest capture of the URL), note. OWN DATA (URLs only), derived by scripts/alignment/analyse_dalilite_snapshots_run4.py --run5-full from\n')
            f.write('# out/run5_unfetched.txt of run 5 (the 888 CDX-listed pages that the 800-page cap of run 5 left unread) and from the links of the pages / PDFs read in run 5 that no run asked.\n')
            f.write('# part a = the %d non-chain pages (tier 0 = path names DaliLite / licence / dalitest first); l = %d links of read pages that no run asked (+ the ftp.embl-ebi.ac.uk host named in DaliLite.pdf, the group home page www.holmgroup.org);\n' % (len(plan_a), len(extra)))
            f.write('# p = one live PDF (the 2022 tutorial was cut at 1 MiB in both captures); b = the %d per-chain result pages www.bioinfo.biocenter.helsinki.fi:8080/dali/HTML/*.html (read last; run 5 read 770 of the same template: none has a link).\n' % len(plan_b))
            for c, u, ts in plan_a:
                f.write(f'a\t{u}\t{ts}\t{c}\n')
            for u in extra:
                f.write(f'l\t{u}\t-\tunasked link\n')
            f.write('p\thttp://ekhidna2.biocenter.helsinki.fi/dali/DaliTutorial2022.pdf\t-\tlive copy of the 2022 tutorial (cut at 1 MiB in the archive)\n')
            for c, u, ts in plan_b:
                f.write(f'b\t{u}\t{ts}\tchain\n')
        known = sorted(u for u in asked if not u.startswith('https://web.archive.org') and '/cdx/search' not in u)
        with gzip.GzipFile(filename='', mode='wb', fileobj=open(os.path.join(a.emit_run6, 'run6_asked.txt.gz'), 'wb'), mtime=0) as g:
            g.write(('\n'.join(known) + '\n').encode())
        print(f'wrote run6_pages.tsv ({len(plan_a) + len(extra) + 1 + len(plan_b)} rows) and run6_asked.txt.gz ({len(known)} URLs)')
    text = '\n'.join(rows) + '\n'
    if a.out:
        with gzip.GzipFile(filename='', mode='wb', fileobj=open(a.out, 'wb'), mtime=0) as g:
            g.write(text.encode())
        print(f'written {a.out}: {len(rows)} rows, {len(text)} bytes before gzip')


BADURL_RC = {1, 3, 4, 43}


def decide6(rc, http, size, head):
    """Final status of one curl attempt (same rule as `decide` of fetch_dalilite_snapshots.py) or None when it was transient (to be asked again)."""
    flowing = (not head) and http.startswith('2') and size > 0
    if rc == 63:
        return 'TOO-LARGE'
    if rc == 28 and flowing:
        return 'TIMEOUT'
    if rc in BADURL_RC or rc == -2:
        return 'BADURL'
    if rc != 0 or http.startswith('5') or http in ('429', '000', ''):
        return None
    return 'OK' if http[:1] in ('2', '3') else 'NOT-FOUND'


def rkey(url):
    """An archive URL without scheme / host (`/web/<when>id_/<url>`), so that the parts of a resumed run agree even if the archive was reached by another name."""
    return re.sub(r'^https?://[^/]+(?=/(?:web|cdx)/)', '', url)


def run6_parts(sources):
    """[(label, Source, directory prefix)] oldest first: prev_run1, prev_run2, ... of a resumed zip, then the top-level out/ of it; the sources in command-line order."""
    parts = []
    for si, src in enumerate(sources):
        dirs = sorted({n[:-len('requests.log')] for n in src.names if n == 'requests.log' or n.endswith('/requests.log')})
        def key(d):
            m = re.search(r'prev_run(\d+)/$', d)
            return (0, int(m.group(1))) if m else (1, 0)
        for d in sorted(dirs, key=key):
            parts.append((f'src{si + 1}:{d or "."}', src, d))
    return parts


def analyse_run6(a):
    sources = [Source(p) for p in a.run6]
    parts = run6_parts(sources)
    if not parts:
        print('no requests.log found in the given archive(s)')
        return 2
    answers = {}            # (method, snapshot url) -> dict(status, http, part, rc)
    pages_read, pages_nr, pages_data = {}, {}, set()
    mentions, candidates_, kept_, part_done, skips = {}, {}, [], [], collections.Counter()
    per_part = []
    problems = []
    for label, src, d in parts:
        rl = src.read(d + 'requests.log').decode('utf-8', 'replace')
        rep = src.text(d + 'report.txt').split('\n')[0] if src.find(d + 'report.txt') else ''
        n_req = collections.Counter()
        last = None
        for line in rl.split('\n'):
            r = parse_req_line(line)
            if r:
                try:
                    rc = int(r['rc'])
                except ValueError:
                    rc = -1
                st = decide6(rc, r['http'], r['bytes'], r['method'] == 'HEAD')
                answers[(r['method'], rkey(r['snap']))] = dict(status=st, http=r['http'], part=label, rc=rc)
                n_req[(r['method'], r['http'] if rc == 0 else f'rc{rc}')] += 1
                last = (r['method'], rkey(r['snap']))
                continue
            m = re.match(r'^RESULT (\S+) (.*?) rc=(-?\d+) http=(\S*)', line)
            if m and last and last[1] == rkey(m.group(2)):
                if m.group(1) in ('TOO-LARGE', 'TIMEOUT', 'BADURL'):
                    answers[last]['status'] = m.group(1)
                else:                                                      # FAILED (old script) / GIVEUP / UNRESOLVED
                    answers[last].update(status=None, gaveup=m.group(1))
                continue
            m = re.match(r'^(?:RESUMED-SKIP )?PAGE (\S+) (\S+) \(', line)
            if m:
                pages_read[(m.group(1), m.group(2))] = label
                pages_nr.pop((m.group(1), m.group(2)), None)
                if line.startswith('RESUMED-SKIP'):
                    skips['PAGE'] += 1
                continue
            m = re.match(r'^(?:RESUMED-SKIP )?PAGE-NOT-READ (\S+) (\S+) status=(\S+) http=(\S*)', line)
            if m:
                if (m.group(1), m.group(2)) not in pages_read:
                    pages_nr[(m.group(1), m.group(2))] = f'{m.group(3)} {m.group(4)}'
                if line.startswith('RESUMED-SKIP'):
                    skips['PAGE-NOT-READ'] += 1
                continue
            m = re.match(r'^(?:RESUMED-SKIP )?PAGE-DATA (\S+) (\S+)', line)
            if m:
                pages_data.add((m.group(1), m.group(2)))
                continue
            if line.startswith('RESUMED-SKIP '):
                skips[line.split()[1]] += 1
            elif line.startswith('MENTION '):
                mentions.setdefault(line.split()[1], set()).add(' '.join(line.split()[3:5]))
            elif line.startswith('CANDIDATE '):
                candidates_[line.split()[1]] = label
            elif line.startswith('KEPT\tnew'):
                kept_.append(line.split('\t')[2])
            elif line.startswith('PART-DONE'):
                part_done.append((label, line[:120]))
            elif line.startswith(('CRASH', 'STOPPED')):
                problems.append((label, line[:160]))
        per_part.append((label, sum(n_req.values()), dict(sorted(n_req.items())), rep))
    # ---- numbers
    print(f'run 6 consists of {len(parts)} part(s): ' + ', '.join(l for l, _, _ in parts))
    for label, n, kinds, rep in per_part:
        print(f'  part {label}: {n} requests {kinds}')
        if rep:
            print(f'     SUMMARY: {rep[:260]}')
    final = collections.Counter(v['status'] or 'UNANSWERED' for v in answers.values())
    print(f'union over the parts: {len(answers)} distinct (method, URL) requests, final answers {dict(sorted(final.items()))}')
    un = sorted((k, v) for k, v in answers.items() if not v['status'])
    print(f'UNANSWERED (transient at the last attempt, GIVEUP / UNRESOLVED / FAILED, 000, 5xx): {len(un)}')
    for (m_, u), v in un[:40]:
        print(f'   {m_} {u[:150]} rc={v["rc"]} http={v["http"]} last asked in {v["part"]}' + (f' ({v["gaveup"]})' if v.get('gaveup') else ''))
    bad = sorted(u for (m_, u), v in answers.items() if v['status'] == 'BADURL')
    print(f'BADURL (curl rejected the URL itself, final): {len(bad)}' + ''.join(f'\n   {u[:150]!r}' for u in bad[:20]))
    print(f'pages read (distinct URL + capture, union): {len(pages_read)}; listed but not read: {len(pages_nr)} {dict(collections.Counter(pages_nr.values()))}; PAGE-DATA: {len(pages_data)}; resumed skips by kind: {dict(skips)}')
    print(f'MENTION names (union): {len(mentions)} {sorted(mentions)[:20]}; CANDIDATE links: {len(candidates_)}; archives kept: {len(kept_)} {kept_[:5]}')
    print('PART-DONE lines: ' + ' | '.join(f'{l}: {t}' for l, t in part_done) if part_done else 'PART-DONE lines: none')
    for l, t in problems:
        print(f'PROBLEM in {l}: {t}')
    print(f'VERDICT: {"every request has a final answer" if not un and not problems else "NOT COMPLETE: " + str(len(un)) + " unanswered request(s), " + str(len(problems)) + " stop / crash line(s): run `./run.sh run6 resume` again"}')
    if a.out:
        rows = ['\t'.join(['#header', 'kind=ANS6', 'method', 'status', 'http', 'rc', 'part', 'snapshot_url'])]
        for (m_, u), v in sorted(answers.items()):
            rows.append(tsv_row('ANS6', m_, v['status'] or 'UNANSWERED', v['http'], v['rc'], v['part'], u[:300]))
        text = '\n'.join(rows) + '\n'
        with gzip.GzipFile(filename='', mode='wb', fileobj=open(a.out, 'wb'), mtime=0) as g:
            g.write(text.encode())
        print(f'written {a.out}: {len(rows) - 1} rows')
    return 1 if un or problems else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run4', nargs='?')
    ap.add_argument('--pages', help='directory with the full out/pages of the returned archive (never committed)')
    ap.add_argument('--run3', help='run-3 archive (zip or directory): its requests.log is merged into the "probed" set')
    ap.add_argument('--run2-known', help='run2_known_404.txt of the package: URLs answered 404 in run 2')
    ap.add_argument('--links-from-run3-pages', action='store_true', help='also resolve the hrefs of the pages stored in the run-3 archive (needs --run3); no PAGE rows are written for them')
    ap.add_argument('--run5', help='run-5 archive (zip or directory) of the same package: PDFs read with pdftotext (optional)')
    ap.add_argument('--out', default=None, help='gzip\'d TSV to write')
    ap.add_argument('--run5-full', help='run 5 archive (zip or directory): analyse run 5 (WP93) instead of run 4')
    ap.add_argument('--run5-pages', help='full out/pages directory of run 5 (never committed)')
    ap.add_argument('--run4', dest='run4_src', help='run-4 archive (zip or directory) for the asked-URL set of --run5-full')
    ap.add_argument('--emit-run6', help='package directory: write run6_pages.tsv and run6_asked.txt.gz there')
    ap.add_argument('--run6', nargs='+', help='run 6 archive(s) (zip or directory), oldest first; a resumed zip holds its earlier parts in out/prev_run*/')
    a = ap.parse_args()
    if a.run6:
        return sys.exit(analyse_run6(a))
    if a.run5_full:
        return analyse_run5(a)
    if not a.run4:
        ap.error('RUN4 archive required')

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
