#!/usr/bin/env python3
"""Self-test of fetch_dalilite_snapshots.py / in_container.sh / pack_out.sh against a LOCAL MOCK of the Internet Archive (no network; the real archive is not reachable from the audit sandbox).
The mock serves /cdx/search/cdx (matchType prefix / exact, filter=[!]field:regex, collapse, limit, showResumeKey / resumeKey) and /web/<when>id_/<url> (nearest capture, 302 to the full timestamp, HEAD, Content-Length or not,
429 every Nth request, stalls). Fixture releases are tiny tar.gz files built in memory. Run: python3 selftest_mock.py   (prints SELFTEST OK; about 1 - 2 minutes)
Scenarios checked: (1) full run: truncated CDX (limit 5 x 3 pages) with TRUNCATED logged, an archive that only the second CDX page lists, a DB tarball rejected by the basename filter (no GET), a huge file with Content-Length
(HEAD -> TOO-LARGE, no GET), a huge chunked file without length (GET killed at the cap -> TOO-LARGE), duplicate captures (3 captures of one URL, 2 distinct digests -> 2 GETs, the same digest never twice), an archive reachable only through a
link on a CDX-listed page, a licence text page saved under pages/, 429 retried, the run-2 known-404 list honoured, inspection of every kept archive written as it is kept, SUMMARY line; (2) DALI_REPROBE asks the run-2 pairs again;
(3) SIGTERM while a GET stalls: the script exits 143 within seconds with report.txt / summary.json written and no .tmp left; (4) in_container.sh forwards SIGTERM to the script; (5) pack_out.sh excludes out/found, .tmp and big files; (7) run 4 (pages list, links one level, capped round 2, a PDF); (8) run 5 (PDFs behind ASCII85 / LZW read with pdftotext + the own decoder, a CDX-listed page on a host nobody asked, a name matrix).
WP94 scenarios (run 6 repairs): (10) hrefs `casp5.html ` / `Andreas Heger` / a no-break space / a fragment are queued NORMALISED and answered at once with the real back-off scale 1 (the whole scenario must finish in seconds: the defect was 33 min per link),
the raw href stays in the log, a host with a space is BADHREF, a URL that curl rejects (rc 3) is BADURL at once (one request, no back-off); (11) a transient 503 is retried and answered, a persistent connection reset (000) ends as GIVEUP after
3 retries, is counted (`gaveup=1`) and listed in out/run6_gaveup.txt; (12) RESUME: the answered pages / 404 / BADURL are not asked again (their saved text is re-used and its links followed), only the GIVEUP is asked; a second resume
(prev_run1 + prev_run2) asks nothing; (13) a part A written by the OLD script (rc=3 rows with a space in the URL, 000 rows, 503, a saved page) is resumed; (14) the analysis script reads a two-part run 6 (two zips and one resumed zip).WP95 scenario (15): run 7 (DALI_MODE=run7) asks only run7_pages.tsv (a repaired link, a frontier page, an ftp page, a 404), follows the links of the NEWLY read pages with the filter (Holm-group host or dali / holm / fssp path) to a fixed point (rounds 1 - 4),
does not ask a URL of run7_asked.txt.gz, an image, a query string, a presentation, an EBI page without a dali path or a university page, probes and keeps an archive linked from a round-2 page, counts a 404, writes the run7_* SUMMARY fields; the analysis script reads run 6 alone
(`repaired form NOT ASKED YET`, verdict NOT COMPLETE) and run 6 + run 7 (verdict complete), derives run7_pages.tsv / run7_asked.txt.gz from a synthetic run 6 (`--run6-full --emit-run7`), and its normalize_url equals the package's on 9 probes.
"""
import gzip, hashlib, io, os, re, signal, subprocess, sys, tarfile, tempfile, threading, time, urllib.parse
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, 'fetch_dalilite_snapshots.py')
H = 'http://ekhidna.biocenter.helsinki.fi/dali_lite/downloads/'
BIG = 6_000_000


def release(version, changes_extra='', licence='ACADEMIC LICENCE AGREEMENT FOR THE PROGRAM DaliLite'):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode='w:gz') as t:
        def add(name, text):
            b = text.encode()
            ti = tarfile.TarInfo(f'DaliLite_{version}/{name}')
            ti.size = len(b)
            t.addfile(ti, io.BytesIO(b))
        add('CHANGES', f'Changes in DaliLite v.{version} (Feb 2010)\n{changes_extra}\n')
        add('LICENCE', licence + '\n')
        add('README', 'DaliLite fixture\n')
        add('DaliLite', '#!/usr/bin/perl\nprint "Running";\n# DaliLite -pairwise <pdbfile1> <pdbfile2> <jobid>\nprint OUT "<h3> Query=$cd1 Sbjct=$cd2 </h3>";\n')
    return buf.getvalue()


A, B, C, D = release('3.3', 'a'), release('3.3', 'b - a different capture'), release('2.4.1'), release('2.2')


def make_pdf(filters, text):
    """A minimal PDF: one page, one text stream written through the `filters` chain (a list of 'A85' / 'Fl' / 'LZW'), the text as `(...) Tj` lines."""
    import base64, zlib
    content = ('BT /F1 10 Tf 72 700 Td ' + ' '.join(f'({ln}) Tj 0 -14 Td' for ln in text.split('\n')) + ' ET').encode()
    data = content
    for f in filters:                      # applied in the order given; the dictionary lists them in the reverse (decoding) order
        if f == 'Fl':
            data = zlib.compress(data)
        elif f == 'A85':
            data = base64.a85encode(data) + b'~>'
        elif f == 'LZW':
            data = lzw_encode(data)
    names = {'Fl': '/FlateDecode', 'A85': '/ASCII85Decode', 'LZW': '/LZWDecode'}
    flt = '[' + ' '.join(names[f] for f in reversed(filters)) + ']'
    objs = [b'<< /Type /Catalog /Pages 2 0 R >>', b'<< /Type /Pages /Kids [3 0 R] /Count 1 >>',
            b'<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Contents 4 0 R /Resources << /Font << /F1 5 0 R >> >> >>',
            b'<< /Length %d /Filter %s >>\nstream\n' % (len(data), flt.encode()) + data + b'\nendstream', b'<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>']
    out = bytearray(b'%PDF-1.3\n')
    offs = []
    for i, o in enumerate(objs, 1):
        offs.append(len(out))
        out += b'%d 0 obj\n' % i + o + b'\nendobj\n'
    xref = len(out)
    out += b'xref\n0 %d\n0000000000 65535 f \n' % (len(objs) + 1) + b''.join(b'%010d 00000 n \n' % o for o in offs)
    out += b'trailer\n<< /Size %d /Root 1 0 R >>\nstartxref\n%d\n%%%%EOF\n' % (len(objs) + 1, xref)
    return bytes(out)


def lzw_encode(data):
    """PDF LZWEncode, EarlyChange 1 (the test's own encoder: the script's decoder is checked against poppler's)."""
    table = {bytes([i]): i for i in range(256)}
    nxt, nbits, bits, nb, out = 258, 9, 0, 0, bytearray()

    def emit(code):
        nonlocal bits, nb
        bits = (bits << nbits) | code
        nb += nbits
        while nb >= 8:
            out.append((bits >> (nb - 8)) & 255)
            nb -= 8
        bits &= (1 << nb) - 1
    emit(256)
    w = b''
    for byte in data:
        c = bytes([byte])
        if w + c in table:
            w += c
            continue
        emit(table[w])
        table[w + c] = nxt
        nxt += 1
        if nxt == (1 << nbits):                    # EarlyChange 1: the code length grows one code before the table is full
            nbits += 1
        if nxt >= 4094:
            emit(256)
            table = {bytes([i]): i for i in range(256)}
            nxt, nbits = 258, 9
        w = c
    if w:
        emit(table[w])
    emit(257)
    if nb:
        out.append((bits << (8 - nb)) & 255)
    return bytes(out)


def data(scenario):
    """url -> list of captures dict(ts, status, mime, body | size, length, hide_cdx, stall)."""
    d = {}

    def cap(url, ts, body=None, status=200, mime='application/x-gzip', size=0, length=True, hide=False, stall=False):
        d.setdefault(url, []).append(dict(ts=ts, status=status, mime=mime, body=body, size=size, length=length, hide=hide, stall=stall))
    cap('http://www.ebi.ac.uk/~holm/DaliLite/', '20021006014055', b'<HTML><A HREF="dalilicence">licenced</A> <A HREF="DaliLite.pdf">pdf</A> DaliLite -align code1 code2</HTML>', mime='text/html')
    cap('http://www.ebi.ac.uk/~holm/DaliLite/dalilicence', '20010430025854', b'ACADEMIC LICENCE for DaliLite 2001 text', mime='text/plain', hide=True)
    cap(H + 'download.html', '20170709182157', b'<html>DaliLite_2.4.1 <a href="DaliLite_2.4.1.tar.gz">old</a> <a href="v3/DAT.tar.gz">db</a> <a href="v3/DaliLite.tar.gz">3.3</a></html>', mime='text/html')
    cap(H + 'DaliLite_2.4.1.tar.gz', '20050301000000', C, hide=True)                      # reachable only through the link on download.html
    cap(H + 'v3/DaliLite.tar.gz', '20140101000000', A)
    cap(H + 'v3/DaliLite.tar.gz', '20170709235707', A)                                    # same digest as the first capture
    cap(H + 'v3/DaliLite.tar.gz', '20200101000000', B)
    cap(H + 'v3/DAT.tar.gz', '20170709235754', size=BIG)                                  # database file: rejected by the basename filter, must never be fetched
    cap(H + 'v2/DaliLite_2.4.5.tar.gz', '20070101000000', size=BIG, length=True)           # huge with Content-Length: HEAD -> TOO-LARGE
    cap(H + 'v4/DaliLite_4.0.tar.gz', '20180101000000', size=BIG, length=False)           # huge without length: the poll kills the GET
    cap(H + 'zzold/DaliLite_2.2.tar.gz', '20040101000000', D)                             # listed on page 2 of the CDX only
    for i in range(40):                                                                   # junk under .../dali/: more than 3 pages of 5 -> TRUNCATED
        cap(f'http://ekhidna.biocenter.helsinki.fi/dali/x{i:03d}.html', '20150101000000', b'x', mime='text/html')
    if scenario == 'run4':                                                                # run 4: pages that run 3 never read, their links, a PDF, a cap on round 2
        import zlib
        E = 'http://www.ebi.ac.uk/DaliLite/'
        cap(E + 'help.html', '20050219050507', b'<html>DaliLite_1.5.tgz is mentioned in the text. <a href="DaliLite_2.0.tar.gz">old</a> <a href="more.html">more</a> <a href="y1.html">y</a> <a href="y2.html">y</a> <a href="http://example.org/DaliLite_9.tar.gz">ext</a> <a href="http://example.org/dali_page.html">dali</a></html>', mime='text/html')
        cap(E + 'more.html', '20081212000000', b'<html><a href="old/DaliLite_1.0.tar.gz">1.0</a> <a href="x1.html">x</a> <a href="x2.html">x</a> <a href="x3.html">x</a></html>', mime='text/html')
        for i in (1, 2, 3):
            cap(E + f'y{i}.html', '20081212000000', b'<html>nothing</html>', mime='text/html')
            cap(E + f'x{i}.html', '20081212000000', b'<html>nothing</html>', mime='text/html')
        cap(E + 'DaliLite_2.0.tar.gz', '20030101000000', release('2.0'))
        cap(E + 'old/DaliLite_1.0.tar.gz', '20020101000000', release('1.0'))
        cap(E + 'DaliLite.pdf', '20050219142943', b'%PDF-1.4\n1 0 obj\n<<>>\nstream\n' + zlib.compress(b'(the code: http://www.ebi.ac.uk/DaliLite/pdfonly/DaliLite_0.9.tar.gz and DaliLite_0.8.tar.gz)') + b'\nendstream\nendobj\n', mime='application/pdf')
        cap(E + 'pdfonly/DaliLite_0.9.tar.gz', '20010101000000', release('0.9'))
    if scenario == 'run5':                                                                # run 5: PDFs behind ASCII85 / LZW, a host nobody asked, a CDX-listed page, a matrix-only archive
        B5 = 'http://www.bioinfo.biocenter.helsinki.fi:8080/dali/DaliLite/'
        cap('http://www.ebi.ac.uk:80/DaliLite/DaliLite.pdf', '20050219142943', make_pdf(['Fl', 'A85'], 'DaliLite download: http://www.ebi.ac.uk/DaliLite/pdfonly/DaliLite_0.9.tar.gz and DaliLite_0.8.tar.gz\nDaliLite v. 2.4.1 (March 2005)'), mime='application/pdf')
        cap('http://www.ebi.ac.uk:80/~holm/DaliLite/DaliLite.pdf', '20030315162316', make_pdf(['LZW'], 'DaliLite manual ' + ' '.join(f'line{i:03d} word{i * 7:04d}' for i in range(120)) + '\nsee DaliLite_0.7.tgz'), mime='application/pdf')
        cap('http://www.ebi.ac.uk/DaliLite/pdfonly/DaliLite_0.9.tar.gz', '20010101000000', release('0.9'))
        cap(B5 + 'index.html', '20040812114447', b'<html>D A L I L I T E v. 2.1 Feb. 2004 <a href="DaliLite_2.1.tar.gz">Click here</a> <a href="DaliLite.tar.gz">x</a></html>', mime='text/html')
        cap(B5 + 'DaliLite_2.1.tar.gz', '20040901000000', release('2.1'), hide=True)           # reachable only through the link on the CDX-listed page
        cap(B5 + 'DaliLite_1.0.tar.gz', '20040901000000', release('1.0'), hide=True)           # reachable only through the name matrix
        for i in range(3):
            cap(f'http://www.bioinfo.biocenter.helsinki.fi:8080/dali/q{i}.html', '20040101000000', b'<html>nothing</html>', mime='text/html')
    if scenario == 'run6':                                                                # run 6: pages / data / PDF / 404 in part a, round 2 with a known URL skipped, a live PDF, part c (CDX + matrix), per-chain pages with a link
        W = 'http://www.bioinfo.biocenter.helsinki.fi:8080/downloads/'
        W2 = 'http://www.bioinfo.biocenter.helsinki.fi/downloads/'
        cap(W + 'dalilite/', '20040815170255', b'<html>Index of dalilite <a href="README">README</a> <a href="DaliLite_2.1.tar.gz">tar</a> <a href="known.html">known</a> <a href="newpage.html">new</a> <a href="http://example.org/DaliLite_9.tar.gz">ext</a></html>', mime='text/html')
        cap(W + 'dalilite/DaliLite_2.1.tar.gz', '20040901000000', release('2.1'), hide=True)     # reachable only through the link on the part-a page
        cap(W + 'dalilite/newpage.html', '20081212000000', b'<html>DaliLite_1.5.tgz is mentioned here</html>', mime='text/html')
        cap(W + 'dalilite/README', '20081212000000', b'DaliLite readme', mime='text/plain')
        cap(W + 'dalilite/known.html', '20081212000000', b'<html>known to runs 3 - 5</html>', mime='text/html')
        cap(W + 'data.bin', '20040815170000', b'\x7fELF\x02\x01\x01\0' + b'\0' * 64, mime='application/octet-stream')
        cap(W + 'doc.pdf', '20040815170001', make_pdf(['Fl'], 'DaliLite documentation text and DaliLite_0.8.tar.gz'), mime='application/pdf')
        cap('http://www.bioinfo.biocenter.helsinki.fi:8080/dali/DaliLite/index.html', '20040812114447', b'<html>D A L I L I T E v. 2.1 Feb. 2004 <a href="DaliLite.tar.gz">Click here</a></html>', mime='text/html')
        cap(W2 + 'index.html', '20050101000000', b'<html>Downloads <a href="DaliLite_3.0.tar.gz">3.0</a></html>', mime='text/html')
        cap(W2 + 'DaliLite_3.0.tar.gz', '20050102000000', release('3.0'), hide=True)           # reachable only through the link on the CDX-listed part-c page
        cap(W2 + 'dali/DaliLite_1.0.tar.gz', '20050103000000', release('1.0'), hide=True)      # reachable only through the name matrix
        D6 = 'http://www.bioinfo.biocenter.helsinki.fi:8080/dali/HTML/'
        cap(D6 + '1aaaA.html', '20041128044933', b'<HTML><PRE>chain page without links</PRE></HTML>', mime='text/html')
        cap(D6 + '1aabA.html', '20041128044934', b'<HTML><PRE>chain page</PRE><a href="old/DaliLite_0.5.tar.gz">x</a></HTML>', mime='text/html')
        cap(D6 + 'old/DaliLite_0.5.tar.gz', '20041128044935', release('0.5'), hide=True)      # reachable only through a part-b page (probed after part b)
        cap(D6 + '1aacA.html', '20041128044936', b'<HTML><PRE>chain page</PRE></HTML>', mime='text/html')
        d['LIVE/live/t.pdf'] = [dict(ts='20260101000000', status=200, mime='application/pdf', body=make_pdf(['A85'], 'live pdf: DaliLite tutorial text'), size=0, length=True, hide=True, stall=False)]
    if scenario == 'wp94':                                                                # WP94: malformed hrefs, flaky answers, resume
        T = 'http://www.bioinfo.biocenter.helsinki.fi:8080/dali/templates/tuomas/'
        cap(T + 'index.html', '20040815170255', b'<html>DaliLite pages <a href="casp5.html ">casp5</a> <a href="Andreas Heger">AH</a> <a href="ok503.html">ok</a> <a href="dead.html">dead</a> <a href="gone.html">gone</a> '
            b'<a href="x%20y.html#frag">x y</a> <a href="lead.html\xa0">nbsp</a> <a href="http://exa mple.org/x.html">bad host</a> <a href="odd[1]|{2}.html">odd</a></html>', mime='text/html')
        for nm in ('casp5.html', 'Andreas Heger', 'ok503.html', 'dead.html', 'x y.html', 'lead.html', 'odd[1]|{2}.html'):
            cap(T + nm, '20040815170300', b'<html>page ' + nm.encode() + b' DaliLite_0.1.tgz mentioned</html>', mime='text/html')
        cap(T + 'chain1.html', '20041128044933', b'<html>chain page</html>', mime='text/html')
    if scenario == 'run7':                                                                # WP95: only the unanswered / unasked items, then the links of the NEW pages to a fixed point
        G = 'http://ekhidna.biocenter.helsinki.fi:8080/'
        P7 = 'http://www.bioinfo.biocenter.helsinki.fi:8080/templates/tuomas/'
        cap(P7 + 'Andreas Heger', '20040815170300', b'<html>personal page <a href="more.html">more</a></html>', mime='text/html')
        cap(P7 + 'more.html', '20040815170301', b'<html>nothing</html>', mime='text/html')
        cap(G + 'downloads', '20040815170255', b'<html><a href="dalilite/">dalilite</a> <a href="http://www.ebi.ac.uk/dali/x.html">x</a> <a href="http://www.ebi.ac.uk/other/y.html">y</a> <a href="http://www.helsinki.fi/z.html">z</a> '
            b'<a href="known.html">known</a> <a href="http://www.ebi.ac.uk/dali/pic.gif">pic</a> <a href="http://www.ebi.ac.uk/dali/q.cgi?a=1">q</a> <a href="http://www.ebi.ac.uk/dali/talk.ppt">ppt</a></html>', mime='text/html')
        cap(G + 'dalilite/', '20040815170256', b'<html>Index <a href="DaliLite_1.0.tar.gz">1.0</a> <a href="round3.html">r3</a></html>', mime='text/html')
        cap(G + 'dalilite/DaliLite_1.0.tar.gz', '20040901000000', release('1.0'), hide=True)    # reachable only through a link of a NEW page (round 2)
        cap(G + 'dalilite/round3.html', '20040815170257', b'<html>DaliLite_0.4.tgz is mentioned <a href="http://www.ebi.ac.uk/dali/deep.html">deep</a></html>', mime='text/html')
        cap('http://www.ebi.ac.uk/dali/deep.html', '20040815170258', b'<html>fixed point <a href="x.html">x</a> <a href="deep.html">self</a></html>', mime='text/html')
        cap('http://www.ebi.ac.uk/dali/x.html', '20040815170259', b'<html>x page</html>', mime='text/html')
        cap('http://www.ebi.ac.uk/other/y.html', '20040815170259', b'<html>must not be asked</html>', mime='text/html')
        cap('http://www.helsinki.fi/z.html', '20040815170259', b'<html>must not be asked</html>', mime='text/html')
        cap(G + 'known.html', '20040815170259', b'<html>known to runs 2 - 6</html>', mime='text/html')
        cap('ftp://ftp.ebi.ac.uk/pub/databases/fssp', '20040101000000', b'<html>Index of /pub/databases/fssp <a href="README.txt">r</a></html>', mime='text/html')
    if scenario == 'stall':
        cap(H + 'v5/DaliLite_5.0.tar.gz', '20190101000000', size=1_000_000, stall=True)
    return d


def norm(u):
    return u.replace(':80/', '/').rstrip('/')


class Mock(BaseHTTPRequestHandler):
    server_version = 'MockArchive'

    def log_message(self, *a):
        pass

    def reply(self, code, body=b'', ctype='text/html', length=True, extra=()):
        self.send_response(code)
        self.send_header('Content-Type', ctype)
        if length:
            self.send_header('Content-Length', str(len(body)))
        for k, v in extra:
            self.send_header(k, v)
        self.end_headers()
        if self.command != 'HEAD':
            try:
                self.wfile.write(body)
            except OSError:
                pass

    def do_HEAD(self):
        self.do_GET()

    def do_GET(self):
        srv = self.server
        with srv.lock:
            srv.n += 1
            srv.hits.append((self.command, self.path))
            n = srv.n
        if srv.delay:
            time.sleep(srv.delay)
        for sub, mode in list(srv.flaky.items()):                      # WP94: persistent connection reset (curl rc 52, http 000) / the first N answers are 503
            if sub in urllib.parse.unquote(self.path):
                if mode[0] == 'reset':
                    self.close_connection = True
                    return
                if mode[0] == '503' and mode[1] > 0:
                    mode[1] -= 1
                    return self.reply(503, b'busy')
        if n % srv.every429 == 0:
            return self.reply(429, b'slow down', extra=[('Retry-After', '0')])
        u = urllib.parse.urlparse(self.path)
        q = urllib.parse.parse_qs(u.query)
        if u.path == '/cdx/search/cdx':
            if srv.refuse_filters and 'filter' in q:
                return self.reply(400, b'bad filter')
            return self.cdx(q)
        if u.path.startswith('/live/'):
            caps = srv.data.get('LIVE' + u.path, [])
            return self.reply(200, caps[0]['body'], caps[0]['mime']) if caps else self.reply(404, b'no')
        m = re.match(r'^/web/(\d+)id_/(.*)$', u.path + ('?' + u.query if u.query else ''))
        if not m:
            return self.reply(404, b'no')
        when, url = m.group(1), urllib.parse.unquote(m.group(2))
        caps = srv.data.get(next((k for k in srv.data if norm(k) == norm(url)), None), [])
        if not caps:
            return self.reply(404, b'<html>nothing archived</html>')
        target = int((when + '0101000000')[:14]) if len(when) < 14 else int(when)
        c = min(caps, key=lambda c: abs(int(c['ts']) - target))
        if when != c['ts']:
            return self.reply(302, b'', extra=[('Location', f'/web/{c["ts"]}id_/' + urllib.parse.quote(url, safe=":/~%?&="))])
        if c['status'] != 200:
            return self.reply(c['status'], b'<html>x</html>')
        if c['body'] is not None:
            return self.reply(200, c['body'], c['mime'])
        size = c['size']
        self.send_response(200)
        self.send_header('Content-Type', c['mime'])
        if c['length']:
            self.send_header('Content-Length', str(size))
        self.end_headers()
        if self.command == 'HEAD':
            return
        sent = 0
        try:
            while sent < size:
                n_ = min(65536, size - sent)
                self.wfile.write((b'\x1f\x8b' + b'\0' * (n_ - 2)) if sent == 0 else b'\0' * n_)
                sent += n_
                if c['stall'] and sent >= 100_000:
                    time.sleep(60)
                    return
        except OSError:
            with srv.lock:
                srv.aborted.append(url)

    def cdx(self, q):
        srv = self.server
        url = q['url'][0]
        prefix = q.get('matchType', ['exact'])[0] == 'prefix'
        rows = []
        for orig, caps in srv.data.items():
            for c in caps:
                if c['hide']:
                    continue
                if (orig.startswith(url) if prefix else norm(orig) == norm(url)):
                    digest = hashlib.sha1((c['body'] or str(c['size']).encode()) + (b'1' if c['stall'] else b'')).hexdigest()[:12].upper() if c['body'] is not None or c['size'] else 'D'
                    if orig.endswith('v3/DAT.tar.gz') or c['size']:
                        digest = hashlib.sha1(orig.encode()).hexdigest()[:12].upper()
                    rows.append((orig, c['ts'], str(c['status']), c['mime'], digest))
        rows.sort()
        for f in q.get('filter', []):
            neg = f.startswith('!')
            field, regex = f.lstrip('!').split(':', 1)
            idx = {'original': 0, 'statuscode': 2, 'mimetype': 3}[field]
            rows = [r for r in rows if bool(re.fullmatch(regex, r[idx])) != neg]
        if q.get('collapse', [''])[0] == 'urlkey':
            seen, res = set(), []
            for r in rows:
                if r[0] not in seen:
                    seen.add(r[0])
                    res.append(r)
            rows = res
        if q.get('resumeKey'):
            k = q['resumeKey'][0]
            rows = [r for r in rows if f'{r[0]} {r[1]}' > k]
        limit = int(q.get('limit', ['5000'])[0])
        page, more = rows[:limit], len(rows) > limit
        text = ''.join(f'{r[1]} {r[2]} {r[3]} {r[4]} {r[0]}\n' for r in page)
        if more and q.get('showResumeKey'):
            text += f'\n{page[-1][0]} {page[-1][1]}\n'
        self.reply(200, text.encode(), 'text/plain')


def serve(scenario, every429=40, delay=0.0, refuse_filters=False, flaky=None):
    srv = ThreadingHTTPServer(('127.0.0.1', 0), Mock)
    srv.daemon_threads = True
    srv.data, srv.lock, srv.n, srv.hits, srv.aborted, srv.delay, srv.every429, srv.refuse_filters = data(scenario), threading.Lock(), 0, [], [], delay, every429, refuse_filters
    srv.flaky = flaky if flaky is not None else {}
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f'http://127.0.0.1:{srv.server_address[1]}'


def env_for(host, **kw):
    e = dict(os.environ, DALI_ARCHIVE_HOST=host, DALI_DELAY='0', DALI_BACKOFF_SCALE='0.01', DALI_MAX_BYTES='2000000', DALI_CDX_LIMIT='5', DALI_CDX_PAGES='3', DALI_GET_TIME='30')
    e.update(kw)
    return e


def check(cond, msg):
    print(('  ok   ' if cond else '  FAIL ') + msg)
    if not cond:
        FAILS.append(msg)


FAILS = []


def main():
    tmp = tempfile.mkdtemp(prefix='dalisim_')
    # ---- (1) full run
    print('(1) full run against the mock')
    srv, host = serve('main')
    work = os.path.join(tmp, 'w1')
    os.makedirs(work)
    known = os.path.join(work, 'run2_known_404.txt')
    open(known, 'w').write('http://www.bioinformatics.org/dali/DaliLite_1.0.tar.gz\n' + H + 'v3/DAT.tar.gz\n')      # the first: a run-2 pair; the second is also a CDX candidate? (rejected: no)
    out = os.path.join(work, 'out')
    t = time.time()
    r = subprocess.run([sys.executable, '-I', SCRIPT, out], env=env_for(host, DALI_KNOWN_404=known), capture_output=True, text=True, timeout=900)
    print(f'     exit {r.returncode} after {time.time() - t:.0f} s, {srv.n} mock requests')
    log = open(f'{out}/requests.log').read()
    rep = open(f'{out}/report.txt').read()
    paths = [p for (_, p) in srv.hits]
    gets = [p for (m_, p) in srv.hits if m_ == 'GET' and p.startswith('/web/')]
    check(r.returncode == 0, 'exit code 0')
    check(rep.startswith('SUMMARY FINAL') and 'archives_kept=4' in rep.split('\n')[0], 'report.txt starts with SUMMARY FINAL ... archives_kept=4: ' + rep.split('\n')[0][:150])
    check(len(os.listdir(f'{out}/found')) == 4 and not os.path.exists(f'{out}/found/.tmp'), '4 distinct archives in found/, no .tmp left')
    check('TRUNCATED' in log and 'cdx_truncated=1' in rep.split('\n')[0], 'TRUNCATED logged for the 40-row base (5 per page x 3 pages) and counted in the SUMMARY')
    check(any('zzold/DaliLite_2.2' in l and l.startswith('KEPT') for l in log.split('\n')), 'the archive that only CDX page 2 lists was kept (resumeKey pagination works)')
    check(re.search(r'REJECT .*v3/DAT\.tar\.gz', log) is not None and not any('DAT.tar.gz' in p for p in gets), 'DAT.tar.gz rejected by the basename filter and never fetched')
    check(not any('DaliLite_2.4.5' in p and p.startswith('/web/') and m_ == 'GET' for (m_, p) in srv.hits) and 'HEAD content-length' in log, 'huge file with Content-Length: HEAD -> TOO-LARGE, no GET')
    check(any('DaliLite_4.0' in p for p in gets) and re.search(r'RESULT TOO-LARGE .*DaliLite_4\.0\.tar\.gz rc=63', log) is not None and any('DaliLite_4.0' in a for a in srv.aborted), 'huge chunked file: GET started, killed at the cap (rc 63), TOO-LARGE, not retried (1 GET): ' + str(sum('DaliLite_4.0' in p for p in gets)))
    check(sum('DaliLite_4.0' in p for p in gets) == 1, 'the TOO-LARGE GET was not retried')
    v3 = [p for p in gets if 'v3/DaliLite.tar.gz' in p]
    check(len(v3) == 2 and not any('20170709235707' in p for p in v3), 'v3/DaliLite.tar.gz: 3 captures, 2 distinct digests -> exactly 2 GETs, the duplicate capture never fetched: ' + str(v3))
    check(any(l.startswith('KEPT\tnew') and 'DaliLite_2.4.1' in l for l in log.split('\n')), 'archive reachable only through a link on the CDX-listed page download.html was kept')
    pages = os.listdir(f'{out}/pages')
    check(any('dalilicence' in p for p in pages) or any('licence' in open(f'{out}/pages/{p}').read().lower() for p in pages), 'the licence page was saved as text under pages/: ' + str(pages))
    check('BACKOFF' in log and 'RESULT FAILED' not in log, '429 answers retried with back-off, no request FAILED')
    check(not any('bioinformatics.org/dali/DaliLite_1.0.tar.gz' in p for p in paths), 'a (base, name) pair in the run-2 known-404 list was not asked')
    check(not any('DaliLite_1.0.tar.gz' in p and 'www.ebi.ac.uk/dali/DaliLite/DaliLite_1.0' in p for p in paths), 'old bases x old names (run 2) not asked again')
    ins = sorted(os.listdir(f'{out}/inspect'))
    check(len(ins) == 4 and all(os.path.exists(f'{out}/inspect/{d}/members.txt') for d in ins), 'inspection written for every kept archive: ' + str(ins))
    check(rep.count('Query_Sbjct_lines_in_text_members=1') >= 4 and 'licence_file=' in rep and 'CHANGES_versions=3.3' in rep, 'report line per archive: licence file, CHANGES versions, Query/Sbjct line count')
    check(open(f'{out}/found_index.tsv').read().count('\n') == 5, 'found_index.tsv: 4 rows + header')
    check('PROGRESS' in r.stdout and 'PLAN run 3' in r.stdout, 'progress and plan lines on the console (stdout)')
    srv.shutdown()
    # pack_out.sh
    print('(5) pack_out.sh')
    open(f'{out}/found/.tmp', 'wb').write(b'x' * 5_000_000)
    open(f'{out}/big.bin', 'wb').write(b'x' * 4_000_000)
    zf = os.path.join(work, 'o.zip')
    subprocess.run(['bash', os.path.join(HERE, 'pack_out.sh'), out, zf], check=True)
    names = subprocess.run(['unzip', '-Z1', zf], capture_output=True, text=True).stdout.split('\n')
    check(any(n.endswith('requests.log') for n in names) and any(n.endswith('report.txt') for n in names), 'zip holds requests.log and report.txt')
    check(not any('/found/' in n for n in names) and not any('.tmp' in n for n in names) and not any(n.endswith('big.bin') for n in names), 'zip excludes out/found/*, .tmp and the 4 MB file; size %d bytes' % os.path.getsize(zf))
    # ---- (7) run 4
    print('(7) run 4: pages list, links one level, second round (capped), a PDF, archives only reachable from them')
    srv, host = serve('run4', every429=10 ** 9)
    work7 = os.path.join(tmp, 'w7')
    os.makedirs(work7)
    E = 'http://www.ebi.ac.uk/DaliLite/'
    open(os.path.join(work7, 'run4_pages.tsv'), 'w').write('# header\n' + f'{E}help.html\t20050219050507\ttext/html\n{E}DaliLite.pdf\t20050219142943\tapplication/pdf\n{E}missing.html\t20050101000000\ttext/html\n')
    r = subprocess.run([sys.executable, '-I', SCRIPT, os.path.join(work7, 'out')], env=env_for(host, DALI_MODE='run4', DALI_MAX_ROUND2='2'), capture_output=True, text=True, timeout=300)
    log7 = open(os.path.join(work7, 'out', 'requests.log')).read()
    rep7 = open(os.path.join(work7, 'out', 'report.txt')).read()
    kept7 = sorted(l.split('\t')[2].rsplit('/', 1)[-1] for l in log7.split('\n') if l.startswith('KEPT\tnew'))
    check(r.returncode == 0 and rep7.startswith('SUMMARY FINAL'), 'run 4 exit 0, SUMMARY FINAL: ' + rep7.split('\n')[0][:120])
    check(kept7 == ['DaliLite_0.9.tar.gz', 'DaliLite_1.0.tar.gz', 'DaliLite_2.0.tar.gz'], 'archives kept: one linked from a page, one from a round-2 page, one named only inside a PDF: ' + str(kept7))
    check('MENTION DaliLite_1.5.tgz' in log7 and 'MENTION DaliLite_0.8.tar.gz' in log7, 'archive names written in the text of a page / a PDF are logged (MENTION) even without a link')
    check('PAGE-NOT-READ' in log7 and 'run4_not_read=1' in rep7, 'a listed page that answers 404 is counted (run4_not_read=1)')
    check('CAPPED round 2' in log7 and 'run4_capped=1' in rep7 and os.path.exists(os.path.join(work7, 'out', 'round2_unfetched.txt')), 'round 2 cap logged, counted and the unfetched pages listed')
    check('EXTERNAL-LINK http://example.org/dali_page.html' in log7 and not any('dali_page' in p for (_, p) in srv.hits), 'an external page link named dali is listed, not fetched')
    check(any('example.org/DaliLite_9.tar.gz' in p for (_, p) in srv.hits), 'an archive link on an external host is probed')
    srv.shutdown()
    # ---- (8) run 5
    print('(8) run 5: PDFs behind ASCII85 / LZW read with pdftotext + the fallback decoder, a host nobody asked: CDX, linked page, name matrix')
    srv, host = serve('run5', every429=10 ** 9)
    work8 = os.path.join(tmp, 'w8')
    os.makedirs(work8)
    open(os.path.join(work8, 'run5_pdfs.tsv'), 'w').write('# header\nhttp://www.ebi.ac.uk:80/DaliLite/DaliLite.pdf\t20050219142943\tapplication/pdf\nhttp://www.ebi.ac.uk:80/~holm/DaliLite/DaliLite.pdf\t20030315162316\tapplication/pdf\nhttp://www.ebi.ac.uk:80/gone.pdf\t20030101000000\tapplication/pdf\n')
    open(os.path.join(work8, 'run5_bases.tsv'), 'w').write('# header\ncdx\thttp://www.bioinfo.biocenter.helsinki.fi:8080/\nmatrix\thttp://www.bioinfo.biocenter.helsinki.fi:8080/dali/DaliLite/\n')
    r = subprocess.run([sys.executable, '-I', SCRIPT, os.path.join(work8, 'out')], env=env_for(host, DALI_MODE='run5', DALI_QUICK='1'), capture_output=True, text=True, timeout=300)
    log8 = open(os.path.join(work8, 'out', 'requests.log')).read()
    rep8 = open(os.path.join(work8, 'out', 'report.txt')).read()
    kept8 = sorted(l.split('\t')[2].rsplit('/', 1)[-1] for l in log8.split('\n') if l.startswith('KEPT\tnew'))
    pdf5 = [l for l in log8.split('\n') if l.startswith('PDF5 ')]
    check(r.returncode == 0 and rep8.startswith('SUMMARY FINAL') and 'run5_pdfs=3 run5_pdfs_read=2 run5_capped=0' in rep8, 'run 5 exit 0, SUMMARY FINAL with run5_pdfs=3 run5_pdfs_read=2: ' + rep8.split('\n')[0][-80:])
    check(len(pdf5) == 2 and all('chars_pdftotext=' in l and 'sha256=' in l for l in pdf5), 'one PDF5 fact line per readable PDF: ' + str([l.split()[1][-30:] for l in pdf5]))
    chars = [(int(re.search(r'chars_pdftotext=(\d+)', l).group(1)), int(re.search(r'chars_fallback=(\d+)', l).group(1))) for l in pdf5]
    check(all(a > 50 and b > 50 for a, b in chars), 'both extractors read text from both PDFs (ASCII85+Flate, LZW): chars (pdftotext, fallback) = ' + str(chars))
    check(kept8 == ['DaliLite_0.9.tar.gz', 'DaliLite_1.0.tar.gz', 'DaliLite_2.1.tar.gz'], 'archives kept: named only in a PDF, found by the matrix, linked on a CDX-listed page: ' + str(kept8))
    check('MENTION DaliLite_0.8.tar.gz' in log8 and 'MENTION DaliLite_0.7.tgz' in log8, 'archive names written in the text of the PDFs are logged (MENTION)')
    check('PDF5-NOT-READ http://www.ebi.ac.uk:80/gone.pdf' in log8, 'a PDF that answers 404 is logged as not read')
    check(os.path.exists(os.path.join(work8, 'out', 'pages')) and len([f for f in os.listdir(os.path.join(work8, 'out', 'pages')) if f.startswith('r5_')]) >= 3 and os.path.isdir(os.path.join(work8, 'out', 'found', 'pdf5')), 'texts under out/pages/r5_*, the PDFs under out/found/pdf5 (never zipped)')
    srv.shutdown()
    # ---- (9) run 6
    print('(9) run 6: part a (pages, data, PDF, 404, round 2 with a known URL skipped, live PDF), part c (CDX + page link + name matrix), part b (per-chain pages), parts restart')
    srv, host = serve('run6', every429=10 ** 9)
    work9 = os.path.join(tmp, 'w9')
    os.makedirs(work9)
    W = 'http://www.bioinfo.biocenter.helsinki.fi:8080/downloads/'
    D6 = 'http://www.bioinfo.biocenter.helsinki.fi:8080/dali/HTML/'
    open(os.path.join(work9, 'run6_pages.tsv'), 'w').write('# header\n' + f'a\t{W}dalilite/\t20040815170255\ta-tier0\na\t{W}data.bin\t20040815170000\ta-tier1\na\t{W}doc.pdf\t20040815170001\ta-tier1\na\t{W}missing.html\t20040815170002\ta-tier1\n'
                                                                  + 'l\thttp://www.bioinfo.biocenter.helsinki.fi:8080/dali/DaliLite/index.html\t-\tunasked link\n'
                                                                  + f'p\t{host}/live/t.pdf\t-\tlive\n' + ''.join(f'b\t{D6}{c}.html\t{t}\tchain\n' for c, t in (('1aaaA', '20041128044933'), ('1aabA', '20041128044934'), ('1aacA', '20041128044936'))))
    open(os.path.join(work9, 'run6_bases.tsv'), 'w').write('# header\ncdx\thttp://www.bioinfo.biocenter.helsinki.fi/downloads/\nmatrix\thttp://www.bioinfo.biocenter.helsinki.fi/downloads/dali/\n')
    with gzip.open(os.path.join(work9, 'run6_asked.txt.gz'), 'wt') as g:
        g.write(W + 'dalilite/known.html\n')
    r = subprocess.run([sys.executable, '-I', SCRIPT, os.path.join(work9, 'out')], env=env_for(host, DALI_MODE='run6', DALI_QUICK='1'), capture_output=True, text=True, timeout=300)
    log9 = open(os.path.join(work9, 'out', 'requests.log')).read()
    rep9 = open(os.path.join(work9, 'out', 'report.txt')).read()
    kept9 = sorted(l.split('\t')[2].rsplit('/', 1)[-1] for l in log9.split('\n') if l.startswith('KEPT\tnew'))
    check(r.returncode == 0 and rep9.startswith('SUMMARY FINAL') and 'run6_listed=9 ' in rep9 and 'run6_parts=a,c,b' in rep9, 'run 6 exit 0, SUMMARY FINAL with run6_listed=9 run6_parts=a,c,b: ' + rep9.split('\n')[0][-110:])
    pd = [log9.find(f'PART-DONE {x}') for x in 'acb']
    check(all(i >= 0 for i in pd) and pd == sorted(pd), 'PART-DONE a, c, b in this order')
    check(kept9 == ['DaliLite_0.5.tar.gz', 'DaliLite_1.0.tar.gz', 'DaliLite_2.1.tar.gz', 'DaliLite_3.0.tar.gz'], 'archives kept: link on a part-a page, CDX-listed part-c page, name matrix, link on a part-b page (probed after part b): ' + str(kept9))
    check('PAGE-DATA ' + W + 'data.bin' in log9 and 'magic=elf' in log9, 'a 200 answer that is not text is logged as PAGE-DATA with its sha256 (body not kept)')
    check(log9.count('PDF6 ') >= 2 and 'MENTION DaliLite_0.8.tar.gz' in log9 and any(f.startswith('r6_') and f.endswith('.txt') for f in os.listdir(os.path.join(work9, 'out', 'pages'))), 'a PDF page and the live PDF are read (PDF6 lines), names inside the PDF are logged (MENTION), texts under out/pages/r6_*')
    check('PAGE-NOT-READ ' + W + 'missing.html' in log9 and 'run6_not_read=1' in rep9, 'a listed page that answers 404 is counted (run6_not_read=1)')
    check(any('newpage.html' in p_ for (_, p_) in srv.hits) and not any('known.html' in p_ for (_, p_) in srv.hits), 'round 2: the in-scope page linked from part a is read, the URL known to runs 3 - 5 is not asked again')
    check('MENTION DaliLite_1.5.tgz' in log9 and any('example.org/DaliLite_9.tar.gz' in p_ for (_, p_) in srv.hits), 'MENTION in a round-2 page; an archive link on an external host is probed')
    check(not os.path.exists(os.path.join(work9, 'out', 'listings', '.r6tmp')) and not [f for f in os.listdir(os.path.join(work9, 'out', 'listings')) if 'r6' in f], 'no copy of the pages in out/listings')
    srv.shutdown()
    # parts restart: only part b
    srv, host = serve('run6', every429=10 ** 9)
    work9b = os.path.join(tmp, 'w9b')
    os.makedirs(work9b)
    for fn in ('run6_pages.tsv', 'run6_bases.tsv', 'run6_asked.txt.gz'):
        open(os.path.join(work9b, fn), 'wb').write(open(os.path.join(work9, fn), 'rb').read())
    r = subprocess.run([sys.executable, '-I', SCRIPT, os.path.join(work9b, 'out')], env=env_for(host, DALI_MODE='run6', DALI_QUICK='1', DALI_RUN6_PARTS='b'), capture_output=True, text=True, timeout=300)
    rep9b = open(os.path.join(work9b, 'out', 'report.txt')).read()
    check(r.returncode == 0 and 'run6_parts=b' in rep9b and any('1aabA' in p_ for (_, p_) in srv.hits) and not any('dalilite/' in p_ for (_, p_) in srv.hits), 'DALI_RUN6_PARTS=b asks only the per-chain pages: ' + rep9b.split('\n')[0][-60:])
    srv.shutdown()
    # ---- (10) - (14) WP94: malformed hrefs, curl rc classification, capped back-off, resume, two-part analysis
    import shutil, zipfile
    T94 = 'http://www.bioinfo.biocenter.helsinki.fi:8080/dali/templates/tuomas/'
    BADPORT = 'http://127.0.0.1:99999/x.pdf'

    def inputs94(work):
        os.makedirs(work, exist_ok=True)
        open(os.path.join(work, 'run6_pages.tsv'), 'w').write(f'# header\na\t{T94}index.html\t20040815170255\tindex with malformed hrefs\np\t{BADPORT}\t-\tlive URL that curl rejects (rc 3)\nb\t{T94}chain1.html\t20041128044933\tchain\n')
        open(os.path.join(work, 'run6_bases.tsv'), 'w').write('# header\n')
        with gzip.open(os.path.join(work, 'run6_asked.txt.gz'), 'wt') as g:
            g.write('http://nowhere.example/\n')

    def run94(work, host, scale='0.01', resume=False):
        env = env_for(host, DALI_MODE='run6', DALI_RUN6_PARTS='a,b', DALI_BACKOFF_SCALE=scale)
        if resume:
            env['DALI_RESUME'] = '1'
        t0 = time.time()
        r_ = subprocess.run([sys.executable, '-I', SCRIPT, os.path.join(work, 'out')], env=env, capture_output=True, text=True, timeout=600)
        return r_, time.time() - t0, open(os.path.join(work, 'out', 'requests.log')).read(), open(os.path.join(work, 'out', 'report.txt')).read()

    def sweep(src_out, dst):                                  # what run.sh does: the previous ./out without found/ and listings/
        shutil.copytree(src_out, dst, ignore=shutil.ignore_patterns('found', 'listings', 'prev_run*', '.tmp*'))

    def hits_of(srv_, sub):
        return [p_ for (_, p_) in srv_.hits if sub in urllib.parse.unquote(p_)]

    print('(10) WP94: malformed hrefs normalised, curl rc 3 = BADURL at once (real back-off scale 1: no step may wait)')
    srv, host = serve('wp94', every429=10 ** 9)
    w10 = os.path.join(tmp, 'w10')
    inputs94(w10)
    r10, dt10, log10, rep10 = run94(w10, host, scale='1')
    all_paths = [p_ for (_, p_) in srv.hits]
    check(r10.returncode == 0 and rep10.startswith('SUMMARY FINAL') and dt10 < 40, f'run finished in {dt10:.1f} s with exit {r10.returncode} (the old code needed 7 attempts x up to 15 min per malformed link)')
    check('BACKOFF' not in log10, 'no back-off at all (every answer final)')
    check(any(p_.endswith('/templates/tuomas/casp5.html') for p_ in all_paths) and not any('casp5.html%20' in p_ or 'casp5.html ' in p_ for p_ in all_paths), 'href `casp5.html ` (trailing space) is queued as .../casp5.html')
    check(any('Andreas%20Heger' in p_ for p_ in all_paths) and not any('Andreas Heger' in p_ for p_ in all_paths), 'href `Andreas Heger` (space inside) is queued as .../Andreas%20Heger')
    check(any('x%20y.html' in p_ for p_ in all_paths) and not any('#frag' in p_ for p_ in all_paths) and not any('%A0' in p_ or '%C2%A0' in p_ for p_ in all_paths), 'valid %20 kept, fragment dropped, trailing no-break space stripped')
    check(any('odd%5B1%5D%7C%7B2%7D.html' in p_ for p_ in all_paths), 'illegal characters [ ] | { } percent-encoded (curl would reject them as globbing / malformed)')
    check("LINK-NORMALISED 'casp5.html '" in log10 and "LINK-NORMALISED 'Andreas Heger'" in log10, 'the ORIGINAL raw href stays in the log (LINK-NORMALISED lines)')
    check("BADHREF 'http://exa mple.org/x.html'" in log10 and not any('exa' in p_ and 'mple.org' in p_ and 'bioinfo' not in p_ for p_ in all_paths), 'a host with a space cannot be repaired: BADHREF logged, not requested, not retried')
    check(len([l for l in log10.split('\n') if l.startswith('REQ') and BADPORT in l]) == 1 and f'RESULT BADURL {BADPORT} rc=3' in log10 and 'badurl=1' in rep10 and 'gaveup=0' in rep10, 'curl rc=3 (port 99999) = final BADURL after ONE request, counted in the SUMMARY')
    check('PAGE-NOT-READ ' + T94 + 'gone.html' in log10 and 'run6_read=9 ' in rep10 and 'run6_not_read=1 ' in rep10, 'the 404 page is counted as not read, the other 9 pages are read: ' + rep10.split('\n')[0][-170:])
    srv.shutdown()

    print('(11) WP94: transient 503 retried and answered; persistent connection reset (000) -> GIVEUP after 3 retries, counted and listed')
    srv, host = serve('wp94', every429=10 ** 9, flaky={'ok503.html': ['503', 2], 'dead.html': ['reset']})
    w11 = os.path.join(tmp, 'w11')
    inputs94(w11)
    r11, dt11, log11, rep11 = run94(w11, host)
    check(r11.returncode == 0 and rep11.startswith('SUMMARY FINAL'), f'exit 0 in {dt11:.1f} s (a stuck URL does not stop the run)')
    check(len(hits_of(srv, 'ok503.html')) == 4 and any(l.startswith('PAGE ') and 'ok503.html' in l for l in log11.split('\n')) and log11.count('BACKOFF') == 2 + 3, '503 twice then 200: 3 requests (4 mock hits: the archive redirects to the capture), 2 back-offs, the page is read (back-offs in total with the GIVEUP URL: 5)')
    check(len(hits_of(srv, 'dead.html')) == 4 and f'RESULT GIVEUP {host}/web/2008id_/{T94}dead.html rc=52 http=000' in log11, 'persistent 000: 1 + 3 requests, then GIVEUP (not 7 attempts with pauses of 15 min)')
    check(' gaveup=1 ' in rep11 and ' failed=1 ' in rep11 and 'run6_read=8 ' in rep11 and 'run6_not_read=2 ' in rep11, 'SUMMARY counts the GIVEUP (gaveup=1) and the page as not read: ' + rep11.split('\n')[0][-170:])
    gv = open(os.path.join(w11, 'out', 'run6_gaveup.txt')).read()
    check('GIVEUP\t' in gv and 'dead.html' in gv and gv.count('\n') == 2, 'out/run6_gaveup.txt lists the unanswered URL: ' + gv.replace('\n', ' | ')[:200])
    srv.shutdown()

    srv, host = serve('wp94', every429=10 ** 9, flaky={'/web/': ['reset']})
    w11b = os.path.join(tmp, 'w11b')
    inputs94(w11b)
    env11b = env_for(host, DALI_MODE='run6', DALI_RUN6_PARTS='a,b', DALI_BACKOFF_SCALE='0.01', DALI_ABORT_STREAK='1')
    r11b = subprocess.run([sys.executable, '-I', SCRIPT, os.path.join(w11b, 'out')], env=env11b, capture_output=True, text=True, timeout=300)
    log11b = open(os.path.join(w11b, 'out', 'requests.log')).read()
    check(r11b.returncode == 4 and 'STOPPED by NETWORK-DOWN' in log11b and 'run `./run.sh run6 resume`' in log11b and open(os.path.join(w11b, 'out', 'report.txt')).read().startswith('SUMMARY FINAL') and ' gaveup=1 ' in open(os.path.join(w11b, 'out', 'report.txt')).read(),
          f'unanswered URLs in a row reach the limit (DALI_ABORT_STREAK, 8 by default; 1 here): the run stops with exit {r11b.returncode}, summary written, the log says to resume')
    srv.shutdown()

    print('(12) WP94: resume: answered pages / 404 / BADURL are not asked again, the GIVEUP is; a second resume asks nothing')
    srv, host = serve('wp94', every429=10 ** 9)
    w12 = os.path.join(tmp, 'w12')
    inputs94(w12)
    sweep(os.path.join(w11, 'out'), os.path.join(w12, 'out', 'prev_run1'))
    r12, dt12, log12, rep12 = run94(w12, host, resume=True)
    check(r12.returncode == 0 and rep12.startswith('SUMMARY FINAL'), f'resume exit 0 in {dt12:.1f} s')
    joined12 = ' '.join(urllib.parse.unquote(p_) for (_, p_) in srv.hits)
    check(not any(sub in joined12 for sub in ('tuomas/index.html', 'casp5.html', 'Andreas Heger', 'ok503.html', 'gone.html', 'chain1.html', 'x y.html', 'lead.html', 'odd[1]')), 'answered URLs (pages read, the 404) are not requested again: hits ' + str([urllib.parse.unquote(p_)[-30:] for (_, p_) in srv.hits]))
    check(len(hits_of(srv, 'dead.html')) == 2 and any(l.startswith('PAGE ') and 'dead.html' in l for l in log12.split('\n')), 'the GIVEUP URL is asked again (its link came from the re-used text of the saved page) and is now read')
    check('RESUMED-SKIP PAGE ' + T94 + 'index.html' in log12 and f'RESUMED-SKIP GET {BADPORT} status=BADURL' in log12 and 'RESUMED-SKIP PAGE-NOT-READ ' + T94 + 'gone.html' in log12, 'RESUMED-SKIP lines for a read page, the BADURL and the 404 page')
    check(' gaveup=0 ' in rep12 and ' failed=0 ' in rep12 and 'run6_read=9 ' in rep12 and 'run6_not_read=1 ' in rep12 and 'prev_parts=1' in rep12 and re.search(r'resumed_skipped=([1-9]\d*)', rep12) is not None, 'SUMMARY of the resumed part covers the whole run (read 9, not read 1, gaveup 0, prev_parts=1): ' + rep12.split('\n')[0][-190:])
    check(len(os.listdir(os.path.join(w12, 'out', 'pages'))) == 1 and 'MENTION DaliLite_0.1.tgz' in log12, 'only the newly read page is saved in out/pages of the resumed part (the others are in prev_run1/pages)')
    n12 = len(srv.hits)
    srv.shutdown()
    srv, host = serve('wp94', every429=10 ** 9)
    w12b = os.path.join(tmp, 'w12b')
    inputs94(w12b)
    sweep(os.path.join(w11, 'out'), os.path.join(w12b, 'out', 'prev_run1'))
    sweep(os.path.join(w12, 'out'), os.path.join(w12b, 'out', 'prev_run2'))
    r12b, _, log12b, rep12b = run94(w12b, host, resume=True)
    check(r12b.returncode == 0 and len(srv.hits) == 0 and 'prev_parts=2' in rep12b and ' gaveup=0 ' in rep12b and 'run6_read=9 ' in rep12b, f'second resume (prev_run1 + prev_run2): {len(srv.hits)} requests to the archive (everything is answered), read 9')
    srv.shutdown()

    print('(13) WP94: a part A written by the OLD script (rc=3 rows with a space in the URL, 000 rows, 503, one saved page) is resumed')
    srv, host = serve('wp94', every429=10 ** 9)
    w13 = os.path.join(tmp, 'w13')
    inputs94(w13)
    pa = os.path.join(w13, 'out', 'prev_run1')
    os.makedirs(os.path.join(pa, 'pages'))
    idx_body = data('wp94')[T94 + 'index.html'][0]['body'].decode('latin-1')
    open(os.path.join(pa, 'pages', 'r6_a0001_20040815170255_index.html.txt'), 'w').write(f'{T94}index.html\t20040815170255\t{host}/web/20040815170255id_/{T94}index.html\n' + idx_body)
    old = [f'REQ 1\tGET\t{host}/web/20040815170255id_/{T94}index.html\trc=0\thttp=200\tfinal={host}/web/20040815170255id_/{T94}index.html\ttype=text/html\tbytes={len(idx_body)}\tattempt=0\t']
    old += [f'REQ {2 + k}\tGET\t{host}/web/2008id_/{T94}casp5.html \trc=3\thttp=000\tfinal=\ttype=\tbytes=0\tattempt={k}\tcurl: (3) URL rejected: Malformed input to a URL function' for k in range(7)]
    old += [f'REQ 9\tGET\t{host}/web/2008id_/{T94}ok503.html\trc=0\thttp=503\tfinal=\ttype=text/html\tbytes=4\tattempt=0\t', f'REQ 10\tGET\t{host}/web/2008id_/{T94}dead.html\trc=52\thttp=000\tfinal=\ttype=\tbytes=0\tattempt=0\tEmpty reply',
            f'RESULT FAILED {host}/web/2008id_/{T94}dead.html rc=52 http=000']
    open(os.path.join(pa, 'requests.log'), 'w').write('\n'.join(old) + '\n')
    r13, dt13, log13, rep13 = run94(w13, host, resume=True)
    check(r13.returncode == 0 and 'prev_parts=1 prev_requests=10' in rep13 and not hits_of(srv, 'tuomas/index.html'), f'old-format part A (10 REQ rows) loaded; the page that it answered is not asked again (exit {r13.returncode})')
    check(any(p_.endswith('/templates/tuomas/casp5.html') for (_, p_) in srv.hits) and len(hits_of(srv, 'ok503.html')) == 2 and len(hits_of(srv, 'dead.html')) == 2, 'the normalised casp5.html, the 503 URL and the 000 URL are asked (503 / 000 / rc=3 are never final answers of the old part)')
    check(' gaveup=0 ' in rep13 and 'run6_read=9 ' in rep13 and re.search(r'RESUME 1 previous part\(s\).*10 requests read', log13) is not None, 'resumed part complete: read 9, gaveup 0')
    srv.shutdown()

    print('(14) WP94: the analysis script reads a two-part run 6 (two zips; one resumed zip)')
    ana = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'scripts', 'alignment', 'analyse_dalilite_snapshots_run4.py'))

    def zip_out(src_out, zpath, prefix='out/', extra=None):
        with zipfile.ZipFile(zpath, 'a') as z:
            for root, dirs, files in os.walk(src_out):
                dirs[:] = [d_ for d_ in dirs if d_ not in ('found', 'listings', 'prev_run1', 'prev_run2')]
                for f_ in files:
                    z.write(os.path.join(root, f_), prefix + os.path.relpath(os.path.join(root, f_), src_out))
    zA, zB, zC, zD = (os.path.join(tmp, n_) for n_ in ('A.zip', 'B.zip', 'C.zip', 'D.zip'))
    zip_out(os.path.join(w11, 'out'), zA)
    zip_out(os.path.join(w12, 'out'), zB)
    zip_out(os.path.join(w11, 'out'), zC, 'out/prev_run1/')
    zip_out(os.path.join(w12, 'out'), zC)
    zip_out(os.path.join(w13, 'out', 'prev_run1'), zD)
    def analyse(*zs):
        return subprocess.run([sys.executable, '-I', ana, '--run6', *zs], capture_output=True, text=True, timeout=120)
    zE = os.path.join(tmp, 'E.zip')
    zip_out(os.path.join(w13, 'out'), zE)
    a1, a2, a3, a4 = analyse(zA), analyse(zA, zB), analyse(zC), analyse(zD, zE)
    check(a1.returncode == 1 and 'UNANSWERED' in a1.stdout and re.search(r'UNANSWERED .*: 1\n', a1.stdout) is not None and 'dead.html' in a1.stdout and 'BADURL (curl rejected the URL itself, the request never reached the archive): 1; of them final (nothing to repair): 1' in a1.stdout and 'NOT COMPLETE' in a1.stdout, 'part A alone: 1 UNANSWERED (the GIVEUP), 1 BADURL, verdict NOT COMPLETE')
    check(a2.returncode == 0 and 'consists of 2 part(s)' in a2.stdout and re.search(r'UNANSWERED .*: 0\n', a2.stdout) is not None and 'every request has a final answer' in a2.stdout, 'part A + part B (two zips): union has 0 unanswered, verdict complete')
    check(a3.returncode == 0 and 'consists of 2 part(s)' in a3.stdout and 'prev_run1' in a3.stdout and 'every request has a final answer' in a3.stdout, 'one resumed zip (out/prev_run1 + out): the same union, verdict complete')
    check(re.search(r"pages read \(distinct URL \+ capture, union\): 9;", a3.stdout) is not None, 'pages read in the union: 9 (the part-B RESUMED-SKIP PAGE lines are not double counted): ' + (re.search(r'pages read[^\n]*', a3.stdout).group(0)[:150] if re.search(r'pages read[^\n]*', a3.stdout) else a3.stdout[-300:]))
    check(a4.returncode == 0 and 'UNANSWERED' in a4.stdout and re.search(r'UNANSWERED .*: 0\n', a4.stdout) is not None, 'a part A of the OLD script (rc=3 rows, 000 rows, RESULT FAILED) + its resumed part B: 0 unanswered in the union, the raw malformed link counted as BADURL: ' + re.search(r'UNANSWERED[^\n]*', a4.stdout).group(0)[:120])
    print('(15) WP95: run 7 asks only the listed items (the repaired link, the frontier, an ftp page), follows the links of the NEW pages with the filter to a fixed point, skips known URLs, probes archives; the analysis script reads run 6 + run 7')
    srv, host = serve('run7', every429=10 ** 9)
    w15 = os.path.join(tmp, 'w15')
    os.makedirs(w15)
    P7 = 'http://www.bioinfo.biocenter.helsinki.fi:8080/templates/tuomas/'
    G7 = 'http://ekhidna.biocenter.helsinki.fi:8080/'
    open(os.path.join(w15, 'run7_pages.tsv'), 'w').write(f'# header\nu\t{P7}Andreas%20Heger\t-\trepaired link\nf\t{G7}downloads\t-\tfrontier\nf\tftp://ftp.ebi.ac.uk/pub/databases/fssp\t-\tfrontier ftp\nf\t{G7}downloads/missing\t-\t404\n')
    with gzip.open(os.path.join(w15, 'run7_asked.txt.gz'), 'wt') as g:
        g.write(G7 + 'known.html\n')
    r15 = subprocess.run([sys.executable, '-I', SCRIPT, os.path.join(w15, 'out')], env=env_for(host, DALI_MODE='run7', DALI_QUICK='1'), capture_output=True, text=True, timeout=300)
    log15 = open(os.path.join(w15, 'out', 'requests.log')).read()
    rep15 = open(os.path.join(w15, 'out', 'report.txt')).read()
    kept15 = sorted(l.split('\t')[2].rsplit('/', 1)[-1] for l in log15.split('\n') if l.startswith('KEPT\tnew'))
    asked15 = [urllib.parse.unquote(p_) for (_, p_) in srv.hits if p_.startswith('/web/')]
    check(r15.returncode == 0 and rep15.startswith('SUMMARY FINAL') and 'run7_listed=4 ' in rep15 and 'gaveup=0' in rep15, 'run 7 exit 0, SUMMARY FINAL with run7_listed=4: ' + rep15.split('\n')[0][-170:])
    check(any(p_.endswith('/templates/tuomas/Andreas Heger') for p_ in asked15) and any('/more.html' in p_ and 'tuomas' in p_ for p_ in asked15), 'the repaired link (%20) is asked and read; the link on that NEW page is followed (host of the Holm group)')
    check(any('/dali/x.html' in p_ for p_ in asked15) and any('/dali/deep.html' in p_ for p_ in asked15) and 'run7_rounds=4' in rep15, 'path names dali on an EBI host: followed; rounds 1 - 4 (the fixed point: deep.html links only to URLs already asked): ' + re.search(r'run7_rounds=\d+', rep15).group(0))
    check(not any(x in p_ for p_ in asked15 for x in ('/other/y.html', 'helsinki.fi/z.html', 'known.html', 'pic.gif', 'q.cgi', 'talk.ppt')), 'not asked: an EBI page without a dali / holm / fssp path, a university page, a URL of runs 2 - 6, an image, a query string, a presentation')
    check(any('ftp://ftp.ebi.ac.uk/pub/databases/fssp' in p_ for p_ in asked15) and len([p_ for p_ in asked15 if p_.endswith('/dali/deep.html') and 'HEAD' not in p_]) >= 1, 'the ftp page is asked (nearest capture)')
    check(kept15 == ['DaliLite_1.0.tar.gz'] and 'MENTION DaliLite_0.4.tgz' in log15, 'an archive linked from a page read in round 2 is probed and kept; a name written in a round-3 page is a MENTION: ' + str(kept15))
    check('PAGE-NOT-READ ' + G7 + 'downloads/missing' in log15 and 'run7_not_read=1 ' in rep15 and 'run7_read=' in rep15, 'a listed URL that answers 404 is counted (run7_not_read=1)')
    reqs15 = [l.split('\t')[2] for l in log15.split('\n') if l.startswith('REQ ') and l.split('\t')[3] == 'rc=0' and l.split('\t')[4] == 'http=200' and l.split('\t')[1] == 'GET']
    check(len(reqs15) == len(set(reqs15)), 'no page was read twice (the self-link of deep.html and the repeated x.html are skipped)')
    srv.shutdown()
    # the analysis script: a run 6 that refused one link (old format) + this run 7
    old6 = os.path.join(tmp, 'old6', 'out')
    os.makedirs(old6)
    badu = '/web/2008id_/' + P7 + 'Andreas Heger'
    open(os.path.join(old6, 'requests.log'), 'w').write('\n'.join(
        [f'REQ 1\tGET\thttps://web.archive.org{badu}\trc=3\thttp=000\tfinal=\ttype=\tbytes=0\tattempt={i}\t' for i in range(2)] +
        [f'RESULT FAILED https://web.archive.org{badu} rc=3 http=000', f'PAGE-NOT-READ {P7}Andreas Heger - status=FAILED http=000']) + '\n')
    open(os.path.join(old6, 'report.txt'), 'w').write('SUMMARY FINAL stage=done requests=2\n')
    zOld, zNew = os.path.join(tmp, 'old6.zip'), os.path.join(tmp, 'new7.zip')
    zip_out(old6, zOld)
    zip_out(os.path.join(w15, 'out'), zNew)
    an1, an2 = analyse(zOld), analyse(zOld, zNew)
    check(an1.returncode == 1 and 'repaired form NOT ASKED YET: 1' in an1.stdout and 'Andreas%20Heger' in an1.stdout and 'NOT COMPLETE' in an1.stdout, 'run 6 alone: the refused link is not final, its normalised form is listed as NOT ASKED YET (verdict NOT COMPLETE)')
    check(an2.returncode == 0 and 'repaired and answered: 1' in an2.stdout and 'every request has a final answer' in an2.stdout, 'run 6 + run 7: the normalised form was answered, verdict complete: ' + (re.search(r'VERDICT[^\n]*', an2.stdout).group(0)[:120] if re.search(r'VERDICT', an2.stdout) else an2.stdout[-200:]))
    # --run6-full on a synthetic run-6 directory: derives run7_pages.tsv (the refused link + the frontier with the filter) and run7_asked.txt.gz
    f6 = os.path.join(tmp, 'full6')
    os.makedirs(os.path.join(f6, 'out', 'pages'))
    pk = os.path.join(tmp, 'pkg6')
    os.makedirs(pk)
    open(os.path.join(pk, 'run6_pages.tsv'), 'w').write('# header\na\thttp://www.bioinfo.biocenter.helsinki.fi:8080/downloads/index.html\t20040815170255\tx\n')
    with gzip.open(os.path.join(pk, 'run6_asked.txt.gz'), 'wt') as g:
        g.write('http://ekhidna.biocenter.helsinki.fi:8080/dali/known.html\n')
    open(os.path.join(f6, 'out', 'requests.log'), 'w').write(
        'REQ 1\tGET\thttps://web.archive.org/web/20040815170255id_/http://www.bioinfo.biocenter.helsinki.fi:8080/downloads/index.html\trc=0\thttp=200\tfinal=x\ttype=text/html\tbytes=100\tattempt=0\t\n'
        'PAGE http://www.bioinfo.biocenter.helsinki.fi:8080/downloads/index.html 20040815170255 (100 bytes)\n')
    open(os.path.join(f6, 'out', 'report.txt'), 'w').write('SUMMARY FINAL stage=done elapsed_s=5 requests=1 ok=1 notfound=0 failed=0 toolarge=0 timeout=0 archives_kept=0 rejected_candidates=0 text_pages=1 skipped_known_404=0 same_capture_skips=0 cdx_truncated=0 '
                                                  'run4_not_read=0 run4_capped=0 run5_pdfs=0 run5_pdfs_read=0 run5_capped=0 run6_listed=1 run6_read=1 run6_not_read=0 run6_capped=0 run6_parts=a\n')
    open(os.path.join(f6, 'out', 'fetch.log'), 'w').write('')
    open(os.path.join(f6, 'out', 'pages', 'r6_a0001_20040815170255_index.html.txt'), 'w').write(
        'http://www.bioinfo.biocenter.helsinki.fi:8080/downloads/index.html\t20040815170255\thttps://web.archive.org/web/20040815170255id_/http://www.bioinfo.biocenter.helsinki.fi:8080/downloads/index.html\n'
        '<html><a href="http://ekhidna.biocenter.helsinki.fi:8080/dali/known.html">k</a> <a href="http://ekhidna.biocenter.helsinki.fi:8080/dali/new.html">n</a> <a href="http://www.ebi.ac.uk/other/o.html">o</a> <a href="http://www.ebi.ac.uk/dali/p.html">p</a> '
        '<a href="http://www.ebi.ac.uk/dali/p.gif">g</a></html>')
    em = os.path.join(tmp, 'emit7')
    os.makedirs(em)
    rf = subprocess.run([sys.executable, '-I', ana, '--run6-full', os.path.join(f6, 'out'), '--run6-pages', os.path.join(f6, 'out', 'pages'), '--package', pk, '--emit-run7', em, '--out', os.path.join(tmp, 'ev.tsv.gz')], capture_output=True, text=True, timeout=120)
    plan7 = [l.split('\t')[:2] for l in open(os.path.join(em, 'run7_pages.tsv')) if l.strip() and not l.startswith('#')] if os.path.exists(os.path.join(em, 'run7_pages.tsv')) else []
    check(rf.returncode == 0 and sorted(u_ for _, u_ in plan7) == ['http://ekhidna.biocenter.helsinki.fi:8080/dali/new.html', 'http://www.ebi.ac.uk/dali/p.html'] and 'CHECK SUMMARY' in rf.stdout,
          'analysis --run6-full --emit-run7: the frontier = the unasked links that pass the filter (not the known one, not the EBI page without a dali path, not the image): ' + str(plan7) + rf.stderr[-300:])
    check(gzip.open(os.path.join(em, 'run7_asked.txt.gz'), 'rt').read().count('known.html') == 1, 'run7_asked.txt.gz holds the URLs of runs 2 - 6')
    # the two copies of normalize_url (script / analysis) agree
    ns = {'re': re, 'urllib': urllib}
    src_ = open(SCRIPT).read()
    exec(src_[src_.index('_EDGE = '):src_.index('def uparse')], ns)
    sys.path.insert(0, os.path.dirname(ana))
    import importlib.util
    spec = importlib.util.spec_from_file_location('ana6', ana)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    probes = ['http://h/a b', 'http://h/casp5.html ', 'http://h/odd[1]|{2}.html', 'http://h/x%20y#f', 'http://exa mple.org/x', 'http://h:99999/x', '  http://h/\xa0', 'http://h/%zz', 'http://h/\u00e9']
    check(all(ns['normalize_url'](x) == mod.normalize_url(x) for x in probes), 'normalize_url of the package script and of the analysis script agree on 9 probes')
    # ---- (2) DALI_REPROBE
    print('(2) DALI_REPROBE with DALI_QUICK')
    srv, host = serve('main', every429=10 ** 9)
    work2 = os.path.join(tmp, 'w2')
    os.makedirs(work2)
    open(os.path.join(work2, 'run2_known_404.txt'), 'w').write('x\n')
    r = subprocess.run([sys.executable, '-I', SCRIPT, os.path.join(work2, 'out')], env=env_for(host, DALI_QUICK='1', DALI_REPROBE='1'), capture_output=True, text=True, timeout=300)
    check(r.returncode == 0 and any('/web/2008id_/http://www.ebi.ac.uk/~holm/DaliLite/DaliLite_1.0.tar.gz' in p for (_, p) in srv.hits), 'with DALI_REPROBE the run-2 pairs are asked again')
    srv.shutdown()
    # ---- (6) CDX filters refused
    print('(6) CDX filter syntax refused (HTTP 400): fallback to the plain paginated query')
    srv, host = serve('main', every429=10 ** 9, refuse_filters=True)
    work6 = os.path.join(tmp, 'w6')
    os.makedirs(work6)
    r = subprocess.run([sys.executable, '-I', SCRIPT, os.path.join(work6, 'out')], env=env_for(host, DALI_QUICK='1'), capture_output=True, text=True, timeout=300)
    check(r.returncode == 0 and 'fallback: no filters' in r.stdout and any(l.startswith('KEPT\tnew') for l in r.stdout.split('\n')), 'filters refused -> plain query used, archives still found')
    srv.shutdown()
    # ---- (3) SIGTERM while a GET stalls
    print('(3) SIGTERM while a GET stalls')
    srv, host = serve('stall', every429=10 ** 9)
    work3 = os.path.join(tmp, 'w3')
    os.makedirs(work3)
    out3 = os.path.join(work3, 'out')
    p = subprocess.Popen([sys.executable, '-I', SCRIPT, out3], env=env_for(host, DALI_GET_TIME='120'), stdout=open(os.path.join(work3, 'console.txt'), 'w'), stderr=subprocess.STDOUT, text=True)
    deadline = time.time() + 120
    while time.time() < deadline and not any('DaliLite_5.0' in pp and m_ == 'GET' and pp.startswith('/web/') for (m_, pp) in srv.hits):
        time.sleep(0.5)
    time.sleep(1.5)
    t = time.time()
    p.send_signal(signal.SIGTERM)
    try:
        rc = p.wait(timeout=20)
    except subprocess.TimeoutExpired:
        p.kill()
        rc = 'HUNG'
    dt = time.time() - t
    check(rc == 143 and dt < 10, f'SIGTERM during a stalled GET: exit {rc} after {dt:.1f} s')
    rep3 = open(f'{out3}/report.txt').read().split('\n')[0] if os.path.exists(f'{out3}/report.txt') else ''
    check(rep3.startswith('SUMMARY FINAL') and 'STOPPED' in rep3 and os.path.exists(f'{out3}/summary.json'), 'report.txt SUMMARY written on SIGTERM: ' + rep3[:110])
    check(not os.path.exists(f'{out3}/found/.tmp') and 'STOPPED by SIGTERM' in open(f'{out3}/requests.log').read(), 'no .tmp left, STOPPED line logged')
    srv.shutdown()
    # ---- (4) in_container.sh forwards SIGTERM
    print('(4) in_container.sh: SIGTERM is forwarded to the script')
    srv, host = serve('stall', every429=10 ** 9)
    work4 = os.path.join(tmp, 'w4')
    os.makedirs(work4)
    sh = open(os.path.join(HERE, 'in_container.sh')).read()
    sh = re.sub(r'for u in .*?done\n', '', sh, flags=re.S).replace('/work', work4).replace('/opt/fetch_dalilite_snapshots.py', SCRIPT)
    open(os.path.join(work4, 'run.sh'), 'w').write(sh)
    p = subprocess.Popen(['bash', os.path.join(work4, 'run.sh')], env=env_for(host, DALI_GET_TIME='120'), stdout=open(os.path.join(work4, 'console.txt'), 'w'), stderr=subprocess.STDOUT, text=True, start_new_session=True)
    deadline = time.time() + 120
    while time.time() < deadline and not any('DaliLite_5.0' in pp and m_ == 'GET' and pp.startswith('/web/') for (m_, pp) in srv.hits):
        time.sleep(0.5)
    time.sleep(1.5)
    t = time.time()
    p.send_signal(signal.SIGTERM)
    try:
        rc = p.wait(timeout=30)
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, signal.SIGKILL)
        rc = 'HUNG'
    check(rc == 0 and time.time() - t < 15, f'in_container.sh ended with {rc} after {time.time() - t:.1f} s')
    check(os.path.exists(f'{work4}/out/report.txt') and 'STOPPED' in open(f'{work4}/out/report.txt').read().split('\n')[0] and 'STOPPED by SIGTERM' in open(f'{work4}/out/fetch.log').read(), 'out/report.txt and out/fetch.log (tee) written after the signal')
    srv.shutdown()
    print('SELFTEST OK' if not FAILS else f'SELFTEST FAILED ({len(FAILS)}): ' + '; '.join(FAILS))
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
