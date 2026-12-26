#!/usr/bin/env python3
"""B09 WP113e (R15-13f) oracle of the database methods whose entries a server or an OBDA index holds. The sets (at least 300 rows each):
    servers   sequence databases with method url, dbfetch, srswww, mrs / mrs3 / mrs4, entrez, seqhound (and wsdbfetch / ebeye): seqret, seqretsplit, entret, infoseq, nthseq
    data      the data inputs (text, xml, obo, resource, taxon, refseq, url, variation, assembly) of synthetic ACD files (emboss_acd_synth.py) that read such databases
    obda      databases with an OBDA "flat/1" index (index files written by this script), sequence programs
    lists     the lists of files of a database (emboss, emblcd and OBDA indexes): files that cannot be opened, filename / exclude; the indexes are built by the installed dbxfasta / dbifasta
    svr       server:database queries: SERVER definitions, their cache files (.embossdata/, aliases), databases of the same name in the configuration; sequences and the data inputs
The installed programs run in namespaces of their own (unshare -mn): the only network is the loopback interface, on which this script is the server; the host names the programs ask for are in a private
/etc/hosts that gives 127.0.0.1 (eutils.ncbi.nlm.nih.gov and www.ncbi.nlm.nih.gov included: no real server can be reached), /usr/share/EMBOSS is mounted read only. All data are invented here.
Every row keeps the replies the server gave, by the address that was asked for ('replies'), the addresses whose connection is refused ('refused') and the hosts that do not resolve ('unknown_hosts'):
the C# test hands them to the port (EmbossRunEnvironment.ServerReplies / UnknownHosts) and compares the run and the set of addresses.
    python3 -I generate_emboss_prog_wp113e_oracle.py SET OUT.jsonl.gz [rows] [seed]      (needs EMBOSS 6.6.0 and root; OUT is a relative path without `..`)"""
import fcntl
import os
import random
import re
import socket
import struct
import subprocess
import sys
import tempfile
import threading
import zlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402
import generate_emboss_prog_wp112y2_oracle as W  # noqa: E402

ISOLATED = 'WP113E_ISOLATED'
HOST = 'db.example.test'
PROXY = 'proxy.example.test'
NOHOST = 'nohost.example.test'
NCBI = ['eutils.ncbi.nlm.nih.gov', 'www.ncbi.nlm.nih.gov']
# the host of a database of emboss.standard that a list file of a row can name: it does not resolve
INSTALLED = {'www.ebi.ac.uk': 'Name or service not known'}
PORTS = [80, 8080, 3128]
CLOSED = 9


def isolate():
    """runs this script again in new mount and network namespaces: a private /etc/hosts and resolver (files only), the installation of EMBOSS read only"""
    if os.environ.get(ISOLATED):
        return
    os.environ[ISOLATED] = '1'
    d = tempfile.mkdtemp(prefix='wp113e-')
    with open(os.path.join(d, 'hosts'), 'w') as fh:
        fh.write('127.0.0.1 localhost %s %s %s\n' % (HOST, PROXY, ' '.join(NCBI)))
    with open(os.path.join(d, 'nss'), 'w') as fh:
        fh.write('passwd: files\ngroup: files\nhosts: files\n')
    script = ('mount --bind /usr/share/EMBOSS /usr/share/EMBOSS && mount -o remount,bind,ro /usr/share/EMBOSS && mount --bind "$1/hosts" /etc/hosts && mount --bind "$1/nss" /etc/nsswitch.conf '
              '&& shift && exec "$@"')
    os.execvp('unshare', ['unshare', '-mn', 'sh', '-c', script, 'sh', d, sys.executable, '-I', os.path.abspath(__file__)] + sys.argv[1:])


# ---- the server -----------------------------------------------------------------------------------------------------------------------------------------

class Server:
    """the server of the run: `row` answers the address of a request and remembers what it gave"""

    def __init__(self):
        s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        ifr = struct.pack('16sH14x', b'lo', 0)
        flags = struct.unpack('16sH14x', fcntl.ioctl(s, 0x8913, ifr))[1]
        fcntl.ioctl(s, 0x8914, struct.pack('16sH14x', b'lo', flags | 1))
        with open('/proc/net/dev') as fh:
            names = [x.split(':')[0].strip() for x in fh.read().split('\n')[2:] if ':' in x]
        with open('/proc/net/route') as fh:
            routes = [x for x in fh.read().split('\n')[1:] if x and not x.startswith('lo')]
        if routes or any(n != 'lo' and not n.startswith(('sit', 'tunl', 'gre', 'erspan', 'ip6', 'ip_')) for n in names):
            raise SystemExit('refused: the namespace has a route or an interface besides loopback: %s %s' % (names, routes))
        self.row = None
        self.lock = threading.Lock()
        for port in PORTS:
            srv = socket.socket()
            srv.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            srv.bind(('127.0.0.1', port))
            srv.listen(64)
            threading.Thread(target=self.accept, args=(srv,), daemon=True).start()

    def accept(self, srv):
        while True:
            c, _ = srv.accept()
            threading.Thread(target=self.serve, args=(c,), daemon=True).start()

    def serve(self, c):
        try:
            c.settimeout(20)
            data = b''
            while b'\r\n\r\n' not in data:
                more = c.recv(4096)
                if not more:
                    break
                data += more
            text = data.decode('latin-1')
            line = text.split('\n', 1)[0].rstrip('\r')          # the requests of entrez, seqhound and mrs end their first line with a line feed only
            m = re.match(r'GET (.*) HTTP/[^ ]*$', line)
            if not m:
                return
            target = m.group(1)
            h = re.search(r'\nHost: ([^\r\n]*)\r?\n', text)
            key = target if target.startswith('http://') else 'http://' + h.group(1) + target
            with self.lock:
                reply = self.row.reply(key)
            c.sendall(reply.encode('latin-1'))
        except OSError:
            pass                                                   # the program has ended before it read the reply
        finally:
            c.close()


class Row:
    """the server side of one row: `content(rnd, key)` gives the reply of an address; a redirect moves the reply to another address"""

    def __init__(self, seed, content, redirects=0.0):
        self.seed, self.content, self.redirects = seed, content, redirects
        self.moved = {}
        self.replies = {}

    def rnd(self, key, what=''):
        return random.Random(self.seed * 1000003 + zlib.crc32((what + key).encode('latin-1')))

    def reply(self, key):
        if key in self.replies:
            return self.replies[key]
        origin = self.moved.get(key, key)
        r = self.rnd(key, 'redirect')
        if key not in self.moved and self.redirects and r.random() < self.redirects:
            text = self.redirect(r, key, origin)
        else:
            text = self.content(self.rnd(origin), origin)
        self.replies[key] = text
        return text

    def redirect(self, r, key, origin):
        """a reply 301 / 302 / 307 / 303 with or without a Location; the reply of the address moves to the target"""
        status = r.choice([301, 301, 302, 302, 307, 303])
        eol = r.choice(['\r\n', '\r\n', '\r\n', '\n'])
        kind = r.choice(['absolute'] * 6 + ['port', 'path', 'none', 'spaces', 'word'])
        n = '/moved%d' % r.randrange(100)
        m = re.match(r'http://([^/:]*):(\d+)', key)
        host, port = m.group(1), m.group(2)
        if kind == 'none':
            return 'HTTP/1.1 %d Moved%sContent-Type: text/plain%s%s%s' % (status, eol, eol, eol, self.content(self.rnd(origin, 'x'), origin))
        if kind == 'word':
            location, target = 'elsewhere', 'http://%s:%s/' % (host, port)
        elif kind == 'path':
            location, target = n + '?q=1', 'http://%s:%s%s?q=1' % (host, port, n)
        elif kind == 'port':
            location = 'http://%s:8080%s' % (host, n)
            target = 'http://%s:8080%s' % (host, n)
        else:
            location = 'http://%s%s' % (HOST, n)
            target = 'http://%s:%s%s' % (HOST, port, n)                   # the port of the request before stays when the new address names none
            if kind == 'spaces':
                location += ' and more'
        self.moved[target] = origin
        if key.startswith(tuple('http://%s:' % h for h in NCBI)) and kind in ('path', 'word'):
            self.moved['http://%s:80%s' % (host, n + '?q=1' if kind == 'path' else '/')] = origin
        # behind a proxy the request keeps the host of the first address
        self.moved.setdefault('http://%s:%s%s' % (host, port, n + ('?q=1' if kind == 'path' else '')), origin)
        self.moved.setdefault('http://%s:8080%s' % (host, n), origin)
        head = ['HTTP/1.1 %d Moved' % status, 'Location: ' + location, 'Content-Type: text/plain']
        if r.random() < 0.3:
            head[1], head[2] = head[2], head[1]
        return eol.join(head) + eol + eol + r.choice(['', 'moved\n', '<a href="x">moved</a>\n'])


# ---- invented entries -----------------------------------------------------------------------------------------------------------------------------------

WORDS = ['alpha', 'beta', 'gamma', 'delta', 'kinase', 'own', 'test', 'protein', 'mu', 'zeta', 'Omega', 'ring']
ORGANISMS = ['Homo sapiens', 'Mus musculus', 'Escherichia coli', 'Saccharomyces cerevisiae']


def entries(rnd, n, protein):
    out = []
    for k in range(n):
        length = rnd.choice([rnd.randint(1, 20), rnd.randint(20, 90), rnd.randint(60, 200)])
        residues = ''.join(rnd.choice('ACDEFGHIKLMNPQRSTVWY' if protein else 'acgt') for _ in range(length))
        ident = '%s%d' % (rnd.choice(['AB', 'CD', 'OWN', 'X', 'Demo']), k + 1)
        out.append({'id': ident, 'acc': '%s%05d' % (rnd.choice('PQXYZ'), 11 * k + rnd.randrange(10)), 'gi': str(1000 + 7 * k), 'des': ' '.join(rnd.choice(WORDS) for _ in range(rnd.randint(1, 4))),
                    'org': rnd.choice(ORGANISMS), 'key': rnd.choice(WORDS), 'seq': residues})
    return out


def blocks(s, width):
    return ' '.join(s[i:i + 10] for i in range(0, width, 10) if s[i:i + 10])


def render(e, fmt, protein):
    s = e['seq']
    if fmt in ('fasta', 'pearson', 'unknown', ''):
        return '>%s %s %s\n' % (e['id'], e['acc'], e['des']) + ''.join(s[i:i + 60] + '\n' for i in range(0, len(s), 60))
    if fmt == 'ncbi':
        return '>gi|%s|ref|%s.1| %s\n' % (e['gi'], e['acc'], e['des']) + ''.join(s[i:i + 60] + '\n' for i in range(0, len(s), 60))
    if fmt == 'embl':
        body = ''.join('     %-66s%9d\n' % (blocks(s[i:i + 60], 60), min(i + 60, len(s))) for i in range(0, len(s), 60))
        return ('ID   %s; SV 1; linear; mRNA; STD; UNC; %d BP.\nXX\nAC   %s;\nXX\nDE   %s\nXX\nKW   %s.\nXX\nOS   %s\nXX\nSQ   Sequence %d BP;\n%s//\n'
                % (e['id'], len(s), e['acc'], e['des'], e['key'], e['org'], len(s), body))
    if fmt == 'swiss':
        body = ''.join('     %s\n' % blocks(s[i:i + 60], 60) for i in range(0, len(s), 60))
        return ('ID   %s_TEST               Reviewed;  %9d AA.\nAC   %s;\nDE   RecName: Full=%s;\nOS   %s.\nKW   %s.\nSQ   SEQUENCE  %5d AA;  100 MW;  0000000000000000 CRC64;\n%s//\n'
                % (e['id'], len(s), e['acc'], e['des'], e['org'], e['key'], len(s), body))
    body = ''.join('%9d %s\n' % (i + 1, blocks(s[i:i + 60], 60)) for i in range(0, len(s), 60))
    return ('LOCUS       %-12s %8d %s    linear   UNC 01-JAN-2000\nDEFINITION  %s.\nACCESSION   %s\nVERSION     %s.1  GI:%s\nKEYWORDS    %s.\nSOURCE      %s\n  ORGANISM  %s\n            Eukaryota.\nORIGIN\n%s//\n'
            % (e['id'], len(s), 'aa' if protein else 'bp    DNA', e['des'], e['acc'], e['acc'], e['gi'], e['key'], e['org'], e['org'], body))


# ---- the shapes of a reply ------------------------------------------------------------------------------------------------------------------------------

def header(rnd, status=200, extra=()):
    eol = rnd.choice(['\r\n'] * 6 + ['\n'])
    reason = {200: 'OK', 204: 'No Content', 300: 'Multiple', 303: 'See Other', 304: 'Not Modified', 400: 'Bad Request', 404: 'Not Found', 500: 'Internal Server Error'}.get(status, 'X')
    lines = ['HTTP/%s %d %s' % (rnd.choice(['1.1', '1.1', '1.0']), status, reason)] + list(extra) + rnd.choice([['Content-Type: text/plain'], ['Server: own', 'Content-Type: text/html'], []])
    return eol.join(lines) + eol + eol


def chunked(rnd, body, broken=True):
    """the body in chunks as a server writes them: the sizes in hexadecimal, the cuts anywhere (at line ends too)"""
    out, i = [], 0
    ends = [m.end() for m in re.finditer('\n', body)]
    while i < len(body):
        later = [e for e in ends if e > i]
        n = rnd.choice([len(body) - i, rnd.randint(1, 40), rnd.randint(1, 4), (rnd.choice(later) - i) if later else len(body) - i, rnd.randint(30, 120)])
        n = max(1, min(n, len(body) - i))
        size = '%x' % n
        if rnd.random() < 0.3:
            size = size.upper()
        if rnd.random() < 0.15:
            size = '000' + size + ' ' * rnd.randrange(3)
        out.append(size + '\r\n' + body[i:i + n] + '\r\n')
        i += n
    out.append(rnd.choice(['0\r\n\r\n', '0\r\n\r\n', '0\r\n', '0\n\n']))
    text = ''.join(out)
    if broken and rnd.random() < 0.06:
        text = rnd.choice([text.replace('\r\n', '\r\nzz\r\n', 1), 'xyz\r\n' + text, text[:len(text) // 2], text.replace('\r\n\r\n', '\r\n', 1), body])
    return text


def html(rnd, body):
    lines = body.split('\n')
    kind = rnd.choice(['pre', 'pre', 'preline', 'tags', 'tags', 'ncbi', 'srs', 'two', 'open'] if rnd.random() < 0.92 else ['pre', 'mixed'])
    if kind == 'pre':
        return rnd.choice(['<html>\n<head><title>own</title></head>\n<body>\n<h1>Result</h1>\n', '']) + rnd.choice(['<pre>\n', '<PRE>\n', '<Pre>\n']) + body + rnd.choice(['</pre>\n</body></html>\n', '</PRE>\n<hr>\ntrailing text\n'])
    if kind == 'preline':
        return 'junk before\n<body><pre>' + body.rstrip('\n') + rnd.choice(['</pre></body>\n', '\n</pre>\n', '</Pre> after\nmore\n'])
    if kind == 'two':
        return '<pre>\nfirst\n</pre>\n<pre>\n' + body + '</pre>\n'
    if kind == 'ncbi':
        return 'Entrez Reports\r\n----------------\r\n' + body
    if kind == 'srs':
        return 'SRS:%s\n\n' % rnd.choice(WORDS) + body.replace('\n', '\n\n', 2) + '\nown-db:X1 extra\n'
    if kind == 'open':
        return '<html><body>\n<b>own</b> text\n' + body + '<hr/>\n</body>\n'
    if kind == 'mixed':
        return body.replace('\n', '<br>\n', rnd.randint(1, 3)) + '<!-- note -->\n<p>paragraph</p>\n'
    out = []
    for line in lines:
        r = rnd.random()
        if r < 0.1 and line:
            line = '<a href="x?y=1">' + line[:4] + '</a>' + line[4:]
        elif r < 0.16 and line:
            line = line + rnd.choice(['<br>', '<p/>', ' <b></b>', '<!-- c -->', '<i>x</i>'])
        elif r < 0.2:
            line = rnd.choice(['<hr>', '<div>', '</div>', '<table border="1">', '<br/>']) + line
        out.append(line)
    return '\n'.join(out)


def wrap(rnd, body, plain=0.45, status=True):
    """a reply of a server with the body"""
    r = rnd.random()
    if r < plain:
        return header(rnd) + body
    r = rnd.random()
    if r < 0.30:
        return header(rnd) + html(rnd, body)
    if r < 0.55:
        return header(rnd, 200, ['Transfer-Encoding: %schunked' % rnd.choice(['', '', ' '])]) + chunked(rnd, body if rnd.random() < 0.7 else html(rnd, body))
    if r < 0.63:
        return body if rnd.random() < 0.6 else html(rnd, body)                          # no header
    if r < 0.73 and status:
        return header(rnd, rnd.choice([300, 303, 304, 400, 404, 404, 500])) + rnd.choice([body, 'error\n', '<html>not found</html>\n'])
    if r < 0.78:
        return rnd.choice(['', '\n', header(rnd), header(rnd) + '\n\n', 'HTTP/1.1 200 OK\r\n', header(rnd, 204)])
    if r < 0.82:
        cut = rnd.randrange(len(body) + 1)
        return header(rnd) + body[:cut] + rnd.choice(['\0junk\n', '', '\r', '\r\n']) + body[cut:]
    if r < 0.9:
        return header(rnd) + body.replace('\n', '\r\n')
    return header(rnd) + rnd.choice(['', 'no entry here\n', 'ERROR 12 No entries found.\n', 'junk\n\n']) + (body if rnd.random() < 0.5 else '')


# ---- the definitions and the queries --------------------------------------------------------------------------------------------------------------------

FIELD_SETS = ['id acc', 'id acc sv', 'id acc sv des org key gi', 'id acc des', 'id', 'acc des org']


def attributes(a):
    return '\n'.join('  %s: "%s"' % (k, v) for k, v in a.items() if v is not None)


def queries(rnd, db, pool, rich=False):
    """a USA of the database `db` over the entries of `pool`"""
    e, f = rnd.choice(pool), rnd.choice(pool)
    ident = rnd.choice([e['id'], e['id'].lower(), e['id'].upper(), e['acc'], 'nosuch'])
    word = rnd.choice([e['des'].split()[0], e['key'], 'own'])
    plain = [':%s' % ident, ':%s' % ident, ':%s' % e['id'], '-id:%s' % e['id'], '-acc:%s' % e['acc'], ':%s' % e['acc']]
    more = [':%s*' % ident[:2], '', ':*', '-des:%s' % word, '-org:%s' % e['org'].split()[0], '-key:%s' % word, '-sv:%s.1' % e['acc'], '-gi:%s' % e['gi'], ':{%s|%s}' % (e['id'], f['id']), ':%s,%s' % (e['id'], f['id']),
            '-des:%s&%s' % (word, f['key']), '-des:%s|%s' % (word, f['key']), '-des:%s!%s' % (word, f['key']), '-des:%s^%s' % (word, f['key']), '-id:{%s|%s}' % (e['id'], f['id']), '-id:%s,%s' % (e['id'], f['id']),
            ':id:%s' % e['id'], '{%s}' % e['id'], '-sv:junk', ':???', '-nosuchfield:x', '-acc:%s*' % e['acc'][:1], ':%s:%s' % ('des', word), '-org:%s' % e['org']]
    value = db + rnd.choice(plain if rnd.random() < (0.65 if not rich else 0.45) else more)
    r = rnd.random()
    if r < 0.05:
        value = rnd.choice(['fasta::', 'embl::', 'swiss::', 'gb::', 'text::', 'nosuch::']) + value
    elif r < 0.09:
        value += rnd.choice(['[1:5]', '[2:]', '[-4:]', '[3:1:r]', '[:3]'])
    return value


def program(rnd, value, files, single=False):
    """(the program, its arguments)"""
    r = rnd.random()
    if r < 0.14:
        files['list.txt'] = value + '\n' + (value if rnd.random() < 0.5 else value.split(':')[0].split('-')[0] + ':nosuch') + '\n'
        value = rnd.choice(['@list.txt', '@list.txt', 'list::list.txt'])
        r = rnd.random()
    first = ['-firstonly'] if single or rnd.random() < 0.12 else []
    if r < 0.55:
        args = ['-sequence', value, '-outseq', 'stdout'] + first
        if rnd.random() < 0.25:
            args += ['-osformat', rnd.choice(['embl', 'gb', 'fasta', 'swiss', 'ncbi', 'gcg', 'raw', 'gff'])]
        if rnd.random() < 0.05:
            args += rnd.choice([['-sbegin', '2'], ['-send', '5'], ['-sreverse'], ['-supper'], ['-feature']])
        return 'seqret', args
    if r < 0.75:
        return 'entret', ['-sequence', value, '-outfile', 'stdout'] + first
    if r < 0.85:
        args = ['-sequence', value, '-outfile', 'stdout']
        if rnd.random() < 0.6:
            args += ['-only'] + rnd.sample(['-name', '-accession', '-length', '-usa', '-database', '-description', '-organism', '-type', '-gi', '-seqversion'], rnd.randint(1, 4))
        return 'infoseq', args
    if r < 0.93 or single:
        return 'nthseq', ['-sequence', value, '-number', str(rnd.choice([1, 1, 2, 2, 3, 5])), '-outseq', 'stdout']
    return 'seqretsplit', ['-sequence', value, '-outseq', 'stdout'] + first


def url_of(rnd, path, special):
    """the url of a definition; `special` collects what the row needs for it"""
    r = rnd.random()
    host = HOST
    if r < 0.035:
        host = NOHOST
        special['unknown_hosts'] = {NOHOST: 'Name or service not known'}
    elif r < 0.07:
        special['refused'] = ['%s:%d' % (HOST, CLOSED)]
        return 'http://%s:%d%s' % (HOST, CLOSED, path)
    r = rnd.random()
    if r < 0.6:
        return 'http://%s%s' % (host, path)
    if r < 0.78:
        return 'http://%s:%d%s' % (host, rnd.choice([80, 8080]), path)
    if r < 0.82:
        return '//%s%s' % (host, path)
    if r < 0.85:
        return 'URL:http://%s%s#top' % (host, path)
    if r < 0.87:
        return 'http://%s%s more words' % (host, path)
    if r < 0.89:
        special['unknown_hosts'] = {'': 'Name or service not known'}
        return rnd.choice(['%s%s' % (host, path), path])                  # no authority: there is no host
    if r < 0.91:
        return 'http://%s' % host
    if r < 0.93:
        return 'ftp://%s:8080%s' % (host, path)
    return 'http://%s%s' % (host, path)


def proxy(rnd, a, special):
    """a proxy of the definition, or of the variable proxy"""
    r = rnd.random()
    if r >= 0.16:
        return ''
    value = rnd.choice(['%s:3128' % PROXY] * 6 + ['%s:3128 Basic user:word' % PROXY, '%s:3128 Digest user:word' % PROXY, '%s:3128 basic user:word' % PROXY, '%s:3128 Basic' % PROXY, ':3128', PROXY, ':',
                                                  '%s:abc' % PROXY, '%s:%d' % (PROXY, CLOSED), '%s:3128,Basic,u:p' % PROXY, '%s:3128' % NOHOST])
    if value.endswith(':abc') or value.endswith(':%d' % CLOSED):
        special['proxy_refused'] = True
    if value.startswith(NOHOST):
        special.setdefault('unknown_hosts', {})[NOHOST] = 'Name or service not known'
    if rnd.random() < 0.7:
        a['proxy'] = value
        return ''
    if rnd.random() < 0.3:
        a['proxy'] = rnd.choice([':', '%s:3128' % PROXY])
    return 'SET proxy "%s"\n' % value


def refused_proxy(a, special):
    """a proxy that takes no connection: the connections to the address of the definition are refused"""
    if not special.pop('proxy_refused', False):
        return
    m = re.search(r'//([^/:# ]*)(?::(\d+))?', a.get('url') or '')
    # a url without "//" names no host; a database without url asks the address its method holds
    hosts = ['%s:%s' % (m.group(1), m.group(2) or 80)] if m else [':80'] if a.get('url') else ['%s:80' % h for h in NCBI]
    special['refused'] = special.get('refused', []) + hosts


FORMATS = {False: ['fasta', 'fasta', 'embl', 'genbank', 'ncbi'], True: ['fasta', 'fasta', 'swiss', 'genbank']}
METHODS = ['url', 'url', 'url', 'dbfetch', 'dbfetch', 'dbfetch', 'srswww', 'srswww', 'srswww', 'mrs', 'mrs3', 'mrs4', 'entrez', 'entrez', 'seqhound', 'seqhound']


def content_of(method, fmt, protein, pool, rnd0):
    """the replies of a server of the method"""
    total = rnd0.choice([1, 1, 2, 3, 5, 31, 34, 0]) if method == 'srswww' else 0
    many = entries(random.Random(rnd0.random()), max(total, 1), protein) if method == 'srswww' else []

    def some(r, key):
        if r.random() < 0.6:
            hit = [e for e in pool if re.search(r'(?i)(?<![A-Za-z0-9])(%s|%s)(?![A-Za-z0-9])' % (e['id'], e['acc']), key)]
            if hit:
                return hit
        return r.sample(pool, min(len(pool), r.choice([1, 1, 1, 2, 3, 4])))

    def body(r, key):
        return ''.join(render(e, fmt, protein) for e in some(r, key))

    def content(r, key):
        if method == 'srswww':
            m = re.search(r'-e\+-ascii\+-bv\+(\d+)\+-lv\+(\d+)', key)
            if not m:
                line = r.choice(['Query "%s" found %d entries\n', 'found %d entries\n', 'Found %d entries in the query %s\n', '<b>found</b> %d entries\n', 'found %d entries of %s\n'])
                text = 'Query %s found %d entries\n' % ('x', total)
                if r.random() < 0.3:
                    text = line.replace('%s', 'x').replace('%d', str(total))
                if r.random() < 0.08:
                    text = r.choice(['no entries\n', 'found entries\n', 'ound %d entries\n' % total, 'we found\n%d entries\n' % total, 'found 1,%d entries\n' % total, 'entries: found %d\n' % total])
                if r.random() < 0.3:
                    text = 'SRS\n\n' + text + 'end\n'
                return wrap(r, text, 0.75)
            first, count = int(m.group(1)), int(m.group(2))
            part = many[first - 1:first - 1 + count]
            return wrap(r, ''.join(render(e, fmt, protein) for e in part), 0.7)
        if method == 'entrez':
            if 'esearch.fcgi' in key:
                ids = [e['gi'] for e in some(r, key)]
                shape = r.random()
                xml = '<?xml version="1.0" ?>\n<eSearchResult><Count>%d</Count><RetMax>%d</RetMax><IdList>\n%s</IdList></eSearchResult>\n' % (len(ids), len(ids), ''.join('  <Id>%s</Id>\n' % i for i in ids))
                if shape < 0.3:
                    xml = r.choice(['<Count>0</Count>\n<Id>5</Id>\n', '<eSearchResult>\n</eSearchResult>\n', '<Id>%s</Id>\n' % ids[0], '<Count>2</Count>\n', '<Count>1</Count><Id>%s</Id><Id>9</Id>\n' % ids[0],
                                    '<Id>%s</Id>\n<Count>0</Count>\n' % ids[0], '  <Count>3</Count>  \n\n  <Id>%s</Id>\n<Id>x</Id>\n<Id>4444</Id>\n' % ids[0], '<Count>0</Count>\n<Count>1</Count>\n<Id>%s</Id>\n' % ids[0]])
                return (header(r) if r.random() < 0.9 else r.choice(['', 'first paragraph\n\n'])) + xml
            gi = re.search(r'&id=(\d+)$', key)
            e = next((x for x in pool if gi and x['gi'] == gi.group(1)), pool[0])
            return wrap(r, render(e, fmt, protein), 0.7)
        if method == 'seqhound':
            if 'SeqHoundGetGenBankff' in key:
                gi = re.search(r'&gi=(\d+)$', key)
                e = next((x for x in pool if gi and x['gi'] == gi.group(1)), pool[0])
                text = 'SEQHOUND_OK\n' + render(e, fmt, protein)
                if r.random() < 0.12:
                    text = r.choice(['SEQHOUND_ERROR\n', 'SEQHOUND_OK\n', '\nSEQHOUND_OK\n' + render(e, fmt, protein), '  SEQHOUND_OK  \n' + render(e, fmt, protein), render(e, fmt, protein)])
                return wrap(r, text, 0.8)
            ids = [e['gi'] for e in some(r, key)]
            text = 'SEQHOUND_OK\n' + ''.join(i + '\n' for i in ids)
            if r.random() < 0.2:
                text = r.choice(['SEQHOUND_ERROR\n', 'SEQHOUND_OK\n', 'SEQHOUND_OK\n(null)\n', 'SEQHOUND_OK\n%s\n(null)\n' % ids[0], 'SEQHOUND_OK\n  %s  \n\n' % ids[0], 'SEQHOUND_OK\nabc\n', 'SEQHOUND_OK\n%s 9\n' % ids[0]])
            return (header(r) if r.random() < 0.95 else '') + text
        text = body(r, key)
        if method == 'dbfetch' and r.random() < 0.08:
            text = r.choice(['ERROR 12 No entries found.\n', 'ERROR 1 Unknown.\n' + text, 'ERROR x.\n', 'error 12 no.\n', 'see ERROR 3 here.\n' + text])
        return wrap(r, text, 0.5)

    return content


def gen_servers(server, seed):
    def gen(rnd, i, d):
        protein = rnd.random() < 0.25
        pool = entries(rnd, rnd.randint(2, 6), protein)
        method = rnd.choice(METHODS)
        if rnd.random() < 0.02:
            method = rnd.choice(['wsdbfetch', 'ebeye'])
        fmt = rnd.choice(FORMATS[protein])
        if method == 'seqhound':
            fmt = 'genbank'
        kind = rnd.choice(['P', 'P', 'Protein'] if protein else ['N', 'N', 'Nucleotide'])
        if method == 'entrez':
            fmt = rnd.choice(['genbank'] * 8 + ['fasta', 'embl'])
            kind = rnd.choice(['Protein', 'Protein', 'P'] if protein else ['Nucleotide', 'Nucleotide', 'N', 'nucleotide'])
        db = rnd.choice(['mydb', 'mydb', 'mydb', 'MyDb', 'embl', 'uniprot', 'entrezdb', 'swissprot'])
        a = {'type': kind, 'format': fmt, 'method': method}
        special, rc = {}, ''
        if method == 'url':
            path = rnd.choice(['/get?id=%s', '/get?id=%s', '/get/%s', '/q?a=%s&b=%s', '/cgi?%s', '/all', '/get?id=%s%s', '/%s/entry', '/get?id=%x'])
            a['url'] = url_of(rnd, path, special)
        elif method != 'entrez':
            path = {'dbfetch': '/Tools/dbfetch/dbfetch', 'srswww': '/srsbin/cgi-bin/wgetz', 'seqhound': '/cgi-bin/seqrem', 'mrs': '/mrs-web/plain.do', 'mrs3': '/mrs/cgi-bin/mrs.cgi', 'mrs4': '/mrsws/plain', 'wsdbfetch': '/ws',
                    'ebeye': '/ebeye'}[method]
            a['url'] = url_of(rnd, path, special)
            if rnd.random() < 0.02:
                a['url'] = None
        if rnd.random() < 0.25:
            a['dbalias'] = rnd.choice(['own', 'UniprotKB', 'sp', 'nucleotide', 'Embl'])
        if rnd.random() < 0.4:
            a['fields'] = rnd.choice(FIELD_SETS)
        if rnd.random() < 0.12:
            a['caseidmatch'] = rnd.choice(['Y', 'N'])
        if rnd.random() < 0.1:
            a['hasaccession'] = rnd.choice(['N', 'Y'])
        if method == 'srswww':
            if rnd.random() < 0.15:
                a['organisms'] = rnd.choice(['Homo sapiens', 'human', 'x y'])
            if rnd.random() < 0.1:
                a['namespace'] = rnd.choice(['data', 'x'])
            if rnd.random() < 0.3:
                a['serverversion'] = rnd.choice(['5', '5.1.0', '8.3', '6'])
        if rnd.random() < 0.12:
            v = rnd.choice(['1.0', '1.1', '1', '2.0', 'x', '1.x', 'nan'])
            if rnd.random() < 0.7:
                a['httpversion'] = v
            else:
                rc += 'SET httpversion "%s"\n' % v
        rc += proxy(rnd, a, special)
        if rnd.random() < 0.02:
            a['format'] = rnd.choice(['', 'unknown', 'nosuchformat'])
        files = {'.embossrc': rc + 'DBNAME %s [\n%s\n]\n' % (db, attributes(a))}
        value = queries(rnd, db, pool, rich=method in ('srswww', 'entrez', 'seqhound', 'dbfetch'))
        prog, args = program(rnd, value, files, single=method == 'seqhound' and rnd.random() > 0.012)
        content = content_of(method, fmt, protein, pool, random.Random(rnd.random()))
        row = Row(seed * 100000 + rnd.randrange(10 ** 9), content, redirects=rnd.choice([0, 0, 0, 0, 0.35, 0.8]) if method not in ('mrs', 'mrs3', 'mrs4') else rnd.choice([0, 0, 0.3]))
        server.row = row
        extra = {'prog': prog, 'rc_home': True, 'replies': row.replies}
        refused_proxy(a, special)
        special.setdefault('unknown_hosts', {}).update(INSTALLED)
        extra.update(special)
        return args, files, extra
    return gen


# ---- the data inputs ------------------------------------------------------------------------------------------------------------------------------------

DATA_TYPES = {'text': 'text', 'xml': 'xml', 'obo': 'obo', 'resource': 'resource', 'taxon': 'taxonomy', 'refseq': 'refseq', 'url': 'url', 'variation': 'variation', 'assembly': 'assembly'}


def data_query(server, seed, work, served=None):
    def query(rnd, t, name):
        method = rnd.choice(['url', 'url', 'url', 'url', 'dbfetch', 'dbfetch', 'srswww', 'srswww', 'mrs', 'mrs4', 'mrs3', 'entrez', 'seqhound', 'obda', 'obda'])
        fmt, maker = rnd.choice(W.MAKERS[t])
        attrs = [('standard', 'Y')]
        if rnd.random() < 0.12:
            attrs.append(('nullok', 'Y'))
        if rnd.random() < 0.25:
            attrs.append(('entry', rnd.choice(['Y', 'N'])))
        if rnd.random() < 0.15:
            attrs.append(('maxreads', rnd.choice(['1', '2', '3'])))
        bodies = [maker(random.Random(rnd.random())) for _ in range(rnd.choice([1, 2, 3]))]
        ids = bodies[0][1] or ['X1']
        db = 'mydb'
        a = {'type': DATA_TYPES[t], 'format': fmt, 'method': method}
        special, rc, files = {}, '', {}
        if method == 'obda':
            texts = {'own%d.dat' % k: b[0] for k, b in enumerate(bodies)}
            files.update(texts)
            a['directory'] = '.'
            a['indexdirectory'] = 'obidx'
            a['fields'] = 'id acc nam des'
            files.update(obda_index(random.Random(rnd.random()), list(texts), [(ident, k, 0 if rnd.random() < 0.7 else rnd.randrange(len(b[0]) + 1)) for k, b in enumerate(bodies) for ident in b[1]], {}, 'obidx', faults=0.2))
            # a record that names a file the configuration does not have: the reference reads beyond its list of files (the memory checker says so)
            if any('\t9\t' in v for k, v in files.items() if k.endswith('.key')):
                special['vg'] = True
        else:
            if method != 'entrez':
                path = '/get?id=%s' if method == 'url' else '/data/' + method
                a['url'] = url_of(rnd, path, special)
        if rnd.random() < 0.1:
            a['caseidmatch'] = 'Y'
        if method == 'srswww' and rnd.random() < 0.3:
            a['serverversion'] = rnd.choice(['5', '8'])
        rc += proxy(rnd, a, special) if method != 'obda' else ''
        if served is None:
            files['.embossrc'] = rc + 'DBNAME %s [\n%s\n]\n' % (db, attributes(a))
            usa = db
        else:
            usa = served(rnd, db, a, rc, files)
        total = rnd.choice([1, 2, 3, 32])

        def content(r, key):
            body = bodies[r.randrange(len(bodies))][0]
            if method == 'srswww' and '-e+-ascii+-bv+' not in key:
                return wrap(r, 'found %d entries\n' % total, 0.8)
            if method == 'entrez' and 'esearch.fcgi' in key:
                return header(r) + '<Count>2</Count>\n<Id>11</Id>\n<Id>12</Id>\n'
            if method == 'seqhound':
                if 'SeqHoundGetGenBankff' in key:
                    return wrap(r, 'SEQHOUND_OK\n' + body, 0.8)
                return header(r) + 'SEQHOUND_OK\n' + ''.join('%d\n' % (11 + k) for k in range(r.choice([1, 1, 2])))
            return wrap(r, body, 0.55)

        row = Row(seed * 100000 + rnd.randrange(10 ** 9), content, redirects=rnd.choice([0, 0, 0, 0, 0.4]))
        server.row = row
        forms = [':%s' % ids[0]] * 14 + ['', ':*', ':nosuch', ':%s' % ids[-1].lower(), '-id:%s' % ids[0], '-acc:%s' % ids[0], '-nam:alpha', '-des:words', ':%s*' % ids[0][:2], ':{%s|%s}' % (ids[0], ids[-1]), ':%s,%s' % (ids[0], ids[-1])]
        value = usa + rnd.choice(forms)
        if rnd.random() < 0.06:
            value = rnd.choice(['text::', fmt + '::', 'xml::', 'nosuch::']) + value
        if rnd.random() < 0.1:
            files['list.txt'] = value + '\n' + usa + ':nosuch\n' + value + '\n'
            value = rnd.choice(['@list.txt', 'list::list.txt'])
        qualifiers = []
        if rnd.random() < 0.05:
            qualifiers = rnd.choice([['-iquery_zzdata', 'id:zz'], ['-iformat_zzdata', 'text'], ['-iquery_zzdata', 'id:' + ids[0]]])
        refused_proxy(a, special)
        query.row, query.special = row, special
        return attrs, value, files, qualifiers
    return query


def gen_data(server, seed):
    def gen(rnd, i, d):
        query = data_query(server, seed, d)
        # a url input read through a server method ends in a fault of the reference program: a few rows only
        t = rnd.choice(['text'] * 6 + ['obo'] * 4 + ['resource'] * 4 + ['taxon'] * 2 + ['xml'] * 2 + ['refseq'] * 2 + ['url', 'variation', 'assembly'])
        args, files, extra = W.make(rnd, 'catalogue', [t], query=query)
        extra.pop('prog')
        extra.pop('type')
        extra['rc_home'] = True
        extra['replies'] = query.row.replies
        query.special.setdefault('unknown_hosts', {}).update(INSTALLED)
        extra.update(query.special)
        return args, files, extra
    return gen


# ---- server:database ------------------------------------------------------------------------------------------------------------------------------------

SERVERS = ['mysrv', 'Srv2', 'lab', 'data_srv', 'remote1']
SVR_METHODS = ['url'] * 9 + ['dbfetch'] * 5 + ['srswww'] * 5 + ['mrs', 'mrs3', 'mrs4'] + ['entrez'] * 3 + ['seqhound', 'direct', 'direct', 'direct', 'emboss', 'emboss', 'emblcd', 'emblcd', 'obda', 'obda']


def block(kind, name, a):
    return '%s %s [\n%s\n]\n' % (kind, name, attributes(a))


def cache_of(rnd, cachename, databases, aliases):
    """the text of a cache file: the line that names it, then the definitions"""
    named = cachename if rnd.random() > 0.05 else 'server.other'
    body = [block('DBNAME', n, a) for n, a in databases]
    body += ['ALIAS %s %s\n' % x for x in aliases]
    if rnd.random() < 0.3:
        rnd.shuffle(body)
    return '# %s %s\n' % (named, rnd.choice(['2026-01-01 10:00:00', '2025-06-30', ''])) + ''.join(body)


def data_server():
    """the data inputs: the database of the query is that of a server; some of its attributes are those of the server"""
    def served(rnd, db, a, rc, files):
        srv = rnd.choice(SERVERS)
        dbattrs, sattrs = dict(a), {'type': a['type']}
        for key in ('method', 'url', 'format'):
            if key in dbattrs and rnd.random() < 0.3:
                sattrs[key] = dbattrs.pop(key)
        r = rnd.random()
        if r < 0.04:
            del sattrs['type']
        elif r < 0.08:
            sattrs['type'] = rnd.choice(['N', 'Text', 'P N', 'obo text'])
        if rnd.random() < 0.08:
            del dbattrs['type']
        files['.embossrc'] = rc + block('SERVER', srv, sattrs)
        if a.get('method') in ('obda', 'mrs', 'mrs3', 'mrs4', 'seqhound') and rnd.random() < 0.6:
            files['.embossrc'] += block('DBNAME', db, {'type': a['type'], 'format': a['format'], 'method': 'direct', 'dbalias': rnd.choice([None, 'mydb', 'own'])})
        cachename = 'server.' + srv
        files['.embossdata/' + cachename] = cache_of(rnd, cachename, [(db, dbattrs)], [('al', db)])
        return srv + rnd.choice([':', ':', ':']) + rnd.choice([db, db, db, db, 'al'])
    return served


def server_queries(server, seed, rnd, d):
    """a sequence row"""
    protein = rnd.random() < 0.2
    pool = entries(rnd, rnd.randint(2, 6), protein)
    srv = rnd.choice(SERVERS)
    method = rnd.choice(SVR_METHODS)
    fmt = rnd.choice(FORMATS[protein])
    if method == 'seqhound':
        fmt = 'genbank'
    if method in ('emboss', 'emblcd', 'direct'):
        fmt, protein = 'fasta', False
        pool = entries(rnd, rnd.randint(2, 6), protein)
    kind = rnd.choice(['P', 'Protein', 'p', 'protein', 'prot', 'Pattern'] if protein else ['N', 'Nucleotide', 'n', 'nucleotide', 'N', 'nuc'])
    skind = kind
    r = rnd.random()
    if r < 0.06:
        skind = None
    elif r < 0.12:
        skind = rnd.choice(['Text', 'N' if protein else 'P', 'N P', 'P,N', 'Nucfeatures;N', 'Sequence', 'obo Sequence', 'taxonomy', 'unknown'])
    elif r < 0.135:
        skind = rnd.choice(['Zed', 'Sequences', 'features2'])
    db = rnd.choice(['mydb', 'mydb', 'MyDb', 'uniprot', 'embl', 'dbx'])
    sattrs = {'type': skind}
    a = {'type': kind if rnd.random() < 0.9 else None, 'format': fmt, 'method': method}
    special, rc, files = {}, '', {}
    if method in ('url', 'dbfetch', 'srswww', 'seqhound', 'mrs', 'mrs3', 'mrs4', 'wsdbfetch'):
        path = rnd.choice(['/get?id=%s', '/get?id=%s', '/get/%s', '/all']) if method == 'url' else '/data/' + method
        url = url_of(rnd, path, special)
        where = rnd.random()
        if where < 0.65:
            a['url'] = url
        elif where < 0.9:
            sattrs['url'] = url
        else:
            a['url'] = url
            sattrs['url'] = 'http://%s/server/%%s' % HOST
    if method == 'direct':
        a.update({'directory': '.', 'filename': 'own*.seq'})
        files['own1.seq'] = ''.join(render(e, 'fasta', False) for e in pool[:2])
        files['own2.seq'] = ''.join(render(e, 'fasta', False) for e in pool[2:]) or render(pool[0], 'fasta', False)
    elif method in ('emboss', 'emblcd', 'obda'):
        texts = {'own1.seq': ''}
        keys = []
        for e in pool:
            keys.append((e['id'], 0, len(texts['own1.seq'])))
            texts['own1.seq'] += render(e, 'fasta', False)
        a.update({'directory': '.', 'indexdirectory': 'idx'})
        resource = 'RES xx [ type: "Index" idlen: "20" ]\n'
        rc += resource
        if method == 'obda':
            files.update(obda_index(random.Random(rnd.random()), ['own1.seq'], keys, {}, 'idx', faults=0.0))
        else:
            files.update(built_index(rnd, method, texts, '.', resource))
        files.update(texts)
    if rnd.random() < 0.3:
        a['dbalias'] = rnd.choice(['own', 'UniprotKB', 'sp', 'Embl', 'mydb'])
    if rnd.random() < 0.55:
        a['fields'] = rnd.choice(FIELD_SETS + ['id acc sv des org key gi'] * 3)
    if rnd.random() < 0.08:
        sattrs['field'] = rnd.choice(['des the description', 'sv', 'org ! comment', 'key'])
    for attrs, p in ((a, 0.1), (sattrs, 0.1)):
        if rnd.random() < p:
            attrs['caseidmatch'] = rnd.choice(['Y', 'N'])
        if rnd.random() < p:
            attrs['hasaccession'] = rnd.choice(['N', 'Y'])
    if method == 'srswww':
        for key, choices, p in (('organisms', ['Homo sapiens', 'x y'], 0.15), ('namespace', ['data'], 0.1), ('serverversion', ['5', '8.3'], 0.25)):
            if rnd.random() < p:
                (a if rnd.random() < 0.7 or key != 'serverversion' else sattrs)[key] = rnd.choice(choices)
    if rnd.random() < 0.08:
        (a if rnd.random() < 0.5 else sattrs)['httpversion'] = rnd.choice(['1.0', '1.1', '2.0'])
    rc += proxy(rnd, a, special)
    # the method and format of the server, and those for the levels of a query
    r = rnd.random()
    if r < 0.2:
        sattrs['method'] = a.pop('method')
    elif r < 0.28:
        sattrs['method'] = rnd.choice(['url', 'direct', 'nosuch', 'dbfetch'])
    r = rnd.random()
    if r < 0.2:
        sattrs['format'] = a.pop('format')
    elif r < 0.3:
        sattrs['format'] = rnd.choice(['embl', 'swiss fasta', 'text', 'nosuch', 'fasta genbank', 'genbank,fasta'])
    elif r < 0.33:
        a['format'] = rnd.choice(['embl swiss', 'text', 'nosuch fasta', ''])
    for attrs, p in ((sattrs, 0.07), (a, 0.07)):
        if rnd.random() < p:
            level = rnd.choice(['all', 'query', 'entry'])
            attrs['method' + level] = rnd.choice(['url', method, 'direct', 'nosuch'])
        if rnd.random() < p:
            attrs['format' + rnd.choice(['all', 'query', 'entry'])] = rnd.choice(['embl', fmt, 'genbank', 'nosuch'])
    if rnd.random() < 0.02:
        a.pop('method', None)
        sattrs.pop('method', None)
    databases = [(db, a)]
    if rnd.random() < 0.3:
        databases.append(('other', {'type': kind, 'format': fmt, 'method': 'url', 'url': 'http://%s/other?%%s' % HOST}))
    aliases = []
    if rnd.random() < 0.35:
        aliases.append(('al', db))
    if aliases and rnd.random() < 0.3:
        aliases.append(('al2', rnd.choice(['al', 'AL'])))
    if rnd.random() < 0.08:
        aliases.append(('dead', 'nosuchdb'))
    if rnd.random() < 0.06:
        aliases.append((db, rnd.choice(['other', 'al'])))
    cachename = 'server.' + srv
    if rnd.random() < 0.15:
        cachename = rnd.choice(['own.cache', 'server.shared'])
        sattrs['cachefile'] = cachename
    definitions = block('SERVER', srv, sattrs)
    needs = method in ('mrs', 'mrs3', 'mrs4', 'seqhound', 'emboss', 'obda')
    if rnd.random() < (0.9 if needs else 0.15):
        normal = {'type': 'N', 'format': 'fasta', 'method': 'direct', 'directory': '.', 'filename': 'nofile', 'dbalias': 'mydb' if method in ('emboss', 'obda') else rnd.choice([None, 'own', 'sp'])}
        definitions += block('DBNAME', db, normal)
    files['.embossrc'] = rc + definitions
    if rnd.random() > 0.02:
        files['.embossdata/' + cachename] = cache_of(rnd, cachename, databases, aliases)
    usedb = db
    r = rnd.random()
    if r < 0.14 and aliases:
        usedb = rnd.choice(aliases)[0]
    elif r < 0.17:
        usedb = rnd.choice([db.upper(), db.lower()])
    elif r < 0.2:
        usedb = rnd.choice(['nosuch', 'other', 'dead'])
    usesrv = srv if rnd.random() > 0.05 else rnd.choice([srv.upper(), srv.lower(), 'nosrv'])
    value = queries(rnd, usesrv + ':' + usedb, pool, rich=rnd.random() < 0.2)
    if rnd.random() < 0.04:
        value = rnd.choice([usesrv + ':', usesrv, usesrv + ':' + usedb, usesrv + ':' + usedb + ':*', usesrv + '::' + usedb])
    prog, args = program(rnd, value, files, single=method == 'seqhound' and rnd.random() > 0.012)
    if 'list.txt' in files and rnd.random() < 0.5:
        # the name of the server of one query is that of the next that has no "name:" in front
        files['list.txt'] = value + '\n' + rnd.choice([usedb, 'other', 'al', 'own1.seq', 'mydb']) + '\n' + (value if rnd.random() < 0.5 else 'nosuch') + '\n'
    content = content_of(method, fmt, protein, pool, random.Random(rnd.random()))
    row = Row(seed * 100000 + rnd.randrange(10 ** 9), content, redirects=rnd.choice([0, 0, 0, 0, 0, 0.35]) if method not in ('mrs', 'mrs3', 'mrs4') else 0)
    server.row = row
    extra = {'prog': prog, 'rc_home': True, 'replies': row.replies}
    refused_proxy({'url': a.get('url') or sattrs.get('url')}, special)
    special.setdefault('unknown_hosts', {}).update(INSTALLED)
    extra.update(special)
    return args, files, extra


def gen_svr(server, seed):
    def gen(rnd, i, d):
        if rnd.random() < 0.8:
            return server_queries(server, seed, rnd, d)
        query = data_query(server, seed, d, served=data_server())
        t = rnd.choice(['text'] * 6 + ['obo'] * 4 + ['resource'] * 4 + ['taxon'] * 2 + ['xml'] * 2 + ['refseq'] * 2 + ['url', 'variation', 'assembly'])
        args, files, extra = W.make(rnd, 'catalogue', [t], query=query)
        extra.pop('prog')
        extra.pop('type')
        extra['rc_home'] = True
        extra['replies'] = query.row.replies
        query.special.setdefault('unknown_hosts', {}).update(INSTALLED)
        extra.update(query.special)
        return args, files, extra
    return gen


# ---- OBDA -----------------------------------------------------------------------------------------------------------------------------------------------

def index_file(rnd, records, faults):
    """an index of fixed-size records: four characters with the size, then the records, sorted"""
    size = max([len(x) for x in records] or [8]) + rnd.choice([0, 0, 1, 5])
    size = max(size, 1)
    text = '%04d' % size if rnd.random() > 0.05 else '%4d' % size
    body = ''.join(x.ljust(size, rnd.choice([' ', ' ', ' ', ' ']) if rnd.random() > faults * 0.2 else '\0') for x in records)
    if rnd.random() < faults * 0.15:
        body = body[:max(0, len(body) - rnd.randrange(1, size + 1))]
    return text + body


def obda_index(rnd, names, keys, secondary, directory, faults=0.1):
    """config.dat, the key index and the secondary indexes. keys: (identifier, file, offset); secondary: {namespace: [(key, identifier)]}"""
    files = {}
    config = ['index\tflat/1' if rnd.random() > faults * 0.1 else 'index\tBerkeleyDB/1']
    listed = ['fileid_%d\t%s\t%d' % (k, n, 100) for k, n in enumerate(names)]
    config += listed
    if rnd.random() > faults * 0.1:
        config.append('primary_namespace\t%s' % rnd.choice(['ID', 'ID', 'LOCUS']))
    else:
        config.append('primary_namespace\tNOSUCH')
    primary = next((x.split('\t')[1] for x in config if x.startswith('primary_namespace')), 'ID')
    if secondary:
        config.append('secondary_namespaces\t' + '\t'.join(secondary))
    config.append('format\turn:open-bio.org:sequence/own')
    files[directory + '/config.dat'] = '\n'.join(config) + rnd.choice(['\n', '\n', ''])
    rows = sorted({(i.upper() if rnd.random() > faults * 0.2 else i, f, o) for i, f, o in keys})
    records = ['%s\t%d\t%d\t%d' % (i, f, o, 10) for i, f, o in rows]
    if rnd.random() < faults * 0.2:
        rnd.shuffle(records)
    if rnd.random() < faults * 0.15 and records:
        k = rnd.randrange(len(records))
        records[k] = rnd.choice([records[k] + '\tmore', records[k].rsplit('\t', 1)[0], records[k].replace('\t', ';', 1), records[k].replace('\t0\t', '\t9\t', 1), records[k].replace('\t', ' ', 1)])
    if rnd.random() < faults * 0.08:
        records = []
    found = 'key_%s.key' % ('ID' if primary == 'NOSUCH' else primary)
    files[directory + '/' + found] = index_file(rnd, records, faults)
    for ns, pairs in secondary.items():
        if rnd.random() < faults * 0.2:
            continue
        sec = sorted({(k.upper() if rnd.random() > faults * 0.2 else k, i.upper()) for k, i in pairs})
        files['%s/id_%s.index' % (directory, ns)] = index_file(rnd, ['%s\t%s' % (k, i) for k, i in sec], faults)
    return files


def gen_obda(server, seed):
    def gen(rnd, i, d):
        protein = rnd.random() < 0.2
        fmt = rnd.choice(['swiss', 'fasta'] if protein else ['fasta', 'fasta', 'embl', 'genbank', 'ncbi', 'text', 'raw'] if rnd.random() < 0.9 else ['unknown'])
        pool = entries(rnd, rnd.randint(2, 9), protein)
        if rnd.random() < 0.15:
            pool[-1] = dict(pool[-1], id=pool[0]['id'])                 # one identifier twice
        nfiles = rnd.choice([1, 1, 2, 3])
        directory = rnd.choice(['obidx', 'obidx', 'obidx/'])
        names = [rnd.choice(['one', 'two', 'x', 'seq']) + '%d.dat' % k for k in range(nfiles)]
        prefix = 'data/' if rnd.random() < 0.3 else ''
        texts = {n: '' for n in names}
        keys = []
        for e in pool:
            k = rnd.randrange(nfiles)
            keys.append((e['id'], k, len(texts[names[k]]), e))
            texts[names[k]] += render(e, fmt, protein) if fmt not in ('text', 'raw') else ('%s\n' % e['seq'] if fmt == 'raw' else render(e, 'fasta', protein))
        secondary = {}
        wanted = {'ACC': 'acc', 'seqvn': None, 'des': 'des', 'taxon': 'org', 'keyword': 'key', 'gi': 'gi'}
        chosen = rnd.sample(list(wanted), rnd.choice([0, 1, 2, 4, 6]))
        for ns in chosen:
            if ns == 'seqvn':
                secondary[ns] = [(e['acc'] + '.1', e['id']) for e in pool]
            elif ns == 'des':
                secondary[ns] = [(w, e['id']) for e in pool for w in set(e['des'].split())]
            else:
                secondary[ns] = [(e[wanted[ns]].split()[0], e['id']) for e in pool]
            if rnd.random() < 0.1:
                secondary[ns].append(('lost', 'NOSUCH'))
        config_names = [prefix + n for n in names] if rnd.random() < 0.7 else list(names)
        files = {prefix + n: texts[n] for n in names}
        if rnd.random() < 0.05:
            del files[prefix + names[rnd.randrange(nfiles)]]
        faults = rnd.choice([0, 0, 0, 0.3, 1.0])
        index = obda_index(random.Random(rnd.random()), config_names, [(ident, k, off) for ident, k, off, _ in keys], secondary, directory.rstrip('/'), faults=faults)
        a = {'type': 'P' if protein else 'N', 'format': fmt, 'method': 'obda', 'indexdirectory': directory, 'directory': (prefix.rstrip('/') or '.') if rnd.random() < 0.9 else 'nodir', 'fields': rnd.choice(FIELD_SETS + ['id acc sv des org key gi'] * 4)}
        db = rnd.choice(['mydb', 'mydb', 'MyDb', 'embl'])
        r = rnd.random()
        if r < 0.03:
            a['indexdirectory'] = rnd.choice(['', 'nodir'])
        elif r < 0.07:                                                 # config.dat in <directory>/<dbalias>: the other files stay in the index directory
            a['indexdirectory'] = 'other'
            a['directory'] = 'alt'
            moved = index.pop(directory.rstrip('/') + '/config.dat')
            index = {('other/' + k.split('/', 1)[1]): v for k, v in index.items()}
            index['alt/%s/config.dat' % db.lower()] = moved
        if rnd.random() < 0.2:
            a[rnd.choice(['exclude', 'exclude', 'filename'])] = rnd.choice(['*.dat', names[0], '*' + names[-1], 'one*', 'x?.dat', '*.zz', names[0] + ',' + names[-1]])
        if rnd.random() < 0.15:
            a['caseidmatch'] = rnd.choice(['Y', 'N'])
        if rnd.random() < 0.1:
            a['hasaccession'] = rnd.choice(['N', 'Y'])
        if rnd.random() < 0.1:
            a['dbalias'] = 'own'
        files.update(index)
        files['.embossrc'] = 'DBNAME %s [\n%s\n]\n' % (db, attributes(a))
        value = queries(rnd, db, pool, rich=True)
        prog, args = program(rnd, value, files)
        server.row = Row(1, lambda r2, key: '')
        extra = {'prog': prog, 'rc_home': True, 'unknown_hosts': dict(INSTALLED)}
        # a record that names a file the configuration does not have: the reference reads beyond its list of files (the memory checker says so)
        if any('\t9\t' in v for k, v in index.items() if k.endswith('.key')):
            extra['vg'] = True
        return args, files, extra
    return gen


# ---- the lists of files of a database -------------------------------------------------------------------------------------------------------------------

def built_index(rnd, method, texts, directory, resource):
    """the index files of dbxfasta (emboss) or dbifasta (emblcd) over the fasta files `texts`, built in a directory of their own"""
    with tempfile.TemporaryDirectory() as work:
        os.makedirs(os.path.join(work, directory, ''), exist_ok=True)
        os.mkdir(os.path.join(work, 'idx'))
        for name, text in texts.items():
            with open(os.path.join(work, directory, name), 'w', encoding='latin-1', newline='\n') as fh:
                fh.write(text)
        with open(os.path.join(work, '.embossrc'), 'w') as fh:
            fh.write(resource)
        command = ['dbxfasta', '-dbresource', 'xx'] if method == 'emboss' else ['dbifasta']
        command += ['-dbname', 'mydb', '-idformat', 'simple', '-fields', 'id,acc' if method == 'emboss' else 'acc', '-directory', directory, '-filenames', '*.seq', '-release', '1', '-date', '01/01/20',
                    '-indexoutdir', 'idx', '-outfile', 'index.log', '-auto']
        subprocess.run(command, cwd=work, env={'HOME': work, 'PATH': os.environ['PATH'], 'EMBOSS_RCHOME': 'Y'}, check=True, capture_output=True, timeout=60)
        out = {}
        for name in sorted(os.listdir(os.path.join(work, 'idx'))):
            with open(os.path.join(work, 'idx', name), 'rb') as fh:
                out['idx/' + name] = fh.read().decode('latin-1')
        return out


LIST_PROGRAMS = ['seqret'] * 5 + ['seqretfirst', 'infoseq', 'infoseq', 'nthseq', 'seqcount', 'seqretsetall', 'seqretsetall', 'union', 'skipseq', 'transeq', 'degapseq', 'notseq', 'descseq', 'wordcount',
                 'seqmatchall', 'seqmatchall', 'entret', 'sizeseq']


def list_program(rnd, value):
    p = rnd.choice(LIST_PROGRAMS)
    args = ['-sequence', value]
    if p == 'seqretfirst':
        return 'seqret', args + ['-firstonly', '-outseq', 'stdout']
    if p == 'infoseq':
        return p, args + ['-only', '-name', '-length', '-database', '-outfile', 'stdout']
    if p == 'nthseq':
        return p, args + ['-number', str(rnd.randint(1, 6)), '-outseq', 'stdout']
    if p == 'skipseq':
        return p, args + ['-skip', str(rnd.randint(0, 4)), '-outseq', 'stdout']
    if p in ('seqcount', 'entret'):
        return p, args + ['-outfile', 'stdout']
    if p == 'notseq':
        return p, args + ['-exclude', 'nosuch*', '-outseq', 'stdout']
    if p in ('wordcount', 'seqmatchall'):
        return p, args + ['-wordsize', '3', '-outfile', 'stdout']
    if p == 'sizeseq':
        return p, args + ['-descending', rnd.choice(['Y', 'N']), '-outseq', 'stdout']
    return p, args + ['-outseq', 'stdout']


def gen_lists(server, seed):
    def gen(rnd, i, d):
        method = rnd.choice(['emboss', 'emboss', 'emblcd', 'emblcd', 'obda'])
        nfiles = rnd.choice([1, 2, 3, 3, 3, 4])
        names = sorted('%s%d.seq' % (rnd.choice(['a', 'b', 'one', 'x']), k) for k in range(nfiles))
        pool = entries(rnd, rnd.randint(nfiles, 8), False)
        texts = {n: '' for n in names}
        keys = []
        for k, e in enumerate(pool):
            which = k if k < nfiles else rnd.randrange(nfiles)
            keys.append((e['id'], which, len(texts[names[which]])))
            texts[names[which]] += render(e, 'fasta', False)
        directory = rnd.choice(['.', '.', 'data'])
        inside = '' if directory == '.' else directory + '/'
        resource = 'RES xx [ type: "Index" idlen: "20" ]\n'
        a = {'type': 'N', 'format': 'fasta', 'method': method, 'directory': directory, 'indexdirectory': 'idx', 'dbalias': 'mydb'}
        if rnd.random() < 0.35:
            for attribute in rnd.sample(['exclude', 'filename'], rnd.choice([1, 1, 2])):
                a[attribute] = rnd.choice(['*.seq', names[0], '*' + names[-1], 'a*', 'b*.seq', 'one*', '*.zz', names[0] + ',' + names[-1], names[rnd.randrange(nfiles)]])
        if method == 'obda':
            files = obda_index(random.Random(rnd.random()), [inside + n for n in names], keys, {}, 'idx', faults=0.0)
        else:
            files = built_index(rnd, method, texts, directory, resource)
        files.update({inside + n: t for n, t in texts.items()})
        files['.embossrc'] = resource + 'DBNAME mydb [\n%s\n]\n' % attributes(a)
        missing = rnd.sample(names, min(nfiles, rnd.choice([0, 1, 1, 1, 1, 2])))
        for gone in missing:
            del files[inside + gone]
        e = rnd.choice(pool)
        forms = ['mydb'] * 7 + ['mydb:*', 'mydb:*', 'mydb:%s*' % e['id'][:1], 'mydb:*1', 'mydb:%s' % e['id'], 'mydb:%s' % e['id'], 'mydb-id:%s' % e['id'], 'mydb:{%s|%s}' % (e['id'], pool[0]['id']), 'mydb:nosuch']
        value = rnd.choice(forms)
        if rnd.random() < 0.12:
            files['list.txt'] = ''.join(rnd.choice(forms) + '\n' for _ in range(rnd.choice([2, 3])))
            value = rnd.choice(['@list.txt', 'list::list.txt'])
        prog, args = list_program(rnd, value)
        extra = {'prog': prog, 'rc_home': True}
        if missing:
            extra['vg'] = True                  # a run that reads the closed file object of the input (a use after free) has no defined result: valgrind tells
        return args, files, extra
    return gen


GENS = {'servers': gen_servers, 'data': gen_data, 'obda': gen_obda, 'lists': gen_lists, 'svr': gen_svr}

if __name__ == '__main__':
    isolate()
    which = sys.argv.pop(1)
    out = sys.argv[1]
    if os.path.isabs(out) or '..' in out.replace('\\', '/').split('/') or out.startswith('~'):
        raise SystemExit('refused: the output path must be relative to the work directory (no absolute path, no .., no ~)')
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 20261701
    server = Server()
    W.PROGRAMS['catalogue'] = ['seqret']
    L.enable_unbounded()
    L.main('seqret', GENS[which](server, seed), 330)
