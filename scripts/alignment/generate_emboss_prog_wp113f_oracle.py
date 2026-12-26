#!/usr/bin/env python3
"""B09 WP113f (R15-13g) oracle of the sequence access methods over local binary databases. The sets (at least 300 rows together):
    gcg        databases of GCG files (.seq: ASCII, 2BIT, split entries, PIR; .ref: EMBL, GenBank, Swiss-Prot, PIR, FASTA text) indexed by the installed dbigcg
    embossgcg  the same files indexed by the installed dbxgcg
    gcgcut     databases of dbigcg with index files that end inside their records, every run checked by valgrind
    blast      BLAST databases of the old layout (version 1: .atb/.ahd/.bsq, .ntb/.nhd/.csq; version 2/3: .pin/.phr/.psq, .nin/.nhr/.nsq) written by this script and indexed by the installed dbiblast, and databases of the
               installed makeblastdb (version 4, which EMBOSS reads with other field widths)
    uri        inputs that are http:// or ftp:// addresses (also in list files, with format prefixes, ranges, -ioffset and a proxy). The installed programs run in namespaces of their own (unshare -mn, needs root): the only
               network is the loopback interface, on which this script is the HTTP and the FTP server; the host names they ask for are in a private /etc/hosts that gives 127.0.0.1; /usr/share/EMBOSS is read only. Every
               row keeps what the server gave, by the address ('replies'), the addresses whose connection is refused ('refused') and the hosts that do not resolve ('unknown_hosts'), as generate_emboss_prog_wp113e_oracle.py does
    sql        databases with the method sql on a MySQL and a PostgreSQL server that the script starts on the loopback interface, with its own tables; the row keeps what the server answered, by the address of the
               database, a blank and the statement the program sent (from the server's log; a null value for the address alone: no connection could be made). Run with a Python that has pymysql and psycopg2
               (the packages python3-pymysql, python3-psycopg2, mysql-server-core-8.0 and postgresql of the distribution)
    das        databases with the method das (also databases of a SERVER with a cache file), answered by the script's DAS server: documents of the sequence command, good and broken, and HTTP errors
    mart       databases with the method biomart (also databases of a SERVER with a cache file), answered by the script's mart service: the attributes and filters of the dataset and the reply of the query
    feat       feature databases (methods gcg, embossgcg, das, chado and the text methods direct and url), feature files with a query and feature addresses, read by featreport (feature databases of every kind above;
               the chado tables are on the script's MySQL and PostgreSQL servers)
    featcopy   the same inputs read by featcopy, which reads every table of them (the access methods that are called again for every table)
Every row of the other sets holds its database, index and definition files; all data are invented here. The sets gcg, embossgcg, uri, das and featcopy end with the rows of further runs that FURTHER names (gcg: of gcgcut too). seqret, entret, infoseq, nthseq and seqretsplit of the installed EMBOSS 6.6.0 are run on them.
    python3 -I generate_emboss_prog_wp113f_oracle.py SET OUT.jsonl.gz [rows] [seed]      (needs EMBOSS 6.6.0; OUT is a relative path without `..`)"""
import atexit
import fcntl
import gzip
import json
import os
import random
import re
import shutil
import signal
import socket
import struct
import subprocess
import sys
import tempfile
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emboss_prog_oracle_lib as L  # noqa: E402

WORDS = ['alpha', 'beta', 'gamma', 'delta', 'kinase', 'putative', 'clone', 'ribosomal', 'protein', 'subunit', 'transporter', 'domain', 'partial', 'mitochondrial', 'factor']
ORGS = [('Homo sapiens', 'human'), ('Mus musculus', 'mouse'), ('Danio rerio', 'zebrafish'), ('Saccharomyces cerevisiae', None), ('Escherichia coli', None)]


def words(rnd, a=1, b=4):
    return ' '.join(rnd.choice(WORDS) for _ in range(rnd.randint(a, b)))


def residues(rnd, n, protein, iupac=False, lower=False):
    if protein:
        s = ''.join(rnd.choice('ACDEFGHIKLMNPQRSTVWY' + ('BZX' if rnd.random() < 0.1 else '')) for _ in range(n))
    else:
        s = ''.join(rnd.choice('RYSWKMBDHVN') if iupac and rnd.random() < 0.08 else rnd.choice('ACGT') for _ in range(n))
    return s.lower() if lower and rnd.random() < 0.5 else s


# ---- GCG databases --------------------------------------------------------------------------------------------------------------------------------------

def entry(rnd, i, protein):
    """an entry: id, accession, version, description, keywords, organism"""
    org = rnd.choice(ORGS)
    return {'id': '%s%03d' % (rnd.choice(['HSA', 'MMU', 'TST', 'ECO', 'ZZ']), i * 7 + rnd.randrange(7)), 'acc': '%s%05d' % (rnd.choice('XYZAJ'), rnd.randrange(100000) if rnd.random() < 0.9 else 1),
            'ver': rnd.randint(1, 3), 'des': words(rnd, 1, 9), 'kw': [rnd.choice(WORDS) for _ in range(rnd.randint(0, 3))], 'org': org,
            'len': rnd.choice([rnd.randint(1, 30), rnd.randint(30, 150), rnd.randint(50, 300), 1, 4, 5, 60, 61, 120])}


def pack2(seq):
    """the 2BIT coding of GCG: C=0 T=1 A=2 G=3, the first base in the high bits"""
    code = {'C': 0, 'T': 1, 'A': 2, 'G': 3}
    out = bytearray()
    for i in range(0, len(seq), 4):
        b = 0
        for j, c in enumerate(seq[i:i + 4]):
            b |= code[c] << (6 - 2 * j)
        out.append(b)
    return out.decode('latin-1')


REF_FEATURES = None                                   # the set of the feature databases: (rnd, fmt, entry id, length) -> the feature lines of an entry of the .ref file


def ref_text(rnd, fmt, e, seq, protein):
    """the lines of the .ref file that follow the two head lines of an entry"""
    n = len(seq)
    if REF_FEATURES and fmt in ('gff3', 'gff2'):
        return 'ID   %s; SV %d; linear; mRNA; STD; HUM; %d BP.\nAC   %s;\n%s' % (e['id'], e['ver'], n, e['acc'], REF_FEATURES(rnd, fmt, e['id'], n))
    org = e['org'][0] + (' (%s)' % e['org'][1] if e['org'][1] else '')
    if fmt == 'embl':
        t = 'ID   %s; SV %d; linear; %s; STD; HUM; %d %s.\nXX\nAC   %s;\nXX\nDE   %s\nXX\n' % (e['id'], e['ver'], 'protein' if protein else 'mRNA', n, 'AA' if protein else 'BP', e['acc'], e['des'])
        if e['kw']:
            t += 'KW   %s.\nXX\n' % '; '.join(e['kw'])
        t += 'OS   %s\nOC   Eukaryota; Metazoa.\nXX\n' % org
        if REF_FEATURES:
            t += 'FH   Key             Location/Qualifiers\nFH\n' + REF_FEATURES(rnd, fmt, e['id'], n)
        elif rnd.random() < 0.5:
            t += 'FH   Key             Location/Qualifiers\nFH\nFT   source          1..%d\nFT                   /organism="%s"\n' % (n, e['org'][0])
            if n > 8:
                t += 'FT   misc_feature    %d..%d\nFT                   /note="%s"\n' % (rnd.randint(1, 4), rnd.randint(5, n), words(rnd))
        t += 'SQ   Sequence %d BP; %d A; %d C; %d G; %d T; %d other;\n' % (n, n, 0, 0, 0, 0)
        return t
    if fmt == 'swiss':
        t = 'ID   %s_HUMAN              Reviewed;         %d AA.\nAC   %s;\nDT   01-JAN-2000, integrated into UniProtKB/Swiss-Prot.\nDE   RecName: Full=%s;\nOS   %s.\n' % (e['id'], n, e['acc'], e['des'], org)
        if e['kw']:
            t += 'KW   %s.\n' % '; '.join(e['kw'])
        if REF_FEATURES:
            t = t.replace('%s_HUMAN' % e['id'], e['id'], 1) + REF_FEATURES(rnd, fmt, e['id'], n)      # dbigcg looks the entries up by the name of the ID line
        t += 'SQ   SEQUENCE   %d AA;  %d MW;  0000000000000000 CRC64;\n' % (n, n * 110)
        return t
    if fmt == 'genbank':
        t = 'LOCUS       %-12s %6d bp    DNA     linear   PRI 01-JAN-2000\nDEFINITION  %s.\nACCESSION   %s\nVERSION     %s.%d  GI:%d\n' % (e['id'], n, e['des'], e['acc'], e['acc'], e['ver'], rnd.randrange(10 ** 6))
        if e['kw']:
            t += 'KEYWORDS    %s.\n' % '; '.join(e['kw'])
        t += 'SOURCE      %s\n  ORGANISM  %s\n            Eukaryota; Metazoa.\n' % (org, e['org'][0])
        if REF_FEATURES:
            t += 'FEATURES             Location/Qualifiers\n' + REF_FEATURES(rnd, fmt, e['id'], n)
        elif rnd.random() < 0.4:
            t += 'FEATURES             Location/Qualifiers\n     source          1..%d\n                     /organism="%s"\n' % (n, e['org'][0])
        t += 'ORIGIN\n'
        return t
    if fmt == 'fasta':
        return '>%s %s %s\n' % (e['id'], e['acc'], e['des'])
    raise ValueError(fmt)


def gcg_files(rnd, fmt, protein):
    """the .seq and .ref files of one division and the entries they hold"""
    n = rnd.choice([1, 2, 3, 3, 4, 5])
    mode = rnd.choice(['ASCII'] * 4 + (['2BIT'] * 3 if not protein else []))
    seqf, reff, entries = [], [], []
    first = rnd.randrange(100)
    for k in range(n):
        e = entry(rnd, first + k, protein)
        seq = residues(rnd, e['len'], protein, iupac=mode == 'ASCII' and not protein and rnd.random() < 0.3, lower=mode == 'ASCII' and rnd.random() < 0.3)
        e['seq'] = seq
        date = '%02d/%02d/%02d' % (rnd.randint(1, 28), rnd.randint(1, 12), rnd.randint(0, 30))
        kind = mode if not (mode == '2BIT' and rnd.random() < 0.3) else 'ASCII'
        if fmt == 'pir':
            # a PIR database of GCG: both files have ">P1;NAME" and a title; the sequence is kept as PIR text
            title = '%s - %s' % (e['des'], e['org'][0])
            seqf.append('>%s;%s\n%s\n' % (rnd.choice(['P1', 'F1']) if rnd.random() < 0.2 else 'P1', e['id'], title))
            seqf.append(''.join('    %s\n' % ' '.join(seq[j:j + 10] for j in range(i, min(i + 30, len(seq)), 10)) for i in range(0, len(seq), 30)) + ('    *\n' if rnd.random() < 0.7 else ''))
            r = '>P1;%s\n%s\n\nC;Species: %s\nC;Accession: %s\n' % (e['id'], title, e['org'][0], e['acc'])
            if REF_FEATURES:
                r += REF_FEATURES(rnd, fmt, e['id'], len(seq))
            if e['kw']:
                r += 'C;Keywords: %s\n' % '; '.join(e['kw'])
            reff.append(r)
            entries.append(e)
            continue
        split = rnd.random() < 0.15 and len(seq) >= 12
        if split:
            suffix = rnd.choice(['_%d', '_%02d', '_%03d'])
            parts = rnd.choice([2, 3])
            step = len(seq) // parts
            over = rnd.choice([0, 0, 2, 3])
            pieces = []
            for p in range(parts):
                a = p * step - (over if p else 0)
                b = len(seq) if p == parts - 1 else (p + 1) * step
                pieces.append((a, seq[a:b]))
            for p, (a, piece) in enumerate(pieces):
                name = e['id'] + suffix % p
                k2 = kind
                desc = 'part %d of the entry, starting from base %d' % (p, a + 1) if p else e['des']
                if p and rnd.random() < 0.04:
                    desc = words(rnd)                                  # no position: the reference writes outside its memory (refused)
                    e['vg'] = True
                seqf.append('>>>>%s  %s  %s  Len: %d\n%s\n%s\n' % (name, date, k2, len(piece), desc, pack2(piece.upper()) if k2 == '2BIT' else piece))
                reff.append('>>>>%s\n%s\n%s' % (name, '' if rnd.random() < 0.7 else words(rnd), ref_text(rnd, fmt, e, seq, protein) if p == 0 else 'XX\n'))
        else:
            head = 'Dummy Header' if rnd.random() < 0.05 else date
            seqf.append('>>>>%s  %s  %s  Len: %d\n%s\n%s\n' % (e['id'], head, kind, len(seq), e['des'], pack2(seq.upper()) if kind == '2BIT' else seq))
            reff.append('>>>>%s\n%s\n%s' % (e['id'], '' if rnd.random() < 0.7 else words(rnd), ref_text(rnd, fmt, e, seq, protein)))
        if kind == '2BIT':
            e['seq'] = seq.upper()
        entries.append(e)
    return ''.join(seqf), ''.join(reff), entries


GCG_IDFORMAT = {'embl': 'EMBL', 'swiss': 'SWISS', 'genbank': 'GENBANK', 'pir': 'PIR', 'fasta': 'EMBL', 'gff3': 'EMBL', 'gff2': 'EMBL'}
FIELDS = ['acc', 'sv', 'des', 'key', 'org']
QFIELDS = ['id', 'acc', 'sv', 'des', 'key', 'org']


def read_dir(d, prefix):
    res = {}
    for n in sorted(os.listdir(d)):
        if n != 'log' and not n.endswith(('.log', '.dbigcg', '.dbxgcg', '.dbiblast')):
            res[prefix + n] = open(os.path.join(d, n), 'rb').read().decode('latin-1')
    return res


def tool(args, cwd, env=None):
    r = subprocess.run(args, cwd=cwd, capture_output=True, timeout=30, env=env, stdin=subprocess.DEVNULL)
    return r.returncode == 0


def gcg_database(rnd, gdir, dbx, formats=None):
    """a database: its files (db/, idx/, .embossrc), its entries, its name"""
    for _ in range(50):
        shutil.rmtree(gdir, ignore_errors=True)
        os.makedirs(os.path.join(gdir, 'db'))
        os.makedirs(os.path.join(gdir, 'idx'))
        fmt = rnd.choice(formats or ['embl'] * 5 + ['swiss', 'swiss', 'genbank', 'genbank', 'pir', 'fasta'])
        protein = fmt in ('swiss', 'pir') or (fmt in ('embl', 'fasta') and rnd.random() < 0.1)
        name = rnd.choice(['gdb', 'tgcg', 'mygcg'])
        divisions = rnd.choice([1, 1, 2, 3])
        entries = []
        for v in range(divisions):
            seq, ref, es = gcg_files(rnd, fmt, protein)
            base = 'f%d' % v if divisions > 1 else 'data'
            open(os.path.join(gdir, 'db', base + '.seq'), 'w', encoding='latin-1', newline='\n').write(seq)
            open(os.path.join(gdir, 'db', base + '.ref'), 'w', encoding='latin-1', newline='\n').write(ref)
            for e in es:
                e['div'] = base
            entries += es
        ids = [e['id'].lower() for e in entries]
        if len(set(ids)) != len(ids):
            continue
        rc = ''
        if dbx:
            rc = 'RESOURCE res [ type: "Index" idlen: "20" acclen: "20" svlen: "20" keylen: "30" orglen: "30" deslen: "30" ]\n'
        attrs = ['type: "%s"' % ('P' if protein else 'N'), 'method: "%s"' % ('embossgcg' if dbx else 'gcg'), 'format: "%s"' % (rnd.choice(['pir', 'nbrf']) if fmt == 'pir' else fmt), 'directory: "db"', 'indexdirectory: "idx"',
                 'release: "1"']
        if rnd.random() < 0.9:
            attrs += ['field: "%s"' % f for f in ['des', 'sv', 'key', 'org']]
        if dbx and rnd.random() < 0.3:
            attrs.append('dbalias: "%s"' % name)
        if divisions > 1 and rnd.random() < 0.3:
            attrs.append(rnd.choice(['exclude: "*0.*"', 'filename: "f1.*"', 'exclude: "*.seq"', 'filename: "*.ref"', 'exclude: "f1.seq,f2.seq"']))
        if rnd.random() < 0.05:
            attrs.append('caseidmatch: "Y"')
        rc += 'DB %s [ %s ]\n' % (name, ' '.join(attrs))
        open(os.path.join(gdir, '.embossrc'), 'w').write(rc)
        prog = 'dbxgcg' if dbx else 'dbigcg'
        args = [prog, '-dbname', name, '-idformat', GCG_IDFORMAT[fmt], '-directory', 'db', '-filenames', '*.seq', '-release', '1', '-date', '01/01/24', '-fields', ('id,' if dbx else '') + ','.join(FIELDS),
                '-indexoutdir', 'idx', '-outfile', 'log', '-auto']
        if dbx:
            args += ['-dbresource', 'res']
        if not tool(args, gdir, dict(os.environ, HOME=gdir)) or not os.listdir(os.path.join(gdir, 'idx')):
            continue
        files = read_dir(os.path.join(gdir, 'db'), 'db/')
        files.update(read_dir(os.path.join(gdir, 'idx'), 'idx/'))
        files['.embossrc'] = rc
        return {'files': files, 'entries': entries, 'name': name, 'protein': protein, 'fmt': fmt}
    raise SystemExit('no database could be indexed')


# ---- queries and programs -------------------------------------------------------------------------------------------------------------------------------

def wild(rnd, word):
    if not word:
        return '*'
    k = rnd.randrange(len(word))
    return rnd.choice([word[:k] + '*', word[:k] + '?' + word[k + 1:], '*' + word[k:], word[:k] + '*' + word[-1]])


def value(rnd, db, field):
    e = rnd.choice(db['entries'])
    v = {'id': e['id'], 'acc': e['acc'], 'sv': '%s.%d' % (e['acc'], e['ver']), 'des': rnd.choice(e['des'].split()), 'key': rnd.choice(e['kw'] or WORDS), 'org': rnd.choice([e['org'][0].split()[0], e['org'][0], e['org'][1] or 'human'])}[field]
    if rnd.random() < 0.07:
        v = rnd.choice(['nothing', 'qq' + v, v + 'x'])
    elif rnd.random() < 0.2:
        v = wild(rnd, v)
    return rnd.choice([v, v.lower(), v.upper()]) if rnd.random() < 0.2 else v


def query(rnd, db, name=None):
    name = name or db['name']
    k = rnd.random()
    if k < 0.17:
        return rnd.choice([name, name + ':*', name + '-id:*'])
    if k < 0.45:
        return '%s:%s' % (name, value(rnd, db, 'id'))
    if k < 0.55:
        return '%s:%s' % (name, value(rnd, db, 'acc'))
    f = rnd.choice(QFIELDS)
    if k < 0.9:
        return '%s-%s:%s' % (name, f, value(rnd, db, f))
    if k < 0.97:
        g = rnd.choice(QFIELDS)
        return '%s:{%s:%s %s %s:%s}' % (name, f, value(rnd, db, f), rnd.choice(['|', '&', '!', '^']), g, value(rnd, db, g))
    return '%s-%s:%s' % (name, rnd.choice(['gi', 'xy', 'id']), value(rnd, db, 'id'))


def command(rnd, db):
    """(program, args, extra files)"""
    q = query(rnd, db)
    extra = {}
    if rnd.random() < 0.04:
        extra['q.list'] = ''.join(query(rnd, db) + '\n' for _ in range(rnd.randint(2, 4)))
        q = '@q.list' if rnd.random() < 0.5 else 'list::q.list'
    opts = []
    if rnd.random() < 0.05:
        opts += rnd.choice([['-sbegin', '2'], ['-send', '5'], ['-sbegin', '-4'], ['-sreverse'], ['-supper'], ['-slower']])
    prog = rnd.choice(['seqret'] * 9 + ['entret'] * 4 + ['infoseq'] * 4 + ['nthseq', 'seqretsplit'])
    if prog == 'seqret':
        fmt = rnd.choice(['fasta'] * 4 + ['embl', 'genbank', 'swiss', 'gcg', 'pir', 'ncbi', 'gifasta', 'raw'])
        return prog, [q, '-outseq', 'stdout', '-osformat', fmt] + opts, extra
    if prog == 'entret':
        return prog, [q, '-outfile', 'stdout'], extra
    if prog == 'infoseq':
        cols = rnd.choice([['-only', '-database', '-name', '-usa', '-length'], ['-only', '-name', '-accession', '-type', '-length', '-description'], []])
        return prog, [q, '-outfile', 'stdout'] + cols + opts, extra
    if prog == 'nthseq':
        return prog, [q, '-number', str(rnd.randint(1, 4)), '-outseq', 'stdout'] + opts, extra
    return prog, [q, '-auto', '-osdirectory2', '.'] + opts, extra


def local_set(dbx):
    state = {}

    def gen(rnd, i, gdir):
        if i // 6 != state.get('at'):
            state['at'], state['db'] = i // 6, gcg_database(rnd, os.path.join(gdir, 'x'), dbx)
        db = state['db']
        prog, args, extra = command(rnd, db)
        files = dict(db['files'])
        files.update(extra)
        damage = rnd.random()
        if damage < 0.04:
            # a database that is not as its index says: a file is missing or cut short
            victim = rnd.choice([k for k in files if k.startswith(('db/', 'idx/'))])
            if rnd.random() < 0.6:
                del files[victim]
            else:
                cut = rnd.randrange(len(files[victim]) + 1)
                if victim.endswith('.hit'):
                    cut = max(cut, 44)          # the hits are read one after the other: of a file without its header every value read is memory the program has not set
                files[victim] = files[victim][:cut]
            # an index file cut inside its header: valgrind reports the date of the header, which is never used (uninitialised bytes on the stack); the run is as defined as any other
            return args, files, {'prog': prog, 'vg': not (victim.startswith('idx/') and len(files.get(victim, ' ' * 44)) < 44), 'rc_home': True}
        return args, files, {'prog': prog, 'rc_home': True, 'vg': any(e.get('vg') for e in db['entries'])}
    return gen


def cut_set():
    """databases of dbigcg with an index file that ends inside its records: what a record does not have is what the program has read before"""
    state = {}

    def gen(rnd, i, gdir):
        if i // 5 != state.get('at'):
            state['at'], state['db'] = i // 5, gcg_database(rnd, os.path.join(gdir, 'x'), False)
        db = state['db']
        prog, args, extra = command(rnd, db)
        if rnd.random() < 0.3:
            extra = {'q.list': ''.join(query(rnd, db) + '\n' for _ in range(rnd.randint(2, 4)))}
            args = ['list::q.list'] + args[1:]
        files = dict(db['files'])
        files.update(extra)
        indexes = sorted(k for k in files if k.startswith('idx/') and k.endswith(('.idx', '.trg', '.hit')) and len(files[k]) > 305)
        chosen = [rnd.choice(['idx/entrynam.idx'] + indexes)] + ([rnd.choice(indexes)] if rnd.random() < 0.5 else [])
        for victim in dict.fromkeys(chosen):                        # each once, in the order drawn (a set would give an order of its own in every process)
            if len(files[victim]) > 305:
                files[victim] = files[victim][:rnd.randrange(304, len(files[victim]))]
        return args, files, {'prog': prog, 'rc_home': True, 'vg': True}
    return gen


# ---- BLAST databases ------------------------------------------------------------------------------------------------------------------------------------

BLAST_EXT = {(1, False): ('ntb', 'nhd', 'csq'), (1, True): ('atb', 'ahd', 'bsq'), (3, False): ('nin', 'nhr', 'nsq'), (3, True): ('pin', 'phr', 'psq')}
CODES1 = '-ARNDCQEGHILKMFPSTWYVBZX*'
CODES2 = '-ABCDEFGHIKLMNPQRSTVWXYZ*'
AMBIG = 'NACMGRSVTWYHKDBN'


def blast_header(rnd, e, version):
    kind = rnd.choice(['plain', 'plain', 'gb', 'sp', 'gi', 'lcl'])
    head = {'plain': '%s %s %s' % (e['id'], e['acc'], e['des']), 'gb': 'gb|%s.%d|%s %s' % (e['acc'], e['ver'], e['id'], e['des']), 'sp': 'sp|%s|%s_HUMAN %s' % (e['acc'], e['id'], e['des']),
            'gi': 'gi|%d|emb|%s.%d|%s %s' % (rnd.randrange(10 ** 6), e['acc'], e['ver'], e['id'], e['des']), 'lcl': 'lcl|%s %s' % (e['id'], e['des'])}[kind]
    if rnd.random() < 0.05:
        head = e['id']
    return head


def pack_nsq(seq):
    """the BLAST 2 coding of a nucleotide sequence: two bits a base (A C G T), the last byte counts its bases, then the runs of the ambiguity codes"""
    code = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    plain = [code.get(c, 0) for c in seq]
    out = bytearray()
    full = len(seq) // 4
    for i in range(full):
        out.append(plain[4 * i] << 6 | plain[4 * i + 1] << 4 | plain[4 * i + 2] << 2 | plain[4 * i + 3])
    rest = len(seq) % 4
    b = rest
    for j in range(rest):
        b |= plain[4 * full + j] << (6 - 2 * j)
    out.append(b)
    runs = []
    i = 0
    while i < len(seq):
        if seq[i] in code:
            i += 1
            continue
        j = i
        while j + 1 < len(seq) and seq[j + 1] == seq[i] and j + 1 - i < 16:
            j += 1
        runs.append(AMBIG.index(seq[i]) << 28 | (j - i) << 24 | i)
        i = j + 1
    amb = struct.pack('>I%dI' % len(runs), len(runs), *runs) if runs else b''
    return bytes(out), amb


def blast_files(rnd, base, entries, protein, version, source):
    """the files of one BLAST database of the old layout"""
    tbl, hdr, sq = BLAST_EXT[(version, protein)]
    title = words(rnd, 1, 4).encode()
    headers, seqs, hoff, soff, amboff, srcoff, src = bytearray(), bytearray(), [], [], [], [], bytearray()
    for e in entries:
        hoff.append(len(headers))
        headers += (('>' if version == 1 else '') + e['head']).encode('latin-1')
    hoff.append(len(headers))
    if protein:
        codes = CODES1 if version == 1 else CODES2
        seqs.append(0)
        for e in entries:
            soff.append(len(seqs))
            seqs += bytes(codes.index(c) for c in e['seq'] + ('*' if e.get('star') else ''))
            seqs.append(0)
        soff.append(len(seqs))
    elif version == 3:
        for e in entries:
            soff.append(len(seqs))
            packed, amb = pack_nsq(e['seq'])
            seqs += packed
            amboff.append(len(seqs))
            seqs += amb
        soff.append(len(seqs))
        amboff.append(len(seqs))
    else:
        # BLAST 1: every sequence is packed two bits a base between two bytes 0xfc; an offset is 4 x (the first byte of the sequence) plus the number of bases of its last byte when that is not full
        code = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
        for e in entries:
            s = e['seq']
            seqs.append(0xfc)
            soff.append(len(seqs) * 4 + len(s) % 4)
            for i in range(0, len(s), 4):
                b = 0
                for j, c in enumerate(s[i:i + 4]):
                    b |= code[c] << (6 - 2 * j)
                seqs.append(b)
            seqs.append(0xfc)
        soff.append((len(seqs) + 1) * 4)
        for e in entries:
            line = ('>' + e['head'] + '\n').encode('latin-1')
            src += line
            srcoff.append(len(src))
            w = rnd.choice([60, 70, 10])
            src += ''.join(e['seq'][i:i + w] + '\n' for i in range(0, len(e['seq']), w)).encode('latin-1')
        srcoff.append(len(src))
        amboff = [0] * (len(entries) + 1)
    n = len(entries)
    total = sum(len(e['seq']) for e in entries)
    longest = max(len(e['seq']) for e in entries)
    t = struct.pack('>iii', 0 if not protein else 1, version, len(title)) + title
    if version == 1:
        t += b'\0' * ((4 - len(title) % 4) % 4)
    else:
        date = ('Jan 1, 2024  %d:%02d AM' % (rnd.randint(1, 12), rnd.randrange(60))).encode()
        t += struct.pack('>i', len(date)) + date
    if version == 1 and not protein:
        t += struct.pack('>i', 60)
    t += struct.pack('>i', n)
    t += struct.pack('>ii', total, longest) if protein else struct.pack('>ii', longest, total)
    if version == 1 and not protein:
        t += struct.pack('>ii', len(seqs), 0)
    offs = lambda a: struct.pack('>%di' % len(a), *a)
    if version == 3:
        t += offs(hoff) + offs(soff)
        if not protein:
            t += offs(amboff)
    else:
        t += offs(soff)
        if not protein:
            t += offs(srcoff)
        t += offs(hoff)
        if not protein:
            t += offs(amboff)
    files = {base + '.' + tbl: t, base + '.' + hdr: bytes(headers), base + '.' + sq: bytes(seqs)}
    if version == 1 and not protein and source:
        files[base] = bytes(src)
    return {k: v.decode('latin-1') for k, v in files.items()}


def blast_database(rnd, gdir):
    for _ in range(50):
        shutil.rmtree(gdir, ignore_errors=True)
        os.makedirs(os.path.join(gdir, 'db'))
        os.makedirs(os.path.join(gdir, 'idx'))
        protein = rnd.random() < 0.45
        version = rnd.choice([3, 3, 3, 3, 1, 1, 4])
        divisions = rnd.choice([1, 1, 1, 2, 3])
        source = rnd.random() < 0.5
        name = rnd.choice(['bdb', 'tblast', 'myb'])
        entries, files = [], {}
        first = rnd.randrange(100)
        for v in range(divisions):
            es = []
            for k in range(rnd.choice([1, 2, 3, 3, 4, 5])):
                e = entry(rnd, first + 10 * v + k, protein)
                if version == 1 and not protein:
                    e['len'] = max(e['len'], 1)
                e['seq'] = residues(rnd, e['len'], protein, iupac=not protein and version == 3 and rnd.random() < 0.4)
                e['star'] = protein and rnd.random() < 0.2
                e['head'] = blast_header(rnd, e, version)
                es.append(e)
            base = 'f%d' % v if divisions > 1 else 'data'
            if version == 4:
                fa = os.path.join(gdir, base + '.fa')
                open(fa, 'w').write(''.join('>%s %s\n%s\n' % (e['id'], e['des'], e['seq']) for e in es))
                if not tool(['makeblastdb', '-in', base + '.fa', '-dbtype', 'prot' if protein else 'nucl', '-blastdb_version', '4', '-out', 'db/' + base], gdir):
                    break
            else:
                for k, val in blast_files(rnd, base, es, protein, version, source).items():
                    open(os.path.join(gdir, 'db', k), 'wb').write(val.encode('latin-1'))
            entries += es
        ids = [e['id'].lower() for e in entries]
        if len(set(ids)) != len(ids):
            continue
        dbtype = 'P' if protein else 'N'
        attrs = ['type: "%s"' % (dbtype if rnd.random() < 0.93 else ('Protein' if protein else 'Nucleotide')), 'method: "blast"', 'format: "%s"' % rnd.choice(['fasta', 'ncbi', 'ncbi']), 'directory: "db"', 'indexdirectory: "idx"',
                 'field: "des"', 'field: "sv"']
        if divisions > 1 and rnd.random() < 0.3:
            attrs.append(rnd.choice(['exclude: "f0.*"', 'filename: "f1.*"']))
        rc = 'DB %s [ %s ]\n' % (name, ' '.join(attrs))
        fields = 'acc,sv,des'
        # dbiblast takes the database files by the name without the extension of the table file
        args = ['dbiblast', '-dbname', name, '-seqtype', dbtype, '-blastversion', '1' if version == 1 else '2', '-directory', 'db', '-filenames', '*', '-release', '1', '-date', '01/01/24', '-fields', fields, '-indexoutdir', 'idx',
                '-outfile', 'log', '-auto']
        if version == 1 and not protein:
            args += ['-sourcefile', 'Y' if source else 'N']
        if not tool(args, gdir) or not os.path.exists(os.path.join(gdir, 'idx', 'entrynam.idx')):
            continue
        files = read_dir(os.path.join(gdir, 'db'), 'db/')
        files.update(read_dir(os.path.join(gdir, 'idx'), 'idx/'))
        files = {k: v for k, v in files.items() if not k.endswith(('.nog', '.nsd', '.nsi', '.pog', '.psd', '.psi', '.pdb', '.pot', '.ptf', '.pto', '.ndb', '.not', '.ntf', '.nto', '.njs', '.pjs'))}
        files['.embossrc'] = rc
        return {'files': files, 'entries': entries, 'name': name, 'protein': protein, 'version': version}
    raise SystemExit('no BLAST database could be indexed')


def blast_set():
    state = {}

    def gen(rnd, i, gdir):
        if i // 6 != state.get('at'):
            state['at'], state['db'] = i // 6, blast_database(rnd, os.path.join(gdir, 'x'))
        db = state['db']
        prog, args, extra = command(rnd, db)
        files = dict(db['files'])
        files.update(extra)
        if rnd.random() < 0.04:
            victim = rnd.choice([k for k in files if k.startswith(('db/', 'idx/'))])
            if rnd.random() < 0.6:
                del files[victim]
            else:
                files[victim] = files[victim][:rnd.randrange(len(files[victim]) + 1)]
        return args, files, {'prog': prog, 'rc_home': True, 'vg': True}
    return gen

# ---- http:// and ftp:// inputs ----------------------------------------------------------------------------------------------------------------------------

ISOLATED = 'WP113F_ISOLATED'
FTP_PORTS = [21, 2121]


def isolate(hosts):
    """runs this script again in new mount and network namespaces: a private /etc/hosts and resolver (files only), the installation of EMBOSS read only"""
    made = os.environ.get(ISOLATED)
    if made:
        atexit.register(shutil.rmtree, made, True)    # the sources of the two bind mounts (not earlier: nothing can be mounted on a deleted file, as a run inside this one does)
        return
    d = os.environ[ISOLATED] = tempfile.mkdtemp(prefix='wp113f-')
    with open(os.path.join(d, 'hosts'), 'w') as fh:
        fh.write('127.0.0.1 localhost %s\n' % ' '.join(hosts))
    with open(os.path.join(d, 'nss'), 'w') as fh:
        fh.write('passwd: files\ngroup: files\nhosts: files\n')
    script = ('mount --bind /usr/share/EMBOSS /usr/share/EMBOSS && mount -o remount,bind,ro /usr/share/EMBOSS && mount --bind "$1/hosts" /etc/hosts && mount --bind "$1/nss" /etc/nsswitch.conf '
              '&& shift && exec "$@"')
    os.execvp('unshare', ['unshare', '-mn', 'sh', '-c', script, 'sh', d, sys.executable, '-I', os.path.abspath(__file__)] + sys.argv[1:])


class Ftp:
    """a passive FTP server on the loopback interface: `file(port, path)` of the row gives the text of a file, None when it has no such file"""

    def __init__(self):
        self.row = None
        for port in FTP_PORTS:
            srv = socket.socket()
            srv.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            srv.bind(('127.0.0.1', port))
            srv.listen(64)
            threading.Thread(target=self.accept, args=(srv, port), daemon=True).start()

    def accept(self, srv, port):
        while True:
            c, _ = srv.accept()
            threading.Thread(target=self.serve, args=(c, port), daemon=True).start()

    def serve(self, c, port):
        data = None
        try:
            c.settimeout(20)
            stream = c.makefile('rb')

            def say(text):
                c.sendall((text + '\r\n').encode('latin-1'))
            row = self.row
            say(row.welcome)
            offset = 0
            while True:
                line = stream.readline()
                if not line:
                    break
                command, _, argument = line.decode('latin-1').rstrip('\r\n').partition(' ')
                if command == 'USER':
                    say('331 password please')
                elif command == 'PASS':
                    say('230 logged in')
                elif command == 'TYPE':
                    say('200 binary')
                elif command == 'PASV':
                    data = socket.socket()
                    data.bind(('127.0.0.1', 0))
                    data.listen(1)
                    data.settimeout(20)
                    p = data.getsockname()[1]
                    say('227 Entering Passive Mode (127,0,0,1,%d,%d).' % (p // 256, p % 256))
                elif command == 'SIZE':
                    text = row.file(port, argument)
                    say('550 no such file' if text is None else '213 %d' % len(text))
                elif command == 'REST':
                    offset = int(argument)
                    say('350 restarting')
                elif command == 'RETR':
                    text = row.file(port, argument)
                    if text is None or data is None:
                        say('550 no such file')
                        continue
                    say('150 opening')
                    d, _ = data.accept()
                    d.sendall(text[offset:].encode('latin-1'))
                    d.close()
                    say('226 done')
                else:
                    say('500 unknown command')
        except (OSError, ValueError):
            pass                                                   # the program has ended before it read the reply
        finally:
            c.close()
            if data is not None:
                data.close()


class FtpRow:
    """the files of one row, recorded by address"""

    def __init__(self, seed, content, replies, host):
        self.seed, self.content, self.replies, self.host = seed, content, replies, host
        self.welcome = random.Random(seed).choice(['220 ready', '220 ready', '220-first\r\n220-second\r\n220 ready'])

    def file(self, port, path):
        key = 'ftp://%s:%d%s' % (self.host, port, path)
        if key not in self.replies:
            r = random.Random(self.seed * 31 + len(path) + port)
            self.replies[key] = None if r.random() < 0.06 else self.content(r, key)
        return self.replies[key]


def uri_set():
    import generate_emboss_prog_wp112y2_oracle as W
    import generate_emboss_prog_wp113e_oracle as S
    web, ftp = S.Server(), Ftp()
    W.PROGRAMS['catalogue'] = ['seqret']
    formats = {False: ['fasta', 'fasta', 'embl', 'genbank', 'ncbi'], True: ['fasta', 'fasta', 'swiss', 'genbank']}

    def address(rnd, scheme, special):
        """the address of one input; `special` collects what the row needs for it"""
        port = 80 if scheme == 'http' else 21
        path = rnd.choice(['/data/a.fa', '/x', '/dir/sub/file.txt', '/get?id=AB1&db=own', '/a.seq', '/']) if rnd.random() < 0.9 else rnd.choice(['', '/x%20y', '/x#top', '/a b', '/x?q=http://y'])
        host = S.HOST
        r = rnd.random()
        word = rnd.choice([scheme] * 8 + [scheme.upper(), scheme.title()])
        if r < 0.04:
            host = S.NOHOST
            special.setdefault('unknown_hosts', {})[S.NOHOST] = 'Name or service not known'
        elif r < 0.08:
            special.setdefault('refused', []).append('%s:%d' % (S.HOST, S.CLOSED))
            return '%s://%s:%d%s' % (word, S.HOST, S.CLOSED, path), S.CLOSED
        r = rnd.random()
        if r < 0.62:
            return '%s://%s%s' % (word, host, path), port
        if r < 0.84:
            port = rnd.choice([80, 80, 8080] if scheme == 'http' else [21, 2121])
            return '%s://%s:%d%s' % (word, host, port, path), port
        if r < 0.87:
            special.setdefault('unknown_hosts', {})[''] = 'Name or service not known'
            return rnd.choice(['%s:%s%s' % (word, host, path), '%s:/%s' % (word, host)]), port          # no authority: there is no host
        if r < 0.9:
            tail = rnd.choice(['', 'x/y'])
            special.setdefault('unknown_hosts', {})['%s:%s' % (host, tail.split('/')[0])] = 'Name or service not known'          # a port that is no number stays part of the host
            return '%s://%s:%s' % (word, host, tail), port
        return '%s://%s%s' % (word, host, path), port

    def content(rnd0, protein, pool, fmt, http):
        def make(r, key):
            body = ''.join(S.render(e, fmt, protein) for e in (pool if r.random() < 0.8 else pool[:1]))
            if r.random() < 0.05:
                body = r.choice(['', '\n', 'no sequence here\n', body[:r.randrange(len(body) + 1)]])
            if http:
                return S.wrap(r, body, 0.65)
            return r.choice([body, body, body, body.replace('\n', '\r\n'), '\n\n' + body, S.html(r, body)])
        return make

    def gen(rnd, i, d):
        protein = rnd.random() < 0.25
        pool = S.entries(rnd, rnd.randint(1, 4), protein)
        fmt = rnd.choice(formats[protein])
        scheme = rnd.choice(['http', 'http', 'http', 'ftp', 'ftp'])
        special, rc, files = {}, '', {}
        replies = {}
        if scheme == 'http':
            row = S.Row(20261804 * 100000 + rnd.randrange(10 ** 9), content(rnd, protein, pool, fmt, True), redirects=rnd.choice([0, 0, 0, 0, 0.5]))
            web.row, replies = row, row.replies
        else:
            row = FtpRow(rnd.randrange(10 ** 9), content(rnd, protein, pool, fmt, False), replies, S.HOST)
            ftp.row = row
        url, port = address(rnd, scheme, special)
        if rnd.random() < 0.08 and scheme == 'http':
            value = rnd.choice(['%s:3128' % S.PROXY] * 4 + ['%s:3128 Basic user:word' % S.PROXY, '%s:3128 Digest user:word' % S.PROXY, '%s:%d' % (S.PROXY, S.CLOSED), ':3128', S.PROXY, '%s:3128' % S.NOHOST])
            rc += 'SET proxy "%s"\n' % value
            if value.endswith(':%d' % S.CLOSED):
                m = re.search(r'//([^/:# ]*)(?::(\d+))?', url)
                special.setdefault('refused', []).append('%s:%s' % (m.group(1), m.group(2) or 80) if m else ':80')
            if value.startswith(S.NOHOST):
                special.setdefault('unknown_hosts', {})[S.NOHOST] = 'Name or service not known'
        value = url
        r = rnd.random()
        if r < 0.1:
            value = rnd.choice(['fasta::', fmt + '::', 'embl::', 'raw::', 'nosuch::', 'text::']) + value
        elif r < 0.16:
            value += rnd.choice(['[1:5]', '[2:]', '[-4:]', '[3:1:r]', '[:3]'])
        data_row = rnd.random() < 0.1
        if data_row:
            # a data input (text, xml, obo, ...) that is an address
            t = rnd.choice(['text'] * 4 + ['obo'] * 3 + ['resource'] * 3 + ['taxon', 'xml', 'refseq', 'url', 'variation', 'assembly'])
            state = {}

            def query(r2, kind, name):
                dfmt, maker = r2.choice(W.MAKERS[kind])
                bodies = [maker(random.Random(r2.random()))[0] for _ in range(r2.choice([1, 2]))]

                def body(r3, key):
                    b = bodies[r3.randrange(len(bodies))]
                    return S.wrap(r3, b, 0.7) if scheme == 'http' else b
                row.content = body
                state['value'] = r2.choice([dfmt + '::', dfmt + '::', dfmt + '::', '']) + url
                attrs = [('standard', 'Y')] + ([('entry', 'Y')] if r2.random() < 0.2 else [])
                return attrs, state['value'], {}, []
            args, files, extra = W.make(rnd, 'catalogue', [t], query=query)
            extra.pop('prog')
            extra.pop('type')
        else:
            if rnd.random() < 0.1:
                files['list.txt'] = value + '\n' + rnd.choice(['%s://%s:%d/x' % (scheme, S.HOST, S.CLOSED), value, 'nosuchfile', url.rstrip('/') + '/2']) + '\n'
                if ':%d/' % S.CLOSED in files['list.txt']:
                    special.setdefault('refused', []).append('%s:%d' % (S.HOST, S.CLOSED))
                value = rnd.choice(['@list.txt', 'list::list.txt'])
            r = rnd.random()
            if r < 0.45:
                prog, args = 'seqret', ['-sequence', value, '-outseq', 'stdout']
                if rnd.random() < 0.3:
                    args += ['-osformat', rnd.choice(['embl', 'gb', 'fasta', 'swiss', 'ncbi', 'gcg', 'raw', 'gff'])]
            elif r < 0.6:
                prog, args = 'entret', ['-sequence', value, '-outfile', 'stdout']
            elif r < 0.85:
                prog, args = 'infoseq', ['-sequence', value, '-outfile', 'stdout', '-only'] + rnd.sample(['-name', '-accession', '-length', '-usa', '-database', '-description', '-organism', '-type', '-gi'], rnd.randint(1, 4))
            elif r < 0.92:
                prog, args = 'nthseq', ['-sequence', value, '-number', str(rnd.choice([1, 2, 3])), '-outseq', 'stdout']
            else:
                prog, args = 'seqretsplit', ['-sequence', value, '-outseq', 'stdout']
            if rnd.random() < 0.12:
                args += rnd.choice([['-sbegin', '2'], ['-send', '5'], ['-sreverse'], ['-ioffset', str(rnd.choice([1, 7, 60, 100000]))], ['-ioffset', str(rnd.randrange(80))], ['-sformat', fmt], ['-sformat', 'embl']])
            extra = {'prog': prog}
        files = dict(files)
        if rc:
            files['.embossrc'] = rc
        extra['rc_home'] = True
        extra['replies'] = replies
        extra.update(special)
        return args, files, extra
    return gen


# ---- das --------------------------------------------------------------------------------------------------------------------------------------------------

ENTITY_SETS = ['<!ENTITY a "acgt">', '<!ENTITY a "acgt"><!ENTITY b "t">', '<!ENTITY a "a"><!ENTITY b "t"><!ENTITY c "g">', '<!ENTITY % p "x">', '<!NOTATION n SYSTEM "x">',
               '<!ELEMENT SEQUENCE (#PCDATA)>', '<!ATTLIST SEQUENCE id CDATA "dflt">', '<!-- a comment -->', '<?pi in the subset?>', '<!ENTITY lt "&#38;#60;">', '<!ENTITY a "a"><!ENTITY a "c">']


def das_letters(r, protein, k=None):
    alphabet = 'ACDEFGHIKLMNPQRSTVWY' if protein else 'acgt'
    seq = ''.join(r.choice(alphabet) for _ in range(k if k is not None else r.choice([r.randint(1, 20), r.randint(20, 200)])))
    if r.random() < 0.15:
        seq = ''.join(c + (r.choice(['*', '.', '~', '?', '#', '+', '-', '1', ' ', '_', '!', 'N']) if r.random() < 0.08 else '') for c in seq)
    if r.random() < 0.2:
        seq = seq.upper() if r.random() < 0.5 else seq.lower()
    return seq


def das_element(r, protein, ident, depth=0):
    seq = das_letters(r, protein)
    body = '\n' + ''.join(seq[i:i + 60] + '\n' for i in range(0, len(seq), 60))
    attrs = ' id="%s" start="1" stop="%d" version="1.0"' % (ident, len(seq))
    x = r.random()
    if x < 0.04:
        attrs = ' start="1" stop="%d"' % len(seq)
    elif x < 0.06:
        attrs = ' id="" start="1"'
    elif x < 0.09:
        attrs = ' ID="%s"' % ident
    elif x < 0.12:
        attrs = ' id=\'%s\'' % r.choice(['a b', 'a:b', 'x,y', ' lead', 'p|q', 'A&amp;B', 'one\ttwo', 'sp  end ', '&#233;t', '%s/2' % ident, 'a\nb'])
    y = r.random()
    if y < 0.03:
        return '<SEQUENCE%s/>' % attrs
    if y < 0.05:
        body = ''
    elif y < 0.08:
        body = '<![CDATA[%s]]>' % body
    elif y < 0.10:
        body = '<!-- c -->' + body
    elif y < 0.12:
        body = body + '<!-- c -->' + das_letters(r, protein, 7) + '\n'
    elif y < 0.14:
        body = '<?pi x?>' + body + '<?pi y?>' + das_letters(r, protein, 5)
    elif y < 0.16:
        body = '<DNA>%s</DNA>' % body
    elif y < 0.18:
        body = body + '<DNA>%s</DNA>tail' % body
    elif y < 0.20:
        body = body + r.choice(['&amp;', '&#65;&#99;', '&lt;x&gt;', '&#x41;\n', '&apos;g&quot;'])
    elif y < 0.22 and depth < 1:
        body = body + das_element(r, protein, ident + 'n', depth + 1)
    return '<SEQUENCE%s>%s</SEQUENCE>' % (attrs, body)


def das_document(r, protein, ids):
    decl = r.choice(['<?xml version="1.0" standalone="no"?>\n'] * 8 + ['<?xml version="1.0" encoding="ISO-8859-1"?>\n', '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n', '', '',
                     '<?xml version="1.0" encoding="windows-1252"?>\n', '<?xml version="1.0"?>', '\n\n<?xml version="1.0"?>\n', ' <?xml version="1.0"?>\n'])
    dtd = r.choice(['<!DOCTYPE DASSEQUENCE SYSTEM "http://www.biodas.org/dtd/dassequence.dtd">\n'] * 8 + ['', '', ''] + ['<!DOCTYPE DASSEQUENCE [%s]>\n' % x for x in ENTITY_SETS]
                   + ['<!DOCTYPE DASSEQUENCE SYSTEM "d.dtd" [%s]>\n' % r.choice(ENTITY_SETS)])
    count = r.choice([1] * 8 + [2, 2, 3, 0])
    parts = [das_element(r, protein, ids[k % len(ids)]) for k in range(count)]
    if r.random() < 0.05:
        parts.insert(0, '<OTHER id="z">acgt</OTHER>')
    root = r.choice(['DASSEQUENCE'] * 10 + ['DASDNA', 'x:das'])
    body = '<%s>\n%s\n</%s>\n' % (root, '\n'.join(parts), root)
    if count == 1 and r.random() < 0.06:
        body = parts[-1] + '\n'
    text = decl + dtd + body
    x = r.random()
    if x < 0.03:
        text = text[:r.randrange(len(text) + 1)]
    elif x < 0.05:
        text = text.replace('</SEQUENCE>', '</SEQUENC>', 1)
    elif x < 0.06:
        text = text + r.choice(['<more/>', 'text', '<!-- after -->', '\n\n'])
    elif x < 0.07:
        text = text.replace('id="', 'id="&nosuch;', 1)
    elif x < 0.08:
        text = text.replace('acg', 'a&g', 1).replace('A', '&', 1)
    elif x < 0.09:
        text = r.choice(['', 'no xml at all\n', '<html><body>error</body></html>\n', '>X\nacgt\n', '<DASSEQUENCE/>'])
    elif x < 0.10:
        text = text.replace('\n', '\r\n')
    return text


def das_set():
    import generate_emboss_prog_wp113e_oracle as S
    web = S.Server()

    def gen(rnd, i, d):
        protein = rnd.random() < 0.2
        via_server = rnd.random() < 0.3
        ids = [rnd.choice(['AB%06d' % rnd.randrange(1000), 'chr%d' % rnd.randint(1, 22), 'P%05d' % rnd.randrange(100000), 'seg_%d' % rnd.randint(1, 9)]) for _ in range(3)]
        fmt = rnd.choice(['das'] * 16 + ['fasta', 'unknown', '', 'DAS'])
        special, rc, files = {'unknown_hosts': {}}, '', {}
        kind = 'P' if protein else 'N'
        r = rnd.random()
        url = 'http://%s/das/%s' % (S.HOST, rnd.choice(['hg19', 'a/b/', 'mm9/', 'x']))
        if r < 0.03:
            url = 'http://%s/das/x' % S.NOHOST
            special['unknown_hosts'][S.NOHOST] = 'Name or service not known'
        elif r < 0.05:
            url = 'http://%s:%d/das/x' % (S.HOST, S.CLOSED)
            special['refused'] = ['%s:%d' % (S.HOST, S.CLOSED)]
        elif r < 0.12:
            url = 'http://%s:%s' % (S.HOST, rnd.choice(['8080/das/y', '80', '80/', '8080/a/b?c=1']))
        elif r < 0.14:
            url = rnd.choice(['', None, None, 'das/x'])
            special['unknown_hosts'][''] = 'Name or service not known'
        a = {'type': kind, 'format': fmt, 'method': 'das', 'url': url or None}
        if rnd.random() < 0.35:
            a['fields'] = rnd.choice(['segment', 'id segment', 'acc segment', 'id', 'acc des', 'sv segment'])
        if rnd.random() < 0.1:
            a['caseidmatch'] = 'Y'
        if rnd.random() < 0.08:
            a['hasaccession'] = rnd.choice(['Y', 'N'])
        if rnd.random() < 0.04:
            a['sequence'] = 'cdna'
        db = rnd.choice(['mydas', 'MyDas', 'ucsc'])
        if via_server:
            srv = rnd.choice(S.SERVERS)
            dbattrs, sattrs = dict(a), {'type': kind}
            for key in ('method', 'url', 'format'):
                if dbattrs.get(key) is not None and rnd.random() < 0.3:
                    sattrs[key] = dbattrs.pop(key)
            files['.embossrc'] = rc + S.block('SERVER', srv, sattrs)
            cachename = 'server.' + srv
            files['.embossdata/' + cachename] = S.cache_of(rnd, cachename, [(db, dbattrs)], [('al', db)])
            db = srv + ':' + rnd.choice([db, db, db, 'al'])
        else:
            files['.embossrc'] = rc + 'DBNAME %s [\n%s\n]\n' % (db, S.attributes(a))
        e = rnd.choice(ids)
        usa = db + rnd.choice([':%s' % e] * 10 + ['-id:%s' % e, ':%s' % e.lower(), ':*', '', ':%s*' % e[:3], ':AB?', '-segment:%s' % e, ':segment:%s' % e, '-acc:%s' % e, ':{%s|%s}' % (e, ids[0]),
                               ':%s|%s' % (e, ids[0]), ':{segment:%s|segment:%s}' % (e, ids[1]), '-des:gene', ':%s,%s' % (e, ids[0]), ':%s:2,9' % e, ':x y'])
        if rnd.random() < 0.15:
            usa += rnd.choice(['[2:9]', '[3:]', '[:7]', '[-9:-2]', '[5:5]', '[1:100:r]', '[2:40]', '[0:6]', '[r]'])

        def content(r_, key):
            body = das_document(r_, protein, ids)
            x = r_.random()
            if fmt == 'fasta' and x < 0.8:
                body = '>%s\n%s\n' % (ids[0], das_letters(r_, protein, 30))
            x = r_.random()
            if x < 0.88:
                return S.header(r_) + body
            if x < 0.92:
                return S.header(r_, 200, ['Transfer-Encoding: chunked']) + S.chunked(r_, body, broken=False) if body else S.header(r_) + body
            if x < 0.95:
                return S.header(r_, r_.choice([303, 304, 300, 404, 500])) + body
            if x < 0.96:
                return S.header(r_, r_.choice([301, 302]), ['Location: http://%s:8080/moved' % S.HOST]) if key.find('/moved') < 0 else S.header(r_) + body
            if x < 0.98:
                return body
            return r_.choice(['', S.header(r_), S.header(r_) + '\n\n' + body, '\n' + body])
        value = usa
        if rnd.random() < 0.1:
            files['list.txt'] = '%s\n%s:nosuch\n%s\n' % (usa, db, db + ':' + ids[2])
            value = rnd.choice(['@list.txt', 'list::list.txt'])
        r = rnd.random()
        if r < 0.5:
            prog, args = 'seqret', ['-sequence', value, '-outseq', 'stdout']
            if rnd.random() < 0.25:
                args += ['-osformat', rnd.choice(['embl', 'gb', 'ncbi', 'gff', 'das', 'fasta'])]
            if rnd.random() < 0.08:
                args += rnd.choice([['-feature'], ['-firstonly']])
        elif r < 0.58:
            prog, args = 'entret', ['-sequence', value, '-outfile', 'stdout']
        elif r < 0.78:
            prog, args = 'infoseq', ['-sequence', value, '-outfile', 'stdout', '-only'] + rnd.sample(['-name', '-accession', '-length', '-usa', '-database', '-description', '-organism', '-type'], rnd.randint(1, 4))
        elif r < 0.84:
            prog, args = 'nthseq', ['-sequence', value, '-number', str(rnd.choice([1, 2, 3])), '-outseq', 'stdout']
        elif r < 0.92:
            prog, args = 'union', ['-sequence', value, '-outseq', 'stdout']
        else:
            prog, args = 'seqretsplit', ['-sequence', value, '-outseq', 'stdout']
        if rnd.random() < 0.12:
            args += rnd.choice([['-sbegin', '2'], ['-send', '5'], ['-sbegin', '3', '-send', '12'], ['-sreverse'], ['-sbegin', '-8'], ['-sformat', 'das']])
        row = S.Row(20261806 * 100000 + rnd.randrange(10 ** 9), content)
        web.row = row
        extra = {'prog': prog, 'rc_home': True, 'replies': row.replies}
        extra.update({k: v for k, v in special.items() if v})
        return args, files, extra
    return gen


# ---- sql --------------------------------------------------------------------------------------------------------------------------------------------------

DB = '/var/tmp/wp113f-db'                        # a tmpfs of the private mount namespace: the data of the two servers
PG = '/usr/lib/postgresql/16/bin'
NAMES = ['G%03d' % k for k in range(1, 31)] + ['AB000%d' % k for k in range(1, 6)] + ['g001', 'X 1', 'a_b', 'a%b', "it's", 'P|q', 'dup', 'dup', 'x.y', 'n-1']


def table_rows(rnd):
    """the rows of the tables: name, sequence, description, extra, number; some values NULL or odd"""
    out = []
    for k, name in enumerate(NAMES):
        if name == 'P|q':
            name = 'sp|P1|q'               # with two barred fields only the reference counts 4 thousand million tokens (ajSeqParseNcbi) and takes a minute
        protein = k % 5 == 4
        seq = ''.join(rnd.choice('ACDEFGHIKLMNPQRSTVWY' if protein else 'ACGT') for _ in range(rnd.choice([rnd.randint(1, 20), rnd.randint(20, 150)])))
        r = rnd.random()
        if r < 0.05:
            seq = None
        elif r < 0.10:
            seq = seq.lower()
        elif r < 0.15:
            seq = seq[:5] + rnd.choice(['\n', '\t', ' ', '-', '*', '.', '1', '\\', '?', '\r\n']) + seq[5:]
        elif r < 0.17:
            seq = ''
        elif r < 0.20:
            seq = '>%s desc\n%s\n' % (name, seq)
        desc = rnd.choice(['a gene', 'two words', None, '', 'tab\there', 'line\nbreak', 'quo"te', 'caf\u00e9', 'back\\slash', 'x' * 70, 'gene %d' % k])
        extra = rnd.choice(['e1', None, '', 'ACGT', '12', 'more text'])
        ident = name if rnd.random() > 0.06 else rnd.choice([None, '', 'other%d' % k])
        out.append((ident, seq, desc, extra, rnd.choice([k, None, 0])))
    return out


class Databases:
    """a MySQL and a PostgreSQL server on the loopback interface with the same tables; `log()` gives the statements the clients of the programs sent since `mark()`, `answer(server, statement)` what the server says to one"""

    def __init__(self, chado=False):
        import pymysql
        import psycopg2
        ifr = struct.pack('16sH14x', b'lo', 0)                         # the loopback interface of the new namespace is down
        with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as s:
            flags = struct.unpack('16sH14x', fcntl.ioctl(s, 0x8913, ifr))[1]
            fcntl.ioctl(s, 0x8914, struct.pack('16sH14x', b'lo', flags | 1))
        os.makedirs(DB, exist_ok=True)
        subprocess.run(['mount', '-t', 'tmpfs', '-o', 'mode=0755', 'none', DB], check=True)
        my, pg = os.path.join(DB, 'my'), os.path.join(DB, 'pg')
        os.makedirs(my)
        os.makedirs(pg)
        subprocess.run(['chown', 'postgres:postgres', pg], check=True)
        sock = os.path.join(DB, 'my.sock')
        common = ['mysqld', '--no-defaults', '--user=root', '--datadir=' + my, '--log-error=' + os.path.join(DB, 'my.err'), '--secure-file-priv=NULL']
        subprocess.run(common + ['--initialize-insecure'], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        self.mysqld = subprocess.Popen(common + ['--port=3306', '--bind-address=127.0.0.1', '--socket=' + sock, '--mysqlx=OFF', '--skip-log-bin', '--log-raw', '--skip-name-resolve', '--innodb-flush-log-at-trx-commit=0'],
                                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        self.pgctl = None
        atexit.register(self.stop)
        for _ in range(300):
            try:
                self.admin = pymysql.connect(unix_socket=sock, user='root', autocommit=True)
                break
            except pymysql.err.OperationalError:
                time.sleep(0.2)
        else:
            raise SystemExit('the MySQL server does not start:\n' + open(os.path.join(DB, 'my.err'), errors='replace').read()[-3000:])
        su = ['setpriv', '--reuid=postgres', '--regid=postgres', '--init-groups']
        subprocess.run(su + [PG + '/initdb', '-D', pg, '-A', 'trust', '-U', 'postgres', '-E', 'UTF8', '--locale=C'], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, cwd=DB)
        self.pglog = os.path.join(pg, 'server.log')
        options = "-p 5432 -k %s -c listen_addresses=127.0.0.1 -c log_statement=all -c log_line_prefix='@@%%u@@ ' -c fsync=off" % pg
        self.pgctl = su + [PG + '/pg_ctl', '-D', pg]
        subprocess.run(self.pgctl + ['-l', self.pglog, '-o', options, '-w', 'start'], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, cwd=DB)

        data = table_rows(random.Random(20261807))
        with self.admin.cursor() as c:
            c.execute('CREATE DATABASE emboss CHARACTER SET utf8mb4')
            c.execute("CREATE USER 'emboss'@'%' IDENTIFIED BY ''")
            c.execute("CREATE USER 'other'@'%' IDENTIFIED BY 'secret'")
            c.execute("GRANT SELECT ON emboss.* TO 'emboss'@'%'")
            c.execute("GRANT SELECT ON emboss.* TO 'other'@'%'")
            c.execute('USE emboss')
            for name in ('genes', 'seqs', 'MyTable'):
                c.execute('CREATE TABLE %s (name VARCHAR(40), seq TEXT, descr TEXT, extra VARCHAR(40), num INT)' % name)
                c.executemany('INSERT INTO ' + name + ' VALUES (%s, %s, %s, %s, %s)', data if name != 'seqs' else data[::2])
            c.execute("SET GLOBAL log_output='TABLE'")
            c.execute('SET GLOBAL general_log=1')
        boot = psycopg2.connect(host=pg, port=5432, user='postgres', dbname='postgres')
        boot.autocommit = True
        with boot.cursor() as c:
            c.execute('CREATE DATABASE emboss')
            c.execute('CREATE ROLE emboss LOGIN')
            c.execute("CREATE ROLE other LOGIN PASSWORD 'secret'")
        self.pgadmin = psycopg2.connect(host=pg, port=5432, user='postgres', dbname='emboss')
        self.pgadmin.autocommit = True
        with self.pgadmin.cursor() as c:
            for name in ('genes', 'seqs', 'MyTable'):
                c.execute('CREATE TABLE %s (name VARCHAR(40), seq TEXT, descr TEXT, extra VARCHAR(40), num INT)' % name)
                c.executemany('INSERT INTO ' + name + ' VALUES (%s, %s, %s, %s, %s)', data if name != 'seqs' else data[::2])
                c.execute('GRANT SELECT ON %s TO emboss, other' % name)
        if chado:
            chado_tables(self.admin, self.pgadmin, random.Random(20261808))
        self.my = {base: pymysql.connect(host='127.0.0.1', port=3306, user='emboss', database=base or None, conv={}, use_unicode=False, autocommit=True) for base in ('emboss', '')}
        self.pgreplay = psycopg2.connect(host=pg, port=5432, user='emboss', dbname='emboss')
        self.pgreplay.autocommit = True
        self.at = 0

    def stop(self):
        if self.pgctl:
            subprocess.run(self.pgctl + ['-m', 'immediate', 'stop'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, cwd=DB)
        self.mysqld.kill()
        self.mysqld.wait()

    def mark(self):
        with self.admin.cursor() as c:
            c.execute('TRUNCATE TABLE mysql.general_log')
        self.at = os.path.getsize(self.pglog)

    def log(self):
        """(server, statement as bytes) in the order sent"""
        out = []
        with self.admin.cursor() as c:
            c.execute("SELECT HEX(argument) FROM mysql.general_log WHERE command_type = 'Query' AND (user_host LIKE 'emboss%%' OR user_host LIKE 'other%%') ORDER BY event_time")
            out += [('mysql', bytes.fromhex(x[0])) for x in c.fetchall()]
        time.sleep(0.02)
        with open(self.pglog, 'rb') as fh:
            fh.seek(self.at)
            text = fh.read()
        current = None
        for line in text.split(b'\n'):
            if current is not None and line.startswith(b'\t'):
                current += b'\n' + line[1:]
                continue
            if current is not None:
                out.append(('postgresql', current))
                current = None
            m = re.match(rb'@@(?:emboss|other)@@ (?:LOG:  statement|STATEMENT): (.*)$', line, re.S)      # the second form: a statement that does not parse
            m = m and re.match(rb' ?(.*)$', m.group(1), re.S)
            if m:
                current = m.group(1)
        if current is not None:
            out.append(('postgresql', current))
        return out

    def answer(self, server, base, statement):
        """the rows or the message of the client library for a connection to the database `base`, as EmbossRunEnvironment.ServerReplies of the port takes them"""
        import pymysql
        import psycopg2

        def value(v):
            if v is None:
                return '\\N'
            b = v if isinstance(v, bytes) else str(v).encode('utf-8')
            return b.decode('latin-1').replace('\\', '\\\\').replace('\t', '\\t').replace('\n', '\\n')
        if server == 'mysql':
            try:
                with self.my[base].cursor() as c:
                    c.execute(statement)
                    rows = c.fetchall() if c.description else []
            except pymysql.err.MySQLError as e:
                return '\\E' + e.args[1].encode('utf-8', 'surrogateescape').decode('latin-1')
        else:
            try:
                with self.pgreplay.cursor() as c:
                    c.execute(statement)
                    rows = c.fetchall() if c.description else []
            except psycopg2.Error as e:
                return '\\E' + (e.pgerror or str(e) + '\n').encode('utf-8').decode('latin-1')
        return ''.join('\t'.join(value(v) for v in row) + '\n' for row in rows)


def sql_set():
    databases = Databases()
    pending = {}

    def after(extra, rc, out, err):
        url, scheme = pending['url'], pending['scheme']
        replies = {}
        if 'Could not connect to SQL database server' in err and scheme in ('mysql', 'postgresql') and 'could not parse port' not in err:
            replies[url] = None
        for server, statement in databases.log():
            if server == 'mysql':
                statement += b';'                        # the server logs a statement without the semicolon it ends with
            replies['%s %s' % (url, statement.rstrip().decode('latin-1'))] = databases.answer(server, pending['base'] if pending['base'] in ('', 'emboss') else 'emboss', statement)
        extra['replies'] = replies

    def gen(rnd, i, d):
        scheme = rnd.choice(['mysql'] * 6 + ['postgresql'] * 4)
        port = '' if scheme == 'mysql' else ':5432'
        user = rnd.choice(['emboss'] * 80 + ['other:secret'] * 5 + ['other:wrong', 'nobody', ''])
        host = 'db.example.test'
        if rnd.random() < 0.15:
            port = ':3306' if scheme == 'mysql' else ':5432'
        base = rnd.choice(['emboss'] * 50 + ['nodb', ''])
        r = rnd.random()
        method = scheme
        if r < 0.02:
            host = 'nohost.example.test'
        elif r < 0.04:
            port = ':3999'
        elif r < 0.06:
            method = rnd.choice(['sqlite', 'http', 'MySQL' if scheme == 'mysql' else 'PostgreSQL', 'URL:' + scheme, ''])
        elif r < 0.07 and scheme == 'postgresql':
            port = ''                                    # the default port is that of MySQL
        url = '%s%s%s%s%s/%s' % (method, '://' if method else '//', user + '@' if user else '', host, port, base)
        if r > 0.985:
            url = ''
        pending['url'], pending['scheme'], pending['base'] = url, method.split(':')[-1].lower(), base

        column = rnd.choice(['seq'] * 40 + ['descr', 'extra', 'num', 'seq, seq', 'upper(seq)', 'nosuch', "concat('>', name, ' ', coalesce(descr, ''), ' ', seq)"]
                            + ["concat('>', name, ' d', %s(10), seq)" % ('char' if scheme == 'mysql' else 'chr')] * 4)
        whole = column.startswith('concat(')                  # a column that makes a FASTA entry of the row
        fmt = rnd.choice((['fasta'] * 40 + ['ncbi'] * 4 if whole else ['plain'] * 200 + ['fasta'] * 3) + ['plain', 'gcg', 'strider', 'genbank', 'embl', 'raw', 'unknown', 'text', ''])
        ident = rnd.choice(['name'] * 70 + ['descr', 'num', 'nosuch', 'upper(name)', ''])
        returns = rnd.choice([None] * 16 + ['descr', 'descr,extra', 'extra,num,descr', 'num', 'nosuch', 'descr, seq'])
        filters = rnd.choice([None] * 24 + ['and num > 3', 'and extra is not null', 'order by name', 'limit 2', 'and (1=1)', 'union select seq, name from seqs', "; select 1, 2", 'and', 'ORDER BY 2 DESC LIMIT 3'])
        table = rnd.choice(['genes'] * 30 + ['seqs'] * 5 + ['MyTable', 'MyTable', 'mytable', 'nosuch'])
        kind = 'N' if rnd.random() < 0.8 else 'P'
        a = {'type': kind, 'format': fmt, 'method': 'sql', 'sequence': column, 'identifier': ident or None, 'return': returns, 'filters': filters.replace('"', "'") if filters else None,
             'dbalias': table if rnd.random() < 0.95 else None}
        if rnd.random() < 0.2:
            a['caseidmatch'] = 'Y'
        if rnd.random() < 0.1:
            a['fields'] = rnd.choice(['id', 'id acc', 'des'])
        if rnd.random() < 0.05:
            a['hasaccession'] = rnd.choice(['Y', 'N'])
        db = rnd.choice(['mysql', 'mydb', 'genes', 'MyTable'])
        files = {}
        if rnd.random() < 0.95:
            srv = rnd.choice(['mysrv', 'lab', 'remote1'])
            dbattrs, sattrs = dict(a), {'type': kind}
            for key in ('method', 'url', 'format'):
                if dbattrs.get(key) is not None and rnd.random() < 0.2:
                    sattrs[key] = dbattrs.pop(key)
            rc = 'SERVER %s [\n%s\n]\n' % (srv, attributes(sattrs))
            if rnd.random() < 0.95:
                local = {'type': kind, 'format': 'fasta' if rnd.random() < 0.7 else 'plain', 'method': rnd.choice(['direct', 'sql']), 'url': url or None}
                if local['method'] == 'direct':
                    local['directory'] = '.'
                rc += 'DBNAME %s [\n%s\n]\n' % (db, attributes(local))
            files['.embossrc'] = rc
            files['.embossdata/server.' + srv] = '# server.%s 2026-01-01 10:00:00\nDBNAME %s [\n%s\n]\n' % (srv, db, attributes(dbattrs))
            name = srv + ':' + db
        else:
            a['url'] = url or None
            files['.embossrc'] = 'DBNAME %s [\n%s\n]\n' % (db, attributes(a))
            name = db
        e = rnd.choice(NAMES[:30] * 2 + NAMES)
        usa = name + rnd.choice([':%s' % e] * 30 + [':*', ':G0*', ':G00?'] * 4 + ['-id:%s' % e, ':%s' % e.lower(), ':*', '', ':G0*', ':G00?', ':*1', ':AB%', ':a_*', ':{G001|G002}', ':G001,G002', ':G00[12]', '-acc:G001', '-des:gene',
                                  ":x' or '1'='1", ':nosuch', ':dup', ':X 1', ':sp|P1|q', ':'])
        value = usa
        if rnd.random() < 0.08:
            files['list.txt'] = '%s\n%s:nosuch\n%s:G003\n' % (usa, name, name)
            value = rnd.choice(['@list.txt', 'list::list.txt'])
        r = rnd.random()
        if r < 0.55:
            prog, args = 'seqret', ['-sequence', value, '-outseq', 'stdout']
            if rnd.random() < 0.25:
                args += ['-osformat', rnd.choice(['embl', 'gb', 'ncbi', 'gff', 'fasta'])]
        elif r < 0.66:
            prog, args = 'entret', ['-sequence', value, '-outfile', 'stdout']
        elif r < 0.84:
            prog, args = 'infoseq', ['-sequence', value, '-outfile', 'stdout', '-only'] + rnd.sample(['-name', '-accession', '-length', '-usa', '-database', '-description', '-organism', '-type'], rnd.randint(1, 4))
        elif r < 0.9:
            prog, args = 'nthseq', ['-sequence', value, '-number', str(rnd.choice([1, 2, 3])), '-outseq', 'stdout']
        else:
            prog, args = 'union', ['-sequence', value, '-outseq', 'stdout']
        if rnd.random() < 0.08:
            args += rnd.choice([['-sbegin', '2'], ['-send', '5'], ['-sreverse'], ['-sformat', 'raw']])
        databases.mark()
        extra = {'prog': prog, 'rc_home': True, 'after': after}
        return args, files, extra
    return gen


def attributes(a):
    return '\n'.join('  %s: "%s"' % (k, v) for k, v in a.items() if v is not None)


# ---- biomart ----------------------------------------------------------------------------------------------------------------------------------------------

DATASETS = ['hsapiens_gene_ensembl', 'mydata', 'dna', 'gene', 'COSMIC46', 'phytozome', 'hm27_gene', 'my set']
IDENTIFIERS = ['ensembl_gene_id', 'gene_id', 'id', 'stable_id']
RETURNS = ['', 'description', 'description,external_gene_id', 'name, description', '"a,b",c', 'description,!x', "'quoted'"]
FILTERS = ['', 'biotype=protein_coding', 'with_go', '!with_go', 'x==1,y="2"', '!a=b', '=z', 'biotype="a,b"', 'c=1,!', 'chromosome_name=1,with_hgnc', '!=2', 'name = "x y"', '"open', 'a=\'b\'']


def tab(rnd, fields, short=0.03, blank=0.03):
    """a line of a list of the mart: the fields with tabs between; now and then fewer of them or a line that is too short to count"""
    if rnd.random() < short:
        fields = fields[:rnd.randrange(1, len(fields))]
    line = '\t'.join(fields) + '\n'
    if rnd.random() < blank:
        line = rnd.choice(['\n', 'x\ty\n', '\t\n', 'short\n']) + line
    return line


def mart_lists(rnd, kind, names):
    lines = []
    for name in names + rnd.sample(['chromosome_name', 'biotype', 'transcript_id', 'description', 'name', 'with_go', 'with_hgnc', 'x', 'y', 'a', 'c', 'external_gene_id', 'cdna', 'peptide'], rnd.randint(2, 9)):
        if not name:
            continue
        if kind == 'attributes':
            lines.append(tab(rnd, [name, 'The %s' % name, rnd.choice(['', 'd']), 'feature_page', 'html,txt', 'main', name], 0.012))
        else:
            lines.append(tab(rnd, [name, 'The %s' % name, '[]', '', 'filters', 'list', '=', 'main', name], 0.012))
    if rnd.random() < 0.2:
        rnd.shuffle(lines)
    if rnd.random() < 0.06:
        lines.insert(rnd.randrange(len(lines) + 1), rnd.choice(['a line without any tab at all\n', '<xml attribute="1"/>\n', 'Problem retrieving the list\n', lines[0] if lines else 'x\n']))
    if rnd.random() < 0.02:
        lines = []
    return ''.join(lines)


def mart_set():
    import generate_emboss_prog_wp113e_oracle as S
    web = S.Server()

    def gen(rnd, i, d):
        protein = rnd.random() < 0.2
        dataset = rnd.choice(DATASETS)
        identifier = rnd.choice(IDENTIFIERS + [''] * (1 if rnd.random() < 0.3 else 0))
        returns, filters = rnd.choice(RETURNS[:3] * 4 + RETURNS), rnd.choice(FILTERS[:3] * 4 + FILTERS)
        sequence = rnd.choice(['cdna', 'peptide', 'transcript_exon_intron', ''])
        via_server = rnd.random() < 0.4
        ids = ['ENSG%06d' % rnd.randrange(1000) for _ in range(3)]
        known = [identifier] + [w.strip() for w in re.split('[,\t\n]', returns) if w.strip()] + ([sequence] if via_server else [])
        used = [identifier] + [re.split('=', w)[0].lstrip('!').strip() for w in filters.split(',') if w]
        if rnd.random() < 0.12:
            known = rnd.sample(known, rnd.randrange(len(known) + 1))
        if rnd.random() < 0.12:
            used = rnd.sample(used, rnd.randrange(len(used) + 1))

        def rows(r):
            out = []
            for k in range(r.choice([1, 1, 1, 2, 3])):
                seq = ''.join(r.choice('ACDEFGHIKLMNPQRSTVWY' if protein else 'ACGT') for _ in range(r.choice([r.randint(1, 30), r.randint(30, 200)])))
                fields = [seq, r.choice(ids + [ids[0].lower(), 'X1 y', ''])] + [r.choice(['a description', '', 'gene', 'two words', 'x']) for _ in range(r.choice([0, 1, 2, 3]))]
                out.append('\t'.join(fields) + '\n')
            if r.random() < 0.05:
                out.insert(r.randrange(len(out) + 1), r.choice(['\n', 'Query ERROR: caught BioMart::Exception::Usage: WITHIN Virtual Schema : default\n', 'ACGT\n', '\tID\n', 'ACGT\t\n']))
            text = ''.join(out)
            if r.random() < 0.7:
                text += '[success]\n'
            if r.random() < 0.04:
                text = r.choice(['', '[success]\n', 'Query ERROR: nothing\n'])
            return text

        def content(r, key):
            if '?type=attributes' in key:
                body = mart_lists(r, 'attributes', known)
            elif '?type=filters' in key:
                body = mart_lists(r, 'filters', used)
            elif fmt == 'fasta':
                body = '>%s\nACGT\n' % ids[0]
            else:
                body = rows(r)
            x = r.random()
            if x < 0.9:
                return S.header(r) + body
            if x < 0.93:
                return S.header(r, 200, ['Transfer-Encoding: chunked']) + S.chunked(r, body, broken=False) if body else S.header(r) + body
            if x < 0.96:
                return S.header(r, r.choice([303, 304, 300, 404, 500])) + body
            if x < 0.98:
                return body
            return r.choice(['', S.header(r), S.header(r) + '\n' + body])
        fmt = rnd.choice(['biomart'] * 14 + ['fasta', 'unknown', ''])
        # a URL without a host goes to www.biomart.org, which does not resolve here
        special, rc, files = {'unknown_hosts': {'www.biomart.org': 'Name or service not known'}}, '', {}
        kind = 'P' if protein else 'N'
        r = rnd.random()
        url = 'http://%s/biomart/martservice' % S.HOST
        if r < 0.03:
            url = 'http://%s/biomart/martservice' % S.NOHOST
            special['unknown_hosts'][S.NOHOST] = 'Name or service not known'
        elif r < 0.05:
            url = 'http://%s:%d/biomart/martservice' % (S.HOST, S.CLOSED)
            special['refused'] = ['%s:%d' % (S.HOST, S.CLOSED)]
        elif r < 0.12:
            url = 'http://%s:%s' % (S.HOST, rnd.choice(['8080/mart', '80', '80/', '8080/a/b?c=1']))
        elif r < 0.14:
            url = rnd.choice(['', 'biomart/martservice', 'http:///x'])
            special['unknown_hosts'][''] = 'Name or service not known'
        a = {'type': kind, 'format': fmt, 'method': 'biomart', 'url': url or None, 'identifier': identifier or None, 'return': returns.replace('"', "'") if returns else None,
             'filters': filters.replace('"', "'") if filters else None, 'sequence': sequence or None, 'dbalias': dataset if rnd.random() < 0.8 else None}
        if rnd.random() < 0.3:
            a['fields'] = rnd.choice(['id', 'id acc', 'des', identifier or 'id'])
        if rnd.random() < 0.1:
            a['caseidmatch'] = 'Y'
        if rnd.random() < 0.05:
            a['hasaccession'] = rnd.choice(['Y', 'N'])
        db = rnd.choice(['mymart', 'MyMart', 'ensmart'])
        if via_server:
            srv = rnd.choice(S.SERVERS)
            dbattrs, sattrs = dict(a), {'type': kind}
            for key in ('method', 'url', 'format'):
                if dbattrs.get(key) is not None and rnd.random() < 0.3:
                    sattrs[key] = dbattrs.pop(key)
            files['.embossrc'] = rc + S.block('SERVER', srv, sattrs)
            cachename = 'server.' + srv
            files['.embossdata/' + cachename] = S.cache_of(rnd, cachename, [(db, dbattrs)], [('al', db)])
            db = srv + ':' + rnd.choice([db, db, db, 'al'])
        else:
            files['.embossrc'] = rc + 'DBNAME %s [\n%s\n]\n' % (db, S.attributes(a))
        e = rnd.choice(ids)
        usa = db + rnd.choice([':%s' % e] * 8 + [':%s' % e.lower(), '-id:%s' % e, ':*', '', ':%s*' % e[:5], ':ENS?', '-acc:%s' % e, ':{%s|%s}' % (e, ids[0]), ':%s,%s' % (e, ids[0]), '-des:gene', ':x y'])
        value = usa
        if rnd.random() < 0.08:
            files['list.txt'] = usa + '\n' + db + ':nosuch\n' + usa + '\n'
            value = rnd.choice(['@list.txt', 'list::list.txt'])
        r = rnd.random()
        if r < 0.5:
            prog, args = 'seqret', ['-sequence', value, '-outseq', 'stdout']
            if rnd.random() < 0.3:
                args += ['-osformat', rnd.choice(['embl', 'gb', 'fasta', 'swiss', 'ncbi', 'gff', 'biomart'])]
        elif r < 0.62:
            prog, args = 'entret', ['-sequence', value, '-outfile', 'stdout']
        elif r < 0.85:
            prog, args = 'infoseq', ['-sequence', value, '-outfile', 'stdout', '-only'] + rnd.sample(['-name', '-accession', '-length', '-usa', '-database', '-description', '-organism', '-type'], rnd.randint(1, 4))
        elif r < 0.92:
            prog, args = 'nthseq', ['-sequence', value, '-number', str(rnd.choice([1, 2, 3])), '-outseq', 'stdout']
        else:
            prog, args = 'seqretsplit', ['-sequence', value, '-outseq', 'stdout']
        if rnd.random() < 0.08:
            args += rnd.choice([['-sbegin', '2'], ['-send', '5'], ['-sreverse'], ['-sformat', 'biomart']])
        row = S.Row(20261805 * 100000 + rnd.randrange(10 ** 9), content)
        web.row = row
        extra = {'prog': prog, 'rc_home': True, 'replies': row.replies}
        extra.update(special)
        return args, files, extra
    return gen



# ---- feature databases (featreport) -----------------------------------------------------------------------------------------------------------------------

CHADO_TYPES = ['chromosome', 'gene', 'mRNA', 'exon', 'polypeptide', 'match', 'sequence_feature', 'CDS', 'region', 'foo_type', 'SO:0000110', 'part_of', 'derives_from', 'overlaps', 'proper_part_of', 'partof', 'producedby',
               'adjacent_to']
CHADO_REGIONS = ['chr1', 'chr2', 'ctg_3', 'ChrX']


def chado_data(rnd):
    """the rows of the CHADO tables: regions, genes with transcripts, exons and proteins on them, matches of analyses"""
    cv = {name: i + 1 for i, name in enumerate(CHADO_TYPES)}
    feature, loc, rel, af = [], [], [], []

    def add(name, uniquename, seqlen, kind):
        i = len(feature) + 1
        stamp = None if rnd.random() < 0.3 else '%04d-%02d-%02d %02d:%02d:%02d' % (rnd.randint(1995, 2026), rnd.randint(1, 12), rnd.randint(1, 28), rnd.randint(0, 23), rnd.randint(0, 59), rnd.randint(0, 59))
        feature.append((i, None if rnd.random() < 0.3 else name, uniquename, seqlen, cv[kind], rnd.choice([None, None, 1, 2, 3, 4]), stamp, rnd.choice([0, 0, 0, 0, 1, None])))
        return i

    def place(i, region, lo, hi):
        a = rnd.randint(lo, max(lo, hi - 2))
        b = rnd.randint(a + 1, max(a + 1, hi))
        loc.append((i, region, None if rnd.random() < 0.02 else a, b, rnd.choice([1, 1, -1, 0, None]), rnd.choice([None, None, 0, 1, 2])))
        return a, b

    regions = [add('Chromosome %s' % n, n, rnd.choice([1000, 800, None, 1200]) if k else 1000, 'chromosome') for k, n in enumerate(CHADO_REGIONS)]
    genes = 0
    for region in regions:
        for _ in range(rnd.randint(2, 4)):
            genes += 1
            g = add('gene%d' % genes, 'g%d' % genes, rnd.choice([None, None, 300]), 'gene')
            a, b = place(g, region, 0, 900)
            transcripts = []
            for t in range(rnd.randint(1, 2)):
                m = add('tr%d.%d' % (genes, t), 'm%d.%d' % (genes, t), None, 'mRNA')
                place(m, region, a, b)
                rel.append((m, g, cv[rnd.choice(['part_of'] * 5 + ['partof', 'proper_part_of', 'producedby', 'overlaps', 'adjacent_to'])]))
                transcripts.append(m)
                if rnd.random() < 0.5:
                    p = add('pep%d.%d' % (genes, t), 'p%d.%d' % (genes, t), None, 'polypeptide')
                    place(p, region, a, b)
                    rel.append((p, m, cv['derives_from']))
            for x in range(rnd.randint(1, 3)):
                e = add('exon%d.%d' % (genes, x), 'e%d.%d' % (genes, x), None, rnd.choice(['exon'] * 6 + ['CDS', 'foo_type', 'sequence_feature', 'SO:0000110', 'region']))
                place(e, region, a, b)
                for m in rnd.sample(transcripts, rnd.choice([1, 1, len(transcripts), 0])):
                    rel.append((e, m, cv['part_of']))
    for k in range(6):
        h = add('hit%d' % k, 'match%d' % k, None, 'match')
        place(h, rnd.choice(regions), 0, 1000)
        if rnd.random() < 0.8:
            af.append((h, rnd.choice([1, 2]), rnd.choice([37.5, 0.0, -2.25, 1e3, 12.0, None])))
    for k in range(2):
        d = add('twin', 'dup1', 50, 'region')
        place(d, regions[k], 10, 700)
    add('alone', 'orphan', None, 'gene')
    cvterm = [(i, n) for n, i in cv.items()]
    dbs = [(1, 'FlyBase'), (2, 'GB'), (3, ''), (4, None)]
    dbxref = [(1, 1), (2, 2), (3, 3), (4, 4)]
    analysis = [(1, 'blastn'), (2, 'genscan')]
    return cvterm, dbs, dbxref, feature, loc, rel, analysis, af


def chado_tables(my, pg, rnd):
    cvterm, dbs, dbxref, feature, loc, rel, analysis, af = chado_data(rnd)
    tables = [('cvterm', 'cvterm_id INT PRIMARY KEY, name VARCHAR(255)', cvterm), ('db', 'db_id INT PRIMARY KEY, name VARCHAR(255)', dbs), ('dbxref', 'dbxref_id INT PRIMARY KEY, db_id INT', dbxref),
              ('feature', 'feature_id INT PRIMARY KEY, name VARCHAR(255), uniquename VARCHAR(255), seqlen INT, type_id INT, dbxref_id INT, timelastmodified TIMESTAMP NULL, is_obsolete %s', feature),
              ('featureloc', 'feature_id INT, srcfeature_id INT, fmin INT, fmax INT, strand INT, phase INT', loc), ('feature_relationship', 'subject_id INT, object_id INT, type_id INT', rel),
              ('analysis', 'analysis_id INT PRIMARY KEY, program VARCHAR(255)', analysis), ('analysisfeature', 'feature_id INT, analysis_id INT, rawscore %s', af)]
    for server, conn in (('mysql', my), ('postgresql', pg)):
        with conn.cursor() as c:
            for name, columns, rows in tables:
                if '%s' in columns:
                    columns = columns % {'feature': 'BOOLEAN', 'analysisfeature': 'DOUBLE' if server == 'mysql' else 'DOUBLE PRECISION'}[name]
                c.execute('CREATE TABLE %s (%s)' % (name, columns))
                if rows:
                    if server == 'postgresql' and name == 'feature':
                        rows = [r[:-1] + (None if r[-1] is None else bool(r[-1]),) for r in rows]
                    c.executemany('INSERT INTO %s VALUES (%s)' % (name, ', '.join(['%s'] * len(rows[0]))), rows)
                if server == 'postgresql':
                    c.execute('GRANT SELECT ON %s TO emboss, other' % name)


def feature_lines(rnd, fmt, ident, n):
    """the feature lines of an entry in the format of a feature database"""
    import generate_featread_oracle as FR
    FR.D2.SPECIAL = False
    if fmt in ('embl', 'genbank'):
        head = ''
        if rnd.random() < 0.6:
            head = ('FT   source          1..%d\n' if fmt == 'embl' else '     source          1..%d\n') % n
        return head + ''.join(line + '\n' for line in FR.ft_lines(rnd, max(n, 10), fmt, FR.TYPES['embl'])) + ('XX\n' if fmt == 'embl' else '')
    if fmt == 'swiss':
        return ''.join(line + '\n' for line in FR.swiss_entry(rnd).split('\n') if line.startswith('FT'))
    if fmt == 'pir':
        return FR.pir_file(rnd)
    if fmt == 'gff3':
        return FR.gff3_file(rnd).replace('seq0', ident).split('##FASTA')[0]        # a line starting with > would begin a GCG entry
    if fmt == 'gff2':
        return FR.gff2_file(rnd).replace('SEQ\t', ident + '\t')
    raise ValueError(fmt)


REPORTS = ['gff'] * 14 + ['embl', 'genbank', 'swiss', 'pir', 'simple', 'table', 'excel', 'listfile', 'seqtable', 'trace', 'feattable', 'tagseq', 'nametable', 'regions', 'srs', 'dbmotif', 'gff2', 'bed']


PROGRAM = 'featreport'                               # the program of the feature sets: featreport, or featcopy (every table of the input, not the first only)
COPY_FORMATS = ['gff'] * 8 + ['debug'] * 5 + ['gff2', 'embl', 'genbank', 'swiss', 'pir', 'bed', 'refseq', 'dasgff']


def report_args(rnd, value, protein):
    if PROGRAM == 'featcopy':
        args = ['-features', value, '-outfeat', 'stdout', '-offormat', rnd.choice(COPY_FORMATS)]
        if rnd.random() < 0.05:
            args += rnd.choice([['-fbegin1', '2'], ['-fend1', '50'], ['-fbegin1', '10', '-fend1', '200']])
        return args
    seq = ''.join(rnd.choice('ACDEFGHIKLMNPQRSTVWY' if protein else 'ACGT') for _ in range(rnd.choice([1100, 1100, 400, 60])))
    args = ['-sequence', 'asis::' + seq, '-features', value, '-outfile', 'stdout']
    form = rnd.choice(REPORTS)
    if form != 'gff' or rnd.random() < 0.3:
        args += ['-rformat', form]
    if rnd.random() < 0.05:
        args += rnd.choice([['-fbegin', '2'], ['-fend', '50'], ['-fbegin', '10', '-fend', '200']])
    return args


def listed(rnd, value, other):
    """the value, or a list file that holds it"""
    if rnd.random() > 0.05:
        return value, {}
    return rnd.choice(['@q.list', 'list::q.list']), {'q.list': '%s\n%s\n' % (rnd.choice([other, value]), value)}


def ranged(rnd, value):
    return value + rnd.choice(['[2:90]', '[30:]', '[:200]', '[100:400]', '[-90:-2]', '[5:5]', '[1:100:r]', '[r]', '[0:6]']) if rnd.random() < 0.12 else value


def feature_gcg(dbx):
    state = {}

    def gen(rnd, i, gdir):
        global REF_FEATURES
        if 'db' not in state or state['left'] == 0:
            REF_FEATURES = feature_lines
            fmt = rnd.choice(['embl'] * 6 + ['genbank'] * 3 + ['swiss'] * 2 + ['gff3', 'gff2', 'pir'])
            db = gcg_database(rnd, os.path.join(gdir, 'x'), dbx, [fmt])
            REF_FEATURES = None
            rc = db['files']['.embossrc'].replace('type: "N"', 'type: "Features"').replace('type: "P"', 'type: "Features"')
            if fmt == 'pir':
                rc = rc.replace('format: "nbrf"', 'format: "pir"')
            if rnd.random() < 0.06:
                rc = rc.replace('format: "%s"' % fmt, 'format: "%s"' % rnd.choice(['embl', 'genbank', 'swiss', 'gff3', 'fasta', 'chado']))
            db['files']['.embossrc'] = rc
            state['db'], state['left'] = db, 6
        state['left'] -= 1
        db = state['db']
        name = db['name']
        e = rnd.choice(db['entries'])
        k = rnd.random()
        if k < 0.45:
            value = '%s:%s' % (name, rnd.choice([e['id']] * 6 + [e['id'].lower(), e['id'] + 'x', wild(rnd, e['id'])]))
        elif k < 0.55:
            value = '%s-acc:%s' % (name, rnd.choice([e['acc']] * 4 + [wild(rnd, e['acc'])]))
        elif k < 0.65:
            value = rnd.choice([name, name + ':*', name + '-id:*'])
        else:
            value = query(rnd, db)
        value = ranged(rnd, value)
        value, extra = listed(rnd, value, '%s:nothing' % name)
        files = dict(db['files'])
        files.update(extra)
        damage = rnd.random()
        if damage < 0.02:
            victim = rnd.choice([key for key in files if key.startswith(('db/', 'idx/'))])
            del files[victim]
        return report_args(rnd, value, db['protein']), files, {'prog': PROGRAM, 'rc_home': True, 'vg': 'slack' if any(x.get('vg') for x in db['entries']) else False}          # 'slack': see valgrind_bad
    return gen


def das_features(rnd, segment):
    import generate_featread_oracle as FR
    docs = []
    for k in range(rnd.choice([1, 1, 1, 2])):
        text = FR.das_file(rnd)
        if rnd.random() < 0.8:
            text = re.sub(r'<SEGMENT id="[^"]*"', '<SEGMENT id="%s"' % (segment if k == 0 or rnd.random() < 0.5 else 'other'), text)
        docs.append(text)
    if len(docs) == 1:
        return docs[0]
    return docs[0].split('</GFF>')[0] + docs[1].split('href="http://x">\n', 1)[1]


def feature_das(web):
    import generate_emboss_prog_wp113e_oracle as S

    def gen(rnd, i, d):
        ids = [rnd.choice(['chr%d' % rnd.randint(1, 22), 'seq1', 'AB%06d' % rnd.randrange(1000), 'seg_%d' % rnd.randint(1, 9)]) for _ in range(3)]
        special = {'unknown_hosts': {}}
        url = 'http://%s/das/%s' % (S.HOST, rnd.choice(['hg19', 'a/b/', 'mm9/', 'x']))
        r = rnd.random()
        if r < 0.02:
            url = 'http://%s/das/x' % S.NOHOST
            special['unknown_hosts'][S.NOHOST] = 'Name or service not known'
        elif r < 0.04:
            url = 'http://%s:%d/das/x' % (S.HOST, S.CLOSED)
            special['refused'] = ['%s:%d' % (S.HOST, S.CLOSED)]
        elif r < 0.09:
            url = 'http://%s:%s' % (S.HOST, rnd.choice(['8080/das/y', '80', '80/']))
        elif r < 0.10:
            url = None
        fmt = rnd.choice(['dasgff'] * 30 + ['gff3', 'unknown', '', 'DASGFF', 'embl'])
        a = {'type': 'Features', 'format': fmt, 'method': 'das', 'url': url}
        if rnd.random() < 0.3:
            a['fields'] = rnd.choice(['segment', 'id segment', 'id', 'acc segment'])
        if rnd.random() < 0.15:
            a['caseidmatch'] = 'Y'
        db = rnd.choice(['fdas', 'UCSC'])
        e = rnd.choice(ids)
        value = db + rnd.choice([':%s' % e] * 10 + ['-id:%s' % e, ':%s' % e.upper(), ':*', '', ':%s*' % e[:3], '-segment:%s' % e, ':{%s|%s}' % (e, ids[0]), ':%s|%s' % (e, ids[0]), ':%s,%s' % (e, ids[0]),
                                 '-des:gene', ':x y'])
        value = ranged(rnd, value)
        value, extra = listed(rnd, value, '%s:%s' % (db, ids[2]))
        files = {'.embossrc': 'DBNAME %s [\n%s\n]\n' % (db, S.attributes(a))}
        files.update(extra)

        def content(r_, key):
            body = das_features(r_, e)
            x = r_.random()
            if x < 0.9:
                return S.header(r_) + body
            if x < 0.93:
                return S.header(r_, r_.choice([303, 404, 500])) + body
            if x < 0.95:
                return S.header(r_, r_.choice([301, 302]), ['Location: http://%s:8080/moved' % S.HOST]) if key.find('/moved') < 0 else S.header(r_) + body
            return r_.choice(['', S.header(r_), S.header(r_) + '\n\n' + body, body, S.header(r_) + body[:r_.randrange(len(body))]])
        row = S.Row(20261808 * 100000 + rnd.randrange(10 ** 9), content)
        web.row = row
        extra = {'prog': PROGRAM, 'rc_home': True, 'replies': row.replies}
        extra.update({k: v for k, v in special.items() if v})
        return report_args(rnd, value, False), files, extra
    return gen


def feature_text(web):
    """the text methods (direct, url), inputs that are addresses and files with a query"""
    import generate_emboss_prog_wp113e_oracle as S
    import generate_featread_oracle as FR

    def names(text, fmt):
        pattern = {'embl': r'^ID   ([^;\s]+)', 'genbank': r'^LOCUS\s+(\S+)', 'gff3': r'^([^#\t\n>][^\t\n]*)\t', 'gff2': r'^([^#\t\n][^\t\n]*)\t', 'swiss': r'^ID   (\S+)', 'dasgff': r'<SEGMENT id="([^"]*)"',
                   'pir': r'^>..;(\S+)'}[fmt]
        return re.findall(pattern, text, re.M) or ['seq1']

    def gen(rnd, i, d):
        fmt = rnd.choice(['embl', 'genbank', 'gff3', 'gff3', 'gff2', 'swiss', 'dasgff'])
        docs = [FR.make(rnd, fmt) for _ in range(rnd.choice([1, 2, 2, 3]))]
        ids = [n for text in docs for n in names(text, fmt)]
        e = rnd.choice(ids)
        q = rnd.choice([e] * 8 + [e.lower(), e[:2] + '*', '*', 'nothing', e + '?', rnd.choice(ids)])
        files, extra = {}, {'prog': PROGRAM, 'rc_home': True}
        fmtname = rnd.choice([fmt] * 20 + ['unknown', 'embl', 'gff3'])
        kind = rnd.choice(['direct', 'direct', 'url', 'http', 'file', 'file'])
        if kind == 'direct':
            a = {'type': 'Features', 'format': fmtname, 'method': 'direct', 'directory': 'fdb', 'filename': rnd.choice(['*.dat'] * 5 + ['a0.dat', 'nothing.*'])}
            # several files of a directory are read in the order readdir gives them, which is that of the file system: one file is matched (two only for DAS documents, where either order never ends)
            if fmt == 'dasgff' and fmtname == fmt and len(docs) > 1 and rnd.random() < 0.3:
                files['fdb/a0.dat'], files['fdb/a1.dat'] = docs[0], docs[1]
            else:
                files['fdb/a0.dat'] = ''.join(docs)
                files['fdb/b.txt'] = docs[0]
            if rnd.random() < 0.15:
                a['caseidmatch'] = 'Y'
            files['.embossrc'] = 'DBNAME fd [\n%s\n]\n' % S.attributes(a)
            value = rnd.choice(['fd:' + q] * 6 + ['fd-id:' + q, 'fd', 'fd:*'])
        elif kind == 'file':
            files['in0.dat'] = ''.join(docs)
            files['other.txt'] = docs[0]
            base = rnd.choice(['in0.dat'] * 5 + ['in*.dat', 'in?.dat', 'nofile'])
            value = rnd.choice(['%s:%s' % (base, q)] * 6 + [base, base + ':', '%s::%s:%s' % (fmtname, base, q), '%s::%s' % (fmtname, base)])
        else:
            def content(r_, key):
                x = r_.random()
                body = docs[0] if x < 0.7 else ''.join(docs)
                return S.header(r_) + body if r_.random() < 0.93 else r_.choice([S.header(r_, 404) + body, '', S.header(r_)])
            row = S.Row(20261808 * 100000 + rnd.randrange(10 ** 9), content)
            web.row = row
            extra['replies'] = row.replies
            if kind == 'url':
                a = {'type': 'Features', 'format': fmtname, 'method': 'url', 'url': 'http://%s/get?id=%%s' % S.HOST}
                files['.embossrc'] = 'DBNAME fu [\n%s\n]\n' % S.attributes(a)
                value = rnd.choice(['fu:' + q] * 6 + ['fu-id:' + q, 'fu'])
            else:
                value = rnd.choice(['', fmtname + '::']) + 'http://%s/%s' % (S.HOST, rnd.choice(['f.dat', 'a/b/c', 'q?x=1']))
        value = ranged(rnd, value)
        value, more = listed(rnd, value, value)
        files.update(more)
        return report_args(rnd, value, fmt == 'swiss'), files, extra
    return gen


def feature_chado(databases):
    pending = {}

    def after(extra, rc, out, err):
        url = pending['url']
        replies = {}
        if 'Could not connect to database server' in err and 'could not parse port' not in err and str(url).split('://')[0] in ('mysql', 'postgresql'):          # no other address is connected to
            replies[url] = None
        for server, statement in databases.log():
            replies['%s %s' % (url, statement.rstrip().decode('latin-1'))] = databases.answer(server, 'emboss', statement)          # the port's key: the statement without the blanks at its end
        extra['replies'] = replies

    def gen(rnd, i, d):
        scheme = rnd.choice(['mysql'] * 6 + ['postgresql'] * 4)
        port = '' if scheme == 'mysql' else ':5432'
        user = rnd.choice(['emboss'] * 40 + ['other:secret'] * 2 + ['other:wrong', 'nobody'])
        host, base = 'db.example.test', 'emboss'
        r = rnd.random()
        method = scheme
        if r < 0.01:
            host = 'nohost.example.test'
        elif r < 0.02:
            port = ':3999'
        elif r < 0.03:
            method = rnd.choice(['sqlite', 'http'])
        elif r < 0.05:
            base = 'nodb'
        url = '%s://%s@%s%s/%s' % (method, user, host, port, base)
        if r > 0.99:
            url = None
        pending['url'] = url or ''
        a = {'type': 'Features', 'method': 'chado', 'format': rnd.choice(['chado'] * 60 + ['gff3', 'unknown', None]), 'url': url}
        if rnd.random() < 0.9:
            a['fields'] = rnd.choice(['id'] * 5 + ['id acc', 'des'])
        if rnd.random() < 0.93:
            a['hasaccession'] = 'N'
        if rnd.random() < 0.08:
            a['filters'] = rnd.choice(['feature.type_id > 1', 'feature.seqlen IS NOT NULL', '1=1 ORDER BY feature.uniquename DESC', 'nosuch = 1', 'feature.feature_id < 5 OR feature.feature_id > 20'])
        if rnd.random() < 0.08:
            a['caseidmatch'] = 'Y'
        db = rnd.choice(['ch', 'FlyBase', 'mychado'])
        rc = 'DBNAME %s [\n%s\n]\n' % (db, attributes(a))
        k = rnd.random()
        if k < 0.45:
            q = rnd.choice(CHADO_REGIONS * 4 + ['CHR1', 'chr9', 'ChrX'])
        elif k < 0.75:
            q = rnd.choice(['g%d', 'm%d.0', 'e%d.0', 'p%d.0']) % rnd.randint(1, 12)
        else:
            q = rnd.choice(['g*', 'g1?', 'match*', 'chr?', '*1', 'dup1', 'orphan', 'nothing', 'e1.*', 'ch*', "x' or '1'='1"])
        value = db + rnd.choice([':' + q] * 16 + ['-id:' + q, '', ':*', '-acc:' + q, ':{%s|g1}' % q, ':%s,g2' % q])
        value = ranged(rnd, value)
        value, extra = listed(rnd, value, db + ':nothing')
        files = {'.embossrc': rc}
        files.update(extra)
        databases.mark()
        return report_args(rnd, value, False), files, {'prog': PROGRAM, 'rc_home': True, 'after': after}
    return gen


TITLE = 'Read and write a feature table\n'          # what featcopy prints when it is not started with -auto


def without_auto(gen):
    """featcopy without -auto, as the typed program of the port is (the input is asked for twice before the program dies): the title line of the program is taken off the error stream"""
    def wrapped(rnd, i, gdir):
        args, files, extra = gen(rnd, i, gdir)
        after = extra.get('after')

        def cut(row, rc, out, err):
            if after:
                after(row, rc, out, err)
            if err.startswith(TITLE):
                row['err'] = err[len(TITLE):]
        return args, files, dict(extra, auto=False, after=cut)
    return wrapped


def feature_set():
    import generate_emboss_prog_wp113e_oracle as S
    databases = Databases(chado=True)
    web = S.Server()
    makers = [(feature_gcg(False), 22), (feature_gcg(True), 13), (feature_das(web), 25), (feature_chado(databases), 25), (feature_text(web), 15)]

    def gen(rnd, i, d):
        return rnd.choices([m for m, _ in makers], weights=[w for _, w in makers])[0](rnd, i, d)
    return gen


# ---- ensembl ----------------------------------------------------------------------------------------------------------------------------------------------
# the access of Ensembl core databases: schemas of release 68 with data of our own on the MySQL server, one user per scenario (SHOW DATABASES lists only what it may read)

ENS_TABLES = {
    'meta': '(meta_id INT PRIMARY KEY, species_id INT, meta_key VARCHAR(40), meta_value VARCHAR(255))',
    'coord_system': "(coord_system_id INT PRIMARY KEY, species_id INT, name VARCHAR(40), version VARCHAR(255), `rank` INT, attrib SET('default_version','sequence_level'))",
    'seq_region': '(seq_region_id INT PRIMARY KEY, name VARCHAR(40), coord_system_id INT, length INT)',
    'seq_region_attrib': '(seq_region_id INT, attrib_type_id SMALLINT, value TEXT)',
    'attrib_type': '(attrib_type_id SMALLINT PRIMARY KEY, code VARCHAR(20), name VARCHAR(255), description TEXT)',
    'exon': '(exon_id INT PRIMARY KEY, seq_region_id INT, seq_region_start INT, seq_region_end INT, seq_region_strand TINYINT, phase TINYINT, end_phase TINYINT, is_current BOOLEAN, is_constitutive BOOLEAN, stable_id VARCHAR(128), version SMALLINT, created_date DATETIME, modified_date DATETIME)',
    'exon_transcript': '(exon_id INT, transcript_id INT, `rank` INT)',
    'transcript': '(transcript_id INT PRIMARY KEY, gene_id INT, analysis_id INT, seq_region_id INT, seq_region_start INT, seq_region_end INT, seq_region_strand TINYINT, display_xref_id INT, biotype VARCHAR(40), status VARCHAR(30), description TEXT, is_current BOOLEAN, canonical_translation_id INT, stable_id VARCHAR(128), version SMALLINT, created_date DATETIME, modified_date DATETIME)',
    'translation': '(translation_id INT PRIMARY KEY, transcript_id INT, seq_start INT, start_exon_id INT, seq_end INT, end_exon_id INT, stable_id VARCHAR(128), version SMALLINT, created_date DATETIME, modified_date DATETIME)',
    'transcript_attrib': '(transcript_id INT, attrib_type_id SMALLINT, value TEXT)',
    'translation_attrib': '(translation_id INT, attrib_type_id SMALLINT, value TEXT)',
    'dna': '(seq_region_id INT PRIMARY KEY, sequence LONGTEXT)',
    'meta_coord': '(table_name VARCHAR(40), coord_system_id INT, max_length INT)',
    'assembly': '(asm_seq_region_id INT, cmp_seq_region_id INT, asm_start INT, asm_end INT, cmp_start INT, cmp_end INT, ori TINYINT)',
    'assembly_exception': '(assembly_exception_id INT, seq_region_id INT, seq_region_start INT, seq_region_end INT, exc_type VARCHAR(10), exc_seq_region_id INT, exc_seq_region_start INT, exc_seq_region_end INT, ori INT)',
    'mapping_set': '(mapping_set_id INT PRIMARY KEY, schema_build VARCHAR(20))',
    'seq_region_mapping': '(mapping_set_id INT, internal_seq_region_id INT, external_seq_region_id INT)',
    'xref': '(xref_id INT PRIMARY KEY, external_db_id INT, dbprimary_acc VARCHAR(40), display_label VARCHAR(128), version VARCHAR(10), description TEXT, info_type VARCHAR(20), info_text VARCHAR(255))',
    'external_db': '(external_db_id INT PRIMARY KEY, db_name VARCHAR(100), db_release VARCHAR(255), status VARCHAR(20), priority INT, db_display_name VARCHAR(255), type VARCHAR(30), secondary_db_name VARCHAR(255), secondary_db_table VARCHAR(255), description TEXT)',
    'analysis': '(analysis_id INT PRIMARY KEY, created DATETIME, logic_name VARCHAR(128), db VARCHAR(120), db_version VARCHAR(40), db_file VARCHAR(120), program VARCHAR(80), program_version VARCHAR(40), program_file VARCHAR(80), parameters TEXT, module VARCHAR(80), module_version VARCHAR(40), gff_source VARCHAR(40), gff_feature VARCHAR(40))',
    'analysis_description': '(analysis_id INT, description TEXT, display_label VARCHAR(255), displayable BOOLEAN, web_data TEXT)',
}
ENS_CODES = ['codon_table', '_rna_edit', '_selenocysteine', 'initial_met', 'amino_acid_sub', 'toplevel', 'circular_seq', 'MultAssem', 'LRG', 'gencode_basic']
ENS_DATE = '2010-01-01 00:00:00'


def ens_dna(rnd, n):
    s = [rnd.choice('ACGT') for _ in range(n)]
    for _ in range(rnd.choice([0, 0, 0, 1, 2])):
        s[rnd.randrange(n)] = rnd.choice('NRYacgtn')
    return ''.join(s)


class EnsCore:
    """the tables of one core-like database: `shape` chooses the coordinate systems and the assembly, `ids` the stable identifiers"""

    def __init__(self):
        self.t = {name: [] for name in ENS_TABLES}
        self.ids = {'E': [], 'T': [], 'P': []}
        self.next = {}
        for i, code in enumerate(ENS_CODES, 1):
            self.t['attrib_type'].append((i, code, code, code))

    def new(self, what):
        self.next[what] = self.next.get(what, 0) + 1
        return self.next[what]

    def meta(self, key, value, species=1):
        self.t['meta'].append((self.new('meta'), species, key, value))

    def attrib(self, table, owner, code, value):
        self.t[table].append((owner, ENS_CODES.index(code) + 1, value))

    def cs(self, name, version, rank, attrib, species=1):
        i = self.new('cs')
        self.t['coord_system'].append((i, species, name, version, rank, attrib))
        return i

    def region(self, name, cs, length):
        i = self.new('sr') * 7 + 3
        self.t['seq_region'].append((i, name, cs, length))
        return i

    def dna(self, rnd, region, length):
        self.t['dna'].append((region, ens_dna(rnd, length)))


def ens_edit(rnd, length, letters='ACGT'):
    start = rnd.randrange(1, max(2, length))
    kind = rnd.random()
    end = start - 1 if kind < 0.3 else start + rnd.choice([0, 0, 1, 3])
    alt = ''.join(rnd.choice(letters) for _ in range(rnd.choice([0, 1, 1, 2, 4])))
    if rnd.random() < 0.05:
        return rnd.choice(['', 'x', '0 1 A', '9 2 A', '3', '3 4', ' 2  2  %s' % rnd.choice(letters)])
    return '%d %d %s' % (start, end, alt)


def ens_genes(rnd, c, places, prefix, species=1):
    """exons on the places (region, first, last), transcripts of them and translations; `places`: regions of the top level with the pieces that are mapped"""
    exons = []                                    # (id, anchor region, strand on the anchor, start, end, length)
    for place in places:
        anchor = place['region']
        for _ in range(place['exons']):
            direct = rnd.random() > place.get('low', 0.25) or not place.get('pieces')
            strand = rnd.choice([1, 1, -1])
            if direct:
                length = rnd.randrange(3, 22)
                start = rnd.randrange(1, max(2, place['length'] - length + 2))
                end = min(place['length'], start + length - 1)
                region, rstart, rend, rstrand, astart, aend = anchor, start, end, strand, start, end
                if place.get('wrap') and rnd.random() < 0.3:
                    rstart, rend = place['length'] - rnd.randrange(0, 8), rnd.randrange(1, 9)
                    astart, aend = rstart, rend
            else:
                asm_start, asm_end, cmp_region, cmp_start, cmp_end, ori = rnd.choice(place['pieces'])
                length = rnd.randrange(3, max(4, min(18, cmp_end - cmp_start + 1) + 1))
                rstart = rnd.randrange(cmp_start, max(cmp_start + 1, cmp_end - length + 2))
                rend = min(cmp_end, rstart + length - 1)
                region, rstrand = cmp_region, strand
                if ori >= 0:
                    astart, aend = asm_start + rstart - cmp_start, asm_start + rend - cmp_start
                else:
                    astart, aend = asm_start + cmp_end - rend, asm_start + cmp_end - rstart
                    strand = -strand
            i = c.new('exon')
            sid = '%sE%011d' % (prefix, i + 100 * species) if rnd.random() > 0.04 else ''
            phase = rnd.choice([0, 0, 0, -1, -1, 1, 2])
            if rnd.random() < 0.012:
                phase = 3
            c.t['exon'].append((i, place.get('external', {}).get(region, region), rstart, rend, rstrand, phase, rnd.choice([0, -1, 1, 2]), int(rnd.random() > 0.04), int(rnd.random() > 0.3), sid, 1, ENS_DATE, ENS_DATE))
            if sid:
                c.ids['E'].append(sid)
            if astart <= aend:
                exons.append((i, anchor, strand, astart, aend, abs(rend - rstart) + 1))
    for place in places:
        anchor = place['region']
        for _ in range(place['transcripts']):
            strand = rnd.choice([1, 1, -1])
            pool = [e for e in exons if e[1] == anchor and e[2] == strand]
            if not pool:
                strand = -strand
                pool = [e for e in exons if e[1] == anchor and e[2] == strand]
            if not pool:
                continue
            chosen = rnd.sample(pool, min(len(pool), rnd.choice([1, 2, 2, 3, 4])))
            chosen.sort(key=lambda e: e[3], reverse=strand < 0)
            t = c.new('transcript')
            sid = '%sT%011d' % (prefix, t + 100 * species) if rnd.random() > 0.04 else ''
            start, end = min(e[3] for e in chosen), max(e[4] for e in chosen)
            if rnd.random() < 0.08:
                start, end = max(1, start - rnd.randrange(0, 4)), min(place['length'], end + rnd.randrange(0, 4))
            xref = 0
            if rnd.random() < 0.3:
                xref = c.new('xref')
                c.t['xref'].append((xref, rnd.choice([1, 1, 2, 3]), 'ACC%d' % xref, 'label%d' % xref, '1', 'a reference', rnd.choice(['DIRECT', 'PROJECTION', 'bogus', '']), ''))
            status = rnd.choice(['KNOWN', 'NOVEL', 'PUTATIVE', 'PREDICTED', 'KNOWN_BY_PROJECTION', 'UNKNOWN', 'ANNOTATED'])
            if rnd.random() < 0.012:
                status = rnd.choice(['known', 'BOGUS', None])
            analysis = rnd.choice([0, 0, 1, 1, 2, 9])
            c.t['transcript'].append((t, 1, analysis, place.get('external', {}).get(anchor, anchor), start, end, strand, xref, 'protein_coding', status, 'a transcript', int(rnd.random() > 0.05), 1, sid, 2, ENS_DATE, ENS_DATE))
            for rank, e in enumerate(chosen, 1):
                c.t['exon_transcript'].append((e[0], t, rank))
            if sid:
                c.ids['T'].append(sid)
            total = sum(e[5] for e in chosen)
            for _ in range(rnd.choice([0, 0, 1, 1, 2])):
                first = rnd.choice([0, 0, 0, min(1, len(chosen) - 1)])
                last = rnd.choice([len(chosen) - 1, len(chosen) - 1, first])
                a, b = chosen[first], chosen[max(first, last)]
                seq_start = rnd.randrange(1, max(2, a[5] // 2 + 1))
                seq_end = rnd.randrange(max(1, b[5] // 2), b[5] + 1)
                p = c.new('translation')
                psid = '%sP%011d' % (prefix, p + 100 * species) if rnd.random() > 0.04 else ''
                start_exon, end_exon = a[0], b[0]
                if rnd.random() < 0.012:
                    start_exon = 999
                if rnd.random() < 0.012:
                    end_exon = 999
                c.t['translation'].append((p, t if rnd.random() > 0.01 else 999, seq_start, start_exon, seq_end, end_exon, psid, 1, ENS_DATE, ENS_DATE))
                if psid:
                    c.ids['P'].append(psid)
                for _ in range(rnd.choice([0, 0, 0, 1, 2])):
                    code = rnd.choice(['initial_met', '_selenocysteine', 'amino_acid_sub', 'gencode_basic'])
                    value = '1 1 M' if code == 'initial_met' and rnd.random() < 0.6 else ens_edit(rnd, max(2, total // 3), 'ACDEFGHIKLMNPQRSTVWYU')
                    c.attrib('translation_attrib', p, code, value)
            for _ in range(rnd.choice([0, 0, 0, 0, 1, 2])):
                c.attrib('transcript_attrib', t, rnd.choice(['_rna_edit', '_rna_edit', '_rna_edit', 'gencode_basic']), ens_edit(rnd, total + 1))


def ens_database(rnd, shape, prefix, names, build='37'):
    """one database: `names` are the aliases of the species"""
    c = EnsCore()
    c.meta('schema_version', '68')
    c.meta('schema_type', 'core', None)
    for n in names:
        c.meta(rnd.choice(['species.alias', 'species.alias', 'species.common_name']), n)
    if prefix:
        c.meta('species.stable_id_prefix', prefix)
    c.meta('species.classification', 'sapiens')
    c.t['analysis'].append((1, ENS_DATE, 'ensembl', 'db', '1', 'file', 'program', '1', 'pf', '', 'module', '1', 'source', 'feature'))
    c.t['analysis'].append((2, ENS_DATE, 'havana', None, None, None, None, None, None, None, None, None, None, None))
    c.t['analysis_description'].append((1, 'the genes', 'genes', 1, ''))
    for i in (1, 2, 3):
        status, kind = rnd.choice(['KNOWNXREF', 'KNOWN', 'XREF', 'PRED', 'ORTH', 'PSEUDO']), rnd.choice(['ARRAY', 'ALT_TRANS', 'ALT_GENE', 'MISC', 'LIT', 'PRIMARY_DB_SYNONYM', 'ENSEMBL', 'IGNORE'])
        if i == 3 and rnd.random() < 0.08:
            kind = 'bogus'
        c.t['external_db'].append((i, 'db%d' % i, '1', status, 5, 'DB %d' % i, kind, '', '', 'a database'))
    places = []
    if shape in ('seq', 'circ'):
        cs = c.cs('chromosome', 'GRCh37', 1, 'default_version,sequence_level')
        for k in range(1 if shape == 'circ' else 2):
            length = rnd.randrange(50, 120)
            region = c.region('MT' if shape == 'circ' else str(k + 1), cs, length)
            c.dna(rnd, region, length)
            if shape == 'circ':
                c.attrib('seq_region_attrib', region, 'circular_seq', '1')
            places.append({'region': region, 'length': length, 'exons': 7, 'transcripts': 5, 'wrap': shape == 'circ'})
        used = [cs]
    else:
        three = shape in ('scaf', 'path3')
        chrom = c.cs('chromosome', 'GRCh37', 1, 'default_version')
        scaf = c.cs('supercontig', None, 2, 'default_version') if three else None
        contig = c.cs('contig', None, 3, 'default_version,sequence_level')
        if shape == 'scaf':
            c.meta('assembly.mapping', 'chromosome:GRCh37|contig')
            c.meta('assembly.mapping', 'supercontig|contig')
        elif shape == 'path3':
            c.meta('assembly.mapping', 'chromosome:GRCh37|contig')
            c.meta('assembly.mapping', 'supercontig|contig')
            c.meta('assembly.mapping', 'chromosome:GRCh37|contig|supercontig')
        else:
            c.meta('assembly.mapping', rnd.choice(['chromosome:GRCh37|contig'] * 12 + ['chromosome:GRCh37#contig', 'contig|chromosome:GRCh37']))
            if rnd.random() < 0.08:
                c.meta('assembly.mapping', rnd.choice(['nonsense', 'clone|contig', 'chromosome|contig']))
        used = [chrom, contig] + ([scaf] if three else [])

        def pieces(anchor, length, first=1):
            out, at = [], first
            while at <= length:
                if rnd.random() < 0.18:
                    at += rnd.randrange(1, 6)
                    continue
                size = min(rnd.randrange(8, 36), length - at + 1)
                if size < 1:
                    break
                lead = rnd.choice([0, 0, rnd.randrange(1, 6)])
                piece = c.region('ctg%d' % c.new('ctg'), contig, lead + size + rnd.choice([0, 0, 4]))
                c.dna(rnd, piece, lead + size + 4)
                ori = rnd.choice([1, 1, -1])
                row = (anchor, piece, at, at + size - 1, lead + 1, lead + size, ori)
                c.t['assembly'].append(row)
                out.append((at, at + size - 1, piece, lead + 1, lead + size, ori))
                at += size
            return out
        for k in range(2):
            length = rnd.randrange(60, 130)
            region = c.region(str(k + 1), chrom, length)
            if rnd.random() < 0.3:
                c.attrib('seq_region_attrib', region, 'toplevel', '1')
            made = pieces(region, length)
            places.append({'region': region, 'length': length, 'exons': 6, 'transcripts': 4, 'pieces': made})
            if three:
                # supercontigs over the same contigs
                for n, (asm_start, asm_end, piece, cmp_start, cmp_end, ori) in enumerate(made[:3]):
                    lead = rnd.choice([0, 2, 5])
                    sr = c.region('sc%d_%d' % (k, n), scaf, lead + cmp_end - cmp_start + 1 + 3)
                    o = rnd.choice([1, -1])
                    c.t['assembly'].append((sr, piece, lead + 1, lead + cmp_end - cmp_start + 1, cmp_start, cmp_end, o))
                    places.append({'region': sr, 'length': lead + cmp_end - cmp_start + 4, 'exons': 1 if n else 3, 'transcripts': 1, 'pieces': [(lead + 1, lead + cmp_end - cmp_start + 1, piece, cmp_start, cmp_end, o)], 'low': 0.3})
        if shape == 'hap':
            ref = places[0]
            a = rnd.randrange(10, ref['length'] // 2)
            b = a + rnd.randrange(5, ref['length'] // 3)
            hap_len = a - 1 + rnd.randrange(4, 30) + (ref['length'] - b)
            hap = c.region('6_hap', chrom, hap_len)
            hb = hap_len - (ref['length'] - b)
            made = pieces(hap, hb, a)
            c.t['assembly_exception'].append((1, hap, a, hb, 'HAP', ref['region'], a, b, 1))
            places.append({'region': hap, 'length': hap_len, 'exons': 7, 'transcripts': 5, 'pieces': made, 'low': 0.2})
            y_len = rnd.randrange(50, 90)
            y = c.region('Y', chrom, y_len)
            p = rnd.randrange(10, 30)
            made = pieces(y, y_len, p + 1)
            c.t['assembly_exception'].append((2, y, 1, p, 'PAR', places[1]['region'], 1, p, 1))
            places.append({'region': y, 'length': y_len, 'exons': 6, 'transcripts': 4, 'pieces': made, 'low': 0.2})
        if shape == 'maps':
            c.t['mapping_set'].append((1, '68_' + build))
            external = {pl['region']: pl['region'] + 1000 for pl in places}
            for pl in places:
                pl['external'] = external
                c.t['seq_region_mapping'].append((1, pl['region'], external[pl['region']]))
        if shape == 'level':
            c.meta('exonbuild.level', '1')
        if shape == 'multiple':
            c.attrib('seq_region_attrib', places[0]['region'], 'MultAssem', '1')
    for place in places:
        if rnd.random() < 0.25:
            c.attrib('seq_region_attrib', place['region'], 'codon_table', rnd.choice(['1', '2', '11', '5', '', 'two', '0']))
        for _ in range(rnd.choice([0, 0, 0, 0, 1, 2])):
            c.attrib('seq_region_attrib', place['region'], '_rna_edit', ens_edit(rnd, place['length']))
    ens_genes(rnd, c, places, prefix)
    lengths = {}
    sr_cs = {row[0]: row[2] for row in c.t['seq_region']}
    back = {ext: inner for pl in places for inner, ext in pl.get('external', {}).items()}
    for row in c.t['exon']:
        cs = sr_cs[back.get(row[1], row[1])]
        lengths[cs] = max(lengths.get(cs, 1), abs(row[3] - row[2]) + 1)
    for cs in used:
        if cs in lengths or rnd.random() < 0.5:
            c.t['meta_coord'].append(('exon', cs, lengths.get(cs, 5) if rnd.random() > 0.06 else rnd.choice([0, 1, 4])))
    return c


def ens_species(rnd, c, species, prefix, offset):
    """a further species of a collection database: one coordinate system with its own regions"""
    c.meta('species.stable_id_prefix', prefix, species)
    cs = c.cs('chromosome', 'GRCh37', 1, 'default_version,sequence_level', species)
    places = []
    for k in range(2):
        length = rnd.randrange(50, 100)
        region = c.region('s%d_%d' % (species, k), cs, length)
        c.dna(rnd, region, length)
        places.append({'region': region, 'length': length, 'exons': 6, 'transcripts': 4})
    ens_genes(rnd, c, places, prefix, species)
    c.t['meta_coord'].append(('exon', cs, 25))


def ens_load(admin, name, c, drop=()):
    with admin.cursor() as cur:
        cur.execute('CREATE DATABASE `%s`' % name)
        cur.execute('USE `%s`' % name)
        for table, shape in ENS_TABLES.items():
            if table in drop:
                continue
            cur.execute('CREATE TABLE `%s` %s' % (table, shape))
            if c.t[table]:
                cur.executemany('INSERT INTO `%s` VALUES (%s)' % (table, ', '.join(['%s'] * len(c.t[table][0]))), c.t[table])


def ensembl_scenarios(admin):
    """the databases and, per scenario, what the rows may ask: (user, names of the species, identifiers by group, databases of a server cache file)"""
    rnd = random.Random(20261811)
    shapes = ['seq', 'chr', 'chr', 'circ', 'scaf', 'path3', 'hap', 'hap', 'maps', 'level', 'multiple', 'chr', 'groups', 'multi', 'genomes', 'broken', 'chr', 'hap', 'scaf', 'circ']
    out = []
    for k, shape in enumerate(shapes, 1):
        user = 'ens%02d' % k
        species = 'homo_s%02d' % k
        alias = 'human%d' % k
        dbs, idents, servers = [], {}, []
        if shape == 'multi':
            name = 'bact%02d_collection_core_68_1' % k
            c = ens_database(rnd, 'seq', 'BAC', [alias])
            c.meta('species.db_name', 'alpha_s%02d' % k)
            c.meta('species.db_name', 'beta_s%02d' % k, 2)
            c.meta('species.alias', 'beta%d' % k, 2)
            ens_species(rnd, c, 2, 'BBT', 1)
            ens_load(admin, name, c)
            dbs.append(name)
            idents = {'core': c.ids}
            names = ['alpha_s%02d' % k, 'beta_s%02d' % k, alias, 'beta%d' % k]
            servers = [('alpha_s%02d' % k, name, 'SpeciesIdentifier=1;', 'BAC'), ('beta_s%02d' % k, name, 'SpeciesIdentifier=2', 'BBT'), ('nobody', name, '', ''), ('bad', name, 'SpeciesIdentifier=x', '')]
        else:
            groups = ['core']
            if shape == 'groups':
                groups = ['core', 'vega', 'otherfeatures', 'cdna']
            prefix = 'ENS' if shape != 'genomes' else ''
            for group in groups:
                name = '%s_%s_68_37' % (species, group)
                if shape == 'genomes':
                    name = '%s_%s_15_68_37' % (species, group)
                p = {'core': prefix, 'vega': 'OTT', 'otherfeatures': prefix, 'cdna': prefix}[group]
                if group == 'vega':
                    c = ens_database(rnd, 'chr', 'OTTHUM', [alias])
                elif group == 'otherfeatures':
                    c = ens_database(rnd, 'seq', 'ENSEST', [alias])
                else:
                    c = ens_database(rnd, 'chr' if shape in ('groups', 'genomes', 'broken') else shape, prefix, [alias, 'name %d' % k])
                if group != 'core':
                    c.t['meta'] = [r for r in c.t['meta'] if r[2] != 'species.stable_id_prefix']
                    c.meta('species.stable_id_prefix', 'ENS')
                drop = ()
                if shape == 'broken':
                    drop = tuple(rnd.sample(['mapping_set', 'assembly_exception', 'analysis_description', 'xref', 'transcript_attrib', 'seq_region_attrib'], 2))
                ens_load(admin, name, c, drop)
                dbs.append(name)
                idents[group] = c.ids
                servers.append((species, name, '', p or 'ENS'))
            names = [species, alias, 'name %d' % k]
            # databases of another release and of a group that is none: not registered
            other = '%s_core_67_37' % species
            ens_load(admin, other, ens_database(rnd, 'seq', 'OLD', ['old%d' % k]))
            dbs.append(other)
        with admin.cursor() as cur:
            cur.execute("CREATE USER '%s'@'%%' IDENTIFIED BY ''" % user)
            for name in dbs:
                cur.execute("GRANT SELECT ON `%s`.* TO '%s'@'%%'" % (name.replace('_', '\\_'), user))
        out.append({'user': user, 'shape': shape, 'names': names, 'ids': idents, 'servers': servers, 'species': species if shape != 'multi' else 'alpha_s%02d' % k})
    return out


def ensembl_set():
    databases = Databases()
    scenarios = ensembl_scenarios(databases.admin)
    pending, connections = {}, {}

    def reply(user, base, statement):
        import pymysql
        if (user, base) not in connections:
            connections[(user, base)] = pymysql.connect(host='127.0.0.1', port=3306, user=user, database=base or None, conv={}, use_unicode=False, autocommit=True)
        databases.my[''] = connections[(user, base)]
        return databases.answer('mysql', '', statement)

    def after(extra, rc, out, err):
        replies = {}
        head = pending['head']
        for m in re.finditer(r"Could not establish an SQL connection for user '([^']*)' to host '[^']*' at port '[^']*' for database '([^']*)'", err):
            if 'could not parse port' not in err:
                replies[head + ('' if m.group(2) == '<null>' else m.group(2))] = None
        with databases.admin.cursor() as c:
            c.execute('SELECT thread_id, command_type, user_host, HEX(argument) FROM mysql.general_log')
            rows = c.fetchall()
        bases = {}
        for thread, command, who, argument in rows:
            if not who.startswith(('ens', '[ens')):
                continue
            text = bytes.fromhex(argument).decode('latin-1')
            if command == 'Connect':
                m = re.match(r'(\w+)@\S* on (\S*) using', text)
                if m:
                    bases[thread] = (m.group(1), m.group(2))
            elif command == 'Query' and thread in bases:
                user, base = bases[thread]
                replies['%s%s %s' % (head, base, text)] = reply(user, base, text)
        for server, statement in databases.log():
            if server == 'postgresql':                       # a PostgreSQL server knows no SHOW DATABASES
                replies['%s %s' % (head, statement.rstrip().decode('latin-1'))] = databases.answer(server, '', statement)
        extra['replies'] = replies

    def quoted(a):
        return attributes(a)

    # the first rows read every exon, transcript and translation of every database, so that each sequence (with its edits, gaps and assembly) is compared whatever the random queries reach
    sweep = [(s, name, kind) for s in scenarios for name in s['names'][:2 if len(s['names']) > 2 and s['names'][0].startswith('alpha') else 1] for kind in ('eid', 'tid', 'pid')]

    def everything(s, name, kind):
        url = 'mysql://%s@db.example.test:3306/' % s['user']
        pending['head'] = url[:url.rindex('/') + 1]
        name = name.replace(' ', '_')
        a = {'type': 'P' if kind == 'pid' else 'N', 'format': 'ensembl', 'method': 'ensembl', 'url': url, 'fields': 'id eid pid tid grp'}
        databases.mark()
        return ['-sequence', '%s-%s:*' % (name, kind), '-outseq', 'stdout'], {'.embossrc': 'DBNAME %s [\n%s\n]\n' % (name, quoted(a))}, {'prog': 'seqret', 'rc_home': True, 'after': after}

    def gen(rnd, i, d):
        if i < len(sweep):
            return everything(*sweep[i])
        s = rnd.choice(scenarios)
        user = s['user']
        r = rnd.random()
        scheme, host, port, login = 'mysql', 'db.example.test', ':3306', user
        if r < 0.012:
            login = 'ghost'
        elif r < 0.02:
            login = user + ':wrong'
        elif r < 0.028:
            host = 'nohost.example.test'
        elif r < 0.036:
            port = ''
        elif r < 0.044:
            port = ':3999'
        if r >= 0.044 and r < 0.056:
            scheme, port, login = 'postgresql', ':5432', 'emboss'
        url = '%s://%s@%s%s/' % (scheme, login, host, port)
        r = rnd.random()
        if r < 0.008:
            url = rnd.choice(['oracle://x@db.example.test/', 'db.example.test', ''])
        elif r < 0.014:
            url += rnd.choice(['mysql', 'nodb'])
        pending['head'] = url[:url.rindex('/') + 1] if '/' in url else url
        group = rnd.choice(sorted(s['ids'])) if rnd.random() < 0.4 else 'core' if 'core' in s['ids'] else sorted(s['ids'])[0]
        ids = s['ids'][group]
        kind = rnd.choice('EEETTTTPPPP')
        pool = ids[kind] or ids['E'] or ['ENSE00000000101']
        ident = rnd.choice(pool)
        field = rnd.choice([''] * 7 + ['id', 'eid' if kind == 'E' else 'tid' if kind == 'T' else 'pid'] * 3 + [rnd.choice(['eid', 'tid', 'pid'])])
        q = rnd.random()
        if q < 0.05:
            ident = ident.lower()
        elif q < 0.09:
            ident = rnd.choice(['ENS%s99999999999' % kind, 'nosuch', "x' or '1'='1", 'ENSE', '1'])
        elif q < 0.19:
            ident = rnd.choice([ident[:-1] + '*', ident[:-2] + '??', ident[:4] + '*', '*' + ident[-2:], ident[:-1] + '?'])
        method = 'ensembl' if rnd.random() < 0.93 else 'ensemblgenomes'
        fmt = 'ensembl' if rnd.random() < 0.985 else rnd.choice(['fasta', 'plain', ''])
        a = {'type': 'P' if kind == 'P' and rnd.random() < 0.6 else 'N', 'format': fmt, 'method': method, 'url': url or None, 'fields': 'id eid pid tid grp' if rnd.random() < 0.97 else None}
        name = rnd.choice(s['names'][:2] * 4 + s['names'])
        if rnd.random() < 0.02:
            name = rnd.choice(['old1', 'mouse', s['species'].upper()])
        name = name.replace(' ', '_')
        files = {}
        if s['servers'] and rnd.random() < 0.16:
            entry = rnd.choice(s['servers'])
            db = entry[0] if rnd.random() < 0.9 else name
            server = {'method': method if rnd.random() < 0.97 else 'direct', 'type': a['type'], 'url': url or None, 'cachefile': 'server.ens' if rnd.random() < 0.96 else None}
            if rnd.random() < 0.02:
                del server['url']
            files['.embossrc'] = 'SERVER ens [\n%s\n]\n' % quoted(server)
            body = '# server.ens 2026-01-01 10:00:00\n'
            for dbname, alias, special, p in s['servers']:
                local = {'type': a['type'], 'method': method, 'format': fmt or None, 'dbalias': alias if rnd.random() < 0.97 else None, 'fields': a['fields']}
                body += 'DBNAME %s [\n%s\n' % (dbname if dbname != entry[0] else db, quoted(local))
                if special:
                    body += '  special: "%s"\n' % special
                if p and rnd.random() < 0.85:
                    body += '  special: "SpeciesPrefix=%s"\n' % p
                body += ']\n'
            files['.embossdata/server.ens'] = body
            name = 'ens:' + db
        else:
            files['.embossrc'] = 'DBNAME %s [\n%s\n]\n' % (name, quoted(a))
        if field:
            usa = '%s-%s:%s' % (name, field, ident)
        else:
            usa = '%s:%s' % (name, ident)
        r = rnd.random()
        if r < 0.06:
            usa = '%s-grp:%s' % (name, rnd.choice(['core', 'vega', 'bogus', 'CDNA', 'otherfeatures', 'none', '']))
        elif r < 0.08:
            usa = rnd.choice([name, name + ':*', name + '-nosuch:' + ident, name + '-acc:' + ident, name + ':{%s|%s}' % (ident, rnd.choice(pool))])
        value = usa
        if rnd.random() < 0.07:
            files['list.txt'] = '%s\n%s:%s\n%s:%s\n' % (usa, name, rnd.choice(ids['T'] or pool), name, rnd.choice(ids['E'] or pool))
            value = '@list.txt'
        r = rnd.random()
        if r < 0.66:
            prog, args = 'seqret', ['-sequence', value, '-outseq', 'stdout']
            if rnd.random() < 0.12:
                args += ['-osformat', rnd.choice(['embl', 'gb', 'ncbi', 'gff', 'swiss'])]
        elif r < 0.8:
            prog, args = 'infoseq', ['-sequence', value, '-outfile', 'stdout', '-only'] + rnd.sample(['-name', '-accession', '-length', '-usa', '-database', '-description', '-pgc', '-type'], rnd.randint(2, 5))
        elif r < 0.84:
            prog, args = 'entret', ['-sequence', value, '-outfile', 'stdout']
        elif r < 0.9:
            prog, args = 'nthseq', ['-sequence', value, '-number', str(rnd.choice([1, 2, 3])), '-outseq', 'stdout']
        else:
            prog, args = 'union', ['-sequence', value, '-outseq', 'stdout']
        if rnd.random() < 0.09:
            args += rnd.choice([['-sbegin', '2'], ['-send', '5'], ['-sreverse'], ['-sbegin', '-7'], ['-sformat', 'raw'], ['-snucleotide'], ['-sprotein']])
        databases.mark()
        extra = {'prog': prog, 'rc_home': True, 'after': after}
        return args, files, extra
    return gen


# rows of further runs that each showed a difference between the installed program and an earlier state of the port: a set ends with them (the set run with this seed, the rows of these numbers)
# rows of other seeds (and of the set `gcgcut`) that are put behind those of a committed set: (the set, the seed, the numbers of the rows)
FURTHER = {'gcg': [('gcg', 501, [17, 396, 399, 765]), ('gcgcut', 20261812, [49, 75, 93, 130, 132, 186, 223, 246, 268, 271, 319, 378])],
           'embossgcg': [('embossgcg', 502, [176, 217, 375, 884])],
           'uri': [('uri', 504, [110, 538, 576, 947, 1167, 1194, 1216, 1318, 1358])],
           'das': [('das', 506, [255, 345, 855])],
           'featcopy': [('featcopy', 508, [866])]}


def append_further(kind, out):
    """the rows of FURTHER[kind] behind those of `out`: the same generator, run with the other seed up to the last row that is taken"""
    with gzip.open(out, 'rt', encoding='utf-8') as fh:
        rows = [json.loads(line) for line in fh]
    for other_kind, seed, numbers in FURTHER[kind]:
        with tempfile.TemporaryDirectory() as d:
            other = os.path.join(d, 'other.jsonl.gz')
            # a run of its own namespaces: the servers of this process still hold their ports
            env = {name: value for name, value in os.environ.items() if name != ISOLATED}
            subprocess.run([sys.executable, '-I', os.path.abspath(__file__), other_kind, other, str(max(numbers) + 1), str(seed)], check=True, stdout=subprocess.DEVNULL, env=env)
            with gzip.open(other, 'rt', encoding='utf-8') as fh:
                further = [json.loads(line) for line in fh]
        for row in (further[n] for n in numbers):
            row['id'] = len(rows)
            rows.append(row)
    with gzip.open(out, 'wt', encoding='utf-8', newline='\n', compresslevel=9) as fh:
        for row in rows:
            fh.write(json.dumps(row, ensure_ascii=True) + '\n')
    print(len(rows), 'rows with the further ones')


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    if sys.argv[1] in ('uri', 'mart', 'das', 'sql', 'feat', 'featcopy', 'ensembl'):
        isolate(['db.example.test', 'proxy.example.test'])
    kind = sys.argv.pop(1)
    signal.signal(signal.SIGTERM, lambda number, frame: sys.exit(128 + number))    # a time limit must not leave the SQL servers running
    L.enable_unbounded()
    if kind == 'gcg':
        L.main('seqret', local_set(False), 320, 20261801)
    elif kind == 'gcgcut':
        L.main('seqret', cut_set(), 300, 20261812)
    elif kind == 'embossgcg':
        L.main('seqret', local_set(True), 320, 20261802)
    elif kind == 'blast':
        L.main('seqret', blast_set(), 320, 20261803)
    elif kind == 'uri':
        L.main('seqret', uri_set(), 340, 20261804)
    elif kind == 'sql':
        L.main('seqret', sql_set(), 480, 20261807)
    elif kind == 'ensembl':
        L.main('seqret', ensembl_set(), 500, 20261811)
    elif kind == 'das':
        L.main('seqret', das_set(), 420, 20261806)
    elif kind == 'mart':
        L.main('seqret', mart_set(), 340, 20261805)
    elif kind == 'feat':
        L.main('featreport', feature_set(), 520, 20261808)
    elif kind == 'featcopy':
        global PROGRAM
        PROGRAM = 'featcopy'
        L.main('featcopy', without_auto(feature_set()), 340, 20261809)
    else:
        raise SystemExit('unknown set ' + kind)
    if kind in FURTHER and len(sys.argv) == 2:                # with its own number of rows and seed
        append_further(kind, sys.argv[1])


if __name__ == '__main__':
    main()
