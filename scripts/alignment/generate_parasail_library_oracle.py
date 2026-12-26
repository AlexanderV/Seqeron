#!/usr/bin/env python3
"""Records the oracle data of the R15-15 port of parasail (B09): the library functions by name (traceback, CIGAR, traceback text, banded, blocked, saturating widths, position-specific matrices, matrix files)
and the program parasail_aligner.

Oracles (installed, nothing is compiled or downloaded by this script):
  * the library: libparasail of the Python package parasail 1.3.4 (`pip install parasail==1.3.4`);
  * the program: /usr/bin/parasail_aligner of the Ubuntu package parasail 2.6.2+dfsg-1ubuntu2 (`apt-get install parasail`).

The diagonal sg / sw kernels of that Ubuntu build read their vector registers through `int16_t*` / `int32_t*` pointers (undefined behaviour under strict aliasing) and lose maxima; the few program cases that name such a
function are run with the library of the Python package preloaded, whose kernels agree with the scalar, scan and striped functions.

Only cases whose result parasail defines are recorded (no letters of a position-specific matrix beyond its rows, no uninitialised alias table of -A, no packed buffer of length 0).

  python3 scripts/alignment/generate_parasail_library_oracle.py          writes tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/parasail_{library,aligner}_oracle.jsonl.gz
"""
import base64
import collections
import ctypes as C
import gzip
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile

ENVIRONMENT = {'MALLOC_PERTURB_': '85', 'GLIBC_TUNABLES': 'glibc.malloc.tcache_count=0'}  # fresh heap blocks are 0xAA: cells parasail never writes are recognised
if __name__ == '__main__' and os.environ.get('MALLOC_PERTURB_') != '85':
    os.execve(sys.executable, [sys.executable] + sys.argv, dict(os.environ, **ENVIRONMENT))

import parasail  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir))
TARGET = os.path.join(ROOT, 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Alignment')
WHEEL = os.path.join(os.path.dirname(parasail.__file__), 'libparasail.so')
PROGRAM = '/usr/bin/parasail_aligner'
WORK = tempfile.mkdtemp(prefix='parasail-oracle-')
MEMORY = os.sysconf('SC_PHYS_PAGES') * os.sysconf('SC_PAGE_SIZE')
ENV = dict(os.environ, OMP_NUM_THREADS='1', LC_ALL='C')
PERTURB = ENVIRONMENT
TIME = re.compile(r'^( *(read and pack time|induced SA time|naive BWT time|clamp LCP time|ESA time|enumerate time|openmp prep time|profile init|profile creation|profile cleanup|alignment time|gcups): ).*$', re.M)
# the recorded names of the program cases are drawn from the functions of the library itself
NAMES = []

lib = C.CDLL(WHEEL)
libc = C.CDLL(None)
libc.fopen.restype = C.c_void_p
libc.fopen.argtypes = [C.c_char_p, C.c_char_p]
libc.fclose.argtypes = [C.c_void_p]
POISON = -1431655766
tally = collections.Counter()

class Cigar(C.Structure):
    _fields_ = [('seq', C.POINTER(C.c_uint32)), ('len', C.c_int), ('beg_query', C.c_int), ('beg_ref', C.c_int)]

class Traceback(C.Structure):
    _fields_ = [('query', C.c_char_p), ('comp', C.c_char_p), ('ref', C.c_char_p)]

def proto(name, res, args):
    f = getattr(lib, name)
    f.restype = res
    f.argtypes = args
    return f

VP = C.c_void_p
IP = C.POINTER(C.c_int)
for n in ['score', 'end_query', 'end_ref', 'matches', 'similar', 'length']:
    proto('parasail_result_get_' + n, C.c_int, [VP])
for n in ['is_saturated', 'is_stats', 'is_table', 'is_rowcol', 'is_trace', 'is_stats_table', 'is_stats_rowcol']:
    proto('parasail_result_is_' + n[3:] if False else 'parasail_result_' + n, C.c_int, [VP])
for n in ['score_table', 'matches_table', 'similar_table', 'length_table', 'score_row', 'score_col', 'matches_row', 'matches_col', 'similar_row', 'similar_col', 'length_row', 'length_col']:
    proto('parasail_result_get_' + n, IP, [VP])
proto('parasail_result_free', None, [VP])
proto('parasail_matrix_lookup', VP, [C.c_char_p])
proto('parasail_matrix_create', VP, [C.c_char_p, C.c_int, C.c_int])
proto('parasail_matrix_pssm_create', VP, [C.c_char_p, IP, C.c_int])
proto('parasail_matrix_from_file', VP, [C.c_char_p])
proto('parasail_result_get_cigar', C.POINTER(Cigar), [VP, C.c_char_p, C.c_int, C.c_char_p, C.c_int, VP])
proto('parasail_result_get_traceback', C.POINTER(Traceback), [VP, C.c_char_p, C.c_int, C.c_char_p, C.c_int, VP, C.c_char, C.c_char, C.c_char])
proto('parasail_traceback_generic_extra2', None, [C.c_char_p, C.c_int, C.c_char_p, C.c_int, C.c_char_p, C.c_char_p, VP, VP, C.c_char, C.c_char, C.c_char, C.c_int, C.c_int, C.c_int, C.c_int, VP, C.c_int, C.c_char_p])

mcache = {}
def matrix(spec):
    key = json.dumps(spec, sort_keys=True)
    if key not in mcache:
        if 'name' in spec:
            m = lib.parasail_matrix_lookup(spec['name'].encode())
        elif 'pssm' in spec:
            p = spec['pssm']
            arr = (C.c_int * len(p['values']))(*p['values'])
            m = lib.parasail_matrix_pssm_create(p['alphabet'].encode(), arr, p['length'])
        elif 'file' in spec:
            path = os.path.join(WORK, 'm.txt')
            open(path, 'w', newline='').write(spec['file'])
            m = lib.parasail_matrix_from_file(path.encode())
        else:
            m = lib.parasail_matrix_create(spec['alphabet'].encode(), spec['match'], spec['mismatch'])
        assert m, spec
        mcache[key] = m
    return mcache[key]

fcache = {}
def func(name):
    if name not in fcache:
        f = getattr(lib, 'parasail_' + name)
        f.restype = VP
        a = [C.c_char_p, C.c_int, C.c_char_p, C.c_int, C.c_int, C.c_int]
        if name.startswith('nw_banded'):
            a += [C.c_int, VP]
        elif name.startswith('sg_flags'):
            a += [VP] + [C.c_int] * 4
        else:
            a += [VP]
        f.argtypes = a
        fcache[name] = f
    return fcache[name]

def arr(p, n):
    return p[:n] if n else []

def lanes_of(name):
    w = int(name.rsplit('_', 1)[1])
    return (256 if 'avx2' in name else 128) // w

TEXT = os.path.join(WORK, 'text.txt')

def run_oracle(c):
    name = c['fn']
    s1, s2 = c['s1'].encode(), c['s2'].encode()
    m = matrix(c['matrix'])
    n1 = c['matrix']['pssm']['length'] if 'pssm' in c['matrix'] else len(s1)
    n2 = len(s2)
    args = [s1, len(s1), s2, len(s2), c['open'], c['gap']]
    if name.startswith('nw_banded'):
        args += [c['band'], m]
    elif name.startswith('sg_flags'):
        args += [m] + c['flags']
    else:
        args += [m]
    r = func(name)(*args)
    assert r, name
    o = {'score': lib.parasail_result_get_score(r), 'eq': lib.parasail_result_get_end_query(r), 'er': lib.parasail_result_get_end_ref(r),
         'sat': bool(lib.parasail_result_is_saturated(r))}
    stats = bool(lib.parasail_result_is_stats(r))
    if stats:
        o.update(m=lib.parasail_result_get_matches(r), s=lib.parasail_result_get_similar(r), l=lib.parasail_result_get_length(r))
    rows = n1
    if 'blocked' in name:
        L = lanes_of(name)
        rows = (n1 + L - 1) // L * L
    if lib.parasail_result_is_table(r) or lib.parasail_result_is_stats_table(r):
        o['table'] = arr(lib.parasail_result_get_score_table(r), rows * n2)
        if stats:
            for k, a in [('mt', 'matches'), ('st', 'similar'), ('lt', 'length')]:
                o[k] = arr(getattr(lib, 'parasail_result_get_%s_table' % a)(r), rows * n2)
    if (lib.parasail_result_is_rowcol(r) or lib.parasail_result_is_stats_rowcol(r)) and not name.startswith('nw_banded'):
        o['row'] = arr(lib.parasail_result_get_score_row(r), n2)
        o['col'] = arr(lib.parasail_result_get_score_col(r), rows)
        if stats:
            for k, a, n in [('mr', 'matches_row', n2), ('mc', 'matches_col', n1), ('sr', 'similar_row', n2), ('sc', 'similar_col', n1), ('lr', 'length_row', n2), ('lc', 'length_col', n1)]:
                o[k] = arr(getattr(lib, 'parasail_result_get_' + a)(r), n)
    if lib.parasail_result_is_trace(r) and not c.get('notrace'):
        cg = lib.parasail_result_get_cigar(r, s1, n1, s2, n2, m)
        if cg:
            x = cg.contents
            o['cigar'] = ''.join('%d%s' % (x.seq[i] >> 4, 'MIDNSHP=XB'[x.seq[i] & 15]) for i in range(x.len))
            o['bq'], o['br'] = x.beg_query, x.beg_ref
        else:
            o['cigar'] = None
        if o['eq'] < 0 or o['er'] < 0:
            lib.parasail_result_free(r)
            return o
        tb = lib.parasail_result_get_traceback(r, s1, n1, s2, n2, m, b'|', b':', b'.')
        o['tb'] = [tb.contents.query.decode(), tb.contents.comp.decode(), tb.contents.ref.decode()] if tb else None
        if 'text' in c:
            t = c['text']
            fp = libc.fopen(TEXT.encode(), b'w')
            lib.parasail_traceback_generic_extra2(s1, n1, s2, n2, t[0].encode(), t[1].encode(), m, r, b'|', b':', b'.', t[2], t[3], t[4], t[5], fp, 0, None)
            libc.fclose(fp)
            o['text'] = open(TEXT).read()
    lib.parasail_result_free(r)
    return o


BASES = ['nw', 'sw', 'sg', 'sg_qb', 'sg_qe', 'sg_db', 'sg_de', 'sg_qx', 'sg_dx', 'sg_qb_db', 'sg_qb_de', 'sg_qe_db', 'sg_qe_de', 'sg_flags']
ISAS = ['sse2_128', 'sse41_128', 'avx2_256']

def rand_seq(rng, alpha, n):
    return ''.join(rng.choice(alpha) for _ in range(n))

def rand_pair(rng, alpha, maxlen):
    n = rng.choice([rng.randint(1, 8), rng.randint(1, 40), rng.randint(1, maxlen)])
    a = rand_seq(rng, alpha, n)
    if rng.random() < 0.6:
        b = list(a)
        for _ in range(rng.randint(0, max(1, n // 3))):
            op = rng.random()
            i = rng.randrange(len(b) + 1)
            if op < 0.4 and i < len(b):
                b[i] = rng.choice(alpha)
            elif op < 0.7:
                b[i:i] = list(rand_seq(rng, alpha, rng.randint(1, 6)))
            elif len(b) > 1:
                del b[i:i + rng.randint(1, 6)]
        if rng.random() < 0.3:
            b = list(rand_seq(rng, alpha, rng.randint(0, 20))) + b + list(rand_seq(rng, alpha, rng.randint(0, 20)))
        b = ''.join(b) or rng.choice(alpha)
    else:
        b = rand_seq(rng, alpha, rng.choice([rng.randint(1, 8), rng.randint(1, maxlen)]))
    return a, b

def rand_matrix(rng):
    k = rng.random()
    if k < 0.3:
        return {'name': 'blosum62'}, 'ARNDCQEGHILKMFPSTWYVBZX*'
    if k < 0.4:
        return {'name': rng.choice(['dnafull', 'nuc44', 'pam250', 'blosum50', 'pam30', 'blosum90'])}, 'ACGT'
    if k < 0.85:
        return {'alphabet': 'ACGT', 'match': rng.choice([1, 2, 5, 10, 40]), 'mismatch': -rng.choice([0, 1, 3, 4, 20])}, 'ACGTN' if rng.random() < 0.2 else 'ACGT'
    return {'alphabet': 'AB', 'match': rng.choice([1, 100, 127]), 'mismatch': -rng.choice([1, 100])}, 'AB'

def rand_penalties(rng):
    r = rng.random()
    if r < 0.6:
        o = rng.randint(1, 14)
        return o, rng.randint(0, o)
    if r < 0.75:
        o = rng.randint(0, 4)
        return o, o
    if r < 0.85:
        return rng.randint(0, 5), rng.randint(0, 9)
    return rng.choice([20, 50, 100, 127, 200]), rng.choice([1, 2, 10, 100])

def case(rng, fn, maxlen=80, pssm_share=0.08, text=False):
    mspec, alpha = rand_matrix(rng)
    a, b = rand_pair(rng, alpha, maxlen)
    o, g = rand_penalties(rng)
    c = {'fn': fn, 's1': a, 's2': b, 'open': o, 'gap': g, 'matrix': mspec}
    if rng.random() < pssm_share and 'blocked' not in fn:
        al = 'ACGT'
        a, b = rand_pair(rng, al, maxlen)
        c.update(s1=a, s2=b, matrix={'pssm': {'alphabet': al, 'values': [rng.randint(-8, 9) for _ in range(4 * len(a))], 'length': len(a)}})
    if fn.startswith('sg_flags'):
        c['flags'] = [rng.randint(0, 1) for _ in range(4)]
    if fn.startswith('nw_banded'):
        c['band'] = rng.randint(1, max(len(c['s1']), len(c['s2'])) + 3)
    if text:
        c['text'] = [rng.choice(['Query:', 'q', 'a_rather_long_query_name_x']), rng.choice(['Target:', 't']), rng.choice([1, 7, 50, 60]), rng.choice([0, 5, 14]), rng.randint(0, 1), rng.choice([1, 7, 10])]
    return c

# ---------------- the program
def ref(case):
    d = tempfile.mkdtemp(dir=WORK)
    try:
        for n, c in case['files'].items():
            open(os.path.join(d, n), 'wb').write(c)
        sp = None
        kw = {}
        if case['stdin'] is None:
            kw['preexec_fn'] = lambda: os.close(0)
        else:
            sp = tempfile.TemporaryFile(); sp.write(case['stdin']); sp.seek(0)
            kw['stdin'] = sp
        # the diagonal sg / sw kernels of the Ubuntu 2.6.2 binary read their vectors through int16_t* and lose the maxima: compare those with the kernels of the 1.3.4 wheel
        preload = any(re.search(r'(^|-a)(parasail_)?s[gw]\w*_diag', a) for a in case['args'])
        p = subprocess.run([PROGRAM] + case['args'], cwd=d, env=dict(ENV, **PERTURB, **({'LD_PRELOAD': WHEEL} if preload else {})), capture_output=True, timeout=60, **kw)
        files = {}
        for n in os.listdir(d):
            data = open(os.path.join(d, n), 'rb').read()
            if n not in case['files'] or data != case['files'][n]:
                files[n] = data.decode('utf-8', 'replace')
        err = p.stderr.decode('utf-8', 'replace').replace(PROGRAM, 'parasail_aligner')
        if preload:
            p.stdout = p.stdout.replace(b'parasail version: 2.6.1', b'parasail version: 2.6.2')
        return {'exit': p.returncode, 'stdout': p.stdout.decode('utf-8', 'replace'), 'stderr': err, 'files': files}
    finally:
        shutil.rmtree(d)

# ---------------- generators
DNA, PROT = 'ACGT', 'ARNDCQEGHILKMFPSTWYV'

def seqset(rng, alpha, n, maxlen, empties=False, weird=False):
    seqs = []
    for _ in range(n):
        if seqs and rng.random() < 0.6:
            s = list(rng.choice(seqs))
            for _ in range(rng.randint(0, max(1, len(s) // 6))):
                k = rng.randrange(len(s) + 1); r = rng.random()
                if r < 0.4 and s: s[min(k, len(s)-1)] = rng.choice(alpha)
                elif r < 0.7: s.insert(k, rng.choice(alpha))
                elif len(s) > 1: del s[min(k, len(s)-1)]
            s = ''.join(s)
        else:
            s = ''.join(rng.choice(alpha) for _ in range(rng.randint(1, maxlen)))
        if empties and rng.random() < 0.06: s = ''
        if weird and s and rng.random() < 0.1: s = s[:len(s)//2] + rng.choice(['-', '*', 'n', 'x', '.', '1', 'U', 'B', ' x', '?', '"', '!', '#']) + s[len(s)//2:]
        seqs.append(s)
    return seqs

def fasta(rng, seqs, prefix, weird=False):
    out = []
    case = rng.choice(['upper', 'upper', 'lower', 'mixed'])
    for i, s in enumerate(seqs):
        if case == 'lower': s = s.lower()
        elif case == 'mixed': s = ''.join(c.lower() if rng.random() < 0.3 else c for c in s)
        name = prefix + str(i)
        if weird and rng.random() < 0.05: name = ''
        if rng.random() < 0.3: name += rng.choice([' desc text', '\tc', ' x=1'])
        eol = '\r\n' if rng.random() < 0.05 else '\n'
        if rng.random() < 0.1:
            q = ''.join(chr(rng.randint(33, 74)) for _ in s)
            if weird and rng.random() < 0.1: q = q[:-1]
            out.append('@' + name + eol + s + eol + '+' + eol + q + eol)
        else:
            w = rng.choice([7, 60, 1000])
            out.append('>' + name + eol + ''.join(s[k:k+w] + eol for k in range(0, len(s), w)) + ('' if s else eol))
    text = ''.join(out)
    if weird and rng.random() < 0.05: text = 'junk line\n' + text
    if rng.random() < 0.05: text = text.rstrip('\r\n')
    return text.encode()

def names_of(rng, kind):
    while True:
        n = rng.choice(NAMES)
        if ('neon' in n or 'altivec' in n) and rng.random() < 0.98: continue
        if kind == 'trace' and '_trace' not in n: continue
        if kind == 'stats' and '_stats' not in n: continue
        if kind == 'table' and '_table' not in n: continue
        if kind == 'plain' and ('_trace' in n or '_stats' in n): continue
        if rng.random() < 0.5: n = n[len('parasail_'):]
        return n

def matrix_file(rng, alpha):
    letters = alpha + '*'
    if rng.random() < 0.6:
        rows = ['   ' + ' '.join(letters)]
        for i, a in enumerate(letters):
            rows.append(a + ' ' + ' '.join(str(rng.randint(2, 9) if i == j else rng.randint(-6, 1)) for j in range(len(letters))))
        return ('# m\n' + '\n'.join(rows) + '\n').encode(), 0
    length = rng.randint(1, 30)
    rows = ['   ' + ' '.join(letters)]
    for i in range(length):
        rows.append(rng.choice(alpha) + ' ' + ' '.join(str(rng.randint(-5, 6)) for _ in letters))
    return ('\n'.join(rows) + '\n').encode(), length

def random_case(rng, weird=False):
    kind = rng.choice(['trace', 'trace', 'stats', 'stats', 'table', 'plain', 'plain', 'any'])
    name = names_of(rng, kind)
    alpha = rng.choice([DNA, DNA, PROT])
    args = []
    files = {}
    stdin = None
    empties = weird and rng.random() < 0.2
    db = seqset(rng, alpha, rng.randint(1 if not weird else 0, 6), rng.choice([8, 30, 90]), empties, weird)
    files['d.fa'] = fasta(rng, db, 's', weird)
    has_q = rng.random() < 0.4
    mode = rng.random()
    if mode < 0.05:
        stdin = files.pop('d.fa')
    else:
        args += ['-f', 'd.fa']
    if has_q:
        q = seqset(rng, alpha, rng.randint(1 if not weird else 0, 3), rng.choice([8, 30]), empties, weird)
        files['q.fa'] = fasta(rng, q + db[:rng.randint(0, 1)], 'q', weird)
        if 0.05 <= mode < 0.1 and 'd.fa' in files:
            stdin = files.pop('q.fa')
        else:
            args += ['-q', 'q.fa']
    args += ['-a', name]
    if 'trace' in name:
        r = rng.random()
        if r < 0.97 or not weird:
            args += ['-O', rng.choice(['SAM', 'SAMH', 'EMBOSS', 'SSW'])]
    elif weird and rng.random() < 0.05:
        args += ['-O', rng.choice(['SAM', 'xxSSWx', 'BAD', ''])]
    if rng.random() < (0.5 if 'blocked' not in name else 0.5): args += ['-x']
    if rng.random() < 0.5: args += ['-c', str(rng.choice([1, 2, 3, 5, 7, 12]))]
    if alpha == DNA and rng.random() < 0.3: args += ['-d']
    if rng.random() < 0.2: args += ['-M', str(rng.randint(0, 5))]
    if rng.random() < 0.2: args += ['-X', str(rng.randint(0, 5))]
    if rng.random() < 0.3: args += ['-o', str(rng.choice([0, 1, 5, 11, 20, 100]))]
    if rng.random() < 0.3: args += ['-e', str(rng.choice([0, 1, 2, 10]))]
    r = rng.random()
    if r < 0.1:
        args += ['-m', rng.choice(['blosum45', 'pam250', 'dnafull', 'nuc44', 'blosum100', 'pam10'])]
    elif r < 0.18:
        files['m.txt'], plen = matrix_file(rng, alpha)
        args += ['-m', 'm.txt']
    if 'stats' in name and rng.random() < 0.3:
        args += [rng.choice(['-E', '-E', '-G'])]
        if rng.random() < 0.7:
            args += ['-l', str(rng.choice([0, 20, 50, 80, 100])), '-s', str(rng.choice([0, 20, 40, 100])), '-i', str(rng.choice([0, 10, 30, 100]))]
    if rng.random() < 0.3: args += ['-g', rng.choice(['o.txt', 'out.csv'])]
    if rng.random() < 0.15: args += ['-v']
    if rng.random() < 0.1: args += ['-V']
    if rng.random() < 0.1: args += ['-C']
    if rng.random() < 0.05: args += ['-p']
    if rng.random() < 0.1: args += ['-b', str(rng.choice([0, 1, 2, 3, 100]))]
    if rng.random() < 0.05 or (weird and rng.random() < 0.1): args += ['-r', rng.choice(['1 gb', '500mb', '3000b', '2000', '1000 bytes', '100 b', '500b', '10kb', 'x', '5 q', '', '-1b'] if weird else ['1 gb', '500mb', '2GB', '1e9'])]
    if weird and rng.random() < 0.05: args += rng.choice([['-t', '0'], ['-t', '1'], ['-z'], ['-k', '0'], ['-k', '5'], ['-h'], ['-c', '0'], ['-e', '-1'], ['-o', 'x'], ['-b', '-2'], ['-l', '101'], ['--'], ['extra'], ['-?'], ['--long'], ['-b'], ['-m'], ['-r'], ['-:']])
    if rng.random() < 0.3:
        groups = []
        i = 0
        while i < len(args):
            if args[i].startswith('-') and len(args[i]) == 2 and args[i][1] in 'aAbcefgiklmMoOqrstX' and i + 1 < len(args):
                groups.append([args[i], args[i+1]] if rng.random() < 0.5 else [args[i] + args[i+1]] if args[i+1] else [args[i], args[i+1]]); i += 2
            else:
                groups.append([args[i]]); i += 1
        rng.shuffle(groups)
        args = [a for g in groups for a in g]
    return {'args': args, 'files': files, 'stdin': stdin}



def function_names():
    """The names parasail_lookup_function knows (those of parasail_aligner -a)."""
    class Info(C.Structure):
        _fields_ = [('pointer', C.c_void_p), ('name', C.c_char_p)]
    names = []
    for base in BASES[:-1]:
        for stats in ['', '_stats']:
            for kind in ['', '_table', '_rowcol', '_trace']:
                for family in ['', '_scan', '_striped', '_diag', '_scan_profile', '_striped_profile']:
                    for isa in ['', '_sse2_128', '_sse41_128', '_avx2_256']:
                        for width in ['', '_8', '_16', '_32', '_64', '_sat']:
                            name = 'parasail_%s%s%s%s%s%s' % (base, stats, kind, family, isa, width)
                            if not (stats and kind == '_trace') and hasattr(lib, name):
                                names.append(name)
    return sorted(names)


def library_cases(rng):
    cases = []
    kinds = ['', '_table', '_rowcol', '_trace', '_stats', '_stats_table', '_stats_rowcol']
    for base in BASES:
        for kind in kinds:
            for family in ['', '_scan']:
                for _ in range(2):
                    cases.append(case(rng, base + kind + family, maxlen=30, text=kind == '_trace'))
            for family in ['striped', 'scan', 'diag']:
                widths = ['8', '16', '32', '64', 'sat']
                rng.shuffle(widths)
                for isa, w in zip(ISAS + ISAS, widths):
                    if not (base == 'sg_flags' and w == 'sat'):
                        cases.append(case(rng, '%s%s_%s_%s_%s' % (base, kind, family, isa, w), maxlen=rng.choice([20, 40, 90]), text=kind == '_trace' and rng.random() < 0.2))
    for kind in ['', '_table', '_rowcol']:
        for _ in range(60):
            cases.append(case(rng, 'nw_banded' + kind, maxlen=30))
        for w in ['16', '32']:
            for _ in range(20):
                cases.append(case(rng, 'sw%s_blocked_sse41_128_%s' % (kind, w), maxlen=30, pssm_share=0))
    return cases


def record_library():
    rng = random.Random(20261515)
    records = []
    for c in library_cases(rng):
        e = run_oracle(c)
        if e['sat']:
            for k, v in e.items():
                if isinstance(v, list):
                    e[k] = [0 if x == POISON else x for x in v]
        if e.get('text') == '':
            e['text'] = None
        records.append({'case': c, 'expected': e})
    # matrices: every built-in and a set of matrix files (with the refusals of the reader)
    for name in BUILTINS:
        records.append({'matrix': {'name': name}, 'expected': matrix_of(lib.parasail_matrix_lookup(name.encode()))})
    for k in range(60):
        alpha = rng.choice(['ACGT', 'ARNDCQEGHILKMFPSTWYV', 'AB'])
        data, _ = matrix_file(rng, alpha)
        text = data.decode()
        if k % 3 == 1:
            text = text.replace('\n', '\r\n')
        if k % 7 == 3:
            text = text.replace(' ', '\t')
        path = os.path.join(WORK, 'matrix.txt')
        open(path, 'w', newline='').write(text)
        pointer = lib.parasail_matrix_from_file(path.encode())
        records.append({'matrix': {'file': text}, 'expected': matrix_of(pointer) if pointer else None})
    for text in ['A C\nA 1\nC 1 1\n', 'A C\nA 1 x\nC 1 1\n', 'A C\nA 1 2 3\nC 1 1\n']:
        path = os.path.join(WORK, 'matrix.txt')
        open(path, 'w', newline='').write(text)
        pointer = lib.parasail_matrix_from_file(path.encode())
        records.append({'matrix': {'file': text}, 'expected': matrix_of(pointer) if pointer else None})
    return records


class Matrix(C.Structure):
    _fields_ = [('name', C.c_char_p), ('matrix', C.POINTER(C.c_int)), ('mapper', C.POINTER(C.c_int)), ('size', C.c_int), ('max', C.c_int), ('min', C.c_int), ('user_matrix', C.POINTER(C.c_int)),
                ('type', C.c_int), ('length', C.c_int), ('alphabet', C.c_char_p), ('query', C.c_char_p)]


def matrix_of(pointer):
    m = C.cast(pointer, C.POINTER(Matrix)).contents
    return {'size': m.size, 'length': m.length, 'type': m.type, 'min': m.min, 'max': m.max, 'values': m.matrix[:m.length * m.size]}


def keep(c, e):
    """Is the run of the program one whose output parasail defines?"""
    if e['exit'] < 0 or 'no sentinal(' in e['stderr']:
        return False
    matrix = c['files'].get('m.txt')
    if matrix is not None:
        rows = [l.split() for l in matrix.decode().splitlines() if l and not l.startswith('#')]
        if rows and rows[0] != [r[0] for r in rows[1:] if r]:  # position-specific
            if any('_trace' in a or '_stats' in a or '_table' in a or 'blocked' in a for a in c['args']) or not any('-a' in a or a.startswith('parasail') for a in c['args']):
                return False
        if any('blocked' in a for a in c['args']) and rows and len(rows[0]) > 24:
            return False
    return not any('blocked' in a for a in c['args']) or not any('blosum' in a or 'pam' in a for a in c['args'])


def record_program():
    records = []
    for seed, count, weird in [(1515, 420, False), (1516, 260, True)]:
        rng = random.Random(seed)
        for _ in range(count):
            c = random_case(rng, weird)
            e = ref(c)
            e['stdout'] = TIME.sub(r'\1T', e['stdout'])
            e['files'] = {n: TIME.sub(r'\1T', v) for n, v in e['files'].items()}
            e['files'] = {n: (v.replace('-1431655766', '   0') if n.startswith('parasail_') and n.endswith('.txt') else v) for n, v in e['files'].items()}
            if not keep(c, e):
                tally['dropped'] += 1
                continue
            records.append({'args': c['args'], 'files': {n: base64.b64encode(v).decode() for n, v in c['files'].items()},
                            'stdin': None if c['stdin'] is None else base64.b64encode(c['stdin']).decode(), 'expected': e})
    return [{'memory': MEMORY, 'processors': 1}] + records


def write(name, records):
    path = os.path.join(TARGET, name)
    with open(path, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as f:
        for r in records:
            f.write((json.dumps(r, separators=(',', ':')) + '\n').encode())
    print(name, len(records), 'records', os.path.getsize(path), 'bytes')


BUILTINS = ['blosum%d' % n for n in (30, 35, 40, 45, 50, 55, 60, 62, 65, 70, 75, 80, 85, 90, 100)] + ['pam%d' % n for n in range(10, 501, 10)] + ['dnafull', 'nuc44']

if __name__ == '__main__':
    NAMES.extend(function_names())
    write('parasail_library_oracle.jsonl.gz', record_library())
    write('parasail_aligner_oracle.jsonl.gz', record_program())
    print(dict(tally))
    shutil.rmtree(WORK)
