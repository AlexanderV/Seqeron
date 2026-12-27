#!/usr/bin/env python3
"""Oracle of the ports of WP117 of batch B09 (the refusals of the port of `mafft` that the script reaches): every case is one run of the installed script `mafft` (Debian 7.505-1).

Where the script calls a program that no package has (mxscarnamod, dafs, mafft_lara, foldalign210, contrafold, dash_client) the run gets a private MAFFT_BINARIES directory: symbolic links
to the installed programs plus small stand-ins of our own, whose answers are a function of their input and are recorded in the case, so that the tests replay exactly the same answers.

Groups:
  xinsi      --scarnapair / --dafspair / --larapair / --slarapair / --foldalignlocalpair / --foldalignglobalpair / --foldalignpair, with --mccaskill / --contrafold / --dafs and the usual options
  wrapper    --dafs and --mccaskill --thread n (the two wrappers of mafft-homologs), --rnaalifold
  merge      --merge with sequence numbers behind the end of tab01
  dash       --dash with --addfragments / --addfull / --addlong (the exchanges of the recorded DASH service of mafft_dash_oracle.jsonl.gz)
  add        --add* --keeplength / --mapout with --retree 0, --blastpair (no blast in the installation) with model options, --weighti 0
  wizard     `mafft` without arguments on a pseudo terminal (the awk program of the script)
  man        `mafft --man`
  atoi       --jtt / --tm / --bl / --kappa / --sparsepickup with numbers beyond int
  lefttree   --treein files that name an absorbed sequence again (the root lacks a sequence; a node taken twice)
  equals     --sp --add with '=' in the rows (the reader drops it: rows shorter than the first one, mtx[-1], the program killed in the local alignment)
  treefile   --treein files with a long first line, the word nodepair, and "test" / "auto" lines whose number of picked sequences stays inside its block
  zeronode   --treein files whose nodes name the sequence 0 (hist[-1])
  emptyseq   --memsavetree with a pair library and empty sequences
  scores     --scoreout with --maxiterate on three or more sequences and after the pairwise stage
  pickup     --sparsepickup, also with empty sequences and other trees, and --sp --add with '='
  anchors    --anchors files with lines of fewer than seven numbers (the first line, or lines that name fewer than two sequences)
  mergefar   --merge with sequence numbers far behind the end of tab01 (what glibc's heap holds there)
  codon      --6merpair --addfragments --codonpos --codonscore with score files that leave variables of sscanf unset (no line of two words: the amino acid holds what the stack of the program holds)
  mpi        --mpi with the options that would run $prefix/mpiscript (--large / --memsavetree with --localpair / --globalpair; the package has no mpiscript) and with those that do not
  blast      --blastpair with BLAST supplied (dndblast): blastall / formatdb of the package ncbi-blast+-legacy behind two stand-ins (BLAST+ writes its XML with another indentation than the NCBI C toolkit, whose layout
             dndblast reads; formatdb runs makeblastdb as the wrapper of the package does, with the default "-p T" and the input type named) and fasta34 = the command of the environment variable SEQERON_FASTA34 (else fasta34 on PATH; the group is left out without
             one; with SEQERON_BLAST_REAL the programs of the NCBI C toolkit are used and only recorded: handoff/WP117-blastpair). Every call of blastall and formatdb is recorded, the tests replay them; the standard error is kept without the two debugging lines per column that dndblast prints, plus the SHA-256 of all of it

Every run of the groups from "equals" on is made twice; a run whose two outputs differ is left out.

Usage: python3 scripts/alignment/generate_mafft_wp117_oracle.py [out.jsonl.gz]     (Linux, mafft 7.505-1, util-linux more, mawk)
"""
import fcntl, gzip, hashlib, json, os, pty, random, re, select, shutil, subprocess, sys, tempfile, termios, time
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mafft_command_oracle_lib import family, mut, P, N  # noqa: E402

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
DATA = os.path.join(ROOT, 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Alignment')
LIBEXEC = '/usr/lib/mafft/lib/mafft'
THREADS = int(os.environ.get('MC_THREADS', '4'))

# ---------------------------------------------------------------------------------------------- stand-ins of the external programs
FAKE_COMMON = r'''
import hashlib, json, os, random, sys

def rng_of(*parts):
    return random.Random(hashlib.sha256('\0'.join(parts).encode()).hexdigest())

def read_fasta(path):
    seqs = []
    for line in open(path).read().split('\n'):
        if line.startswith('>'):
            seqs.append('')
        elif seqs:
            seqs[-1] += line
    return seqs

def gapped(rng, a, b):
    x, y, i, j = [], [], 0, 0
    if rng.random() < 0.3 and len(a) > 3:
        k = rng.randint(1, 3); x += a[:k]; y += '-' * k; i = k
    while i < len(a) and j < len(b):
        r = rng.random()
        if r < 0.86: x.append(a[i]); y.append(b[j]); i += 1; j += 1
        elif r < 0.93: x.append(a[i]); y.append('-'); i += 1
        else: x.append('-'); y.append(b[j]); j += 1
    while i < len(a): x.append(a[i]); y.append('-'); i += 1
    while j < len(b): x.append('-'); y.append(b[j]); j += 1
    return ''.join(x), ''.join(y)

def wrap(s, w):
    return ''.join(s[i:i + w] + '\n' for i in range(0, len(s), w)) if s else '\n'

def log(entry):
    open(os.environ['CF_LOG'], 'a').write(json.dumps(entry) + '\n')

def probabilities(rng, length, sure):
    lines = ['>in']
    if length >= 6:
        for _ in range(rng.randint(3, max(4, length // 3))):
            i = rng.randint(0, length - 4)
            if i + 3 <= length - 1:
                p = rng.uniform(0.3, 0.99) if rng.random() < sure else rng.uniform(0.001, 0.2)
                lines.append('%d %d %s' % (i, rng.randint(i + 3, length - 1), '%.17g' % p))
    return lines
'''

FAKE_HEAD = '''#!/usr/bin/python3 -I
import os, sys
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from fakecommon import *
a = sys.argv
'''

FAKES = {
    'mxscarnamod': r'''
if a[1] == '-readbpp':
    bpp = open('_bpp').read(); text = open(a[2]).read(); s = read_fasta(a[2])
    rng = rng_of('s', bpp, text); r = rng.random()
    if r < 0.01:
        log(['sa', bpp, text, None]); sys.exit(1)
    x, y = gapped(rng, s[0], s[1])
    if r < 0.02: x, y = '', ''
    w = rng.choice([60, 17, 1000])
    out = '>a\n' + wrap(x, w) + '>b\n' + wrap(y, w)
    sys.stdout.write(out); log(['sa', bpp, text, out]); sys.exit(0)
seq = ''.join(l.strip() for l in open(a[3]).read().split('\n')[1:])
rng = rng_of(seq)
lines = probabilities(rng, len(seq), 0.7)
if len(seq) >= 6:
    lines.append('0 0 %.17g' % rng.uniform(0.1, 0.9))
out = '\n'.join(lines) + '\n'
sys.stdout.write(out); log(['mx', seq, out])
''',
    'dafs': r'''
if a[1] == '--mafft-in':
    bpp = open(a[2]).read(); text = open(a[3]).read(); s = read_fasta(a[3])
    rng = rng_of('G', bpp, text)
    if rng.random() < 0.01:
        log(['da', bpp, text, None]); sys.exit(1)
    x, y = gapped(rng, s[0], s[1])
    w = rng.choice([60, 17, 1000])
    out = 'dafs header\nscore 1\n\nstructure\n>a\n' + wrap(x, w) + '>b\n' + wrap(y, w)
    sys.stdout.write(out); log(['da', bpp, text, out]); sys.exit(0)
assert a[1] == '--mafft-out'
seq = ''.join(l.strip() for l in open(a[3]).read().split('\n')[1:])
rng = rng_of('dafsout', seq)
if rng.random() < 0.01:
    log(['dp', seq, None]); sys.exit(1)
out = '\n'.join(probabilities(rng, len(seq), 1.0)) + '\n'
open(a[2], 'w').write(out); log(['dp', seq, out])
''',
    'mafft_lara': r'''
assert a[1] == '-i' and a[3] == '-w' and a[5] == '-o'
slara = a[7:] == ['-s']
text = open(a[2]).read(); params = open(a[6]).read(); s = read_fasta(a[2])
rng = rng_of('B', text, params, str(slara)); r = rng.random()
if r < 0.01:
    log(['la', text, params, slara, None, 1]); sys.exit(1)
if r < 0.02:
    log(['la', text, params, slara, None, 0]); sys.exit(0)
out = []
bad = 0.02 <= r < 0.04
for i in range(len(s)):
    for j in range(i + 1, len(s)):
        x, y = gapped(rng, s[i], s[j])
        if rng.random() < 0.2: x = x.upper().replace('U', 'T')
        if bad and rng.random() < 0.3: x = x + 'a'
        out.append('pair %d %d\n%s\n%s\n' % (i + 1, j + 1, x, y))
out = ''.join(out)
open(a[4], 'w').write(out); log(['la', text, params, slara, out, 0])
''',
    'foldalign210': r'''
opts = a[1:-1]; text = open(a[-1]).read(); s = read_fasta(a[-1])
rng = rng_of('H', text, ' '.join(opts)); r = rng.random()
if r < 0.01:
    log(['fo', opts, text, None]); sys.exit(1)
out = []
for i in range(len(s)):
    for j in range(i + 1, len(s)):
        out.append('; FOLDALIGN 2.1\n; ALIGNING            %d against %d\n; score %d\n; --------\n' % (i + 1, j + 1, rng.randint(0, 99)))
        if rng.random() < float(os.environ.get('NOAL', '0.15')):
            out.append('; ********\n; --------\n; ********\n')
            continue
        cut = lambda q: (rng.randint(0, len(q) // 3), len(q) - rng.randint(0, len(q) // 3))
        b1, e1 = cut(s[i]); b2, e2 = cut(s[j])
        x, y = gapped(rng, s[i][b1:e1], s[j][b2:e2])
        for k, (row, start) in enumerate(((x, b1), (y, b2))):
            pos = start
            for col, ch in enumerate(row):
                if ch == '-':
                    out.append('N - . %d 0 0\n' % (col + 1))
                else:
                    pos += 1
                    out.append('N %s %d %d %d %d\n' % (ch, pos, col + 1, 0, 0))
            out.append('; ********\n')
            if k == 0:
                out.append('; --------\n')
if 0.01 <= r < 0.015:
    out = []
out = ''.join(out)
sys.stdout.write(out); log(['fo', opts, text, out])
''',
    'contrafold': r'''
seq = ''.join(l.strip() for l in open(a[2]).read().split('\n')[1:])
rng = rng_of(seq)
if not seq:
    log(['cf', seq, None])
    sys.stderr.write('ERROR: Zero-length sequence read.\n'); sys.exit(1)
pairs = {}
if len(seq) >= 10:
    for _ in range(rng.randint(1, 3)):
        k = rng.randint(3, 6)
        if len(seq) < 2 * k + 5:
            continue
        x = rng.randint(1, len(seq) - 2 * k - 4)
        y = rng.randint(x + k + 3, len(seq) - k + 1)
        p0 = rng.uniform(0.3, 0.99)
        for t in range(k):
            if x + t < y - t - 2:
                pairs[(x + t, y - t)] = max(0.011, p0 * rng.uniform(0.8, 1.0))
lines = []
for i in range(1, len(seq) + 1):
    row = ' '.join('%d:%s' % (j, '%.6g' % p) for (x, j), p in sorted(pairs.items(), key=lambda kv: kv[0][1]) if x == i)
    lines.append('%d %s%s' % (i, seq[i - 1], ' ' + row if row else ''))
out = '\n'.join(lines) + '\n'
open(a[5], 'w').write(out); log(['cf', seq, out])
''',
}

DASH_CLIENT = r'''#!/bin/sh
# stand-in of dash_client: writes the files the real client wrote against the recorded service
url=""
prev=""
for a in "$@"; do [ "$prev" = "-url" ] && url="$a"; prev="$a"; done
sed "s#http://127.0.0.1:8765/dash/REST1.0/#$url#" "$DASHCAN/stdout"
cp "$DASHCAN/hat3.seed" hat3.seed
cp "$DASHCAN/dashsequences" dashsequences
'''


def make_binaries(directory):
    os.mkdir(directory)
    for name in os.listdir(LIBEXEC):
        if name not in FAKES and name != 'dash_client':
            os.symlink(os.path.join(LIBEXEC, name), os.path.join(directory, name))
    open(os.path.join(directory, 'fakecommon.py'), 'w').write(FAKE_COMMON)
    for name, body in FAKES.items():
        open(os.path.join(directory, name), 'w').write(FAKE_HEAD + body)
        os.chmod(os.path.join(directory, name), 0o755)
    open(os.path.join(directory, 'dash_client'), 'w').write(DASH_CLIENT)
    os.chmod(os.path.join(directory, 'dash_client'), 0o755)


# ---------------------------------------------------------------------------------------------- one run
def run_mafft(case_id, group, args, text, files, binaries=None, env_extra=None, path_first=None):
    with tempfile.TemporaryDirectory() as td, tempfile.TemporaryDirectory() as tmp:
        work = os.path.join(td, 'w')
        os.mkdir(work)
        open(work + '/in.fa', 'w', newline='').write(text)
        for name, value in files.items():
            open(work + '/' + name, 'w', newline='').write(value)
        log = os.path.join(td, 'log')
        env = dict(os.environ, TMPDIR=tmp, LC_ALL='C', CF_LOG=log, **(env_extra or {}))
        if binaries:
            env['MAFFT_BINARIES'] = binaries
        if path_first:
            env['PATH'] = path_first + ':' + env['PATH']
        p = subprocess.run(['timeout', '-s', 'KILL', '120', '/usr/bin/mafft'] + args + ['in.fa'], capture_output=True, cwd=work, env=env, stdin=subprocess.DEVNULL)
        if p.returncode in (-9, 137):
            return None
        out_files = {f: open(work + '/' + f, errors='replace').read() for f in sorted(os.listdir(work)) if os.path.isfile(work + '/' + f) and f != 'in.fa' and f not in files}
        err = p.stderr.decode('utf-8', 'replace')
        if binaries:
            err = err.replace(binaries, LIBEXEC)
        record = dict(id=case_id, group=group, args=args, input=text, files=files, rc=p.returncode, out=p.stdout.decode('utf-8', 'replace'), err=err, outfiles=out_files)
        entries = [json.loads(line) for line in open(log)] if os.path.exists(log) else []
        mx = {e[1]: e[2] for e in entries if e[0] == 'mx'}
        cf = {e[1]: e[2] for e in entries if e[0] == 'cf'}
        pair = [e for e in entries if e[0] not in ('mx', 'cf')]
        if mx:
            record['canned_mx'] = mx
        if cf:
            record['canned_cf'] = cf
        if pair:
            record['pair'] = pair
        return record


# ---------------------------------------------------------------------------------------------- inputs
PAIRED = {'A': 'U', 'U': 'A', 'G': 'C', 'C': 'G'}


def rna_family(rng, n):
    base = ''
    for _ in range(rng.choice([1, 2])):
        stem = ''.join(rng.choice('ACGU') for _ in range(rng.randint(3, 7)))
        loop = ''.join(rng.choice('ACGU') for _ in range(rng.randint(3, 6)))
        base += ''.join(rng.choice('ACGU') for _ in range(rng.randint(1, 4))) + stem + loop + ''.join(PAIRED[c] for c in reversed(stem))
    out = []
    for _ in range(n):
        s = []
        for c in base:
            x = rng.random()
            if x < 0.03:
                continue
            if x < 0.06:
                s.append(c + rng.choice('ACGU'))
                continue
            s.append(rng.choice('ACGU') if rng.random() < 0.08 else c)
        s = ''.join(s)
        if rng.random() < 0.3:
            s = s.lower()
        if rng.random() < 0.2:
            s = s.replace('U', 'T').replace('u', 't')
        out.append(s)
    return out


def fasta(seqs, prefix='s'):
    return ''.join('>%s%d\n%s\n' % (prefix, i, s) for i, s in enumerate(seqs))


def aligned(seqs):
    width = max(map(len, seqs))
    return [s + '-' * (width - len(s)) for s in seqs]


# ---------------------------------------------------------------------------------------------- groups
PAIRS = ['--scarnapair', '--dafspair', '--larapair', '--slarapair', '--foldalignlocalpair', '--foldalignglobalpair']
PAIR_OPTIONS = [['--clustalout'], ['--reorder'], ['--retree', '1'], ['--retree', '2'], ['--op', '2'], ['--ep', '0.2'], ['--lop', '-1.5'], ['--lexp', '-0.2'], ['--gop', '1'], ['--lep', '0.2'], ['--treeout'], ['--distout'],
                ['--unweight'], ['--nuc'], ['--preservecase'], ['--quiet'], ['--memsavetree'], ['--weighti', '1.0'], ['--weighti', '0'], ['--noscore'], ['--phylipout'], ['--anysymbol'], ['--leavegappyregion'], ['--nofft'], ['--fft']]


def xinsi_case(binaries, k):
    rng = random.Random(1000 + k)
    files = {}
    pair = '--foldalignpair' if k % 20 == 19 else PAIRS[k % len(PAIRS)]
    fold = pair.startswith('--foldalign')
    n = rng.choice([2, 2, 2, 3, 4]) if fold else rng.choice([2, 3, 3, 4, 5, 6])
    seqs = rna_family(rng, n)
    if rng.random() < 0.04:
        seqs[rng.randrange(n)] = ''
    wrapper = None
    if pair in ('--scarnapair', '--dafspair'):
        wrapper = rng.choice(['--mccaskill', '--contrafold', '--dafs', '--mccaskill', '--contrafold', '--dafs', None])
    elif rng.random() < 0.2:
        wrapper = rng.choice(['--mccaskill', '--contrafold', '--dafs'])
    args = [pair] + ([wrapper] if wrapper else [])
    if 'lara' in pair:
        x = rng.random()
        if x < 0.95:
            files['p.txt'] = ''.join(rng.choice(['lambda 1', 'iterations 5', '', 'mixed  2', 'x']) + rng.choice(['\n', '\r\n']) for _ in range(rng.randint(1, 4))) if x < 0.92 else ''
            args += ['--laraparams', 'p.txt']
        elif x < 0.97:
            args += ['--laraparams', 'nofile']
    for option in rng.sample(PAIR_OPTIONS, rng.choice([0, 0, 1, 1, 2, 3])):
        args += option
    if rng.random() < 0.3 and not wrapper:
        args += ['--maxiterate', rng.choice(['1', '2', '16', '1000'])]
    if rng.random() < 0.06:
        files['seed.fa'] = fasta(aligned(rna_family(rng, rng.randint(2, 3))), 't')
        args += ['--seed', 'seed.fa']
    if rng.random() < 0.04:
        args += ['--adjustdirection']
    if rng.random() < 0.08:
        args += ['--rnaalifold']
    return run_mafft('X%d' % k, 'xinsi', args, fasta(seqs), files, binaries, dict(NOAL=rng.choice(['0', '0.15', '0.15', '1'])))


def wrapper_case(binaries, k):
    rng = random.Random(2000 + k)
    files = {}
    wrapper = rng.choice(['--dafs', '--dafs', '--mccaskill'])
    pair = rng.choice(['--globalpair', '--localpair', '--genafpair', None, None])
    args = ([pair] if pair else []) + [wrapper]
    n = rng.choice([2, 3, 4, 5, 8])
    seqs = rna_family(rng, n)
    if rng.random() < 0.08:
        seqs[rng.randrange(n)] = rng.choice(['', '---'])
    if wrapper == '--mccaskill' or rng.random() < 0.6:
        args += ['--thread', rng.choice(['2', '3', '4', '8'])]
    text = fasta(seqs)
    mode = rng.choice(['plain'] * 6 + ['seed', 'merge', 'anysymbol', 'adjust', 'addprofile'])
    if mode == 'seed':
        files['seed.fa'] = fasta(aligned(rna_family(rng, rng.randint(2, 3))), 't')
        args += ['--seed', 'seed.fa']
    elif mode == 'merge':
        files['table'] = '1 2\n'
        args += ['--merge', 'table']
    elif mode == 'anysymbol':
        args += ['--anysymbol']
    elif mode == 'adjust':
        args += ['--adjustdirection']
    elif mode == 'addprofile':
        files['new.fa'] = fasta(aligned(rna_family(rng, 2)), 'n')
        args += ['--addprofile', 'new.fa']
        text = fasta(aligned(seqs))
    for option in rng.sample([['--clustalout'], ['--reorder'], ['--retree', '1'], ['--retree', '2'], ['--op', '2'], ['--treeout'], ['--preservecase'], ['--quiet'], ['--nuc'], ['--weightr', '8'], ['--weightm', '2'],
                              ['--rop', '-2'], ['--rnaalifold'], ['--distout']], rng.choice([0, 0, 1, 1, 2])):
        args += option
    record = run_mafft('W%d' % k, 'wrapper', args, text, files, binaries)
    # the worker threads of the wrappers report their jobs in any order: with several threads the text of standard error is not compared
    if record and '--thread' in args:
        record['anyerr'] = True
    return record


def merge_case(binaries, k):
    rng = random.Random(3000 + k)
    n = rng.choice([3, 4, 5, 6, 7, 9, 12, 20, 30])
    slots = (max(32, (4 * n + 8 + 15) // 16 * 16) - 8) // 4
    pick = rng.choice(['valid', 'gap', 'beyond', 'beyond', 'beyond', 'beyond'])
    others = list(range(1, n + 1))
    rng.shuffle(others)
    count = rng.choice([1, 2, 3, 4, 6])
    bad = rng.randrange(count)
    lines = []
    for i in range(count):
        group = [others.pop() for _ in range(min(len(others), rng.choice([1, 2, 3])))]
        if i == bad and pick != 'valid':
            value = rng.randint(n + 1, max(n + 1, slots)) if pick == 'gap' else slots + 1 + rng.randrange(10)
            if rng.random() < 0.2:
                value = -value
            group.insert(rng.randrange(len(group) + 1), value)
            if rng.random() < 0.15:
                group.append(value)
        if group:
            lines.append(' '.join(map(str, group)) + rng.choice(['', '', ' # c']))
    if not lines:
        lines = ['1 2']
    if rng.random() < 0.1:
        lines.append(lines[0])
    args = ['--merge', 't'] + rng.choice([[], [], ['--localpair'], ['--maxiterate', '2'], ['--reorder'], ['--globalpair'], ['--anysymbol']])
    return run_mafft('M%d' % k, 'merge', args, fasta(rna_family(rng, n)), {'t': '\n'.join(lines) + '\n'})


def records(text):
    out = []
    for block in text.split('>')[1:]:
        lines = block.split('\n')
        out.append((lines[0], ''.join(lines[1:])))
    return out


def dash_sets():
    rows = [json.loads(line) for line in gzip.open(os.path.join(DATA, 'mafft_dash_oracle.jsonl.gz'), 'rt')]
    usable = []
    for r in rows:
        if r['k'] == 'x' or r['kind'] != 'client' or not r['replay'] or 'hat3.seed' not in r['out'] or not r['id'].startswith('client/'):
            continue
        query = records(r['input'])
        templates = records(r['out']['dashsequences'])
        if len(query) == 1 and templates[:len(templates) - 1]:
            usable.append((r, query))
    return usable


AMINO = 'ACDEFGHIKLMNPQRSTVWY'


def dash_case(binaries, sets, k):
    rng = random.Random(4000 + k)
    r, query = sets[k % len(sets)]
    base = query[0][1]

    def mutate(rate):
        return ''.join(rng.choice(AMINO) if rng.random() < rate else c for c in base)

    existing = [('o%d' % i, mutate(rng.choice([0.0, 0.1, 0.3, 0.6]))) for i in range(rng.choice([1, 1, 2, 3, 5]))]
    added = []
    for i in range(rng.choice([1, 1, 2, 3, 6])):
        s = mutate(rng.choice([0.0, 0.1, 0.3]))
        if rng.random() < 0.8 and len(s) > 20:
            a = rng.randrange(0, len(s) - 10)
            s = s[a:a + rng.randint(10, len(s) - a)]
        if rng.random() < 0.3:
            c = rng.randrange(len(s))
            s = s[:c] + ''.join(rng.choice(AMINO) for _ in range(rng.randint(1, 12))) + s[c:]
        added.append(('f%d' % i, s))
    text = ''.join('>%s\n%s\n' % x for x in existing)
    fragments = ''.join('>%s\n%s\n' % x for x in added)
    mode = rng.choice(['--addfragments', '--addfragments', '--addfull', '--addlong'])
    options = rng.choice([['--localpair'], ['--localpair'], ['--localpair'], ['--localpair', '--maxiterate', '1'], ['--localpair', '--reorder'], ['--localpair', '--keeplength'], ['--localpair', '--clustalout'],
                          ['--localpair', '--mapout'], ['--multipair'], ['--hybridpair'], ['--6merpair']])
    args = options + ['--dash', mode, 'f.fa']
    templates = r['out']['dashsequences']
    templates = templates[:templates.index('>' + query[0][0])]
    with tempfile.TemporaryDirectory() as can:
        for name, value in (('stdout', r['stdout']), ('hat3.seed', r['out']['hat3.seed']), ('dashsequences', templates + ''.join('>%s\n%s\n' % x for x in existing + added))):
            open(os.path.join(can, name), 'w').write(value)
        record = run_mafft('D%d' % k, 'dash', args, text, {'f.fa': fragments}, binaries, dict(DASHCAN=can))
    if record:
        record['dash'] = r['x']  # the ids of the exchanges in mafft_dash_oracle.jsonl.gz
    return record


def add_case(binaries, k):
    rng = random.Random(5000 + k)
    kind = k % 3
    if kind == 0:  # --retree 0: nothing adds the new sequences
        n = rng.randint(2, 5)
        family = rna_family(rng, n + rng.randint(1, 3))
        old, new = aligned(family[:n]), family[n:]
        add = ''.join('>n%d\n%s\n' % (i, s[:rng.randint(5, len(s))] if rng.random() < 0.5 else s + 'ACGT' * rng.choice([0, 0, 5, 20])) for i, s in enumerate(new))
        args = [rng.choice(['--add', '--addlong', '--addfull', '--addfragments']), 'new.fa', rng.choice(['--keeplength', '--keeplength', '--mapout']), '--retree', '0']
        args += rng.choice([[], [], ['--localpair'], ['--6merpair'], ['--reorder'], ['--clustalout'], ['--amino'], ['--preservecase'], ['--maxiterate', '2']])
        return run_mafft('A%d' % k, 'add', args, fasta(old), {'new.fa': add})
    if kind == 1:  # --blastpair: the installation has no blast
        matrix = 'ARNDCQEGHILKMFPSTWYV\nx\n' + ''.join(' '.join('5' if i == j else '-1' for j in range(i + 1)) + '\n' for i in range(20))
        options = [['--bl', '45'], ['--bl', '80'], ['--jtt', '100'], ['--tm', '200'], ['--aamatrix', 'm.txt'], ['--kimura', '50'], ['--amino'], ['--nuc'], ['--anysymbol'], ['--op', '2'], ['--maxiterate', '2'],
                   ['--reorder'], ['--quiet'], ['--clustalout'], ['--fmodel'], ['--text'], ['--retree', '1'], ['--preservecase'], ['--treeout']]
        args = ['--blastpair'] + sum(rng.sample(options, rng.choice([0, 1, 1, 2, 3])), [])
        if rng.random() < 0.5:
            seqs = [''.join(rng.choice('MKVLAGDEFWY') for _ in range(rng.randint(5, 60))) for _ in range(rng.randint(2, 6))]
        else:
            seqs = rna_family(rng, rng.randint(2, 6))
        return run_mafft('A%d' % k, 'add', args, fasta(seqs), {'m.txt': matrix})
    # --weighti 0: the distances of the pairs are zero
    args = [rng.choice(['--localpair', '--globalpair', '--genafpair']), '--weighti', '0'] + rng.choice([[], ['--reorder'], ['--maxiterate', '2'], ['--treeout'], ['--distout']])
    return run_mafft('A%d' % k, 'add', args, fasta(rna_family(rng, rng.randint(3, 7))), {})


def wizard_answers(rng):
    a = []
    rounds = rng.choice([1, 1, 1, 1, 1, 2, 2, 3])

    def bad(pool, p):
        while rng.random() < p:
            a.append(rng.choice(pool))

    for round_ in range(rounds):
        bad(['', '   ', 'nofile', 'empty.fa', None, ' in.fa', 'in.fa ', 'x/y.fa', '\t'], 0.3)
        a.append(rng.choice(['in.fa', 'in.fa', 'in.fa', 'two words.fa', 'aa.fa']))
        bad(['', '  ', None, '\t'], 0.2)
        a.append(rng.choice(['out.txt', 'out.txt', 'o', 'out file.txt', 'in.fa', ' lead', '/dev/null', 'sub_out', 'OUT.aln']))
        bad(['0', '7', 'x', '', '1.5', '-1', '2.5', 'inf', '9', 'one'], 0.3)
        a.append(rng.choice(['1', '2', '3', '4', '5', '6', '3abc', '0x3', '+3', ' 4 x', 'nan', '6.', '1e0', None]))
        bad(['0', '7', 'x', '', '-1', 'inf', '8', ''], 0.25)
        a.append(rng.choice(['1', '2', '3', '4', '5', '6', '3', '2', ' 5', '06', '2.5', '1.5x', 'nan']))
        a.append(rng.choice(['', '', '', '   ', None, '--ep 0.1', '--op 2 --kappa 3', '--quiet', '--anysymbol', '--treeout', '--nofft', '--thread 0', '--amino', '--reorder', '--text', '--maxiterate 2',
                             '--weighti 1', '--nuc', '--bl 45', "--ep '0.2'", '--foo', '--outnum  ', '--distout']))
        bad([None], 0.15)
        a.append(rng.choice(['n', 'N', 'no', 'q', ' y', '0', 'x']) if round_ < rounds - 1 else rng.choice(['', '', 'y', 'Y', 'yes', 'Yq', '  ']))
    a.append(rng.choice(['', '', 'x', None]))
    return a


def wizard_case(k):
    """`mafft` without arguments, its questions answered on a pseudo terminal (None = end of file)."""
    rng = random.Random(6000 + k)
    text = fasta(rna_family(rng, rng.randint(2, 6)))
    files = {'empty.fa': '', 'two words.fa': text, 'aa.fa': ''.join('>p%d\n%s\n' % (i, ''.join(rng.choice('MKVLAGDEFWY') for _ in range(rng.randint(15, 40)))) for i in range(rng.randint(2, 5)))}
    answers = wizard_answers(rng)
    with tempfile.TemporaryDirectory() as td:
        work, tmp = td + '/w', td + '/tmp'
        os.mkdir(work)
        os.mkdir(tmp)
        open(work + '/in.fa', 'w').write(text)
        for name, value in files.items():
            open(work + '/' + name, 'w').write(value)
        master, slave = pty.openpty()
        attr = termios.tcgetattr(slave)
        attr[3] &= ~termios.ECHO
        attr[1] &= ~termios.OPOST
        termios.tcsetattr(slave, termios.TCSANOW, attr)

        def controlling_terminal():
            os.setsid()
            fcntl.ioctl(slave, termios.TIOCSCTTY, 0)

        with open(td + '/o', 'w+b') as out, open(td + '/e', 'w+b') as err:
            p = subprocess.Popen(['/usr/bin/mafft'], stdin=subprocess.DEVNULL, stdout=out, stderr=err, cwd=work, env=dict(os.environ, TMPDIR=tmp, LC_ALL='C', PWD=work), preexec_fn=controlling_terminal, pass_fds=(slave,))
            tty, used, seen, deadline = b'', 0, 0, time.time() + 60
            while True:
                ready, _, _ = select.select([master], [], [], 0.05)
                if ready:
                    tty += os.read(master, 65536)
                    continue
                if p.poll() is not None:
                    break
                if time.time() > deadline:
                    p.kill()
                    break
                if len(tty) > seen and (tty.endswith(b'@ ') or tty.endswith(b'Press Enter to exit.')):
                    if used >= len(answers):
                        p.kill()  # this set of answers is too short for the dialogue: the case is dropped
                        break
                    seen = len(tty)
                    answer = answers[used]
                    used += 1
                    os.write(master, b'\x04' if answer is None else (answer + '\n').encode())
            p.wait()
            os.close(master)
            os.close(slave)
            out.seek(0)
            err.seek(0)
            stdout, stderr = out.read().decode('utf-8', 'replace'), err.read().decode('utf-8', 'replace')
        if p.returncode != 0:
            return None
        out_files = {}
        for f in sorted(os.listdir(work)):
            if os.path.isfile(work + '/' + f):
                value = open(work + '/' + f, errors='replace').read()
                if files.get(f, text if f == 'in.fa' else None) != value:
                    out_files[f] = value
    return dict(id='Z%d' % k, group='wizard', args=[], input=text, files=files, tty=answers, pwd=work, rc=p.returncode, out=stdout, err=stderr, outfiles=out_files, ttyout=tty.decode('utf-8', 'replace'))


def atoi_case(binaries, k):
    """Numbers beyond int: the programs read them with atoi, (int) strtol in glibc, which keeps the low 32 bits (4294967496 is 200)."""
    rng = random.Random(8000 + k)
    wrapped = lambda v: str(v + rng.choice([1, 2, 3, 1000000]) * 2 ** 32 * rng.choice([1, 1, 1, -1]))
    option = rng.choice(['--jtt', '--tm', '--bl', '--kappa', '--sparsepickup'])
    values = {'--jtt': [1, 100, 200, 250], '--tm': [100, 200, 250], '--bl': [30, 45, 62, 80], '--kappa': [1, 2, 4], '--sparsepickup': [3, 4, 100]}
    args = [option, wrapped(rng.choice(values[option]))]
    args += rng.choice([[], ['--localpair'], ['--globalpair'], ['--maxiterate', '2'], ['--reorder'], ['--retree', '1'], ['--clustalout']])
    if rng.random() < 0.5 and option != '--bl':
        seqs = rna_family(rng, rng.randint(2, 6))
    else:
        seqs = [''.join(rng.choice('MKVLAGDEFWY') for _ in range(rng.randint(8, 50))) for _ in range(rng.randint(2, 6))]
    return run_mafft('I%d' % k, 'atoi', args, fasta(seqs), {})


def man_case(man_dir, k):
    rng = random.Random(7000 + k)
    pool = ['--auto', 'in.fa', '--quiet', 'x y', '--help', '--version', '', '--man', '--thread', '4', '--foo', '-h', '--op', 'abc', '>', '--maxiterate', '1000']
    args = ['--man'] + [rng.choice(pool) for _ in range(rng.randint(0, 5))]
    record = run_mafft('N%d' % k, 'man', args, '>a\nACDE\n', {}, path_first=man_dir)
    if record:
        record['man'] = True
    return record

# ---------------------------------------------------------------------------------------------- the runs that are made twice
def stable(case_id, group, args, text, files):
    """The run, or None where a second run answers differently (process ids and the names of temporary directories aside)."""
    def norm(r):
        err = re.sub(r'(line \d+: ) *\d+', r'\1<pid>', re.sub(r'/tmp/[\w./]+', 'TMP', re.sub(r'hit\[i\]\.end = -?\d+', 'hit[i].end = <int>', r['err'])))
        return r['rc'], r['out'], err, json.dumps(r['outfiles'], sort_keys=True)
    first, second = run_mafft(case_id, group, args, text, files), run_mafft(case_id, group, args, text, files)
    return first if first and second and norm(first) == norm(second) else None


def usable_ints(count):
    """The ints of a block of glibc that was asked for `count` ints."""
    return (max(32, (4 * count + 8 + 15) // 16 * 16) - 8) // 4


def random_tree(rng, n):
    lines, alive = [], list(range(1, n + 1))
    while len(alive) > 1:
        i, j = sorted(rng.sample(alive, 2))
        lines.append('%d %d %.3f %.3f\n' % (i, j, rng.random(), rng.random()))
        alive.remove(j)
    return ''.join(lines)


LIBRARIES = [['--localpair'], ['--globalpair'], ['--genafpair'], ['--hybridpair']]


def equals_case(k):
    rng = random.Random(11000 + k)
    al, n = rng.choice([P, N]), rng.randint(2, 6)
    seqs = family(rng, al, rng.choice([8, 15, 30]), n)
    width = max(map(len, seqs)) + 2
    rows = [list(x.ljust(width, '-')) for x in seqs]
    kind = rng.choice(['every', 'every', 'some', 'many'])
    if kind == 'every':
        count = rng.choice([1, 1, 2, 3])
        for row in rows:
            for position in rng.sample(range(width), count):
                row[position] = '='
    else:
        for _ in range(rng.choice([1, 1, 2, 4] if kind == 'some' else [3, 5, 8, 12])):
            rows[rng.randrange(n)][rng.randrange(width)] = '='
    added = fasta([mut(rng, seqs[0], al, 0.1, 0.05) for _ in range(rng.choice([1, 1, 2]))], 'n')
    args = ['--sp', '--add', 'add.fa'] + rng.choice([[], ['--localpair'], ['--globalpair'], ['--genafpair'], ['--localpair', '--keeplength'], ['--localpair', '--reorder'], ['--maxiterate', '2'], ['--6merpair']])
    return stable('E%d' % k, 'equals', args, fasta([''.join(x) for x in rows]), {'add.fa': added})


def treefile_case(k):
    rng = random.Random(12000 + k)
    al = rng.choice([P, N])
    kind = ('long', 'nodepair', 'test')[k % 3]
    extra = rng.choice([[], [], ['--reorder'], ['--clustalout'], ['--op', '2'], ['--quiet'], ['--amino'], ['--anysymbol'], ['--nofft']])
    if kind == 'long':
        n = rng.randint(2, 6)
        width = rng.choice([97, 98, 99, 100, 101, 130, 400, 998, 999, 1001, 3000])
        first = rng.choice(['x' * width, '1 2 0.' + '0' * (width - 10) + ' 0.1', 'shuffle ' + '1' * (width - 8), ' ' * width])
        table = first + '\n' + (random_tree(rng, n) if rng.random() < 0.5 else '')
        args = rng.choice([[], ['--retree', '1'], ['--localpair'], ['--globalpair'], ['--genafpair'], ['--hybridpair'], ['--maxiterate', '2'], ['--auto'], ['--memsave']])
    elif kind == 'nodepair':
        n = rng.randint(2, 7)
        table = rng.choice(['nodepair\n', 'nodepair', 'nodepair x\n', 'nodepair\n' + random_tree(rng, n)])
        args = rng.choice(LIBRARIES[:3]) + rng.choice([[], ['--maxiterate', '2'], ['--retree', '1']])
    else:
        n = rng.choice([2, 3, 4, 5, 7, 8, 9, 11, 12, 13])
        table = '%s %d %d\n' % (rng.choice(['test', 'test', 'test', 'auto']), rng.randint(0, 99), rng.randint(n + 1, usable_ints(n)))
        args = rng.choice([[], ['--retree', '1'], ['--nofft'], ['--reorder'], ['--maxiterate', '2'], ['--6merpair'], ['--treeout']])
    return stable('T%d' % k, 'treefile', args + extra + ['--treein', 't'], fasta(family(rng, al, rng.choice([8, 15, 30]), n)), {'t': table})


def zeronode_case(k):
    rng = random.Random(13000 + k)
    al = rng.choice([P, N])
    n = rng.choice([2, 3, 3, 4, 5, 6, 8, 11, 12, 15, 25, 32])
    seqs = family(rng, al, rng.choice([8, 15, 30, 60]), n)
    rows = [x.split() for x in random_tree(rng, n).split('\n') if x]
    zeros = rng.choice([1, 1, 1, 1, 2])
    for _ in range(zeros):
        i = rng.randrange(len(rows)) if rng.random() < 0.75 else rng.choice([0, len(rows) - 1, min(1, len(rows) - 1)])
        rows[i][0] = '0'
        if rng.random() < 0.1:
            rows[i][1] = '1'
    r = rng.random()
    if r < 0.06:
        rows[rng.randrange(len(rows))][1] = str(n + rng.randint(1, 3))
    elif r < 0.1 and len(rows[0]) > 2:
        rows[rng.randrange(len(rows))] = rows[0][:2]
    elif r < 0.13:
        rows = rows[:-1]
    files = {'t': ''.join(' '.join(x) + '\n' for x in rows)}
    kind = rng.choice(['progressive', 'progressive', 'progressive', 'pair', 'add', 'large'])
    extra = rng.choice([[], [], ['--reorder'], ['--clustalout'], ['--op', '2'], ['--quiet'], ['--nofft'], ['--anysymbol']])
    text = fasta(seqs)
    if kind == 'progressive':
        args = rng.choice([[], ['--retree', '1'], ['--maxiterate', '2'], ['--6merpair'], ['--memsave'], ['--auto']]) + rng.choice([[], [], ['--treeout']]) + extra
    elif kind == 'pair':
        args = rng.choice(LIBRARIES) + rng.choice([[], ['--maxiterate', '2']]) + rng.choice([[], [], ['--treeout']]) + extra
    elif kind == 'large':
        args = rng.choice([['--memsavetree'], ['--memsavetree', '--localpair'], ['--large'], ['--stepadd']]) + extra
    else:
        files['f.fa'] = fasta([mut(rng, seqs[0], al, 0.1, 0.05) for _ in range(rng.choice([1, 1, 2]))], 'f')
        args = [rng.choice(['--addfragments', '--addfull', '--addlong', '--addtotop']), 'f.fa'] + rng.choice([[], ['--localpair'], ['--multipair'], ['--6merpair'], ['--reorder'], ['--keeplength']]) + rng.choice([[], ['--quiet']])
        text = fasta(aligned(seqs))
    return stable('O%d' % k, 'zeronode', args + ['--treein', 't'], text, files)


def emptyseq_case(k):
    rng = random.Random(14000 + k)
    seqs = family(rng, rng.choice([P, N]), rng.choice([10, 25, 40]), rng.randint(2, 6))
    for _ in range(rng.randint(1, 2)):
        seqs[rng.randrange(len(seqs))] = ''
    args = rng.choice([['--localpair'], ['--globalpair'], ['--genafpair']]) + ['--memsavetree'] + rng.choice([[], ['--retree', '1'], ['--maxiterate', '2'], ['--reorder'], ['--treeout'], ['--distout'], ['--op', '2'], ['--quiet'], ['--clustalout']])
    return stable('P%d' % k, 'emptyseq', args, fasta(seqs), {})


def scores_case(k):
    rng = random.Random(15000 + k)
    al = rng.choice([P, N])
    extra = rng.choice([[], [], ['--reorder'], ['--clustalout'], ['--op', '2'], ['--quiet'], ['--amino'], ['--weighti', '0'], ['--anysymbol'], ['--nofft'], ['--bl', '45']])
    if k % 2:
        args = rng.choice([[], ['--6merpair'], ['--retree', '1']]) + ['--maxiterate', rng.choice(['1', '2', '5', '16', '1000'])] + ['--scoreout']
        seqs = family(rng, al, rng.choice([8, 15, 25, 40]), rng.randint(3, 10))
    else:
        args = rng.choice(LIBRARIES) + rng.choice([[], ['--maxiterate', '2'], ['--retree', '1']]) + ['--scoreout']
        if rng.random() < 0.15:
            args = rng.choice(LIBRARIES[:2]) + ['--memsavetree', '--scoreout']
        seqs = family(rng, al, rng.choice([8, 15, 25, 40]), rng.randint(2, 7))
        if rng.random() < 0.15:
            # the pair without a column of two letters
            seqs = [rng.choice(al) * rng.randint(1, 3), rng.choice(al) * rng.randint(1, 3)]
    return stable('R%d' % k, 'scores', args + extra, fasta(seqs), {})


def pickup_case(k):
    rng = random.Random(16000 + k)
    kind = ('plain', 'odd', 'add')[k % 3]
    files = {}
    if kind == 'plain':
        n = rng.randint(3, 12)
        seqs = family(rng, rng.choice([P, N]), rng.choice([10, 25]), rng.randint(2, 5))
        seqs = [rng.choice(seqs) if rng.random() < 0.7 else mut(rng, seqs[0], N, 0.2, 0.1) for _ in range(n)]
        args = ['--sparsepickup', str(rng.choice([2, 3, 4, 5, 8, 11]))] + rng.choice([[], ['--reorder'], ['--retree', '1'], ['--nofft'], ['--quiet']])
    elif kind == 'odd':
        n = rng.randint(3, 12)
        base = family(rng, rng.choice([P, N]), rng.choice([6, 10]), 1)[0]
        seqs = [rng.choice([base, base[:rng.randint(1, len(base))], mut(rng, base, N, 0.2, 0.1), '', '---' + base]) for _ in range(n)]
        if sum(1 for x in seqs if x.strip('-')) < 2:
            seqs[0] = seqs[1] = base
        args = ['--sparsepickup', str(rng.choice([2, 3, 4, 5, 8, 11, 100]))] + rng.choice([[], ['--reorder'], ['--retree', '1'], ['--retree', '0'], ['--parttree'], ['--randomchain'], ['--pileup'], ['--youngestlinkage'], ['--large'], ['--treein', 't']])
        if '--treein' in args:
            files['t'] = random_tree(rng, n)
    else:
        n = rng.randint(2, 6)
        base = family(rng, rng.choice([P, N]), rng.choice([15, 30]), n)
        width = max(map(len, base)) + 2
        rows = [list(x.ljust(width, '-')) for x in base]
        rows[0][rng.randrange(width)] = '='
        if rng.random() < 0.3:
            rows[1][rng.randrange(width)] = '='
        seqs = [''.join(x) for x in rows]
        files['add.fa'] = fasta([mut(rng, base[0], N, 0.1, 0.05)], 'n')
        args = ['--sp', '--add', 'add.fa'] + rng.choice([[], ['--localpair'], ['--maxiterate', '2'], ['--keeplength'], ['--reorder'], ['--anysymbol']])
    return stable('K%d' % k, 'pickup', args, fasta(seqs), files)


def anchors_case(k):
    rng = random.Random(17000 + k)
    n, al = rng.choice([2, 3, 4, 6, 12, 40]), rng.choice([P, N])
    length = rng.choice([12, 30, 80, 200])
    base = ''.join(rng.choice(al) for _ in range(length))
    seqs = []
    for _ in range(n):
        s = [c if rng.random() < 0.7 else rng.choice(al) for c in base]
        for _ in range(rng.randint(0, 3)):
            position = rng.randrange(len(s))
            del s[position:position + rng.randint(1, 5)]
        seqs.append(''.join(s) or 'A')

    def good():
        i = rng.randint(1, n - 1)
        j = rng.randint(i + 1, n)
        li, lj = len(seqs[i - 1]), len(seqs[j - 1])
        a, b = rng.randint(1, li), rng.randint(1, lj)
        w = rng.randint(0, min(li - a, lj - b, 8))
        return [i, j, a, a + w, b, b + w, rng.randint(0, 9)]

    lines, anchors = [], 0
    for _ in range(rng.choice([1, 1, 2, 3, 5, 12, 30])):
        g, kind = good(), rng.random()
        if kind < 0.3:
            # a line of 2 to 6 numbers only in front (the fields that sscanf leaves are zeros there); a line of 0 or 1 numbers anywhere
            keep = rng.randint(0, 6) if anchors == 0 else rng.randint(0, 1)
            lines.append(' '.join(map(str, g[:keep])) + rng.choice(['', ' ', ' x', ' x 5', '\t']))
            if keep < 2:
                break
        elif kind < 0.4:
            lines.append(rng.choice(['', ' ', '\t', 'x', 'i j s e s e sc', '-']))
            break
        elif kind < 0.45:
            lines.append('# ' + ' '.join(map(str, g)))
            continue
        else:
            lines.append(' '.join(map(str, g)))
        anchors += 1
    table = '\n'.join(lines) + rng.choice(['\n', '\n', '\n\n', ''])
    args = ['--anchors', 'a.txt'] + rng.choice([[], [], ['--retree', '1'], ['--maxiterate', '2'], ['--nofft'], ['--memsave'], ['--reorder'], ['--clustalout'], ['--quiet'], ['--globalpair'], ['--6merpair'], ['--unalignlevel', '0.5'], ['--treeout']])
    return stable('H%d' % k, 'anchors', args, fasta(seqs), {'a.txt': table})


def mergefar_case(k):
    rng = random.Random(18000 + k)
    mode = rng.choice([[], [], ['--localpair'], ['--globalpair'], ['--genafpair'], ['--hybridpair'], ['--adjustdirection'], ['--adjustdirectionaccurately']])
    n = rng.choice([2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16, 20, 25, 30, 41])
    length = rng.choice([5, 10, 30, 80, 200])
    al = N if mode[:1] in (['--adjustdirection'], ['--adjustdirectionaccurately']) else rng.choice([N, N, P])
    seqs = [''.join(rng.choice(al) for _ in range(rng.randint(max(1, length // 2), length))) for _ in range(n)]
    members = list(range(1, n + 1))
    rng.shuffle(members)
    lines, position = [], 0
    for _ in range(rng.randint(0, 2)):
        if rng.random() < 0.3:
            lines.append('# ' + 'x' * rng.choice([1, 5, 30, 200, 2000, 9000]))
    for _ in range(rng.randint(0, 3)):
        group = members[position:position + rng.randint(1, max(1, n // 3))]
        position += len(group)
        if group:
            lines.append(' '.join(map(str, group)) + rng.choice(['', ' # c', ' ']))
    others = [members[position]] if position < len(members) and rng.random() < 0.5 else []
    slots = usable_ints(n)
    kind = rng.choice(['near', 'mid', 'far', 'negative', 'huge'])
    if kind == 'near':
        far = rng.randint(n + 1, slots + 40)
    elif kind == 'mid':
        far = rng.choice([rng.randint(n + 1, 1300), rng.randint(slots + 1020, slots + 1060), rng.randint(1100, 20000)])
    elif kind == 'far':
        far = rng.choice([rng.randint(20000, 1300000), rng.randint(249900, 251600), rng.randint(499800, 501800)])
    elif kind == 'negative':
        far = -rng.choice([rng.randint(n + 1, 3000), 2147483648, 2147483647, 3000000000, 1294967295])
    else:
        far = rng.choice([2147483647, 2147483648, 4294967295, 4294967296 + n + 3, 99999999999999999999, rng.randint(1300000, 10 ** 9)])
    lines.append(' '.join(map(str, others + [far])))
    for _ in range(rng.randint(0, 2)):
        lines.append(rng.choice(['# tail ' + 'y' * rng.choice([3, 60, 900]), '7 8', str(rng.randint(1, n))]))
    extra = rng.choice([[], [], ['--maxiterate', '2'], ['--reorder'], ['--treeout'], ['--retree', '1'], ['--op', '2.0'], ['--anysymbol'], ['--quiet'], ['--clustalout'], ['--nofft'], ['--distout']])
    return stable('G%d' % k, 'mergefar', ['--merge', 't'] + mode + extra, fasta(seqs), {'t': ''.join(x + '\n' for x in lines)})


def lefttree_case(k):
    """--treein files that name a sequence again after a line has joined it to another, so that the root lacks a sequence."""
    rng = random.Random(19000 + k)
    al, n = rng.choice([P, N]), rng.choice([4, 4, 5, 6, 8])
    alive, used, lines = list(range(1, n + 1)), [], []
    for _ in range(n - 1):
        earlier = [j for j in used if any(x < j for x in alive)]
        if earlier and rng.random() < 0.3:
            j = rng.choice(earlier)
            i = rng.choice([x for x in alive if x < j])
        else:
            i, j = sorted(rng.sample(alive, 2))
            alive.remove(j)
            used.append(j)
        lines.append('%d %d %.3f %.3f\n' % (i, j, rng.random(), rng.random()))
    args = rng.choice([[], [], ['--reorder'], ['--clustalout'], ['--retree', '1'], ['--maxiterate', '2'], ['--localpair'], ['--globalpair'], ['--genafpair'], ['--hybridpair'], ['--6merpair'], ['--auto'], ['--memsave'],
                       ['--memsavetree'], ['--memsavetree', '--localpair'], ['--large'], ['--parttree'], ['--treeout']])
    return stable('L%d' % k, 'lefttree', args + ['--treein', 't'], fasta(family(rng, al, rng.choice([8, 15, 30]), n)), {'t': ''.join(lines)})


# ---------------------------------------------------------------------------------------------- mafft --blastpair
BLAST_SHIM = r'''#!/usr/bin/python3 -I
import json, os, re, subprocess, sys
a = sys.argv[1:]
program = os.path.basename(sys.argv[0])
def value(option):
    return a[a.index(option) + 1]
real = os.environ.get('SEQERON_BLAST_REAL')  # a directory with bin/blastall and bin/formatdb of the NCBI C toolkit (and lib/): they are only recorded, nothing is changed
if real:
    r = subprocess.run([os.path.join(real, 'bin', program)] + a, capture_output=True, env=dict(os.environ, LD_LIBRARY_PATH=os.path.join(real, 'lib'), NCBI='/etc/ncbi'))
    if program == 'formatdb':
        entry = ['fd', open(value('-i')).read(), '-p' in a, r.stderr.decode('latin-1')]
    else:
        entry = ['bl', open(value('-d')).read(), open(value('-i')).read(), value('-p') == 'blastn', r.returncode, r.stdout.decode('latin-1'), r.stderr.decode('latin-1')]
    open(os.environ['CF_LOG'], 'a').write(json.dumps(entry) + '\n')
    sys.stdout.buffer.write(r.stdout)
    sys.stderr.buffer.write(r.stderr)
    sys.exit(r.returncode)
if program == 'formatdb':
    # what /usr/bin/formatdb of the package runs; makeblastdb guesses the format of the file and takes the titles of dndblast ("+==========+n") in front of a short sequence for something else (the C program does
    # not guess), so the database is made from the file with the titles "seqn", which the stand-in of blastall turns back in the hits
    nucleotide = '-p' in a
    database = open(value('-i')).read()
    open(value('-i') + '.x', 'w').write(re.sub(r'(?m)^>\+==========\+(\d+) *$', r'>seq\1', database))
    r = subprocess.run(['/usr/bin/makeblastdb', '-dbtype', 'nucl' if nucleotide else 'prot', '-title', 'data', '-in', value('-i') + '.x', '-out', value('-i')], capture_output=True)
    entry = ['fd', database, nucleotide, r.stderr.decode('latin-1')]
    out = b''
else:
    database, query = open(value('-d')).read(), open(value('-i')).read()
    r = subprocess.run(['/usr/bin/blastall'] + a, capture_output=True)
    depth, lines = 0, []
    for line in r.stdout.decode('latin-1').splitlines():
        s = line.strip()
        if s.startswith('<?') or s.startswith('<!'):
            lines.append(s)
        elif s.startswith('</'):
            depth -= 1
            lines.append('  ' * depth + s)
        elif s.startswith('<') and '</' not in s and not s.endswith('/>'):
            lines.append('  ' * depth + s)
            depth += 1
        else:
            lines.append('  ' * depth + s)
    text = re.sub(r'<Hit_def>seq(\d+)</Hit_def>', r'<Hit_def>+==========+\1</Hit_def>', ''.join(x + '\n' for x in lines))
    text = re.sub(r'<BlastOutput_db>[^<]*</BlastOutput_db>', '<BlastOutput_db>data</BlastOutput_db>', text)
    entry = ['bl', database, query, value('-p') == 'blastn', r.returncode, text, r.stderr.decode('latin-1')]
    out = text.encode('latin-1')
open(os.environ['CF_LOG'], 'a').write(json.dumps(entry) + '\n')
sys.stdout.buffer.write(out)
sys.stderr.buffer.write(r.stderr)
sys.exit(r.returncode)
'''

DEBUG_LINE = re.compile(r'^(In in while loop|pt = ., ., st=\d)\n', re.M)


def blast_path(directory):
    '''The directory in front of PATH of the --blastpair runs, or None where BLAST or fasta34 is missing.'''
    fasta34 = os.environ.get('SEQERON_FASTA34') or shutil.which('fasta34')
    if not fasta34 or not os.path.exists('/usr/bin/legacy_blast') and not os.environ.get('SEQERON_BLAST_REAL'):
        return None
    os.mkdir(directory)
    for name in ('blastall', 'formatdb'):
        open(os.path.join(directory, name), 'w').write(BLAST_SHIM)
        os.chmod(os.path.join(directory, name), 0o755)
    open(os.path.join(directory, 'fasta34'), 'w').write('#!/bin/sh\nexec %s "$@"\n' % fasta34)
    os.chmod(os.path.join(directory, 'fasta34'), 0o755)
    return directory


def blast_sequences(rng, al, n):
    length = rng.randint(10, 24) if n >= 8 else rng.randint(15, 70)
    seqs = family(rng, al, length, n)
    for i in range(n):
        x = rng.random()
        if x < 0.06:
            seqs[i] = ''.join(rng.choice(al) for _ in range(rng.randint(2, 6)))  # shorter than a word
        elif x < 0.16:
            seqs[i] = ''.join(rng.choice(al) for _ in range(rng.randint(15, 50)))  # unrelated: no hit of another sequence
        elif x < 0.30:
            seqs[i] = seqs[i] + ''.join(rng.choice(al) for _ in range(rng.randint(3, 12))) + seqs[(i + 1) % n]  # several HSPs
        elif x < 0.34:
            seqs[i] = rng.choice(al) * rng.randint(10, 30)  # low complexity: the filter of BLAST can leave no hit at all
    return seqs


def blast_case(path, k):
    rng = random.Random(23000 + k)
    al = rng.choice([P, P, P, N, N])
    n = rng.choice([0, 1, 2, 2, 3, 3, 3, 3, 4, 4, 4, 5, 5, 6, 11, 13])
    if n >= 8 and rng.random() < 0.5:
        n = 4
    options = [['--maxiterate', '2'], ['--reorder'], ['--clustalout'], ['--op', '2'], ['--ep', '0.1'], ['--treeout'], ['--thread', '1'], ['--weighti', '0'], ['--weighti', '5'], ['--retree', '0'],
               ['--amino'] if al == P else ['--nuc'], ['--anysymbol'], ['--quiet'], ['--distout'], ['--large'], ['--lop', '-2'], ['--bl', '45'], ['--leavegappyregion'], ['--maxiterate', '1000'], ['--retree', '1']]
    args = ['--blastpair'] + sum(rng.sample(options, rng.choice([0, 0, 1, 1, 2])), [])
    seqs = blast_sequences(rng, al, n) if n else []
    text = fasta(seqs) if n else ''
    files = {}
    extra = rng.random()
    if n >= 2 and extra < 0.12:  # --add / --addfull to the input as an alignment
        width = max(map(len, seqs))
        text = fasta([s + '-' * (width - len(s)) for s in seqs])
        files = {'new': fasta(blast_sequences(rng, al, rng.choice([1, 2])))}
        args += [rng.choice(['--add', '--add', '--addfull', '--addprofile', '--addfragments']), 'new'] + rng.choice([[], [], ['--keeplength'], ['--mapout']])
    elif n >= 2 and extra < 0.22:  # --seed with an alignment of one or two sequences
        rows = blast_sequences(rng, al, rng.choice([1, 2]))
        width = max(map(len, rows))
        files = {'seed': fasta([s + '-' * (width - len(s)) for s in rows])}
        args += ['--seed', 'seed']

    def one():
        with tempfile.TemporaryDirectory() as home:
            os.mkdir(home + '/tmp')
            record = run_mafft('B%d' % k, 'blast', args, text, files, path_first=path, env_extra={'HOME': home})
            if record is None:
                return None
            err = record['err'].replace(home + '/tmp/', 'HOME/tmp/')
            err = re.sub(r'(query|data|fasta)-\d+', r'\1-<pid>', err)
            err = re.sub(r'localhompt = 0x[0-9a-f]+', 'localhompt = 0x0', err)
            err = re.sub(r'(line \d+: ) *\d+( Segm| Abort)', r'\1<pid>\2', err)
            record['errSha256'] = hashlib.sha256(err.encode('utf-8')).hexdigest()
            record['err'] = DEBUG_LINE.sub('', err)
            entries = record.pop('pair', [])
            record['blast'] = [e for e in entries if e[0] in ('fd', 'bl')]
            return record
    first, second = one(), one()

    def norm(r):
        return r['rc'], r['out'], re.sub(r'/tmp/[\w./]+', 'TMP', r['errSha256']), json.dumps(r['outfiles'], sort_keys=True), json.dumps(r['blast'])
    return first if first and second and norm(first) == norm(second) else None


def mpi_case(k):
    rng = random.Random(21000 + k)
    al, n = rng.choice([P, N]), rng.choice([0, 1, 2, 3, 3, 4, 5, 6])
    seqs = family(rng, al, rng.choice([8, 20, 45]), max(n, 1))[:n]
    pair = rng.choice([['--localpair'], ['--localpair'], ['--globalpair'], ['--globalpair'], ['--genafpair'], ['--6merpair'], []])
    tree = rng.choice([['--large'], ['--large'], ['--memsavetree'], ['--memsavetree'], []])
    options = [['--anysymbol'], ['--quiet'], ['--reorder'], ['--maxiterate', '2'], ['--retree', '1'], ['--thread', '0'], ['--clustalout'], ['--amino'] if al == P else ['--nuc'], ['--treeout'], ['--op', '2'], ['--weighti', '0'], ['--namelength', '5']]
    args = ['--mpi'] + pair + tree + sum(rng.sample(options, rng.choice([0, 0, 1, 1, 2])), [])
    files, text = {}, fasta(seqs) if seqs else ''
    if n >= 2 and rng.random() < 0.15:
        width = max(map(len, seqs))
        text = fasta([s + '-' * (width - len(s)) for s in seqs])
        files = {'new': fasta(family(rng, al, 12, 2), 'n')}
        args += ['--add', 'new']
    elif n >= 2 and rng.random() < 0.15:
        rows = family(rng, al, 12, 2)
        width = max(map(len, rows))
        files = {'seed': fasta([s + '-' * (width - len(s)) for s in rows], 'r')}
        args += ['--seed', 'seed']
    return stable('M%d' % k, 'mpi', args, text, files)


CODON_FILES = ['', '\n', '# only a comment\n', '   \n', 'aaa\n', 'aaa K\n', 'aaa K aaa\n', 'aaa K aaa K\n', 'aaa K aaa K 1\n', '# c\n\t\n', 'x\n', 'aaa K aaa K 1', '#\n#\n', 'aaa K aaa K 1\nggg\n']


def codon_case(k):
    rng = random.Random(22000 + k)
    base = ''.join(rng.choice(N) for _ in range(rng.choice([30, 45, 90])))
    files = {'new': fasta(family(rng, N, 12, 1), 'n'), 'codonpos.txt': ''.join('%d\n' % (i % 3 + 1) for i in range(len(base))), 'codonscore.txt': CODON_FILES[k % len(CODON_FILES)]}
    args = ['--6merpair', rng.choice(['--addfragments', '--addfull']), 'new', '--codonpos', 'codonpos.txt', '--codonscore', 'codonscore.txt']
    if k >= len(CODON_FILES):
        args += ['--thread', '1']  # the matrix is read in a thread: a fresh stack
    return stable('C%d' % k, 'codon', args, fasta([base, base]), files)


# ---------------------------------------------------------------------------------------------- degenerate inputs and the runs that the refusal inventory reached
# Each maker is a function of its seed. The sites that few inputs reach are generated from the seeds of SEEDS (below), which "--search" finds by trying 0, 1, 2, ...
HUGE = ['1e39', '1e38', '1e308', '-1e39', '1e400', '3e6', '1e7', 'inf']


def residues(rng, alphabet, length):
    return ''.join(rng.choice(alphabet) for _ in range(length))


def mutants(rng, alphabet, count, lengths, substitute=0.25, delete=0.08):
    base = residues(rng, alphabet, rng.choice(lengths))
    return [''.join(rng.choice(alphabet) if rng.random() < substitute else c for c in base if rng.random() > delete) or alphabet[0] for _ in range(count)]


def smoothing_make(rng):
    alphabet = rng.choice([P, N])
    rows = aligned(family(rng, alphabet, rng.choice([15, 20, 30]), rng.randint(2, 6)))
    added = []
    for _ in range(rng.choice([4, 8, 10, 12, 16])):
        core = mut(rng, rows[0].replace('-', ''), alphabet, 0.3, 0.08)
        added.append(residues(rng, alphabet, rng.randrange(0, 10)) + core + residues(rng, alphabet, rng.randrange(0, 10)))
    args = ['--add', 'new.fa', '--smoothing'] + rng.choice([[], [], ['--localpair'], ['--globalpair'], ['--genafpair'], ['--maxiterate', '2'], ['--retree', '1'], ['--nofft'], ['--keeplength'], ['--mapout'],
                                                            ['--reorder'], ['--op', '0.5'], ['--op', '4'], ['--ep', '1'], ['--large'], ['--clustalout']])
    return args, fasta(rows), {'new.fa': fasta(added, 'n')}


def longrow_make(rng):
    nuc = rng.random() < 0.5
    alphabet = N.upper() if nuc else P
    base = residues(rng, alphabet, 400)

    def piece(length):
        start = rng.randrange(0, 400 - length)
        s = base[start:start + length]
        return ''.join(rng.choice(alphabet) if rng.random() < 0.15 else c for c in s if rng.random() > 0.04) or alphabet[0]

    n = rng.choice([4, 5, 6])
    long_one = rng.randrange(60, 330)
    lengths = [rng.randrange(10, 130) for _ in range(n)]
    lengths[1] = long_one
    big = rng.random() < 0.5
    if big:
        lengths[n - 2] = rng.randrange(200, 390)
    seqs = [piece(x) for x in lengths]
    lines = ['4 5'] if big and n >= 5 else []
    lines += ['1 %d' % n, '2 %d' % n, '1 3']
    for x in range(2, n):
        if x == 3 or (x == 5 and lines[0] == '4 5'):
            continue
        lines.append('1 %d' % x)
    tree = ''.join('%s %.3f %.3f\n' % (line, rng.random(), rng.random()) for line in lines[:n - 1])
    return ['--treein', 't.txt'] + rng.choice([[], [], ['--retree', '1'], ['--op', '2.4']]), fasta(seqs), {'t.txt': tree}


def pickcrash_make(rng):
    n = rng.choice([4, 5, 6])
    alphabet = N.upper() if rng.random() < 0.5 else P
    base = residues(rng, alphabet, rng.choice([40, 80, 150, 300]))

    def copy():
        out = []
        for c in base:
            x = rng.random()
            if x < 0.05:
                continue
            if x < 0.10:
                out.append(rng.choice(alphabet) * rng.randrange(1, 6))
            out.append(rng.choice(alphabet) if rng.random() < 0.15 else c)
        return ''.join(out) or 'A'

    seqs = [copy() for _ in range(n)]
    # a tree whose later lines may name a sequence that an earlier line has joined to another one
    live, lines, gone = list(range(1, n + 1)), [], []
    for _ in range(n - 1):
        i, j = sorted(rng.sample(live, 2))
        if gone and rng.random() < 0.7:
            g = rng.choice(gone)
            a = rng.choice([i, j])
            if g != a:
                i, j = sorted([a, g])
        lines.append('%d %d %.3f %.3f' % (i, j, rng.random(), rng.random()))
        if j in live:
            live.remove(j)
            gone.append(j)
        elif i in live:
            live.remove(i)
            gone.append(i)
        if len(live) < 2:
            live = list(range(1, n + 1))
    return ['--treein', 't.txt', '--sparsepickup', str(rng.randrange(2, n + 1))], fasta(seqs), {'t.txt': ''.join(x + '\n' for x in lines)}


def parttree_make(rng, options, values, variants):
    alphabet = rng.choice([P, P, N.upper()])
    seqs = mutants(rng, alphabet, rng.randint(2, 9), [15, 40, 90])
    return [rng.choice(options), rng.choice(values)] + rng.choice(variants), fasta(seqs), {}


def splitcrash_make(rng):
    return parttree_make(rng, ['--op', '--op', '--op', '--ep'], HUGE, [['--parttree'], ['--parttree'], ['--parttree', '--retree', '3'], ['--parttree', '--reorder'], ['--parttree', '--treeout'], ['--dpparttree'], ['--parttree', '--retree', '1']])


def splitsingle_make(rng):
    return parttree_make(rng, ['--ep'], ['1e39', '1e38', '1e308', '1e400', '1e7', '3e6', 'inf'], [['--parttree'], ['--parttree'], ['--parttree', '--retree', '3'], ['--parttree', '--reorder']])


def splitaligned_make(rng):
    return parttree_make(rng, ['--op', '--op', '--ep'], HUGE, [['--parttree', '--retree', '3'], ['--parttree', '--retree', '4'], ['--parttree', '--retree', '3', '--reorder']])


def emptyref_make(rng):
    alphabet = 'ACGT' if rng.random() < 0.7 else P
    count, width = rng.choice([1, 1, 2, 3]), rng.choice([0, 0, 0, 1, 2])
    ref = ''.join('>r%d\n%s\n' % (i, rng.choice(['', '-' * width, residues(rng, alphabet, width)]) if width else rng.choice(['', '', '-', '--', '----'])) for i in range(count))
    new = ''.join('>n%d\n%s\n' % (i, residues(rng, alphabet, rng.choice([0, 1, 2, 3, 6, 10, 25, 60]))) for i in range(rng.choice([1, 1, 2, 3])))
    args = [rng.choice(['--addfragments', '--addfragments', '--add', '--addfull']), 'new.fa'] + rng.choice([[], [], ['--parttree'], ['--keeplength'], ['--reorder'], ['--6merpair'], ['--localpair'], ['--globalpair'], ['--multipair'],
                                                                                                          ['--keeplength', '--mapout'], ['--nofft'], ['--maxiterate', '2'], ['--smoothing'], ['--adjustdirection']])
    return args, ref, {'new.fa': new}


def direction_make(rng):
    count = rng.choice([1, 2, 2, 3, 4, 5, 8])
    base = residues(rng, 'ACGT', rng.choice([1, 2, 6, 12, 25, 60]))
    seqs = []
    for _ in range(count):
        s = ''.join(rng.choice('ACGT') if rng.random() < 0.15 else c for c in base if rng.random() > 0.1) or 'A'
        seqs.append(s[::-1].translate(str.maketrans('ACGT', 'TGCA')) if rng.random() < 0.3 else s)
    for i in rng.sample(range(count), min(count, rng.choice([1, 1, 1, 2, 3, 8]))):
        seqs[i] = rng.choice(['', '', '-', '---', 'N', 'NNNN'])
    files = {}
    args = ['--adjustdirectionaccurately'] + rng.choice([[], [], ['--localpair'], ['--maxiterate', '2'], ['--reorder'], ['--retree', '1'], ['--6merpair'], ['--clustalout']])
    if rng.random() < 0.25:
        files['new.fa'] = ''.join('>n%d\n%s\n' % (i, rng.choice(['', 'ACGTACGT', base, base[::-1], '-'])) for i in range(rng.choice([1, 2, 3])))
        args = [rng.choice(['--add', '--addfragments']), 'new.fa'] + args
    return args, fasta(seqs), files


def noresidue_make(rng):
    seqs = [rng.choice(['', '', '-', '---']) for _ in range(rng.choice([2, 2, 3, 4, 6]))]
    args = ['--maxiterate', rng.choice(['1', '2', '16', '1000'])] + rng.choice([[], ['--scoreout'], ['--retree', '1'], ['--reorder'], ['--clustalout'], ['--nofft'], ['--treeout'], ['--localpair'], ['--globalpair']])
    return args, fasta(seqs), {}


def memsave_make(rng):
    alphabet = rng.choice(['ACGT', P])
    seqs = mutants(rng, alphabet, rng.randint(2, 5), [4, 12, 21, 40], 0.3, 0.2)
    for i in rng.sample(range(len(seqs)), rng.choice([1, 1, 2])):
        seqs[i] = rng.choice(['', '-', '--', residues(rng, alphabet, 2)])
    args = ['--memsave'] + rng.choice([[], [], ['--retree', '1'], ['--clustalout'], ['--reorder'], ['--maxiterate', '2'], ['--op', '2']])
    return args, fasta(seqs), {}


def numopt_make(rng):
    alphabet = rng.choice([P, P, 'ACGT'])
    base = residues(rng, alphabet, rng.choice([15, 40, 90]))
    seqs = [''.join(rng.choice(alphabet) if rng.random() < 0.2 else c for c in base if rng.random() > 0.05) or alphabet[0] for _ in range(rng.randint(1, 6))]
    args = []
    for option in rng.sample(['--op', '--ep', '--exp', '--lop', '--lep', '--lexp', '--LOP', '--LEXP', '--weighti', '--groupsize', '--kappa'], rng.choice([1, 1, 2])):
        args += [option, rng.choice(['inf', '-inf', 'nan', 'NaN', '-nan', '-nan', '1e400', '-1e400', 'infinity', '1e39', '1e308', 'abc'])]
    if rng.random() < 0.4:
        args = ['--ep', rng.choice(['nan', '-nan', 'NaN', '1e39', '1e400'])] + rng.choice([[], ['--bl', '45'], ['--op', '2']])
    args += rng.choice([[], [], ['--localpair'], ['--globalpair'], ['--genafpair'], ['--maxiterate', '2'], ['--retree', '1'], ['--6merpair'], ['--parttree'], ['--clustalout']])
    return args, fasta(seqs), {}


def crashed(program):
    return lambda r: re.search(r'(Segmentation fault|Aborted) +"\$prefix/%s"' % program, r['err']) is not None


def said(words):
    return lambda r: words in r['err']


# group: (letter of the ids, maker, what a run of the site shows)
SITES = {
    'smoothing': ('SM', smoothing_make, said('hit[i].end = ')),
    'longrow': ('LR', longrow_make, lambda r: r['rc'] == 0),
    'pickcrash': ('PC', pickcrash_make, crashed('disttbfast')),
    'splitcrash': ('SC', splitcrash_make, crashed('splittbfast')),
    'splitsingle': ('SS', splitsingle_make, said('okashii, nyuko = 1')),
    'splitaligned': ('SA', splitaligned_make, said('Input sequences must be aligned')),
    'emptyref': ('ER', emptyref_make, crashed('addsingle')),
    'direction': ('DR', direction_make, crashed('makedirectionlist')),
    'noresidue': ('NR', noresidue_make, said('Warning: No sequence found.')),
    'memsave': ('MS', memsave_make, said('### cut2[i+1]=')),
    'numopt': ('NO', numopt_make, lambda r: True),
}

# the seeds of every group of SITES whose run shows the site (search(), "--search group"; "longrow": rows that reach behind the buffers of the FFT, found with the port)
SEEDS = {
    'smoothing': (
        '11 38 43 45 49 50 95 99 126 135 168 188 196 212 231 247 253 255 270 311 323 343 348 370 380 385 390 414 417 428 433 458 493 499 502 507 517 559 564 589 603 618 642 648 697 698 709 716 722 727 728 743 '
        '746 759 760 764 765 835 847 849 859 885 888 889 901 918 919 920 922 934 950 970 1004 1012 1022 1048 1057 1059 1066 1071 1088 1125 1137 1159 1165 1173 1182 1189 1200 1207 1214 1224 1241 1246 1286 1309 '
        '1311 1343 1349 1369 1374 1388 1389 1413 1415 1427 1441 1451 1463 1471 1476 1516 1517 1546 1553 1557 1561 1585 1592 1603 1619 1625 1671 1722 1738 1744 1778 1827 1881 1904 1924 1950 1954 1958 1987 2037 '
        '2040 2042 2048 2052 2078 2099 2122 2133 2141 2180 2192 2236 2264 2273 2305 2343 2344 2351 2352 2370 2390 2395 2398 2413 2494 2503 2514 2521 2526 2536 2547 2564 2609 2618 2639 2640 2652 2657 2716 2726 '
        '2729 2758 2768 2788 2789 2794 2799 2807 2815 2832 2864 2875 2935 2937 2984 3019 3025 3057 3058 3079 3101 3115 3127 3132 3146 3207 3211 3222 3223 3225 3282 3287 3289 3295 3301 3308 3341 3342 3344 3347 '
        '3350 3370 3392 3394 3406 3418 3443 3449 3450 3461 3465 3490 3517 3518 3521 3533 3539 3548 3578 3590 3597 3613 3649 3700'),
    'pickcrash': (
        '0 8 12 13 15 16 18 25 26 27 30 31 34 36 37 40 43 46 51 57 58 59 62 66 72 76 80 81 83 86 93 95 100 102 106 107 109 110 112 113 117 121 127 134 135 136 139 140 143 144 148 151 153 159 162 164 165 170 '
        '173 178 180 183 184 189 192 193 195 197 199 201 202 208 216 220 224 227 228 232 235 240 242 252 254 255 256 257 264 268 273 274 275 277 280 281 282 286 288 289 291 296 298 299 309 310 312 315 316 321 '
        '322 324 325 329 332 336 340 345 348 351 353 355 366 368 374 375 376 379 382 387 389 390 391 394 397 398 402 403 404 408 410 413 416 417 418 421 423 424 426 427 428 429 433 435 450 453 463 464 468 470 '
        '471 472 490 499 503 509 510 514 518 520 521 524 526 529 530 539 540 544 545 551 552 557 558 560 563 565 567 569 577 578 581 582 584 587 588 591 592 593 597 602 603 605 607 609 612 615 619 621 624 625 '
        '626 627 635 640 642 650 651 652 656 657 658 659 661 668 673 677 679 682 687 688 689 692 695 697 698 700 704 705 714 715 718 726'),
    'splitcrash': (
        '1 2 3 9 13 18 26 29 37 38 41 42 44 46 49 53 56 57 59 63 65 66 68 69 78 80 81 84 85 87 90 95 96 98 100 101 103 106 109 112 113 117 120 121 128 129 135 141 142 143 148 150 151 152 158 160 161 170 172 '
        '178 179 181 182 186 189 190 193 196 198 203 207 211 214 216 218 221 226 227 233 237 239 242 246 249 252 254 256 259 260 262 268 271 275 276 279 284 288 291 292 294 297 301 303 304 308 311 312 315 321 '
        '322 327 331 332 333 335 337 338 340 341 342 343 344 348 349 354 358 360 361 364 366 367 368 369 370 379 385 390 392 394 400 402 406 409 411 415 417 418 430 436 439 441 445 446 449 452 453 457 458 462 '
        '465 467 472 473 476 480 485 486 488 489 491 493 495 498 502 508 510 514 517 518 522 524 530 531 532 534 535 536 539 544 545 548 550 555 558 561 566 572 573 574 576 578 580 582 584 588 590 592 593 594 '
        '596 599 604 605 606 608 611 614 617 622 630 631 633 634 636 637 638 645 647 648 650 660 661 662 663 665 668 669 671 676 677'),
    'splitsingle': (
        '6 8 9 13 14 17 20 24 33 34 50 51 54 58 60 64 65 69 70 77 80 81 83 85 89 90 92 97 104 108 109 110 115 121 123 124 126 128 129 132 134 137 138 142 143 150 152 154 155 161 162 171 177 182 183 184 185 187 '
        '191 205 209 217 220 223 227 228 232 233 235 236 240 248 250 252 253 254 259 260 261 262 266 267 268 273 277 280 283 286 288 299 305 313 321 326 329 333 334 336 337 341 342 343 350 351 355 360 361 362 '
        '364 365 366 370 373 378 381 385 386 389 394 400 404 405 406 407 409 410 412 417 418 422 423 427 429 430 433 438 442 444 448 452 453 454 456 457 461 463 466 467 475 478 481 483 486 489 495 499 501 502 '
        '505 507 509 528 531 534 539 543 546 551 555 561 567 568 569 570 573 578 579 580 582 583 585 586 587 588 593 595 599 600 601 604 607 608 610 611 613 617 619 624 626 628 635 636 637 643 645 647 650 655 '
        '656 660 662 665 667 673 675 676 685 686 688 689 692 693 698 705 708 710 711 712 713 720 725 727 734 736 737 740 741 742 744 745'),
    'splitaligned': (
        '9 79 85 149 201 238 239 283 382 388 402 447 459 486 503 650 724 741 771 817 819 908 953 1068 1111 1229 1241 1248 1379 1382 1424 1474 1488 1520 1548 1611 1636 1660 1665 1731 1858 1859 1903 1924 2007 '
        '2012 2024 2055 2063 2080 2151 2212 2250 2275 2276 2282 2293 2325 2359 2388 2435 2545 2616 2650 2656 2699 2823 2843 2850 2903 2906 2919 2925 3004 3024 3071 3127 3131 3176 3203 3206 3223 3260 3264 3294 '
        '3346 3364 3445 3583 3601 3633 3657 3686 3745 3844 3917 3990 4023 4098 4126 4138 4164 4169 4187 4218 4253 4294 4315 4438 4516 4521 4539 4552 4564 4582 4613 4647 4708 4819 4823 4884 4928 5034 5064 5069 '
        '5071 5114 5168 5273 5291 5373 5449 5535 5701 5705 5722 5786 5792 5812 5887 5935 6040 6088 6089 6155 6247 6342 6367 6385 6386 6407 6425 6439 6441 6493 6534 6672 6687 6693 6805 6843 6881 6901 6971 7023 '
        '7024 7045 7062 7106 7112 7113 7141 7146 7172 7267 7298 7320 7358 7374 7382 7444 7622 7771 7848 7899 8093 8107 8109 8175 8218 8259 8281 8314 8328 8382 8429 8608 8666 8780 8782 8928 9045 9099 9163 9198 '
        '9282 9293 9344 9637 9649 9650 9653 9739 9748 9762 9784 9808 9810 9818 9851 9887 9923 10028 10034 10043 10081 10145 10160 10210 10275 10312 10380 10394 10407 10460 10471 10474 10503 10507 10523'),
    'emptyref': (
        '2 4 7 12 15 16 18 19 20 23 24 25 27 35 38 40 41 42 48 49 50 53 62 65 67 73 77 78 80 81 83 84 85 88 91 95 102 108 109 111 117 119 123 130 133 135 136 137 138 141 142 143 145 146 147 154 155 156 157 159 '
        '161 169 170 172 176 182 183 184 186 188 189 190 192 193 196 197 202 217 219 221 222 227 228 229 238 241 242 243 245 249 250 256 257 260 261 272 273 275 284 287 291 293 297 298 299 301 309 313 314 318 '
        '320 322 333 336 338 339 340 341 346 347 348 349 350 352 354 357 362 365 368 369 371 376 379 384 386 388 394 395 397 399 400 404 406 407 408 409 417 422 423 426 429 430 436 440 442 444 448 449 450 451 '
        '456 459 461 468 470 473 474 475 482 483 487 489 490 491 495 496 500 502 503 505 508 512 517 519 521 523 526 530 533 536 540 543 545 549 551 552 555 556 557 560 561 562 563 564 565 566 568 571 572 575 '
        '577 578 580 581 583 585 588 589 591 592 595 596 601 607 608 613 614 615 617 618 619 621 623 624 630 631 638 640 645 646'),
    'direction': (
        '14 16 26 36 54 55 57 62 65 73 80 85 87 92 101 104 106 107 134 140 157 159 160 172 179 183 185 198 199 201 209 211 214 216 220 222 225 226 230 236 239 251 257 261 262 264 265 286 291 292 293 295 298 '
        '301 307 311 312 314 315 323 324 341 346 355 356 373 385 387 388 390 397 398 400 406 407 411 412 423 433 440 443 449 451 453 459 470 496 499 507 513 516 523 528 537 556 557 558 559 566 567 568 570 573 '
        '579 589 604 606 611 614 616 617 629 633 647 656 657 658 660 665 674 685 686 687 693 698 701 705 714 715 717 721 730 742 745 749 759 761 766 776 784 788 792 794 804 806 809 813 820 822 825 827 833 836 '
        '837 846 864 871 872 873 875 881 884 886 888 889 893 899 905 911 912 916 919 924 925 928 934 940 945 957 965 978 981 987 992 994 1004 1009 1032 1035 1038 1045 1046 1062 1073 1081 1084 1087 1092 1095 '
        '1100 1102 1116 1124 1126 1135 1136 1141 1143 1146 1148 1162 1163 1178 1196 1206 1207 1208 1209 1216 1219 1220 1246 1249 1250 1255 1256 1274 1282 1288 1303 1305 1312 1322 1330 1341 1347 1349 1352 1363 '
        '1375'),
    'memsave': (
        '4 7 18 19 21 25 26 33 40 44 52 56 57 60 62 74 88 89 96 101 119 126 128 129 140 141 142 144 146 149 168 169 173 174 177 192 193 197 200 202 203 206 216 217 220 221 238 240 242 243 244 245 252 253 254 '
        '258 260 261 268 269 275 276 280 284 286 289 290 293 298 310 312 321 324 332 340 350 357 363 370 373 374 377 379 380 381 388 394 414 415 426 431 432 435 437 445 447 449 455 462 464 470 471 474 477 482 '
        '488 490 492 496 501 503 511 526 530 531 534 535 551 553 558 559 560 565 583 584 587 594 600 601 605 612 616 620 638 639 646 657 662 663 664 673 676 681 682 683 694 707 717 718 723 730 733 737 738 748 '
        '751 756 776 777 783 785 802 809 811 816 817 818 824 833 843 846 863 869 874 885 892 895 902 907 908 910 918 924 931 936 946 958 960 965 968 976 977 986 994 996 999 1001 1009 1010 1012 1017 1018 1027 '
        '1029 1030 1040 1047 1052 1062 1063 1069 1082 1089 1091 1092 1103 1105 1107 1109 1111 1128 1133 1136 1144 1150 1161 1167 1172 1173 1183 1189 1194 1198 1200 1203 1205 1206 1215 1222 1224'),
    'noresidue': range(240),
    'numopt': range(240),
    'longrow': (
        '1503 1513 1589 1645 1671 1819 1885 2023 2050 2062 2092 2178 2213 2296 2387 2452 2524 2557 2559 2677 2740 2770 2825 2926 2948 2973 3007 3015 3061 3146 3155 3156 3160 3197 3288 3363 3372 3392 3427 3436 '
        '3493 3630 3655 3676 3793 3826 3865 3871 3950 3967 3976 3982 4085 4122 4147 4424 4429 4466 4472 4508 4699 4776 4834 4911 4960 4964 5091 5100 5229 5289 5327 5389 5443 5483 5492 5494 5574 5668 5702 5725 '
        '5741 5755 5812 5853 5883 5885 5960 6016 6027 6095 6172 6195 6299 6343 6438 6440 6465 6468 6479 6683 6707 6813 6846 6875 6887 6941 6994 7000 7057 7176 7248 7294 7341 7475 7595 7599 7605 7611 7654 7682 '
        '7806 7825 7906 8108 8218 8252 8394 8405 8487 8507 8517 8565 8583 8638 8713 8863 8866 8916 8986 9004 9039 9104 9164 9166 9207 9280 9289 9440 9452 9469 9634 9697 9750 9759 9792 10077 10158 10159 10201 '
        '10336 10346 10365 10375 10423 10453 10465 10536 10541 10598 10744 10783 10816 10833 10909 11235 11261 11336 11372 11399 11598 11647 11651 11750 11893 12236 12333 12368 12563 12632 12646 12730 12808 '
        '12845 12889 12898 12947 12949 12953 13210 13258 13429 13474 13666 13699 13979 13990 14167 14228 14450 14523 14552 14563 14580 14618 14703 14831 14881 14918 14963 15001 15036 15037 15076 15101 15159 '
        '15189 15220 15238 15261 15495 15503 15525 15571 15621 15750 15791 15809 15836 15861 15950'),
}


def site_case(group, seed, twice=True):
    letters, make, _ = SITES[group]
    seed = int(seed)
    args, text, files = make(random.Random(12000 + seed if group == 'longrow' else '%s %d' % (group, seed)))
    run = stable if twice else run_mafft
    record = run('%s%d' % (letters, seed), group, args, text, files)
    if record and group == 'smoothing':
        record['err'] = re.sub(r'hit\[i\]\.end = -?\d+', 'hit[i].end = <int>', record['err'])
    return record


def search(group, wanted, start=0):
    """Prints the first `wanted` seeds, from `start`, whose run shows the site of the group."""
    found, seed = [], start
    with ThreadPoolExecutor(THREADS) as ex:
        while len(found) < wanted and seed < start + 200000:
            block = range(seed, seed + 500)
            for k, record in zip(block, ex.map(lambda k: site_case(group, k, False), block)):
                if record and SITES[group][2](record):
                    found.append(k)
            seed += 500
            print(group, len(found), 'of', seed - start, file=sys.stderr, flush=True)
    print(json.dumps({group: found[:wanted]}))


TWICE = [equals_case, treefile_case, zeronode_case, emptyseq_case, scores_case, pickup_case, anchors_case, mergefar_case, lefttree_case, mpi_case]
TWICE_COUNT = 240


def hide_rnaalifold(directory):
    """The --rnaalifold cases record an installation without the package vienna-rna: where it is installed, every directory of PATH that holds RNAalifold is replaced by links to its other programs (the order of PATH stays)."""
    if not shutil.which('RNAalifold'):
        return
    os.mkdir(directory)
    path = os.environ['PATH'].split(':')
    for k, entry in enumerate(path):
        if not os.path.exists(os.path.join(entry, 'RNAalifold')):
            continue
        path[k] = os.path.join(directory, str(k))
        os.mkdir(path[k])
        for name in os.listdir(entry):
            if name != 'RNAalifold':
                os.symlink(os.path.join(entry, name), os.path.join(path[k], name))
    os.environ['PATH'] = ':'.join(path)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == '--search':
        search(sys.argv[2], int(sys.argv[3]))
        return
    out_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(DATA, 'mafft_wp117_oracle.jsonl.gz')
    with tempfile.TemporaryDirectory() as td:
        hide_rnaalifold(os.path.join(td, 'path'))
        binaries = os.path.join(td, 'bin')
        make_binaries(binaries)
        man_dir = os.path.join(td, 'man')
        os.mkdir(man_dir)
        open(man_dir + '/man', 'w').write('#!/bin/sh\necho "man: $# argument(s): $*"\necho "note on stderr" >&2\nexit 3\n')
        os.chmod(man_dir + '/man', 0o755)
        sets = dash_sets()
        jobs = ([lambda k=k: xinsi_case(binaries, k) for k in range(240)]
                + [lambda k=k: wrapper_case(binaries, k) for k in range(80)]
                + [lambda k=k: merge_case(binaries, k) for k in range(80)]
                + [lambda k=k: dash_case(binaries, sets, k) for k in range(60)]
                + [lambda k=k: add_case(binaries, k) for k in range(90)]
                + [lambda k=k: man_case(man_dir, k) for k in range(20)]
                + [lambda k=k: atoi_case(binaries, k) for k in range(220)]
                + [lambda k=k: codon_case(k) for k in range(2 * len(CODON_FILES))]
                + [lambda k=k, case=case: case(k) for case in TWICE for k in range(TWICE_COUNT)]
                + [lambda group=group, seed=seed: site_case(group, seed) for group in SITES for seed in (SEEDS[group].split() if isinstance(SEEDS[group], str) else SEEDS[group])])
        blast = blast_path(os.path.join(td, 'blast'))
        if blast:
            jobs += [lambda k=k: blast_case(blast, k) for k in range(340)]
        else:
            print('the group blast is left out: it needs the package ncbi-blast+-legacy and fasta34 (SEQERON_FASTA34)', file=sys.stderr)
        with ThreadPoolExecutor(THREADS) as ex:
            rows = list(ex.map(lambda job: job(), jobs))
        # the pseudo terminal cases run one at a time (os.setsid / TIOCSCTTY)
        rows += [wizard_case(k) for k in range(90)]
    rows = [r for r in rows if r]
    with gzip.GzipFile(out_path, 'wb', mtime=0) as f:
        for r in rows:
            f.write((json.dumps(r, sort_keys=True) + '\n').encode('utf-8'))
    counts = {}
    for r in rows:
        counts[r['group']] = counts.get(r['group'], 0) + 1
    print('written', len(rows), counts, os.path.getsize(out_path), 'bytes', file=sys.stderr)


if __name__ == '__main__':
    main()
