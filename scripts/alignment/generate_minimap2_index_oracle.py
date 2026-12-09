#!/usr/bin/env python3
"""R15-8 (B09 WP107) oracle: the index file of minimap2 2.26 (`-d`: mm_idx_dump, reading a prebuilt index: mm_idx_load) and the `[M::...]` progress log of the program, compared with the installed minimap2 (apt, 2.26-r1175).

Every oracle line is {"set": group, "args": [...], "files": {name: text}, "stdout": ..., "stderr": <normalised, see below>, "exit": rc, "outfiles": {name: text},
"mmi": {name: {"size", "sha256", "gz"}}} where "gz" (base64 of the gzip of the bytes) is present when the file is small, so that part of the rows compares the index BYTES directly and every row compares the
SHA-256 of the whole file. Files whose name ends in .mmi are binary: written by the generator ("mmi_in" rows) or by the program.
Groups (default 330 rows each, seed 20261231):
  idx_dump  - `minimap2 [options] -d out.mmi ref.fa [query.fa]`: presets, -k -w -H, --bucket-bits, -I (several parts in one file), --idx-no-seq, references with several sequences / N / IUPAC / lower case / repeats / empty
              sequences / long and non-ASCII names, with and without queries, -v levels, -c / -a with --idx-no-seq (the error); the file, the standard output, the standard error and the exit status
  idx_load  - an index built by the program (the "pre" command line), optionally altered ("mods": truncation to the header, junk appended, two indexes joined, a file shorter than the magic number), then used as the reference of the main command line:
              mapping options, -k / -w / -H that differ from the index (the "overridden" warning), multi-part indexes (-I; no @SQ lines, --split-prefix), -d (re-dump of the loaded index), --idx-no-seq indexes with -c (the error), no query file.
              "eq_fasta" is true when the program maps from the .mmi exactly as from the FASTA (standard output equal)
  log_lines - the whole standard error at the default verbosity for mapping runs: -K mini-batches (one "mapped N sequences" line per batch), paired reads, fragment mode, several query files, -I parts, --split-prefix, --junc-bed, --alt,
              duplicate names, empty names, malformed FASTQ, files of different length, missing query files, -v 0..3, -N 0, invalid -R, -o FILE
Normalisation of the standard error (the same as `Minimap2Log.Normalize` of the port): `[M::stage::<seconds>*<cpu/real>]` -> `[M::stage::T*C]`, the last line -> `Real time: T sec; CPU: T sec; Peak RSS: M GB`, and for a run whose first index part
has no minimizer (`distinct minimizers: 0`) every `mid_occ = N` -> `mid_occ = H`: mm_idx_cal_max_occ reads element 0 of an empty array that was never written (valgrind: uninitialised value; the same command line gives 10 or 1000000 on different runs).
Every row is run twice and the normalised results (and the index bytes) are compared; a row whose two runs differ is run twice again with `-t 1` (the order of a warning of the reader against the "mapped" line of the previous batch depends on
the threads), and a row that is still not equal is dropped and counted on the standard error (an index part without minimizers followed by more parts makes mid_occ of all later parts uninitialised memory).
Usage: python3 scripts/alignment/generate_minimap2_index_oracle.py [per_group=330] > minimap2_index_oracle.jsonl      (needs minimap2 2.26 on PATH)
"""
import base64, gzip, hashlib, json, os, random, re, shutil, subprocess, sys, tempfile
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from minimap2_oracle_lib import Gen, fasta, fastq, revcomp

g = Gen(20261231)
rnd = g.rnd
DROPPED = {'n': 0}


def normalize(err):
    err = re.sub(r'\[M::(\w+)::\d+\.\d{3}\*\d+\.\d{2}\]', r'[M::\1::T*C]', err)
    err = re.sub(r'Real time: \d+\.\d{3} sec; CPU: \d+\.\d{3} sec; Peak RSS: \d+\.\d{3} GB', 'Real time: T sec; CPU: T sec; Peak RSS: M GB', err)
    lines = err.split('\n')
    first = next((i for i, l in enumerate(lines) if l.startswith('[M::mm_mapopt_update::T*C] mid_occ = ')), -1)
    if first >= 0:
        stat = next((i for i in range(first, len(lines)) if lines[i].startswith('[M::mm_idx_stat::T*C] distinct minimizers: ')), -1)
        if stat >= 0 and lines[stat].startswith('[M::mm_idx_stat::T*C] distinct minimizers: 0 ('):
            lines = ['[M::mm_mapopt_update::T*C] mid_occ = H' if l.startswith('[M::mm_mapopt_update::T*C] mid_occ = ') else l for l in lines]
    return '\n'.join(lines)


def run_once(args, files, collect):
    """One run in a fresh directory: files are str (text) or bytes (binary). Returns (stdout, stderr normalised, rc, {name: bytes of the files the program made})."""
    d = tempfile.mkdtemp()
    try:
        for n, t in files.items():
            with open(os.path.join(d, n), 'wb') as f:
                f.write(t if isinstance(t, bytes) else t.encode('utf-8', 'surrogateescape'))
        p = subprocess.run(['minimap2'] + args, capture_output=True, cwd=d)
        made = {}
        for n in collect:
            fp = os.path.join(d, n)
            if os.path.exists(fp):
                made[n] = open(fp, 'rb').read()
        return p.stdout.decode('utf-8', 'surrogateescape'), normalize(p.stderr.decode('utf-8', 'surrogateescape')), p.returncode, made
    finally:
        shutil.rmtree(d)


READER_WARNINGS = ('failed to parse', 'empty sequence name', 'different number of records')


def stable(args, files, collect):
    """Run twice; returns (args, result) or None when no stable result exists. A run whose standard error holds a warning of the sequence reader is repeated with `-t 1`: with more threads the reader of the next batch
    (step 0 of the pipeline) runs while the previous batch is mapped and printed, so the order of that warning and of the "mapped N sequences" line is a race of the program."""
    candidates = [args]
    if '-t' not in args:
        candidates.append(['-t', '1'] + args)
    for a in candidates:
        r1 = run_once(a, files, collect)
        r2 = run_once(a, files, collect)
        if r1 != r2:
            continue
        if a is args and '-t' not in args and any(w in r1[1] for w in READER_WARNINGS):
            continue
        return a, r1
    DROPPED['n'] += 1
    return None


def mmi_record(data):
    z = gzip.compress(data, 9, mtime=0)
    rec = {'size': len(data), 'sha256': hashlib.sha256(data).hexdigest()}
    if len(z) <= 4096:
        rec['gz'] = base64.b64encode(z).decode()
    return rec


def text_files(files):
    return {n: t for n, t in files.items() if isinstance(t, str)}


def jsonable_files(files):
    return {n: (t if isinstance(t, str) else {'mmi': mmi_record(t)}) for n, t in files.items()}


def emit_row(out, group, args, files, extra=None):
    collect = sorted({a for a in args if a.endswith('.mmi')} | {'out.txt', 'o.paf'})
    res = stable(args, files, collect)
    if res is None:
        return False
    args, (stdout, stderr, rc, made) = res
    if rc not in (0, 1):
        return False
    outfiles = {n: b.decode('utf-8', 'surrogateescape') for n, b in made.items() if not n.endswith('.mmi')}
    mmi = {n: mmi_record(b) for n, b in made.items() if n.endswith('.mmi') and n not in files}
    row = {'set': group, 'args': args, 'files': jsonable_files(files), 'stdout': stdout, 'stderr': stderr, 'exit': rc, 'outfiles': outfiles, 'mmi': mmi}
    if extra:
        row.update(extra)
    out.write(json.dumps(row) + '\n')
    return True


# ------------------------------------------------------------------------------------------------------------------ inputs

def make_seq(n, kind):
    s = g.rseq(n, hp=rnd.random() < 0.3)
    if kind == 'n' and n > 30:
        c = list(s)
        for _ in range(rnd.randint(1, 4)):
            a = rnd.randrange(n - 10)
            for j in range(a, a + rnd.randint(1, 12)):
                c[j] = 'N'
        s = ''.join(c)
    elif kind == 'iupac' and n > 10:
        c = list(s)
        for _ in range(rnd.randint(1, 6)):
            c[rnd.randrange(n)] = rnd.choice('RYKMSWBDHVN')
        s = ''.join(c)
    elif kind == 'lower':
        s = s.lower() if rnd.random() < 0.5 else ''.join(ch.lower() if rnd.random() < 0.4 else ch for ch in s)
    elif kind == 'rna':
        s = s.replace('T', 'U')
    elif kind == 'repeat' and n > 200:
        unit = s[:rnd.randint(30, 120)]
        s = (unit * 6 + s)[:n + 100]
    return s


def make_ref(rich=True):
    """Returns (text, names, seqs)."""
    n_seq = rnd.choice([1, 1, 1, 2, 2, 3, 4, 6, 9]) if rich else rnd.choice([1, 2, 3])
    seqs, names = [], []
    for i in range(n_seq):
        r = rnd.random()
        n = rnd.choice([0, 3, 14, 15, 16, 28, 29, 40, 80]) if r < 0.12 else rnd.randint(120, 1800) if r < 0.9 else rnd.randint(2500, 6000)
        kind = rnd.choice(['plain'] * 6 + ['n', 'iupac', 'lower', 'rna', 'repeat'])
        s = make_seq(n, kind) if n else ''
        if seqs and rnd.random() < 0.15 and len(seqs[-1]) > 100:
            s = seqs[-1][rnd.randint(0, 20):] + s[:50]            # shared k-mers between sequences: minimizers that occur more than once
        seqs.append(s)
        nm = 'ctg%d' % i
        x = rnd.random()
        if x < 0.06:
            nm = 'dup'
        elif x < 0.10:
            nm = ''
        elif x < 0.14:
            nm = 'n' * rnd.choice([254, 255, 256, 257, 300])
        elif x < 0.18:
            nm = 'ctégß%d' % i
        elif x < 0.30:
            nm += ' some description %d' % i
        names.append(nm)
    width = rnd.choice([None, None, 50, 60, 70])
    nl = '\r\n' if rnd.random() < 0.05 else '\n'
    text = fasta(names, seqs, width).replace('\n', nl)
    if rnd.random() < 0.05:
        text = text.rstrip('\r\n')
    return text, names, seqs


def reads_of(seqs, n=None):
    reads = []
    cand = [s for s in seqs if len(s) > 100]
    for k in range(n or rnd.randint(1, 4)):
        if cand and rnd.random() < 0.85:
            s = rnd.choice(cand)
            a = rnd.randrange(len(s) - 80)
            q = g.mutate(s[a:a + rnd.randint(80, 600)].upper().replace('U', 'T'), rnd.choice([0.0, 0.01, 0.05, 0.1]), False)
            if rnd.random() < 0.4:
                q = revcomp(q)
        else:
            q = g.rseq(rnd.randint(30, 300))
        if q:
            reads.append(('read%d' % k, q))
    return reads


def query_file(seqs, fq=False, n=None):
    reads = reads_of(seqs, n)
    if fq:
        return fastq([(nm, q, g.quals(len(q))) for nm, q in reads])
    return fasta([nm for nm, _ in reads], [q for _, q in reads])


PRESETS = ['map-ont', 'map-pb', 'map-hifi', 'ava-ont', 'ava-pb', 'asm5', 'asm10', 'asm20', 'sr', 'splice', 'splice:hq', 'map10k', 'map-ccs']


def index_options():
    args = []
    if rnd.random() < 0.35:
        args += ['-x', rnd.choice(PRESETS)]
    if rnd.random() < 0.5:
        args += ['-k', str(rnd.choice([1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 15, 17, 19, 21, 24, 28]))]
    if rnd.random() < 0.5:
        args += ['-w', str(rnd.choice([1, 2, 3, 5, 8, 10, 15, 19, 25, 50, 100, 255]))]
    if rnd.random() < 0.25:
        args += ['-H']
    r = rnd.random()
    if r < 0.45:
        args += ['--bucket-bits', str(rnd.choice([0, 1, 2, 3, 4, 5, 6, 8, 10]))]
    elif r < 0.55:
        args += ['--bucket-bits', str(rnd.choice([12, 14, 16]))]
    if rnd.random() < 0.3:
        args += ['-I', rnd.choice(['100', '500', '1k', '2k', '3k', '8k', '20k'])]
    if rnd.random() < 0.12:
        args += ['--idx-no-seq']
    return args


# ------------------------------------------------------------------------------------------------------------------ groups

def case_idx_dump(out):
    text, names, seqs = make_ref(rich=rnd.random() < 0.7)
    files = {'r.fa': text}
    args = index_options()
    if rnd.random() < 0.15:
        args += [rnd.choice(['-c', '-a', '--cs'])]
    if rnd.random() < 0.1:
        args += ['-v', rnd.choice(['0', '1', '2'])]
    args += ['-d', 'i.mmi', 'r.fa']
    if rnd.random() < 0.45:
        files['q.fa'] = query_file(seqs)
        args.append('q.fa')
    return emit_row(out, 'idx_dump', args, files)


def mods_of(data, other):
    """Alterations of a real index that the program handles without undefined reads: (description, new bytes)."""
    r = rnd.random()
    if r < 0.08:
        return [{'op': 'truncate', 'n': 4}], data[:4]
    if r < 0.16:
        n = rnd.randint(5, 23)
        return [{'op': 'truncate', 'n': n}], data[:n]
    if r < 0.24:
        n = rnd.randint(1, 3)
        return [{'op': 'truncate', 'n': n}], data[:n]
    if r < 0.34:
        j = bytes(rnd.randrange(256) for _ in range(rnd.randint(1, 3)))
        return [{'op': 'append', 'hex': j.hex()}], data + j
    if r < 0.44:
        j = bytes(rnd.randrange(1, 256) for _ in range(rnd.randint(4, 40)))
        if j[:4] == b'MMI\x02':
            j = b'x' + j
        return [{'op': 'append', 'hex': j.hex()}], data + j
    if r < 0.52:
        j = b'MMI\x02' + bytes(rnd.randrange(256) for _ in range(rnd.randint(0, 19)))
        return [{'op': 'append', 'hex': j.hex()}], data + j
    if r < 0.62 and other is not None:
        return [{'op': 'join', 'with': 'other'}], data + other
    return [], data


def case_idx_load(out):
    text, names, seqs = make_ref(rich=rnd.random() < 0.7)
    files = {'r.fa': text, 'q.fa': query_file(seqs, fq=rnd.random() < 0.2)}
    pre = index_options()
    pre_args = pre + ['-d', 'i.mmi', 'r.fa']
    r = stable(pre_args, files, ['i.mmi'])
    if r is None or r[1][2] != 0 or 'i.mmi' not in r[1][3]:
        return False
    pre_args, (_, _, _, made) = r
    data = made['i.mmi']
    other_text, _, other_seqs = make_ref(rich=False)
    other = None
    if rnd.random() < 0.3:
        ro = stable(['-d', 'o.mmi', 'o.fa'], {'o.fa': other_text}, ['o.mmi'])
        if ro is not None and 'o.mmi' in ro[1][3]:
            other = ro[1][3]['o.mmi']
    mods, altered = mods_of(data, other)
    mfiles = dict(files)
    mfiles['i.mmi'] = altered
    if any(m['op'] == 'join' for m in mods):
        mods = [{'op': 'join', 'with': 'o.fa', 'args': ['-d', 'o.mmi', 'o.fa']}]
        mfiles['o.fa'] = other_text
    # the main command line: mapping options, indexing options that may differ from the index, -d (re-dump)
    main = []
    if rnd.random() < 0.3:
        main += ['-x', rnd.choice(PRESETS)]
    if rnd.random() < 0.3:
        main += ['-k', str(rnd.choice([10, 15, 19, 21]))]
    if rnd.random() < 0.3:
        main += ['-w', str(rnd.choice([5, 10, 20]))]
    if rnd.random() < 0.2:
        main += ['-H']
    main += rnd.choice([[], [], ['-c'], ['-a'], ['--cs'], ['-c', '--MD'], ['-N', '3'], ['-f', '0.001'], ['--secondary=no'], ['-p', '0.5'], ['-a', '-Y'], ['--split-prefix', 'sp'], ['--split-prefix', 'sp', '-a'], ['-x', 'sr', '-a'],
                        ['-c', '-x', 'asm5'], ['-U', '2,50'], ['-n', '2'], ['-m', '20']])
    if rnd.random() < 0.15:
        main += ['-d', 'j.mmi']
    qf = ['q.fa'] if rnd.random() > 0.15 else []
    if '--split-prefix' in main and not qf:
        main.remove('--split-prefix')
        main.remove('sp')
    margs = main + ['i.mmi'] + qf
    stab = stable(margs, mfiles, ['j.mmi'])
    if stab is None:
        return False
    margs, (stdout, stderr, rc, made2) = stab
    if rc not in (0, 1):
        return False
    row = {'set': 'idx_load', 'args': margs, 'pre': pre_args, 'files': jsonable_files({n: t for n, t in mfiles.items() if n != 'i.mmi'}), 'mods': mods, 'mmi_in': mmi_record(altered), 'stdout': stdout, 'stderr': stderr, 'exit': rc,
           'outfiles': {}, 'mmi': {n: mmi_record(b) for n, b in made2.items()}}
    # mapping from the FASTA: the main options without the index file, k / w / H taken from the header of the index (the program takes them from the index)
    if rc == 0 and not mods and qf:
        w, k, flag = (int.from_bytes(data[4 + 4 * i:8 + 4 * i], 'little') for i in (0, 1, 4))
        hpc_in_main = '-H' in main or any(a in ('map-pb', 'map10k', 'ava-pb') for a in main)
        if flag & 1 or not hpc_in_main:
            fa_args = [a for i, a in enumerate(main) if a not in ('-d', 'j.mmi')]
            fa_args = [a for a in fa_args if a != '-H'] + ['-k', str(k), '-w', str(w)] + (['-H'] if flag & 1 else [])
            fa = stable(fa_args + ['r.fa'] + qf, mfiles, [])
            row['eq_fasta'] = None if fa is None else fa[1][0] == stdout
            row['fasta_args'] = None if fa is None else fa[0]
    out.write(json.dumps(row) + '\n')
    return True


def case_log_lines(out):
    text, names, seqs = make_ref(rich=rnd.random() < 0.6)
    files = {'r.fa': text}
    args = []
    if rnd.random() < 0.3:
        args += ['-x', rnd.choice(PRESETS)]
    fq = rnd.random() < 0.3
    mode = rnd.choice(['single', 'single', 'multi', 'pair', 'frag', 'k', 'k', 'parts', 'split', 'junc', 'alt', 'bad', 'badref', 'unequal', 'missing', 'verbose', 'misc', 'dupnames', 'emptyname'])
    qf = ['q.fa']
    files['q.fa'] = query_file(seqs, fq, rnd.randint(1, 6))
    if mode == 'multi':
        files['q2.fa'] = query_file(seqs, fq, rnd.randint(1, 4))
        qf = ['q.fa', 'q2.fa']
    elif mode in ('pair', 'unequal') and any(len(s) > 600 for s in seqs):
        s = rnd.choice([x for x in seqs if len(x) > 600]).upper().replace('U', 'T')
        frs = []
        for k in range(rnd.randint(2, 5) if mode == 'unequal' else rnd.randint(1, 4)):
            a = rnd.randint(0, len(s) - 500)
            frag = s[a:a + rnd.randint(250, 500)]
            frs.append(('fr%d' % k, g.mutate(frag[:120], 0.01, False), g.mutate(revcomp(frag)[:120], 0.01, False)))
        qa, qb = [(n + '/1', a) for n, a, b in frs], [(n + '/2', b) for n, a, b in frs]
        if mode == 'unequal':
            qb = qb[:rnd.randint(0, len(qb) - 1)]
        mk = (lambda rs: fastq([(n, q, g.quals(len(q))) for n, q in rs])) if fq else (lambda rs: fasta([n for n, _ in rs], [q for _, q in rs]))
        files['q.fa'], files['q2.fa'] = mk(qa), mk(qb)
        qf = ['q.fa', 'q2.fa']
        args += ['-x', 'sr'] if '-x' not in args else []
    elif mode == 'frag':
        reads = reads_of(seqs, 3)
        items = []
        for n, q in reads:
            for j in range(rnd.randint(1, 3)):
                items.append((n, q[j * 20:j * 20 + 100] or q))
        files['q.fa'] = fasta([n for n, _ in items], [q for _, q in items])
        args += ['--frag=yes']
    elif mode == 'k':
        files['q.fa'] = query_file(seqs, fq, rnd.randint(4, 12))
        args += ['-K', rnd.choice(['1', '100', '300', '600', '1k', '2k'])]
        if rnd.random() < 0.3:
            args += ['--frag=yes']
    elif mode == 'parts':
        args += ['-I', rnd.choice(['1', '300', '1k', '3k'])]
    elif mode == 'split':
        args += ['-I', rnd.choice(['1', '500', '1k', '3k']), '--split-prefix', 'sp', rnd.choice(['-c', '-a'])]
    elif mode == 'junc':
        s0 = names[0].split()[0] if names and names[0] else 'ctg0'
        files['j.bed'] = '%s\t100\t300\tj1\t0\t+\n%s\t400\t500\tj2\t0\t-\n' % (s0, s0)
        args += ['-x', 'splice', '--junc-bed', 'j.bed']
    elif mode == 'alt':
        files['alt.txt'] = '%s\n' % (names[0].split()[0] if names and names[0] else 'ctg0')
        args += ['--alt', 'alt.txt', '-c']
    elif mode == 'bad':
        good = fastq([('g1', 'ACGT' * 25, 'I' * 100)])
        files['q.fa'] = good + '@bad\n' + 'ACGT' * 25 + '\n+\n' + 'I' * rnd.choice([50, 90]) + '\n' + good
        args += ['-K', rnd.choice(['1', '50', '500M'])]
    elif mode == 'badref':
        files['r.fa'] = '@a\n' + (seqs[0][:300] or 'ACGT' * 80) + '\n+\n' + 'I' * 300 + '\n@b\nACGTACGTAC\n+\nIII\n'
        if rnd.random() < 0.5:
            args += ['-I', '200']
    elif mode == 'missing':
        qf = ['q.fa', 'nofile.fa']
        if rnd.random() < 0.5:
            qf = ['nofile.fa', 'q.fa']
    elif mode == 'verbose':
        args += ['-v', rnd.choice(['0', '1', '2', '3', '4'])]
    elif mode == 'dupnames':
        files['r.fa'] = fasta(['dup', 'dup'], [g.rseq(300), g.rseq(300)])
        files['alt.txt'] = 'dup\n'
        args += rnd.choice([['--alt', 'alt.txt'], ['--junc-bed', 'nofile.bed'], ['--alt', 'alt.txt', '--junc-bed', 'nofile.bed']])
    elif mode == 'emptyname':
        files['q.fa'] = '>\n' + g.rseq(120) + '\n>q2\n' + g.rseq(100) + '\n'
        if rnd.random() < 0.5:
            files['r.fa'] = '>\n' + g.rseq(400) + '\n'
    else:
        args += ['-t', str(rnd.choice([1, 2, 4]))]
        args += rnd.choice([['-a'], ['-c'], ['-N', '0'], ['-R', '@RG\\tID:x'], ['-R', 'bad'], ['-o', 'out.txt'], ['--no-hash-name'], ['-a', '-R', '@RG\\tID:g1\\tSM:s'], ['--cs', '--MD'], ['-X'], ['--paf-no-hit'], ['-f', '100']])
    if mode != 'missing' and rnd.random() < 0.25:
        args += [rnd.choice(['-c', '-a', '--cs'])]
    return emit_row(out, 'log_lines', args + ['r.fa'] + qf, files)


GROUPS = [('idx_dump', case_idx_dump), ('idx_load', case_idx_load), ('log_lines', case_log_lines)]


def main():
    per = int(sys.argv[1]) if len(sys.argv) > 1 else 330
    out = sys.stdout
    for name, fn in GROUPS:
        n = 0
        tries = 0
        while n < per and tries < per * 6:
            tries += 1
            if fn(out):
                n += 1
        print('%s: %d rows (%d tries)' % (name, n, tries), file=sys.stderr)
    print('dropped (no stable result): %d' % DROPPED['n'], file=sys.stderr)


if __name__ == '__main__':
    main()
