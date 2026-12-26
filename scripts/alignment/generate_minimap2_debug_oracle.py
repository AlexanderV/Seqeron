#!/usr/bin/env python3
"""R15-8a (B09 WP108b) oracle: the debug lines of minimap2 2.26 on the standard error, compared with the installed minimap2 (apt, 2.26-r1175).

Every oracle line is {"set": group, "args": [...], "files": {name: text}, "stdout": ..., "stderr": <normalised, see below>, "exit": rc}. The test feeds `args` and `files` to Minimap2Program.Run and compares the standard output and the
standard error normalised with `Minimap2Log.Normalize` (the port's own normaliser).
Groups (default 330 rows each, seed 20261209; every command line has `-t 1`, as the program forces for --print-seeds and --print-aln-seq):
  print_seeds  - `--print-seeds` (RS / SD lines of mm_map_frag, the CN lines, QR / QM / QT): presets, -k / -w / -H / -f / -U / -N / -p / -g / -r / -T / --q-occ-frac, queries of every kind (exact, mutated, reverse strand, chimeric, repeats, short, N-rich,
                 lower case, unrelated), paired reads (two files, --frag=yes, --no-pairing), -K mini-batches, -I parts and --split-prefix
  print_chains - `--print-chains` (CN lines), the same inputs, with -c / -a / --cs
  print_aln_seq - `--print-aln-seq` (the "===> q=..." blocks of mm_align_pair with both sequences, the score and the CIGAR), always with -c or -a; splice and short-read presets, -A / -B / -O / -E / -z / -r / --end-bonus / --cap-sw-mem / --score-N
  print_qname  - `--print-qname` (QR / QM / QT): the kalloc counters of the thread-local allocator after every query, small and long queries (the long ones need more than one 8 MB core), -c / -a / --cs, several reads per batch, -K batches
  no_kalloc    - `--no-kalloc` alone and with --print-qname / --print-seeds / --print-chains / --print-aln-seq (no allocator: no QM line), with --cs (the output buffer's allocator)
  cap_kalloc   - `--cap-kalloc N` (0, negative, 1, 100k, 1m, 8m, 9m, 16m, 1g ...) with --print-qname: the "reset thread-local memory" warning and the counters of the reads after it
Normalisation of the standard error (the same as `Minimap2Log.Normalize` of the port): `[M::stage::<seconds>*<cpu/real>]` -> `[M::stage::T*C]`, the last line -> `Real time: T sec; CPU: T sec; Peak RSS: M GB`, `QT<TAB>name<TAB>thread<TAB>seconds` ->
`QT<TAB>name<TAB>thread<TAB>T`, and for a run whose first index part has no minimizer every `mid_occ = N` -> `mid_occ = H`.
Every row is run twice and the normalised results are compared; a row whose two runs differ is dropped and counted on the standard error.
Usage: python3 scripts/alignment/generate_minimap2_debug_oracle.py [per_group=330] > minimap2_debug_oracle.jsonl      (needs minimap2 2.26 on PATH)
"""
import json, os, random, re, shutil, subprocess, sys, tempfile
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from minimap2_oracle_lib import Gen, fasta, fastq, revcomp

g = Gen(20261209)
rnd = g.rnd
DROPPED = {'n': 0}


def normalize(err):
    err = re.sub(r'\[M::(\w+)::\d+\.\d{3}\*\d+\.\d{2}\]', r'[M::\1::T*C]', err)
    err = re.sub(r'Real time: \d+\.\d{3} sec; CPU: \d+\.\d{3} sec; Peak RSS: \d+\.\d{3} GB', 'Real time: T sec; CPU: T sec; Peak RSS: M GB', err)
    err = re.sub(r'^QT\t([^\t\n]*)\t(\d+)\t\d+\.\d{6}$', r'QT\t\1\t\2\tT', err, flags=re.M)
    lines = err.split('\n')
    first = next((i for i, l in enumerate(lines) if l.startswith('[M::mm_mapopt_update::T*C] mid_occ = ')), -1)
    if first >= 0:
        stat = next((i for i in range(first, len(lines)) if lines[i].startswith('[M::mm_idx_stat::T*C] distinct minimizers: ')), -1)
        if stat >= 0 and lines[stat].startswith('[M::mm_idx_stat::T*C] distinct minimizers: 0 ('):
            lines = ['[M::mm_mapopt_update::T*C] mid_occ = H' if l.startswith('[M::mm_mapopt_update::T*C] mid_occ = ') else l for l in lines]
    return '\n'.join(lines)


def run_once(args, files):
    d = tempfile.mkdtemp()
    try:
        for n, t in files.items():
            with open(os.path.join(d, n), 'wb') as f:
                f.write(t.encode('utf-8', 'surrogateescape'))
        p = subprocess.run(['minimap2'] + args, capture_output=True, cwd=d)
        return p.stdout.decode('utf-8', 'surrogateescape'), normalize(p.stderr.decode('utf-8', 'surrogateescape')), p.returncode
    finally:
        shutil.rmtree(d)


def emit_row(out, group, args, files):
    r1 = run_once(args, files)
    r2 = run_once(args, files)
    if r1 != r2:
        DROPPED['n'] += 1
        return False
    stdout, stderr, rc = r1
    if rc not in (0, 1):
        return False
    out.write(json.dumps({'set': group, 'args': args, 'files': files, 'stdout': stdout, 'stderr': stderr, 'exit': rc}) + '\n')
    return True


# ------------------------------------------------------------------------------------------------------------------ inputs

def make_ref(big=False):
    n_seq = rnd.choice([1, 1, 1, 2, 2, 3, 4]) if not big else 1
    seqs, names = [], []
    for i in range(n_seq):
        r = rnd.random()
        if big:
            n = rnd.randint(18000, 40000)
        else:
            n = rnd.randint(80, 600) if r < 0.15 else rnd.randint(600, 3000) if r < 0.92 else rnd.randint(3000, 6000)
        s = g.rseq(n, hp=rnd.random() < 0.3)
        if rnd.random() < 0.3 and n > 400:
            unit = s[:rnd.randint(20, 120)]
            pos = rnd.randrange(n // 2)
            s = s[:pos] + unit * rnd.randint(3, 8) + s[pos:]
        if seqs and rnd.random() < 0.25 and len(seqs[-1]) > 200:
            s = seqs[-1][rnd.randint(0, 50):rnd.randint(150, len(seqs[-1]))] + s       # shared sequence between targets: frequent minimizers, several chains
        if rnd.random() < 0.15:
            c = list(s)
            for _ in range(rnd.randint(1, 3)):
                a = rnd.randrange(len(c) - 10)
                for j in range(a, min(len(c), a + rnd.randint(1, 20))):
                    c[j] = 'N'
            s = ''.join(c)
        if rnd.random() < 0.08:
            s = s.lower()
        seqs.append(s)
        names.append('ctg%d' % i + (' some description' if rnd.random() < 0.2 else ''))
    width = rnd.choice([None, None, 60, 70])
    return fasta(names, seqs, width), names, seqs


def read_of(seqs, big=False, kind=None):
    cand = [s for s in seqs if len(s) > 150]
    kind = kind or rnd.choice(['exact', 'mut', 'mut', 'mut', 'rev', 'chimera', 'inverted', 'repeat', 'random', 'short', 'nrich', 'longindel', 'lower'])
    if not cand:
        return g.rseq(rnd.randint(30, 200))
    s = rnd.choice(cand).upper().replace('U', 'T')
    if big:
        a = rnd.randrange(len(s) // 3)
        q = s[a:a + rnd.randint(len(s) // 3, len(s) - a)]
        q = g.mutate(q, rnd.choice([0.03, 0.08, 0.15]), True)
        return revcomp(q) if rnd.random() < 0.3 else q
    ln = rnd.randint(60, min(1500, len(s)))
    a = rnd.randrange(len(s) - ln + 1)
    q = s[a:a + ln]
    if kind == 'exact':
        return q
    if kind == 'mut':
        return g.mutate(q, rnd.choice([0.01, 0.05, 0.1, 0.15]), False)
    if kind == 'rev':
        return revcomp(g.mutate(q, rnd.choice([0.0, 0.02, 0.08]), False))
    if kind == 'chimera':
        b = rnd.randrange(len(s) - ln + 1)
        return q[:ln // 2] + s[b:b + ln // 2]
    if kind == 'inverted':
        return q[:ln // 2] + revcomp(q[ln // 2:])
    if kind == 'repeat':
        return (q[:rnd.randint(20, 80)] * rnd.randint(3, 10))[:rnd.randint(150, 800)]
    if kind == 'random':
        return g.rseq(rnd.randint(30, 800))
    if kind == 'short':
        return q[:rnd.randint(1, 30)]
    if kind == 'nrich':
        return g.with_n(q, rnd.randint(5, max(6, ln // 5)))
    if kind == 'longindel':
        return g.mutate(q, 0.06, True)
    return q.lower()


def reads_file(seqs, n, fq=False, big=False, names=None, suffix=''):
    reads = []
    for k in range(n):
        q = read_of(seqs, big)
        if q:
            reads.append(((names[k] if names else 'read%d' % k) + suffix, q))
    if fq:
        return fastq([(nm, q, g.quals(len(q))) for nm, q in reads])
    return fasta([nm for nm, _ in reads], [q for _, q in reads])


PRESETS = ['map-ont', 'map-pb', 'map-hifi', 'ava-ont', 'ava-pb', 'asm5', 'asm10', 'asm20', 'sr', 'splice', 'splice:hq', 'map10k', 'map-ccs']


def mapping_options(cigar):
    args = []
    if rnd.random() < 0.35:
        args += ['-x', rnd.choice(PRESETS)]
    for opt, vals, p in [('-k', ['8', '10', '12', '15', '19', '21'], 0.2), ('-w', ['3', '5', '10', '15', '25'], 0.2), ('-f', ['0.001', '0.01', '0.1'], 0.1), ('-U', ['2,50', '5,100'], 0.05),
                         ('-N', ['0', '1', '3', '10'], 0.15), ('-p', ['0.1', '0.5', '0.9'], 0.1), ('-g', ['100', '500', '2000'], 0.1), ('-r', ['100', '300,2000', '1000'], 0.12),
                         ('-n', ['1', '2', '5'], 0.1), ('-m', ['20', '40', '100'], 0.1), ('-s', ['30', '60', '120'], 0.1), ('-z', ['50', '200,50', '800,100'], 0.12),
                         ('-A', ['1', '2', '3'], 0.1), ('-B', ['2', '4', '8'], 0.1), ('-O', ['2,16', '4,24', '6,30'], 0.1), ('-E', ['1,0', '2,1', '3,2'], 0.1),
                         ('-T', ['5', '20', '40'], 0.05), ('--q-occ-frac', ['0.01', '0.1', '0.5'], 0.05), ('--end-bonus', ['0', '5', '20'], 0.05), ('--score-N', ['0', '2', '5'], 0.05),
                         ('--cap-sw-mem', ['1k', '100k', '10m'], 0.05), ('--max-chain-skip', ['5', '25', '100'], 0.05), ('--min-dp-len', ['10', '200'], 0.05)]:
        if rnd.random() < p:
            args += [opt, rnd.choice(vals)]
    for flag, p in [('-H', 0.08), ('-X', 0.03), ('--for-only', 0.04), ('--rev-only', 0.04), ('--qstrand', 0.03), ('--secondary=no', 0.08), ('--no-long-join', 0.05), ('--eqx', 0.04), ('-Y', 0.03), ('--MD', 0.05), ('--no-end-flt', 0.03)]:
        if rnd.random() < p and (cigar or flag in ('-H', '-X', '--for-only', '--rev-only', '--qstrand', '--secondary=no', '--no-long-join')):
            args.append(flag)
    if cigar:
        args.append(rnd.choice(['-c', '-c', '-c', '-a', '--cs', '-c']))
    elif rnd.random() < 0.3:
        args.append(rnd.choice(['-c', '-a', '--cs']))
    return args


def base_case(group, cigar, big=False, extra=None, mode=None):
    """A reference and one or more query files, the command line `-t 1 [options] [extra] r.fa q.fa ...`."""
    text, names, seqs = make_ref(big)
    files = {'r.fa': text}
    args = ['-t', '1'] + mapping_options(cigar) + (extra or [])
    fq = rnd.random() < 0.2
    mode = mode or rnd.choice(['single'] * 6 + ['multi', 'pair', 'frag', 'k', 'parts', 'split', 'nopair'])
    qf = ['q.fa']
    nreads = 1 if big else rnd.randint(1, 5)
    files['q.fa'] = reads_file(seqs, nreads, fq, big)
    if mode == 'multi' and not big:
        files['q2.fa'] = reads_file(seqs, rnd.randint(1, 3), fq)
        qf = ['q.fa', 'q2.fa']
    elif mode in ('pair', 'nopair') and not big and any(len(s) > 600 for s in seqs):
        s = rnd.choice([x for x in seqs if len(x) > 600]).upper().replace('U', 'T')
        frs = []
        for k in range(rnd.randint(1, 3)):
            a = rnd.randint(0, len(s) - 500)
            frag = s[a:a + rnd.randint(250, 500)]
            frs.append(('fr%d' % k, g.mutate(frag[:150], 0.01, False), g.mutate(revcomp(frag)[:150], 0.01, False)))
        qa, qb = [(n + '/1', a) for n, a, b in frs], [(n + '/2', b) for n, a, b in frs]
        mk = (lambda rs: fastq([(n, q, g.quals(len(q))) for n, q in rs])) if fq else (lambda rs: fasta([n for n, _ in rs], [q for _, q in rs]))
        files['q.fa'], files['q2.fa'] = mk(qa), mk(qb)
        qf = ['q.fa', 'q2.fa']
        if '-x' not in args:
            args = ['-t', '1', '-x', 'sr'] + args[2:]
        if mode == 'nopair':
            args.append('--no-pairing')
    elif mode == 'frag' and not big:
        items = []
        for k in range(rnd.randint(1, 3)):
            q = read_of(seqs, False, 'exact')
            for j in range(rnd.randint(1, 3)):
                items.append(('rd%d' % k, q[j * 20:j * 20 + 120] or q))
        files['q.fa'] = fasta([n for n, _ in items], [q for _, q in items])
        args.append('--frag=yes')
    elif mode == 'k' and not big:
        files['q.fa'] = reads_file(seqs, rnd.randint(3, 8), fq)
        args += ['-K', rnd.choice(['1', '100', '300', '600', '1k'])]
    elif mode == 'parts':
        args += ['-I', rnd.choice(['1', '300', '1k', '3k'])]
    elif mode == 'split':
        args = [a for a in args if a not in ('--cs', '--MD')]
        args += ['-I', rnd.choice(['1', '500', '1k', '3k']), '--split-prefix', 'sp']
        if '-c' not in args and '-a' not in args:
            args.append('-c')
    return args + ['r.fa'] + qf, files


# ------------------------------------------------------------------------------------------------------------------ groups

def case_print_seeds(out):
    args, files = base_case('print_seeds', rnd.random() < 0.4)
    args = ['--print-seeds'] + args
    return emit_row(out, 'print_seeds', args, files)


def case_print_chains(out):
    args, files = base_case('print_chains', rnd.random() < 0.6)
    args = ['--print-chains'] + args
    return emit_row(out, 'print_chains', args, files)


def case_print_aln_seq(out):
    args, files = base_case('print_aln_seq', True)
    if not any(a in args for a in ('-c', '-a', '--cs')):
        args = ['-c'] + args
    args = ['--print-aln-seq'] + args
    return emit_row(out, 'print_aln_seq', args, files)


def case_print_qname(out):
    big = rnd.random() < 0.05
    args, files = base_case('print_qname', rnd.random() < 0.6, big, mode=None if not big else 'single')
    args = ['--print-qname'] + args
    return emit_row(out, 'print_qname', args, files)


def case_no_kalloc(out):
    big = False
    args, files = base_case('no_kalloc', rnd.random() < 0.6, big, mode=None if not big else 'single')
    extra = rnd.choice([[], ['--print-qname'], ['--print-qname'], ['--print-seeds'], ['--print-chains'], ['--print-aln-seq'], ['--cs'], ['--print-qname', '--cs'], ['--print-qname', '-c']])
    args = ['--no-kalloc'] + extra + args
    return emit_row(out, 'no_kalloc', args, files)


def case_cap_kalloc(out):
    big = rnd.random() < 0.05
    args, files = base_case('cap_kalloc', rnd.random() < 0.6, big, mode=None if not big else 'single')
    val = rnd.choice(['0', '-1', '1', '1000', '100k', '1m', '4m', '8m', '8388608', '9m', '16m', '17m', '64m', '1g', '1000000000', '300m'])
    args = ['--cap-kalloc', val, '--print-qname'] + args
    return emit_row(out, 'cap_kalloc', args, files)


GROUPS = [('print_seeds', case_print_seeds), ('print_chains', case_print_chains), ('print_aln_seq', case_print_aln_seq), ('print_qname', case_print_qname), ('no_kalloc', case_no_kalloc), ('cap_kalloc', case_cap_kalloc)]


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
    print('dropped (unstable): %d' % DROPPED['n'], file=sys.stderr)


if __name__ == '__main__':
    main()
