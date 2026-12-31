#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt, -t 1) rows for B10 R40 (F4800-): every output file a user reads, byte for byte, of runs with and without --careful / --mismatch-correction.
Modes default / --sc / --isolate / --plasmid / --rna / --meta / --metaplasmid / --metaviral / --rnaviral; paired, single and mixed reads; --disable-rr; --trusted-contigs / --pacbio; genomes with repeats, coverage holes (N gaps) and a minor
haplotype with substitutions and indels (so that the mismatch corrector changes sequences).

usage:  python3 -I spades_r40_output_files_real.py OUT.jsonl.gz
"""
import gzip, json, os, random, shutil, subprocess, sys, tempfile

FILES = ['contigs.fasta', 'scaffolds.fasta', 'before_rr.fasta', 'assembly_graph.fastg', 'assembly_graph_with_scaffolds.gfa', 'assembly_graph_after_simplification.gfa', 'contigs.paths', 'scaffolds.paths',
         'transcripts.fasta', 'transcripts.paths', 'soft_filtered_transcripts.fasta', 'hard_filtered_transcripts.fasta', 'first_pe_contigs.fasta', 'strain_graph.gfa']


def rand(r, n): return ''.join(r.choice('ACGT') for _ in range(n))
def rc(s): return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def mutate(r, s, sub, indel):
    out = []
    for c in s:
        u = r.random()
        if u < sub: out.append(r.choice([b for b in 'ACGT' if b != c]))
        elif u < sub + indel: pass
        elif u < sub + 2 * indel: out += [c, r.choice('ACGT')]
        else: out.append(c)
    return ''.join(out)


def genome(r, kind):
    if kind == 'gaps':                       # repeats and short coverage holes: scaffolds with Ns
        reps = [rand(r, r.randint(90, 300)) for _ in range(2)]
        g = rand(r, r.randint(300, 600))
        for _ in range(r.randint(2, 4)):
            g += r.choice(reps) + rand(r, r.randint(150, 600))
        pieces, p = [], 0
        while p < len(g):
            e = min(len(g), p + r.randint(450, 900)); pieces.append(g[p:e]); p = e + r.choice([0, 3, 8, 15, 25])
        return [x for x in pieces if len(x) >= 320], g
    if kind == 'tandem':
        unit = rand(r, r.randint(20, 90))
        g = rand(r, r.randint(300, 700)) + unit * r.randint(2, 6) + rand(r, r.randint(300, 700))
        return [g], g
    reps = [rand(r, r.randint(80, 400)) for _ in range(2)]
    g = rand(r, r.randint(300, 600))
    for _ in range(r.randint(2, 5)):
        rep = r.choice(reps)
        g += (rep if r.random() < 0.7 else rc(rep)) + rand(r, r.randint(100, 600))
    return [g], g


def reads(r, haps, L, cov, err, circular=False):
    r1, r2 = [], []
    for h, c in haps:
        if circular: h = h + h[:400]
        for _ in range(c * len(h) // (2 * L)):
            ins = max(2 * L - 20, int(r.gauss(280, 20)))
            if len(h) <= ins + 1: continue
            s = r.randrange(0, len(h) - ins)
            frag = h[s:s + ins]
            a, b = frag[:L], rc(frag[-L:])
            if r.random() < 0.5: a, b = b, a
            r1.append(mutate(r, a, err, 0.0)); r2.append(mutate(r, b, err, 0.0))
    return r1, r2


def fastq(path, rs):
    with open(path, 'w') as f:
        for i, s in enumerate(rs):
            f.write('@r%d\n%s\n+\n%s\n' % (i, s, 'I' * len(s)))


def run_row(seed, spec, work, hammer=False):
    mode, careful, mc, kind, layout, rr_off, k, lib_kind = spec
    r = random.Random(seed)
    d = '%s/%d' % (work, seed); os.makedirs(d)
    pieces, g = genome(r, kind)
    haps = []
    for p in pieces:
        haps.append((p, r.choice([18, 25, 35])))
        minor = mutate(r, p, r.choice([0.004, 0.008, 0.012]), r.choice([0.0, 0.0006, 0.0015]))
        haps.append((minor, r.choice([6, 10, 14])))
    r1, r2 = reads(r, haps, r.choice([75, 100]), None, r.choice([0.003, 0.008, 0.015]), circular=mode in ('plasmid', 'metaplasmid', 'metaviral'))
    s = []
    args = (['--phred-offset', '33'] if hammer else ['--only-assembler']) + ['-t', '1', '-m', '4', '--disable-gzip-output', '-o', d + '/a']
    if mode != 'default': args.append('--' + mode)
    if careful: args.append('--careful')
    if mc: args.append('--mismatch-correction')
    if rr_off: args.append('--disable-rr')
    if k: args += ['-k', ','.join(map(str, k))]
    if layout == 'single':
        s = [x for pair in zip(r1, r2) for x in pair]; r1, r2 = [], []
    elif layout == 'mixed':
        cut = len(r1) * 3 // 4
        s = r1[cut:]; r1, r2 = r1[:cut], r2[:cut]
    if r1:
        fastq(d + '/r1.fq', r1); fastq(d + '/r2.fq', r2); args += ['-1', d + '/r1.fq', '-2', d + '/r2.fq']
    if s:
        fastq(d + '/s.fq', s); args += ['-s', d + '/s.fq']
    lib = []
    if lib_kind:
        p = 0
        while p < len(g) - 200:
            l = r.randint(400, 900)
            x = mutate(r, g[p:p + l], 0.002, 0.0)
            lib.append(rc(x) if r.random() < 0.5 else x)
            p += r.randint(200, 500)
        with open(d + '/lib.fa', 'w') as f:
            f.write(''.join('>c%d\n%s\n' % (i, x) for i, x in enumerate(lib)))
        args += ['--' + lib_kind, d + '/lib.fa']
    p = subprocess.run(['spades.py'] + args, capture_output=True, text=True, timeout=900)
    if p.returncode != 0:
        return None
    o = d + '/a'
    files = {n: open(o + '/' + n).read() for n in FILES if os.path.exists(o + '/' + n)}
    changed = [n for n in ('contigs', 'scaffolds') if os.path.exists('%s/misc/assembled_%s.fasta' % (o, n))
               and open('%s/misc/assembled_%s.fasta' % (o, n)).read() != files.get(n + '.fasta')]
    shutil.rmtree(d)
    return dict(hammer=hammer, name='%s%s%s%s_%s_%s%s%s%d' % ('hammer_' if hammer else '', mode, '_careful' if careful else '', '_mc' if mc else '', kind, layout, '_norr' if rr_off else '', '_' + lib_kind if lib_kind else '', seed),
                mode=mode, careful=careful, mismatch_correction=mc, disable_rr=rr_off, k=k, r1=r1, r2=r2, s=s, lib_kind=lib_kind, lib=lib, files=files, corrected=changed)


def specs():
    # (mode, careful, mismatch_correction, genome, layout, disable_rr, k, contig library)
    out = []
    for kind in ('repeat', 'gaps', 'tandem'):
        for careful, mc in ((False, False), (True, False), (False, True)):
            out.append(('default', careful, mc, kind, 'paired', False, None, None))
        out.append(('default', True, False, kind, 'paired', False, [21, 33], None))
        out.append(('default', True, False, kind, 'mixed', False, None, None))
        out.append(('sc', True, False, kind, 'paired', False, None, None))
        out.append(('plasmid', False, False, kind, 'paired', False, None, None))
        out.append(('plasmid', True, False, kind, 'paired', False, None, None))
        out.append(('rna', False, False, kind, 'paired', False, None, None))
    out += [('default', True, False, 'repeat', 'single', False, None, None), ('default', False, False, 'gaps', 'single', False, None, None),
            ('default', True, False, 'gaps', 'paired', True, None, None), ('default', False, False, 'repeat', 'paired', True, [21], None),
            ('plasmid', True, False, 'repeat', 'paired', True, None, None), ('sc', False, False, 'gaps', 'paired', False, None, None),
            ('isolate', False, False, 'gaps', 'paired', False, None, None), ('default', True, False, 'gaps', 'paired', False, None, 'trusted-contigs'),
            ('default', True, False, 'gaps', 'paired', False, None, 'pacbio'), ('default', False, False, 'gaps', 'paired', True, None, 'pacbio')]
    for kind in ('repeat', 'gaps', 'tandem'):
        out += [(mode, False, False, kind, 'paired', False, None, None) for mode in ('meta', 'metaplasmid', 'metaviral', 'rnaviral')]
    return out


def hammer_specs():
    out = []
    for kind in ('repeat', 'gaps'):
        out += [('default', True, False, kind, 'paired', False, None, None), ('default', True, False, kind, 'mixed', False, None, None),
                ('default', False, False, kind, 'single', False, None, None), ('default', True, False, kind, 'paired', True, None, None)]
    return out


if __name__ == '__main__':
    work = tempfile.mkdtemp(prefix='spades_r40_')
    rows = []
    for i, (spec, hammer) in enumerate([(x, False) for x in specs()] + [(x, True) for x in hammer_specs()]):
        seed, row = 4800 + 100 * i, None
        while row is None and seed < 4800 + 100 * i + 5:
            row = run_row(seed, spec, work, hammer); seed += 1
        if row: rows.append(row)
        else: print('no row for', spec, file=sys.stderr)
    with gzip.GzipFile(sys.argv[1], 'wb', mtime=0) as f:
        for row in rows:
            f.write((json.dumps(row, separators=(',', ':')) + '\n').encode())
    shutil.rmtree(work, ignore_errors=True)
    print(len(rows), 'rows;', sum(1 for x in rows if x['corrected']), 'with files changed by the corrector')
