#!/usr/bin/env python3
"""Real-binary oracle, round 20c, for paired-end Bowtie 2 reporting of SequenceAssembler (F1900-F1939).

Runs the distro `bowtie2` 2.5.2 (`-p 1 --reorder --show-rand-seed`) and freezes every SAM record (both mates, every reported alignment) on

  {"kind": "ref", "set": S, "ref": ..., "binary": "..."}
  {"kind": "pk",  "set": S, "feature": F, "args": [...], "name", "read1", "qual1", "read2", "qual2", "recs": [rec, ...]}   recs in output order, rec.mate = 1 | 2
  {"kind": "xn",  "set": S, "feature": "xn", "args": [...], "name", "read", "qual", "recs": [rec, ...]}                       single-end reads over references with N windows

  rec = {mate, flag, pos, mapq, cigar, rnext, pnext, tlen, as, xs, ys, xn, xm, xo, xg, nm, md, zs, yt}

Features (every feature has >= 200 pair rows):
  pe      full record of the pair options -I / -X / --no-mixed / --no-discordant / --no-contain / --no-overlap / --dovetail / --ff / --rf / --local
  nofw    --nofw / --norc on pairs (end-to-end and local)
  k       paired -k <int> / -a (end-to-end and local, with --no-mixed / --no-discordant / -I -X / -N 1)
  xn      reference windows that hold N (single end and paired)

usage:  python3 -I bowtie2_real_r20c_oracle.py OUT.jsonl
Only the `bowtie2` / `bowtie2-build` binaries are used.  Frozen file: tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/bowtie2_real_r20c_oracle.jsonl.gz (`gzip_corpora.py`).
"""
import importlib.util, json, os, random, re, subprocess, sys, tempfile

_here = os.path.dirname(os.path.abspath(__file__))
def _load(name, f):
    s = importlib.util.spec_from_file_location(name, os.path.join(_here, f)); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
r2 = _load('r2', 'bowtie2_real_round2_oracle.py')
rb = _load('rb', 'bowtie2_real_r19b_oracle.py')
rnd_seq, mutate, quals, rc, write_fq = r2.rnd_seq, r2.mutate, r2.quals, r2.rc, r2.write_fq


def parse_full(line):
    f = line.split('\t')
    flag = int(f[1])
    g = lambda tag: (lambda m: int(m.group(1)) if m else None)(re.search(r'\t' + tag + r':i:(-?\d+)', line))
    md = re.search(r'\tMD:Z:(\S+)', line)
    return {'mate': 1 if flag & 0x40 else 2, 'flag': flag, 'pos': int(f[3]), 'mapq': int(f[4]), 'cigar': f[5], 'rnext': f[6], 'pnext': int(f[7]), 'tlen': int(f[8]),
            'as': g('AS'), 'xs': g('XS'), 'ys': g('YS'), 'xn': g('XN'), 'xm': g('XM'), 'xo': g('XO'), 'xg': g('XG'), 'nm': g('NM'), 'md': md.group(1) if md else None,
            'zs': g('ZS'), 'yt': re.search(r'YT:Z:(\w+)', line).group(1)}


def run_pairs(w, sid, args, pairs):
    write_fq(f'{w}/1.fq', [(n, a, b) for n, a, b, _, _, _ in pairs])
    write_fq(f'{w}/2.fq', [(n, c, d) for n, _, _, c, d, _ in pairs])
    cmd = ['bowtie2', '-p', '1', '--reorder', '--show-rand-seed', '--no-hd', '-x', f'{w}/{sid}', *args, '-1', f'{w}/1.fq', '-2', f'{w}/2.fq']
    lines = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.splitlines()
    by = {}
    for l in lines: by.setdefault(l.split('\t')[0], []).append(parse_full(l))
    return by


def run_se(w, sid, args, reads):
    write_fq(f'{w}/r.fq', reads)
    cmd = ['bowtie2', '-p', '1', '--reorder', '--show-rand-seed', '--no-hd', '-x', f'{w}/{sid}', *args, '-U', f'{w}/r.fq']
    lines = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.splitlines()
    by = {}
    for l in lines: by.setdefault(l.split('\t')[0], []).append(parse_full(l))
    return by


def repeat_pairs(rng, ref, units, n):
    """Pairs whose mates come from repeat copies (several concordant / mate-rescue alignments), plus the usual types of round 2."""
    out = []
    for i in range(n):
        typ = i % 12
        L1 = rng.choice([40, 50, 60, 75, 100]); L2 = rng.choice([40, 50, 60, 75, 100])
        F = rng.randint(max(L1, L2) + 20, 480)
        if typ == 4: F = rng.randint(max(L1, L2), min(L1, L2) + max(L1, L2) - 10)
        if typ == 7: F = rng.randint(520, 1400)
        if typ == 8: F = rng.randint(max(L1, L2) + 5, 120)
        if typ in (0, 1, 2, 3) and rng.random() < .7:
            # fragment that starts inside (or ends inside) a repeat unit copy: one mate repeated, the other unique
            u = rng.choice(units)
            at = ref.find(u)
            if at < 0: at = rng.randint(0, len(ref) - F - 5)
            st = max(0, min(len(ref) - F - 5, at - rng.randint(0, F // 2)))
        else:
            st = rng.randint(0, len(ref) - F - 5)
        frag = ref[st:st + F]
        m1, m2 = frag[:L1], rc(frag[F - L2:])
        if typ == 5:
            L1 = max(L1, L2 + 10); F = L1; frag = ref[st:st + F]
            m1 = frag; o = rng.randint(0, L1 - L2); m2 = rc(frag[o:o + L2])
        elif typ == 6:
            m1 = frag[F - L1:F] if F > L1 else frag[:L1]
            m2 = rc(frag[:L2])
        if typ == 9: m2 = rc(m2)
        if typ == 10: m1, m2 = rc(m1), rc(m2)
        mm = lambda s: mutate(rng, s, rng.choice([0, 0, 1, 2, 4]), rng.choice([0, 0, 0, 1]), rng.choice([0, 0, 0, 1]))
        m1, m2 = mm(m1), mm(m2)
        if typ == 11 and rng.random() < .5: m2 = rnd_seq(rng, len(m2))
        out.append((f'P{i}', m1, quals(rng, len(m1)), m2, quals(rng, len(m2)), typ))
    return out


PE = [[], ['-I', '100', '-X', '300'], ['-I', '150', '-X', '250'], ['-X', '800'], ['-X', '200'], ['-I', '60'], ['--no-mixed'], ['--no-discordant'], ['--no-mixed', '--no-discordant'],
      ['--no-contain'], ['--no-overlap'], ['--no-contain', '--no-overlap'], ['--dovetail'], ['--dovetail', '--no-contain'], ['--no-contain', '--dovetail', '--no-mixed'],
      ['--ff'], ['--rf'], ['--ff', '--no-mixed'], ['--local'], ['--local', '--no-mixed'], ['--local', '--no-discordant'], ['--local', '--no-contain'], ['--local', '--dovetail'],
      ['--local', '-I', '100', '-X', '350'], ['--local', '--no-overlap']]
NOFW = [['--nofw'], ['--norc'], ['--nofw', '--no-mixed'], ['--norc', '--no-discordant'], ['--local', '--nofw'], ['--local', '--norc'], ['--nofw', '--ff'], ['--norc', '--rf'],
        ['--nofw', '-I', '100', '-X', '300'], ['--nofw', '--norc']]
PK = [['-k', '1'], ['-k', '2'], ['-k', '3'], ['-k', '5'], ['-k', '10'], ['-a'], ['-k', '3', '--no-mixed'], ['-k', '3', '--no-discordant'], ['-k', '3', '--no-mixed', '--no-discordant'],
      ['-k', '3', '-I', '100', '-X', '300'], ['-k', '3', '--ff'], ['-k', '2', '--no-contain'], ['-k', '2', '--dovetail'], ['-k', '4', '-N', '1'], ['-k', '3', '--ignore-quals'],
      ['-k', '3', '--nofw'], ['-k', '3', '--norc'], ['-k', '2', '--very-sensitive'],
      ['--local', '-k', '2'], ['--local', '-k', '3'], ['--local', '-k', '5'], ['--local', '-a'], ['--local', '-k', '3', '--no-mixed'], ['--local', '-k', '3', '--no-discordant']]


def make_n_ref(rng, n):
    """Random reference with 4-7 N runs of 1-12 bases."""
    ref = list(rnd_seq(rng, n))
    for _ in range(rng.randint(4, 7)):
        at = rng.randint(150, n - 150); ln = rng.choice([1, 1, 2, 3, 5, 12])
        for j in range(at, at + ln): ref[j] = 'N'
    return ''.join(ref)


def main():
    outp = sys.argv[1]
    ver = subprocess.run(['bowtie2', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    with open(outp, 'w') as fo, tempfile.TemporaryDirectory() as w:
        plan = [('R1', 20301, 9000, 20311, 216, [('pe', PE), ('nofw', NOFW), ('k', PK)]),
                ('R2', 20302, 6000, 20312, 216, [('pe', PE[:10] + PE[18:21]), ('k', PK[:8] + PK[18:21])])]
        for sid, rseed, rsize, qseed, npairs, feats in plan:
            rng = random.Random(rseed)
            ref, units = rb.make_repeat_ref(rng, rsize)
            pairs = repeat_pairs(random.Random(qseed), ref, units, npairs)
            open(f'{w}/{sid}.fa', 'w').write('>ref\n' + ref + '\n')
            subprocess.run(['bowtie2-build', '-q', f'{w}/{sid}.fa', f'{w}/{sid}'], check=True, stdout=subprocess.DEVNULL)
            fo.write(json.dumps({'kind': 'ref', 'set': sid, 'ref': ref, 'binary': ver}) + '\n')
            for feat, option_sets in feats:
                for args in option_sets:
                    by = run_pairs(w, sid, args, pairs)
                    for n, a, b, c, d, typ in pairs:
                        fo.write(json.dumps({'kind': 'pk', 'set': sid, 'feature': feat, 'args': args, 'name': n, 'type': typ, 'read1': a, 'qual1': b, 'read2': c, 'qual2': d, 'recs': by[n]}) + '\n')
        # ---- N windows in the reference
        for sid, rseed, qseed in (('N1', 20303, 20313), ('N2', 20304, 20314)):
            rng = random.Random(rseed)
            ref = make_n_ref(rng, 5000)
            open(f'{w}/{sid}.fa', 'w').write('>ref\n' + ref + '\n')
            subprocess.run(['bowtie2-build', '-q', f'{w}/{sid}.fa', f'{w}/{sid}'], check=True, stdout=subprocess.DEVNULL)
            fo.write(json.dumps({'kind': 'ref', 'set': sid, 'ref': ref, 'binary': ver}) + '\n')
            rr = random.Random(qseed)
            ns = [m.start() for m in re.finditer('N+', ref)]
            reads = []
            for i in range(220):
                L = rr.choice([40, 50, 75, 100])
                near = rr.choice(ns)
                st = max(0, min(len(ref) - L, near - rr.randint(0, L)))
                s = ref[st:st + L].replace('N', rr.choice('ACGT')) if rr.random() < .5 else ref[st:st + L]
                s = mutate(rr, s, rr.choice([0, 1, 2, 3]), rr.choice([0, 0, 1]))
                if rr.random() < .5: s = rc(s)
                reads.append((f'Q{i}', s, quals(rr, len(s))))
            for args in ([], ['--local'], ['-k', '3'], ['--n-ceil', 'L,0,0.5'], ['--ignore-quals'], ['--local', '-N', '1']):
                by = run_se(w, sid, args, reads)
                for n, s, q in reads:
                    fo.write(json.dumps({'kind': 'xn', 'set': sid, 'feature': 'xn', 'args': args, 'name': n, 'read': s, 'qual': q, 'recs': by[n]}) + '\n')
            # paired over the N reference
            pr = random.Random(qseed + 1)
            pairs = []
            for i in range(120):
                F = pr.randint(150, 400); st = pr.randint(0, len(ref) - F - 5)
                near = pr.choice(ns); st = max(0, min(len(ref) - F - 5, near - pr.randint(0, F)))
                frag = ref[st:st + F]; L1 = pr.choice([50, 75]); L2 = pr.choice([50, 75])
                m1, m2 = mutate(pr, frag[:L1], pr.choice([0, 1, 2])), mutate(pr, rc(frag[F - L2:]), pr.choice([0, 1, 2]))
                m1 = m1.replace('N', 'A') if pr.random() < .3 else m1
                pairs.append((f'P{i}', m1, quals(pr, len(m1)), m2, quals(pr, len(m2)), 0))
            for args in ([], ['--local'], ['-k', '3'], ['--no-mixed']):
                by = run_pairs(w, sid, args, pairs)
                for n, a, b, c, d, typ in pairs:
                    fo.write(json.dumps({'kind': 'pk', 'set': sid, 'feature': 'xn', 'args': args, 'name': n, 'type': typ, 'read1': a, 'qual1': b, 'read2': c, 'qual2': d, 'recs': by[n]}) + '\n')


if __name__ == '__main__':
    main()
