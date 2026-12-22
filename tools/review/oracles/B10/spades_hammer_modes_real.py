#!/usr/bin/env python3
"""Real-binary oracle for the spades.py driver options around BayesHammer (R22b, F1840-F1869): `--phred-offset 64`, `--only-error-correction`, `--tmp-dir` and the rejected option values.

Cases come from spades_hammer_libs_real.gen_case (random genome, 2-3 paired-end / single libraries, substitutions with lowered quality, quality-2 tails).  Per case the apt spades 3.15.5 runs:
  base      `--phred-offset 33 -t 1 -k K`                         (hammer on, the reference of spades_hammer_libs_real.py)
  p64       the same reads with Phred+64 qualities and `--phred-offset 64`
  p64auto   Phred+64 qualities without `--phred-offset` (hammer's determine_offset)
  oec       `--only-error-correction --phred-offset 33`           (corrected/*.cor.fastq and no assembly output)
  tmp       `--tmp-dir <other directory>` on top of base           (the corrected reads and before_rr.fasta must equal base)
  p40       Phred+40 qualities and `--phred-offset 40` (spades.py accepts any offset, not only 33 / 64)
Records the corrected reads of every run and before_rr.fasta of the assembling runs.  `reject` rows record the exit status and the first "Error" line of `--only-error-correction` with `--only-assembler`
and `--mp1-*` / `--hqmp1-*` alone or with an unpaired / paired-end library (spades.py: "you should specify at least one unpaired, paired-end, or high-quality mate-pairs library!").
Usage:  python3 -I spades_hammer_modes_real.py SEED N OUT.jsonl      (needs spades.py; nothing downloaded is built or run)"""
import json, os, random, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_hammer_libs_real as hl  # noqa: E402


def shift(q, delta):
    return ''.join(chr(ord(c) + delta) for c in q)


def write_libs(w, libs, delta, args):
    pe = 0
    for li, lib in enumerate(libs):
        if lib['kind'] == 'pe':
            pe += 1
            with open(f'{w}/l{li}_1.fq', 'w') as a, open(f'{w}/l{li}_2.fq', 'w') as b:
                for j, (r1, r2) in enumerate(lib['recs']):
                    a.write(f'@l{li}p{j}/1\n{r1[0]}\n+\n{shift(r1[1], delta)}\n'); b.write(f'@l{li}p{j}/2\n{r2[0]}\n+\n{shift(r2[1], delta)}\n')
            args += [f'--pe{pe}-1', f'{w}/l{li}_1.fq', f'--pe{pe}-2', f'{w}/l{li}_2.fq', f'--pe{pe}-fr']
        else:
            with open(f'{w}/l{li}_s.fq', 'w') as a:
                for j, (r1,) in enumerate(lib['recs']): a.write(f'@l{li}s{j}\n{r1[0]}\n+\n{shift(r1[1], delta)}\n')
            args += ['-s', f'{w}/l{li}_s.fq']


def run(ks, libs, delta, extra, assemble=True, tmp=False):
    with tempfile.TemporaryDirectory() as w:
        args = ['spades.py', '-o', 'out', '-t', '1', '--disable-gzip-output'] + extra
        if assemble: args += ['-k', ','.join(map(str, ks))]
        if tmp:
            os.makedirs(f'{w}/mytmp'); args += ['--tmp-dir', f'{w}/mytmp']
        write_libs(w, libs, delta, args)
        p = subprocess.run(args, cwd=w, capture_output=True, text=True)
        out = f'{w}/out'
        res = dict(rc=p.returncode, corrected={}, before_rr=None, contigs_exist=os.path.exists(f'{out}/contigs.fasta'), assembly_dirs=sorted(d for d in os.listdir(out) if d.startswith('K')) if os.path.isdir(out) else [])
        if os.path.isdir(f'{out}/corrected'):
            for d in sorted(os.listdir(f'{out}/corrected')):
                if d.endswith('.fastq'): res['corrected'][d] = [[a, b] for a, b in hl.fastq(f'{out}/corrected/{d}')]
        if os.path.exists(f'{out}/before_rr.fasta'): res['before_rr'] = hl.fasta(f'{out}/before_rr.fasta')
        return res


def reject_rows():
    rows = []
    with tempfile.TemporaryDirectory() as w:
        rng = random.Random(7)
        g = ''.join(rng.choice('ACGT') for _ in range(600))
        r1, r2 = f'{w}/a.fa', f'{w}/b.fa'
        with open(r1, 'w') as a, open(r2, 'w') as b:
            for i in range(60):
                s = rng.randint(0, 400); a.write(f'>r{i}\n{g[s:s+100]}\n'); b.write(f'>r{i}\n{hl.rc(g[s+100:s+200])}\n')
        import shutil
        for nm in ('c', 'd', 'e'): shutil.copy(r1, f'{w}/{nm}.fa')
        q1, q2 = f'{w}/a.fq', f'{w}/b.fq'
        with open(q1, 'w') as a, open(q2, 'w') as b:
            for (nm, src, dst) in (('a', r1, a), ('b', r2, b)):
                for name, seq in zip(*[iter([l.strip() for l in open(src)])] * 2):
                    dst.write(f'@{name[1:]}\n{seq}\n+\n{"I" * len(seq)}\n')
        cases = {
            'phred40_accepted': ['--phred-offset', '40', '--pe1-1', q1, '--pe1-2', q2],
            'oec_with_only_assembler': ['--only-error-correction', '--only-assembler', '--pe1-1', q1, '--pe1-2', q2],
            'mp_alone': ['--mp1-1', r1, '--mp1-2', r2, '--mp1-rf'],
            'hqmp_alone': ['--hqmp1-1', r1, '--hqmp1-2', r2, '--hqmp1-rf'],
            'mp_and_single': ['--mp1-1', r1, '--mp1-2', r2, '--mp1-rf', '-s', f'{w}/c.fa'],
            'mp_and_pe': ['--mp1-1', r1, '--mp1-2', r2, '--mp1-rf', '--pe1-1', f'{w}/d.fa', '--pe1-2', f'{w}/e.fa', '--pe1-fr'],
        }
        for name, extra in cases.items():
            only = ['--only-assembler'] if name.startswith(('mp_', 'hqmp_')) else []
            p = subprocess.run(['spades.py', '-o', f'{w}/o_{name}', '-t', '1', '-k', '21'] + only + extra, cwd=w, capture_output=True, text=True)
            text = p.stdout + p.stderr
            err = next((l.strip() for l in text.splitlines() if 'Error' in l or 'error:' in l), '')
            rows.append(dict(kind='reject', name=name, rc=p.returncode, error=err, accepted=os.path.exists(f'{w}/o_{name}/contigs.fasta') or os.path.exists(f'{w}/o_{name}/corrected')))
    return rows


def main():
    seed, n, outp = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        ks, g, libs = hl.gen_case(rng)
        base = run(ks, libs, 0, ['--phred-offset', '33'])
        if not base['contigs_exist']: continue
        row = dict(id=len(rows), ks=ks, genome=g, libs=[dict(kind=l['kind'], insert=l['insert'], sd=l['sd'], recs=l['recs']) for l in libs], base=base)
        row['p64'] = run(ks, libs, 31, ['--phred-offset', '64'])
        row['p64auto'] = run(ks, libs, 31, [])
        row['p40'] = run(ks, libs, 7, ['--phred-offset', '40'])
        row['oec'] = run(ks, libs, 0, ['--only-error-correction', '--phred-offset', '33'], assemble=False)
        row['tmp'] = run(ks, libs, 0, ['--phred-offset', '33'], tmp=True)
        rows.append(row)
        print('row', len(rows), row['p64']['corrected'] == base['corrected'], row['oec']['corrected'] == base['corrected'], row['tmp']['before_rr'] == base['before_rr'], flush=True)
    rows += reject_rows()
    with open(outp, 'w') as f:
        for r in rows: f.write(json.dumps(r, separators=(',', ':')) + '\n')


def sha_reads(corrected):
    import hashlib
    reads = sorted(x[1] for v in corrected.values() for x in v)
    return hashlib.sha256('\n'.join(reads).encode()).hexdigest(), len(reads)


def pack(outp, srcs, n):
    """`pack OUT.jsonl N SRC.jsonl ...`: the first N case rows (plus the reject rows of the first source); the corrected reads of the variants other than `base` are replaced by the sha256 of their sorted
    reads joined by newlines (the base keeps the full lists), before_rr only for `base` and `tmp`."""
    rows = []
    rejects = []
    for src in srcs:
        for line in open(src):
            r = json.loads(line)
            if r.get('kind') == 'reject':
                if not rejects or src == srcs[0]: rejects.append(r)
                continue
            if len(rows) >= n: continue
            for v in ('p64', 'p64auto', 'p40', 'oec', 'tmp'):
                sha, cnt = sha_reads(r[v]['corrected'])
                r[v] = dict(r[v], corrected=None, correctedSha=sha, correctedCount=cnt, before_rr=r[v]['before_rr'] if v == 'tmp' else None)
            r['base'] = dict(r['base'], contigs_exist=True)
            r['id'] = len(rows)
            rows.append(r)
    with open(outp, 'w') as f:
        for r in rows + rejects[:6]:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('packed', len(rows), 'rejects', len(rejects[:6]))


if __name__ == '__main__':
    if sys.argv[1] == 'pack':
        pack(sys.argv[2], sys.argv[4:], int(sys.argv[3]))
    else:
        main()
