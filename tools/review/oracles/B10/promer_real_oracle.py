#!/usr/bin/env python3
"""R16-WP2 (A23-1, A23-2): real MUMmer 3.23 `promer` (apt `mummer`) as the oracle of PromerAlign.

The case generator and the Python transcription are those of promer_oracle.py; this script runs the installed `promer` binary on the same
inputs and compares its delta with the transcription (which sorts clusters with the libstdc++ introsort, libstdcxx_sort.py).

usage: (set PROMER_TIE=1 for the tie-stress generator)
        python3 promer_real_oracle.py cmp <seed> <n>                  compare, print the equal / different counts and the differing case numbers
        python3 promer_real_oracle.py gen <seed> <n> <out.jsonl>      write the cases with the REAL delta (rows where binary and transcription agree
                                                                       carry "agree": true; all rows are stored, the C# test compares with the binary)
        python3 promer_real_oracle.py one <seed> <case>               print the real and the transcribed delta of one case

The run is promer.pl's own pipeline (prepro, mummer, mgaps, postpro command lines read from /usr/bin/promer) with the apt binaries; the generator's
`fixed` (mgaps -d, the fixed diagonal difference that promer.pl cannot pass; default 5) is given to mgaps directly. Run without -I.
"""
import json, os, random, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import promer_oracle as po

HEADER = "reference.fa query.fa\nPROMER\n"


def write_fa(path, recs):
    with open(path, 'w') as f:
        for rid, s in recs:
            f.write('>%s\n%s\n' % (rid, s))


def run_real(refs, qrys, o, wd):
    """promer.pl 3.23, stage by stage with the installed binaries (prepro, mummer, mgaps, postpro): the script's own command lines, plus
    `mgaps -d <fixed>` (the fixed diagonal difference that promer.pl cannot set; its default 5 is promer's)."""
    r, q = os.path.join(wd, 'reference.fa'), os.path.join(wd, 'query.fa')
    write_fa(r, refs)
    write_fa(q, qrys)
    pfx = os.path.join(wd, 'out')
    for flag, src, dst in (('-r', r, pfx + '.aaref'), ('-q', q, pfx + '.aaqry')):
        with open(dst, 'w') as f:
            subprocess.run(['/usr/lib/mummer/prepro', '-m', str(o['mask']), flag, src], check=True, stdout=f, stderr=subprocess.DEVNULL)
    mm = subprocess.run(['mummer', '-' + o['mode'], '-l', str(o['minMatch']), pfx + '.aaref', pfx + '.aaqry'], check=True, capture_output=True).stdout
    cmd = ['mgaps', '-l', str(o['minCluster']), '-s', str(o['maxGap']), '-f', str(o['diagFactor'])]
    if o['fixed'] != 5:
        cmd += ['-d', str(o['fixed'])]
    mg = subprocess.run(cmd, input=mm, check=True, capture_output=True).stdout
    psw = [] + (['-e'] if not o['extend'] else []) + (['-t'] if not o['optimize'] else [])
    subprocess.run(['/usr/lib/mummer/postpro'] + psw + ['-x', str(o['matrix']), '-b', str(o['breakLen']), r, q, pfx], input=mg, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, cwd=wd)
    with open(pfx + '.delta') as f:
        text = f.read()
    return HEADER + text.split('\n', 2)[2]


def gen_tie_case(rng):
    """Tie stress: one reference built of repeated protein-coding blocks, a query holding every block in both orientations several times, so that
    many clusters of one synteny start at the same reference coordinate (equal first sA, different query frames) and the cluster sort runs the
    introsort path (> 16 clusters)."""
    blocks = [po.rand_codons(rng, rng.randint(14, 40)) for _ in range(rng.randint(3, 6))]
    ref = ''.join(blocks[i] + po.rand_codons(rng, rng.randint(2, 8)) for i in range(len(blocks)))
    parts = []
    for _ in range(rng.randint(8, 14)):
        b = rng.choice(blocks)
        b = po.mutate_protein_dna(rng, b, rng.choice([0.0, 0.0, 0.05]), 0.0)
        if rng.random() < .5:
            b = po.revcomp(b)
        parts.append(b + po.rand_codons(rng, rng.randint(0, 3))[:rng.randint(0, 9)])
    o = dict(minMatch=rng.choice([3, 4, 5, 6]), minCluster=rng.choice([6, 8, 10]), maxGap=rng.choice([20, 30]),
             diagFactor=rng.choice([0.11, 0.2]), fixed=rng.choice([5, 5, 3]), breakLen=rng.choice([20, 40, 60]),
             matrix=rng.choice([1, 2, 2, 3]), mask=rng.choice([0, 4, 8]), mode=rng.choice(['maxmatch', 'maxmatch', 'mumreference', 'mum']),
             extend=rng.random() > .15, optimize=rng.random() > .2)
    return [("r0", ref)], [("q0", ''.join(parts))], o


def cases(seed, n, tie=False):
    rng = random.Random(seed)
    for _ in range(n):
        refs, qrys, o = gen_tie_case(rng) if tie else po.gen_case(rng)
        yield refs, qrys, o


def main():
    cmd = sys.argv[1]
    tie = 'tie' in sys.argv[0:2] or os.environ.get('PROMER_TIE') == '1'
    seed, n = int(sys.argv[2]), int(sys.argv[3]) if cmd != 'one' else 1
    out = open(sys.argv[4], 'w') if cmd == 'gen' else None
    bad = []
    total = 0
    with tempfile.TemporaryDirectory() as wd:
        for k, (refs, qrys, o) in enumerate(cases(seed, n if cmd != 'one' else 100000, tie)):
            if cmd == 'one' and k != int(sys.argv[3]):
                continue
            anchors, clusters, rows, delta = po.pipeline(refs, qrys, o)
            real = run_real(refs, qrys, o, wd)
            total += 1
            if real != delta:
                bad.append(k)
            if cmd == 'gen':
                out.write(json.dumps(dict(refs=refs, qrys=qrys, options=o, delta=real, agree=real == delta)) + "\n")
            if cmd == 'one':
                print(real, '---', delta)
                return
    print('cases %d equal %d different %d %s' % (total, total - len(bad), len(bad), bad))


if __name__ == '__main__':
    main()
