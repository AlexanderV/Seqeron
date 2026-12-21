#!/usr/bin/env python3
"""Fresh real-binary rows for the Velvet items of round 20d (F1980-F1999): velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8) through the row format of velvet_r19c_real_oracle.py.

  tworef    -reference files with 2-4 overlapping / diverged sequences, short (paired) reads with errors, optional long reads (F1992: the Tour Bus must not merge parallel reference paths)
  latefresh -reference behind another read, more shapes than latequirk (several late files, late reference after a paired library, -long first, formats) (F1990)
  samfresh  -sam / -bam paired and single libraries with partial references, reverse records, errors (F1991)
  rbroutes  one unpaired -short library + -long reads, odd k, no -coverage_mask (the rows on which the Rock Band routes of ResolveRepeatsWithLongReads are compared with real velvetg, F2010)
  evenk     rows of the long / longpaired / reference / formats generators with an even k (velveth decrements it, F2011)
Usage: python3 -I velvet_r20d_real_oracle.py FEATURE OUT.jsonl [SEED [COUNT]]   (rows are then gzipped with gzip_corpora.py)."""
import json, os, random, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import velvet_r19c_real_oracle as V

rc, B64, genome, mutate = V.rc, V.B64, V.genome, V.mutate


def tworef(rng, ci):
    k = rng.choice([15, 19, 21, 25, 27])
    G = rng.choice([700, 900, 1200, 1600])
    g = genome(rng, G, rng.choice([0, 1, 2]))
    L = rng.choice([36, 50, 60]); k = min(k, L - 4)
    paired = rng.random() < 0.6
    ins = rng.choice([200, 300, 400])
    err = rng.choice([0.003, 0.01, 0.02])
    cov = rng.choice([8, 14, 24])
    reads = V.sim_pairs(rng, g, L, cov, ins, ins // 10, err) if paired else V.sim_single(rng, g, L, cov, err)
    nref = rng.choice([2, 2, 3, 4])
    refs = []
    cuts = sorted(rng.sample(range(80, G - 80), nref - 1))
    start = 0
    for c in cuts:
        refs.append(g[start:c + rng.choice([20, 40, 80])]); start = c
    refs.append(g[start:])
    if rng.random() < 0.3: refs = [mutate(rng, r, 0.02) for r in refs]
    if rng.random() < 0.3: refs = [rc(r) if rng.random() < 0.5 else r for r in refs]
    files = [dict(flag='-reference', fmt='fasta', b64=B64(V.fa(refs, 'ref')), mate=None)]
    if rng.random() < 0.3 and nref > 2:   # one reference file per sequence
        files = [dict(flag='-reference', fmt='fasta', b64=B64(V.fa([r], f'ref{i}')), mate=None) for i, r in enumerate(refs)]
    files.append(dict(flag='-shortPaired' if paired else '-short', fmt='fasta', b64=B64(V.fa(reads, 's')), mate=None))
    if rng.random() < 0.3:
        longs = V.sim_single(rng, g, rng.choice([150, 250, 400]), rng.choice([3, 5]), 0.001)
        files.append(dict(flag='-long', fmt='fasta', b64=B64(V.fa(longs, 'l')), mate=None))
    vg = V.knobs(rng, 'reference', len(files) > 2, paired, False, k)
    if paired and rng.random() < 0.8: vg['ins1'] = ins; vg['sd1'] = ins // 10
    return dict(feature='tworef', name=f'tworef{ci}', k=k, files=files, vg=vg)


def latefresh(rng, ci):
    row = V.build(rng, 'latequirk', ci)
    row['feature'] = 'latefresh'; row['name'] = f'latefresh{ci}'
    return row


def samfresh(rng, ci):
    row = V.build(rng, 'sam', ci)
    row['name'] = f'samfresh{ci}'   # the feature stays 'sam': execute() keeps the Sequences text of sam rows
    return row


def rbroutes(rng, ci):
    while True:
        row = V.build(rng, 'long', ci)
        f = row['files']
        if len(f) == 2 and f[0]['flag'] == '-short' and f[1]['flag'] == '-long' and row['k'] % 2 == 1 and row['vg']['mask'] == 0:
            row['feature'] = 'rbroutes'; row['name'] = f'rbroutes{ci}'
            return row


def evenk(rng, ci):
    row = V.build(rng, rng.choice(['long', 'longpaired', 'reference', 'formats', 'long']), ci)
    row['k'] = rng.choice([14, 16, 18, 20, 22, 24, 26, 28, 30])
    row['feature'] = 'evenk'; row['name'] = f'evenk{ci}'
    return row


def main():
    feature, out = sys.argv[1], sys.argv[2]
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else {'tworef': 200401, 'latefresh': 200402, 'samfresh': 200403, 'rbroutes': 200404, 'evenk': 200405}[feature]
    count = int(sys.argv[4]) if len(sys.argv) > 4 else 110
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'velvet'], capture_output=True, text=True).stdout
    rng = random.Random(seed)
    make = {'tworef': tworef, 'latefresh': latefresh, 'samfresh': samfresh, 'rbroutes': rbroutes, 'evenk': evenk}[feature]
    with open(out, 'w') as f:
        for ci in range(count):
            row = make(rng, ci)
            row['binary'] = 'velvet ' + ver
            f.write(json.dumps(V.execute(row)) + '\n')


if __name__ == '__main__':
    main()
