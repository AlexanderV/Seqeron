#!/usr/bin/env bash
# Inside the container: /repo is the Seqeron checkout (mounted). Writes
# /repo/tests/Seqeron/Seqeron.Genomics.Tests/TestData/Disorder/espritz/espritz_binary_oracle.tsv with the per-residue scores
# printed by the original MobiDB-lite disbinD/N/X (the program of MobiDB-lite espritz.py) for the sequences of
# espritz_real_oracle.tsv, in the same columns, and prints the maximum |difference| to the BRNN-library driver values.
set -euo pipefail
R=/repo; D=$R/tests/Seqeron/Seqeron.Genomics.Tests/TestData/Disorder/espritz
cd /work
git clone -q --depth 1 https://github.com/BioComputingUP/MobiDB-lite.git
E=/work/MobiDB-lite/src/mobidb_lite/bin/ESpritz
chmod +x $E/disbin? 2>/dev/null || true
python3 - "$D" "$E" <<'PY'
import sys, subprocess, os, collections
D, E = sys.argv[1], sys.argv[2]
seqs = collections.OrderedDict(); ref = {}
for l in open(D + '/espritz_real_oracle.tsv'):
    if l[0] == '#' or not l.strip(): continue
    f, s, p, r, v = l.rstrip('\n').split('\t')
    seqs.setdefault(s, {})[int(p)] = r; ref[(f, s, int(p))] = float(v)
out = ["# flavour\tsequence\tposition\tresidue\tscore (original disbinD/N/X of MobiDB-lite bin/ESpritz, run as in espritz.py: '<disbin> model_definition/ensemble<F> <file> /dev/null', cwd = bin/ESpritz)"]
worst = collections.defaultdict(float)
for s, d in seqs.items():
    seq = ''.join(d[i] for i in range(len(d)))
    open('/work/in.txt', 'w').write(f"1\n{len(seq)}\n{seq}")
    for f in 'DNX':
        r = subprocess.run([f'{E}/disbin{f}', f'{E}/model_definition/ensemble{f}', '/work/in.txt', '/dev/null'],
                           capture_output=True, text=True, cwd=E)
        sc = [float(x.split('\t')[1]) for x in r.stdout.splitlines() if x and x[0] in 'DO']
        if r.returncode != 0 or len(sc) != len(seq):
            print(f'WARNING disbin{f} rejected or mis-sized output for {s} (rc {r.returncode}, {len(sc)}/{len(seq)}): skipped'); continue
        for i, v in enumerate(sc):
            out.append(f"{f}\t{s}\t{i}\t{seq[i]}\t{v}")
            worst[f] = max(worst[f], abs(v - ref[(f, s, i)]))
open(D + '/espritz_binary_oracle.tsv', 'w').write('\n'.join(out) + '\n')
for f in 'DNX': print(f'flavour {f}: max |binary - BRNN-library driver| = {worst[f]:.6g}')
PY
echo "written $D/espritz_binary_oracle.tsv"
