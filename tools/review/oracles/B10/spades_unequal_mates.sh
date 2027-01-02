#!/bin/sh
# Oracle (B10 P39): spades.py behaviour for an odd number of consecutive mates (distro spades). Usage: spades_unequal_mates.sh <empty work dir>
set -e
cd "$1"
python3 - <<'PY'
import random
r = random.Random(2); g = ''.join(r.choice('ACGT') for _ in range(1500))
rc = lambda s: s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
reads = []
for i in range(0, 1200, 4):
    reads += [g[i:i+100], rc(g[i+200:i+300])]
reads = reads[:-1]
def fa(path, seqs):
    with open(path, 'w') as f:
        for n, s in enumerate(seqs):
            f.write('>r%d\n%s\n' % (n, s))
fa('inter.fa', reads); fa('r1.fa', reads[0::2]); fa('r2.fa', reads[1::2])
PY
for mode in "--12 inter.fa" "-1 r1.fa -2 r2.fa" "--rna --12 inter.fa" "--rna -1 r1.fa -2 r2.fa"; do
    rm -rf out
    rc=0; spades.py --only-assembler $mode -o out -t 2 -m 4 > log 2>&1 || rc=$?
    echo "== $mode: exit $rc"; grep -m3 -i "unequal\|odd\|ERROR" log || true
done
