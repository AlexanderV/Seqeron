# Oracle for the DEFAULT arguments of EpigeneticsAnalyzer.FindAccessibleRegions (EPIGEN-CHROM-001, audit R3-A7.1):
# `macs3 bdgpeakcall` run WITHOUT -c/-l/-g, i.e. with its own defaults (-c 5, -l 200, -g 30; `macs3 bdgpeakcall --help`, MACS 3.1.0).
# Run: python3 macs3_bdgpeakcall_defaults_simulate.py   (needs macs3 on PATH) -> macs3_bdgpeakcall_defaults_oracle.tsv
import random, subprocess, os, tempfile
random.seed(20261225)
rows = []
pos = 0
for _ in range(60):                       # alternating background and enriched stretches, 1-bp samples
    pos += random.randint(5, 120)
    n = random.randint(20, 400)
    hi = random.random() < 0.7
    for i in range(n):
        v = round(random.uniform(3.0, 12.0), 1) if hi and random.random() < 0.93 else round(random.uniform(0, 4.9), 1)
        rows.append((pos + i, v))
    pos += n
rows = sorted(set(rows))
track = dict(rows)
d = tempfile.mkdtemp()
with open(os.path.join(d, 'in.bdg'), 'w') as f:           # every 1-bp position written, unsampled ones as 0
    for p in range(0, max(track) + 1):
        f.write('chr1\t%d\t%d\t%s\n' % (p, p + 1, track.get(p, 0)))
subprocess.run(['macs3', 'bdgpeakcall', '-i', 'in.bdg', '--outdir', d, '-o', 'out.bed'], cwd=d, check=True, capture_output=True)
peaks = []
for line in open(os.path.join(d, 'out.bed')):
    if line.startswith(('track', '#')) or not line.strip():
        continue
    c = line.split('\t')
    peaks.append('%s-%s-%d' % (c[1], c[2], int(c[1]) + int(c[9])))
with open('macs3_bdgpeakcall_defaults_oracle.tsv', 'w') as o:
    o.write('#oracle: macs3 3.1.0 (PyPI) bdgpeakcall with NO -c/-l/-g (defaults 5/200/30) on a bedGraph with one 1-bp row per position (unsampled = 0); peaks = start-end(exclusive)-summit\n')
    o.write('track\t' + ','.join('%d:%s' % (p, v) for p, v in rows) + '\n')
    o.write('peaks\t' + ';'.join(peaks) + '\n')
print(len(rows), 'samples', len(peaks), 'peaks')
