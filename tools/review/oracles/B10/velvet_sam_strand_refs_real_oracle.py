#!/usr/bin/env python3
"""Real-binary oracle for the reference-coordinate table of `velveth -strand_specific -sam` (R16-WP15, F1484): velveth 1.2.10 (apt package velvet 1.2.10+dfsg1-8).

`sortReferenceCoordinateTable` calls glibc `qsort` with `compareRefCoords`; under -strand_specific the comparator answers 1 or 0 (never -1) for two entries of one name whose strands differ, so it is not a
strict weak order and the table order (hence which reference a binary search finds for a read) depends on glibc's merge sort (`msort_with_tmp`; the same text as the packaged glibc 2.39).

One row per velveth call (jsonl): name, refheaders (the FASTA header lines `name:start-finish`, start > finish = reverse strand), sam (the lines), paired, seqs (read part of the Sequences file:
[name, category, sequence, [[refid, pos], ...]]), exit.

Usage: python3 -I velvet_sam_strand_refs_real_oracle.py OUT.jsonl [SEED [COUNT]]   (needs velveth on PATH; then gzip_corpora.py)."""
import json, os, random, subprocess, sys, tempfile


def parse_sequences(path):
    rows, cur = [], None
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('>'):
            name, idx, cat = line[1:].split('\t'); cur = [name, int(cat), '', []]; rows.append(cur)
        elif line.startswith('M\t'):
            _, rid, pos = line.split('\t'); cur[3].append([int(rid), int(pos)])
        else:
            cur[2] += line
    return [r for r in rows if r[1] != 6]


def row(rng, ci, genome):
    names = rng.sample(['chrA', 'chrB', 'chrC'], rng.choice([1, 2, 3]))
    spans = []   # (name, start, finish, strand)
    for nm in names:
        pos = 1
        for _ in range(rng.choice([2, 3, 4, 5])):
            ln = rng.choice([120, 160, 200]); gap = rng.choice([0, 20, 60])
            a, b = pos + gap, pos + gap + ln - 1
            spans.append((nm, a, b, rng.random() < 0.5)); pos = b + 1
    rng.shuffle(spans)
    headers = [f'{nm}:{a}-{b}' if fw else f'{nm}:{b}-{a}' for nm, a, b, fw in spans]
    refseqs = []
    for nm, a, b, fw in spans:
        s = genome[a - 1:b]
        refseqs.append(s if fw else ''.join({'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}[c] for c in reversed(s)))
    sam = []
    for i in range(60):
        nm, a, b, fw = rng.choice(spans)
        L = 40
        st = rng.randrange(a, b - L + 2)
        seq = genome[st - 1:st - 1 + L]
        flag = rng.choice([0, 16])
        sam.append('\t'.join([f'q{i}', str(flag), nm, str(st), '60', f'{L}M', '*', '0', '0', seq, 'I' * L]))
    return headers, refseqs, sam


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 160118)
    count = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    out = open(sys.argv[1], 'w')
    genome = ''.join(rng.choice('ACGT') for _ in range(3000))
    for ci in range(count):
        headers, refseqs, sam = row(rng, ci, genome)
        with tempfile.TemporaryDirectory() as w:
            open(f'{w}/ref.fa', 'w').write(''.join(f'>{h}\n{s}\n' for h, s in zip(headers, refseqs)))
            open(f'{w}/x.sam', 'w').write('@HD\tVN:1.0\n' + ''.join(l + '\n' for l in sam))
            p = subprocess.run(['velveth', 'o', '21', '-strand_specific', '-reference', '-fasta', 'ref.fa', '-short', '-sam', 'x.sam'], cwd=w, capture_output=True, text=True)
            seqs = parse_sequences(f'{w}/o/Sequences') if p.returncode == 0 else None
        out.write(json.dumps(dict(name=f'strandrefs{ci}', refheaders=headers, sam=sam, paired=False, exit=p.returncode, seqs=seqs)) + '\n')
