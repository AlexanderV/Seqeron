#!/usr/bin/env python3
"""Data behind the default gapAsymmetryRatio = 2 of DetectRearrangements (CHROM-SYNT-001).

Input: the two sample data sets of MCScanX (github.com/wyp1125/MCScanX, folder data: at_vv = Arabidopsis/grape,
os_sb = rice/sorghum) and the blocks that MCScanX itself writes for them:
  MCScanX -b 2 PREFIX            -> PREFIX.collinearity

For two gene pairs of a collinear block that are k pairs apart (k = 1 for neighbours, 2-10 for the longer distances between
blocks), the distance is taken in both genomes and the genes in between are counted:
  equal    gene numbers differ by at most 10 %                -> the distance should count as equal
  unequal  at least twice as many genes in one genome         -> a segment with genes was gained or lost
A ratio cutoff is judged by the share of equal pairs above it (false calls) and of unequal pairs above it (sensitivity).

  synt_gap_ratio.py PREFIX [PREFIX ...]
"""
import bisect, re, statistics, sys

CUTOFFS = (1.5, 2, 2.5, 3, 5, 10)


def load(prefix):
    genes = {}
    for line in open(prefix + '.gff'):
        chromosome, name, start, end = line.split()[:4]
        genes[name] = (chromosome, int(start), int(end))
    starts = {}
    for chromosome, start, _ in genes.values():
        starts.setdefault(chromosome, []).append(start)
    for s in starts.values():
        s.sort()
    blocks = []
    for line in open(prefix + '.collinearity'):
        if line.startswith('## Alignment'):
            blocks.append([])
        elif blocks and re.match(r'\s*\d+-\s*\d+:', line):
            blocks[-1].append(line.split(':', 1)[1].split()[:2])
    return genes, starts, blocks


def spacing(a, b, starts):
    """bases and genes between two genes of one chromosome; None when they overlap"""
    first, second = sorted((a, b), key=lambda g: g[1])
    bases = second[1] - first[2] - 1
    s = starts[a[0]]
    return None if bases < 1 else (bases, bisect.bisect_left(s, second[1]) - bisect.bisect_right(s, first[1]))


def share(ratios, cutoff):
    return sum(r > cutoff for r in ratios) / len(ratios)


for prefix in sys.argv[1:]:
    genes, starts, blocks = load(prefix)
    for k in (1, 2, 5, 10):
        equal, unequal = [], []
        for block in blocks:
            for p, q in zip(block[::k], block[k::k]):
                d = [spacing(genes[p[i]], genes[q[i]], starts) for i in (0, 1)]
                if None in d:
                    continue
                (b1, n1), (b2, n2) = d
                if max(n1, n2) <= 1.1 * min(n1, n2):
                    equal.append(max(b1, b2) / min(b1, b2))
                elif max(n1, n2) >= 2 * min(n1, n2):
                    unequal.append(b1 / b2 if n1 > n2 else b2 / b1)     # < 1: the longer side has fewer genes
        if min(len(equal), len(unequal)) < 50:
            continue
        best = max((round(1 + i * 0.05, 2) for i in range(400)), key=lambda c: share(unequal, c) - share(equal, c))
        print(f'{prefix} k={k}: {len(equal)} equal (median ratio {statistics.median(equal):.2f}), {len(unequal)} unequal; best cutoff {best}')
        print('   ' + '  '.join(f'>{c}: {share(equal, c):.0%}/{share(unequal, c):.0%}' for c in CUTOFFS))
