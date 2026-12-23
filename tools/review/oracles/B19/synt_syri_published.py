#!/usr/bin/env python3
"""Published SyRI output as oracle for CHROM-SYNT-001 DetectRearrangements. SyRI is not run.

plotsr (github.com/schneebergerlab/plotsr, MIT, Copyright (c) 2019 Manish Goel) ships SyRI results for Arabidopsis assemblies:
  https://raw.githubusercontent.com/schneebergerlab/plotsr/master/example/col_lersyri.filtered.out
  https://raw.githubusercontent.com/schneebergerlab/plotsr/master/example/ler_cvisyri.filtered.out
The '*AL' rows (alignments) are the input blocks, the parent rows and the HDR/CPG/CPL/TDM rows the expected events. The files
have neither the alignment identities nor the alignments that SyRI rejected.

  synt_syri_published.py blocks FILE             print the alignments: chr1 start1 end1 chr2 start2 end2 strand
  synt_syri_published.py compare FILE EVENTS     compare events of DetectRearrangements(blocks, ratio = infinity,
                                                 reportDivergedRegions: true), one per line, tab-separated:
                                                 type, chromosome 1, position 1, chromosome 2, position 2, size, description
"""
import re, sys
from collections import Counter

PARENT = {'INV': 'Inversion', 'TRANS': 'Translocation', 'INVTR': 'Inverted translocation',
          'DUP': 'Duplication', 'INVDP': 'Inverted duplication'}
CHANGE = {'copygain': ' (copy gained in species 2)', 'copyloss': ' (copy lost in species 2)', '-': ''}


def rows(path):
    return [line.rstrip('\n').split('\t') for line in open(path)]


def region(c, a, b):
    return c, min(int(a), int(b)), max(int(a), int(b))


def blocks(table):
    for r in table:
        if r[10].endswith('AL') and r[10] != 'NOTAL':
            strand = '-' if r[10].startswith('INV') else '+'
            yield region(*r[0:3]) + region(*r[5:8]) + (strand,)


def expected(table):
    """(label, region 1, region 2) of the rearrangements, (label, chr1, start, end) of the differences between alignments"""
    moved, local = Counter(), Counter()
    for r in table:
        if r[10] in PARENT:
            moved[PARENT[r[10]] + CHANGE[r[11]], region(*r[0:3]), region(*r[5:8])] += 1
        elif r[10] in ('HDR', 'CPG', 'CPL', 'TDM'):         # INS and DEL rows were filtered out of the files
            local['HDR' if r[10] == 'HDR' else 'copy number', r[0], int(r[1]), int(r[2])] += 1
    return moved, local


def called(path):
    moved, local = Counter(), Counter()
    for type_, c1, p1, c2, p2, size, text in rows(path):
        found = re.match(r'(.*?):? (?:of )?(\S+):(\d+)-(\d+) (?:at |\()(\S+):(\d+)-(\d+)', text)
        numbers = re.findall(r'(\d+)-(\d+)', text)
        if type_ in ('Inversion', 'Translocation') or type_ == 'Duplication' and not text.startswith('Tandem'):
            moved[found[1], region(*found.group(2, 3, 4)), region(*found.group(5, 6, 7))] += 1
        elif type_ == 'DivergedRegion':
            local['HDR', c1, int(numbers[0][0]) + 1, int(numbers[0][1]) - 1] += 1
        elif type_ == 'Duplication' or text.startswith('Copy lost'):
            local['copy number', c1, int(numbers[0][0]), int(numbers[0][1])] += 1
    return moved, local


def report(name, ours, theirs):
    print(name)
    for label in sorted({k[0] for k in ours} | {k[0] for k in theirs}):
        a, b = ({k for k in x if k[0] == label} for x in (ours, theirs))
        print(f'  {label:46} published {len(b):5}  ours {len(a):5}  equal {len(a & b):5}')
    print(f'  {"all":46} published {len(theirs):5}  ours {len(ours):5}  equal {len(set(ours) & set(theirs)):5}')


if __name__ == '__main__':
    table = rows(sys.argv[2])
    if sys.argv[1] == 'blocks':
        for b in blocks(table):
            print(*b)
    else:
        (moved, local), (ours, our_local) = expected(table), called(sys.argv[3])
        report('Rearrangements', ours, moved)
        parts = Counter(r[9] for r in table if r[10].endswith('AL'))
        merged = {(PARENT[r[10]] + CHANGE[r[11]], region(*r[0:3]), region(*r[5:8])) for r in table if r[10] in PARENT and parts[r[8]] > 1}
        print(f'  published events of several alignments: {len(merged)}, equal {len(merged & set(ours))}')
        places = lambda events: {k[1:] for k in events}
        print(f'  equal regions, whatever the type: {len(places(moved) & places(ours))}')
        report('Between neighbouring alignments', our_local, local)
        if '-v' in sys.argv:
            for sign, a, b in (('-', moved, ours), ('+', ours, moved), ('-', local, our_local), ('+', our_local, local)):
                for k in sorted(set(a) - set(b), key=lambda k: str(k[1:])):
                    print(sign, *k)
