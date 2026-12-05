#!/usr/bin/env python3
"""Generates dnadiff test inputs (ref/qry records with SNPs, indels, inversion, relocation, duplication, unique insertions,
unaligned records, reverse-complemented contigs). Usage: dnadiff_cases_gen.py > inputs.jsonl ; the C# dump test adds the deltas,
dnadiff_oracle.py adds the expected report (see dnadiff_cases_build.sh in the README of this folder)."""
import json
import random

COMP = str.maketrans('ACGT', 'TGCA')


def rnd(r, n):
    return ''.join(r.choice('ACGT') for _ in range(n))


def rc(s):
    return s.translate(COMP)[::-1]


def mutate(r, s, snp, indel):
    out = []
    for ch in s:
        x = r.random()
        if x < snp:
            out.append(r.choice([c for c in 'ACGT' if c != ch]))
        elif x < snp + indel / 2:
            continue
        elif x < snp + indel:
            out.append(ch + r.choice('ACGT'))
        else:
            out.append(ch)
    return ''.join(out)


def case(seed):
    r = random.Random(seed)
    a, b, c, d = rnd(r, 1500), rnd(r, 1200), rnd(r, 1400), rnd(r, 1000)
    ref = [['refA', a + b + c + d], ['refB', rnd(r, 1800)], ['refU', rnd(r, 700)]]
    refB = ref[1][1]
    kind = seed % 5
    sn, ind = [0.004, 0.01, 0.002, 0.008, 0.006][kind], [0.002, 0.004, 0.001, 0.003, 0.002][kind]
    q = []
    if kind == 0:   # collinear with SNPs/indels + unique insertion
        q.append(['q1', mutate(r, a + b, sn, ind) + rnd(r, 300) + mutate(r, c + d, sn, ind)])
    elif kind == 1:  # inversion
        q.append(['q1', mutate(r, a, sn, ind) + rc(mutate(r, b, sn, ind)) + mutate(r, c + d, sn, ind)])
    elif kind == 2:  # relocation (c before b)
        q.append(['q1', mutate(r, a, sn, ind) + mutate(r, c, sn, ind) + mutate(r, b, sn, ind) + mutate(r, d, sn, ind)])
    elif kind == 3:  # duplication + reverse-complemented contig
        q.append(['q1', mutate(r, a + b, sn, ind) + mutate(r, b, sn, ind) + mutate(r, c, sn, ind)])
        q.append(['q2', rc(mutate(r, d, sn, ind))])
    else:            # translocation across two reference records
        q.append(['q1', mutate(r, a + b, sn, ind) + mutate(r, refB[:900], sn, ind)])
        q.append(['q2', mutate(r, c + d, sn, ind)])
    q.append(['qU', rnd(r, 600)])
    return dict(name='gen%d' % seed, ref=ref, qry=q)


def case_dupref(seed):
    # distant repeat in the QUERY (b twice, not adjacent): the second copy is a QLIS member outside the RLIS -> show-diff -q DUP
    r = random.Random(seed)
    a, b, c, d = rnd(r, 1300), rnd(r, 1000), rnd(r, 1200), rnd(r, 900)
    return dict(name='gen%d' % seed, ref=[['refA', a + b + c + d]],
                qry=[['q1', mutate(r, a + b + c, 0.004, 0.002) + mutate(r, b, 0.01, 0.002) + mutate(r, d, 0.004, 0.002)], ['qU', rnd(r, 500)]])


if __name__ == '__main__':
    for s in range(10):
        print(json.dumps(case(s)))
    for s in (10, 11, 12):
        print(json.dumps(case_dupref(s)))
