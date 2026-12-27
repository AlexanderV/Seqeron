#!/usr/bin/python3.12
"""Oracle for F2556 / F4054: paired `--revcomp` with `--info-file` and `--info-file-paired` (cutadapt 5.2 only; the apt package is 4.4, whose CLI has no paired --revcomp).

The call order of cutadapt 5.2's PairedReverseComplementer (modifiers.py, transcribed below: cutter 1 on R1, cutter 2 on R2, cutter 1 on R2, cutter 2 on R1, the " rc" suffix
on the chosen reads, is_rc) drives the INSTALLED cutadapt 4.4 library objects, whose AdapterCutter.match_and_trim (including the in-place upper-casing of --action
lowercase) and InfoFileWriter are the same code as 5.2's. One aligner difference matters to the orientation choice: 5.x charges deletions before the first aligned read base
(_align.pyx first column, score = i * deletion_score), 4.4 does not, so a case is dropped when a match could hold such a deletion (errors, read start 0, more adapter than read).

Usage: python3.12 -I cutadapt_paired_revcomp_info_oracle.py OUT.jsonl.gz SEED COUNT"""
import gzip, io, json, random, sys

import dnaio
from cutadapt.modifiers import AdapterCutter, ModificationInfo
from cutadapt.parser import make_adapters_from_specifications
from cutadapt.steps import InfoFileWriter

SEARCH = dict(max_errors=0.1, min_overlap=3, read_wildcards=False, adapter_wildcards=True, indels=True)
KINDS = {'-a': 'back', '-g': 'front', '-A': 'back', '-G': 'front'}
COMP = str.maketrans('ACGTacgt', 'TGCAtgca')


def cutter(specs, action, times):
    if not specs:
        return None
    return AdapterCutter(make_adapters_from_specifications([(KINDS[k], v) for k, v in specs], dict(SEARCH)), times, action)


class VersionDependent(Exception):
    pass


def paired_reverse_complementer(c1, c2, r1, r2, info1, info2):
    def run(c, r):
        trimmed, matches = c.match_and_trim(r) if c is not None else (r, [])
        if any(m.errors and m.rstart == 0 and m.astop - m.astart > m.rstop - m.rstart for m in matches):
            raise VersionDependent
        return trimmed, matches
    t1, m1 = run(c1, r1)
    t2, m2 = run(c2, r2)
    plain = sum(m.score for m in m1) + sum(m.score for m in m2)
    s1, sm1 = run(c1, r2)
    s2, sm2 = run(c2, r1)
    swapped = sum(m.score for m in sm1) + sum(m.score for m in sm2)
    rc = swapped > plain
    if rc:
        t1, t2, m1, m2 = s1, s2, sm1, sm2
        t1.name += ' rc'
        t2.name += ' rc'
    info1.is_rc = info2.is_rc = rc
    info1.matches.extend(m1)
    info2.matches.extend(m2)
    return t1, t2


def one(rng):
    dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    a1, a2 = dna(rng.randint(8, 14)), dna(rng.randint(8, 14))
    action = rng.choice(['lowercase', 'lowercase', 'trim', 'mask', 'retain', 'none'])
    times = 1 if action == 'retain' else rng.choice([1, 1, 2])
    sides = rng.choice(['both', 'both', 'r1', 'r2'])
    spec1 = [(rng.choice(['-a', '-g']), 'first=' + a1)] if sides != 'r2' else []
    spec2 = [(rng.choice(['-A', '-G']), 'second=' + a2)] if sides != 'r1' else []
    reads1, reads2 = [], []
    for i in range(rng.randint(3, 6)):
        pair = []
        for own, other in ((a1, a2), (a2, a1)):
            s = dna(rng.randint(10, 30))
            u = rng.random()
            planted = own if u < 0.4 else other if u < 0.7 else None
            if planted:
                cut = planted[:rng.randint(4, len(planted))]
                s = s + cut if rng.random() < 0.6 else planted[-rng.randint(4, len(planted)):] + s
            if rng.random() < 0.5:
                s = ''.join(c.lower() if rng.random() < 0.3 else c for c in s)
            pair.append(s)
        for reads, s in zip((reads1, reads2), pair):
            reads.append((f'r{i}', s, ''.join(chr(rng.randint(40, 70)) for _ in s)))
    c1 = cutter(spec1, None if action == 'none' else action, times)
    c2 = cutter(spec2, None if action == 'none' else action, times)
    f1, f2 = io.StringIO(), io.StringIO()
    w1, w2 = InfoFileWriter(f1), InfoFileWriter(f2)
    out1, out2 = [], []
    for x, y in zip(reads1, reads2):
        r1, r2 = dnaio.SequenceRecord(*x), dnaio.SequenceRecord(*y)
        info1, info2 = ModificationInfo(r1), ModificationInfo(r2)
        t1, t2 = paired_reverse_complementer(c1, c2, r1, r2, info1, info2)
        w1(t1, info1)
        w2(t2, info2)
        out1.append([t1.name, t1.sequence, t1.qualities])
        out2.append([t2.name, t2.sequence, t2.qualities])
    return dict(action=action, times=times, adapters=spec1 + spec2, r1=reads1, r2=reads2, out1=out1, out2=out2, info1=f1.getvalue(), info2=f2.getvalue())


def main():
    rng = random.Random(int(sys.argv[2]))
    with gzip.GzipFile(sys.argv[1], 'wb', mtime=0) as out:
        written = 0
        while written < int(sys.argv[3]):
            try:
                row = one(rng)
            except VersionDependent:
                continue
            out.write((json.dumps(row, separators=(',', ':')) + '\n').encode())
            written += 1


if __name__ == '__main__':
    main()
