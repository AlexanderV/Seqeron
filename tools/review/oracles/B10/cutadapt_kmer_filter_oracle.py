#!/usr/bin/python3.12 -I
"""ASSEMBLY-TRIM-001 / F2841 oracle: cutadapt's k-mer pre-filter with error rates >= 1 (empty k-mers), both versions.

4.4: the REAL installed cutadapt 4.4 KmerFinder (apt), shift-or. 5.2: a transcription of v5.2 _kmer_finder.pyx (shift-and;
read as text from raw.githubusercontent.com/marcelm/cutadapt/v5.2, never built); x86-64 takes a shift by (size_t)-1 modulo 64.
The (start, stop, kmers) sets come from kmer_heuristic.create_positions_and_kmers, whose code is identical in 4.4 and 5.2.

  cutadapt_kmer_filter_oracle.py SEED N OUT.tsv
Row: adapter, minOverlap, errorRate, back, front, internal, read, present44, present52.
"""
import random
import sys

from cutadapt._kmer_finder import KmerFinder
from cutadapt.kmer_heuristic import create_positions_and_kmers

MASK = (1 << 64) - 1


def present52(sets, read):
    n = len(read)
    for start, stop, kmers in sets:
        # KmerFinder.__cinit__: words are concatenated into 64-bit masks
        words, index = [], 0
        while index < len(kmers):
            text, init, found = "", 0, 0
            while index < len(kmers):
                kmer = kmers[index]
                offset = len(text)
                if offset + len(kmer) > 64:
                    break
                init |= (1 << (offset % 64)) & MASK
                found |= 1 << ((offset + len(kmer) - 1) % 64)
                text += kmer
                index += 1
            words.append((text, init, found))
        if start < 0:
            lo = max(0, n + start)
        elif start > n:
            continue
        else:
            lo = start
        if stop is None or stop == 0:
            hi = n
        elif stop < 0:
            hi = n + stop
            if hi <= 0:
                continue
        else:
            hi = stop
        if hi - lo <= 0:
            continue
        for text, init, found in words:
            r = 0
            for c in read[lo:min(hi, n)]:
                needle = sum(1 << i for i, k in enumerate(text) if k == c)
                r = ((r << 1) | init) & needle & MASK
                if r & found:
                    return True
    return False


def main():
    rng = random.Random(int(sys.argv[1]))
    with open(sys.argv[3], "w") as out:
        rows = 0
        while rows < int(sys.argv[2]):
            adapter = "".join(rng.choice("ACGT") for _ in range(rng.randint(1, rng.choice((5, 12, 70)))))
            min_overlap = rng.randint(1, len(adapter))
            rate = rng.choice((1.0, 1.0, 1.25, 1.5, 2.0, 3.0, 7.0, 31.0, 2000.0, 0.34, 0.9))
            kind = rng.choice(((True, False, True), (False, True, True), (True, True, True), (True, False, False), (False, True, False)))
            sets = create_positions_and_kmers(adapter, min_overlap, rate, *kind)
            if any(len(k) > 63 for s in sets for k in s[2]):
                continue
            read = "".join(rng.choice("ACGT") for _ in range(rng.choice((1, 2, 3, 5, 8, 20, 90))))
            p44 = KmerFinder(sets, False, False).kmers_present(read)
            p52 = present52(sets, read)
            out.write("\t".join((adapter, str(min_overlap), repr(rate), *(str(int(b)) for b in kind), read, str(int(p44)), str(int(p52)))) + "\n")
            rows += 1


main()
