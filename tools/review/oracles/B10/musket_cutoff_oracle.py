"""R1-WP8 oracle (A9-3 / A9-5): Musket 1.1 automatic cut-off (main.cpp findWatershed + thread.cpp excludeunique + the
stage-4 histogram merge) transcribed line by line, and the MusketExact mode of musket_oracle.py.

Histogram (one worker thread = Musket default -nthreads 2): kmerFreqs[512] zero-filled; every k-mer with multiplicity
m >= 2 adds 1 to bin min(m, 511); the merge loop runs j = 2 .. min(512, maxMulti) - 1 (j < maxMulti: the top bin is
dropped) and the vector is then resized to maxMulti when maxMulti < 512 (maxMulti starts at 1).

find_watershed returns (valleyIndex, oob): oob is True when the C++ code reads kmerFreqs[i] with i >= size (undefined
behaviour in C++; the never-written bins read 0 in practice and are modelled so).
Run: python3 -I musket_cutoff_oracle.py   (self-test on hand histograms)
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import musket_oracle as m

DEFAULT_MAX_MULTI = 512
LOWER_BOUND_MULTI = 100
FOLD = {c: c for c in 'ACGT'}


def fold(r):
    """Musket Kmer::encode: every symbol but A/C/G/T (either case) is 0 = A."""
    return ''.join(c if c in 'ACGT' else 'A' for c in r.upper())


def histogram(reads, k, canonical=True, max_len=None):
    cnt = {}
    for r in reads:
        r = fold(r)
        if max_len is not None and len(r) > max_len:
            continue
        for i in range(len(r) - k + 1):
            x = r[i:i + k]
            if canonical:
                y = m.rc(x)
                x = x if x <= y else y  # any canonical form: only the grouping matters for the histogram
            cnt[x] = cnt.get(x, 0) + 1
    freqs = [0] * DEFAULT_MAX_MULTI
    max_multi = 1
    for v in cnt.values():
        if v < 2:
            continue
        max_multi = max(max_multi, v)
        freqs[DEFAULT_MAX_MULTI - 1 if v >= DEFAULT_MAX_MULTI else v] += 1
    merged = [0] * DEFAULT_MAX_MULTI
    j = 2
    while j < len(merged) and j < max_multi:
        merged[j] = freqs[j]
        j += 1
    if max_multi < len(merged):
        merged = merged[:max_multi]
    return merged


def find_watershed(freqs):
    oob = [False]
    n = len(freqs)

    def f(i):
        if i >= n:
            oob[0] = True
            return 0
        return freqs[i]

    valley = 2
    i = valley + 1
    while i < n:
        if f(i) > f(valley):
            break
        valley += 1
        i += 1
    valley += 1
    peak = valley
    max_m = f(peak)
    for i in range(peak + 1, n):
        if f(i) > max_m:
            max_m = f(i)
            peak = i
    min_m = f(valley)
    for i in range(valley + 1, peak):
        if f(i) < LOWER_BOUND_MULTI:
            continue
        if f(i) < min_m:
            min_m = f(i)
            valley = i
    return valley, oob[0]


def auto_cutoff(reads, k, canonical=True, max_len=None):
    return find_watershed(histogram(reads, k, canonical, max_len))


def correct_auto(reads, k, canonical=True, max_iters=2, num_errors=4, fix_quirks=True, exact=False):
    w, _ = auto_cutoff(reads, k, canonical, 255 if exact else None)
    return w, m.correct_all(reads, k, w, canonical, max_iters, num_errors, fix_quirks, exact)


if __name__ == '__main__':
    # hand histograms (index = multiplicity): bins 0/1 unused
    h = [0, 0, 500, 200, 80, 30, 60, 150, 300, 150, 60, 20, 5, 0]
    print('bimodal', find_watershed(h))          # first rise at 6 -> valley 6; peak 8; no candidate >= 100 below -> 6
    h2 = [0, 0, 900, 700, 400, 250, 160, 130, 180, 400, 700, 450, 200, 90, 30]
    print('error slope + genomic peak', find_watershed(h2))  # rise at 8; peak 10; i=9 400 !< 180 -> 8
    print('monotone (falls off the vector)', find_watershed([0, 0, 50, 30, 10, 5, 2]))
    print('too short', find_watershed([0]), find_watershed([0, 0, 7]))
