#!/usr/bin/env python3
"""Independent transcription of the SPAdes `PairInfoCount` stage (R10-WP13, F920-F929; A22-4): insert size estimation + the raw paired index.

Source (ablab/spades tag v3.15.5 assembler/src, read as text): projects/spades/pair_info_count.cpp (PairInfoCount::run, CollectLibInformation, DEFilter, ProcessPairedReads,
ChooseProperMapper), common/paired_info/{is_counter.hpp (InsertSizeCounter), insert_size_refiner.hpp (get_median, get_mad, hist_crop, GetISInterval, find_median, find_mean),
pair_info_filler.hpp (LatePairedIndexFiller), paired_info_buffer.hpp / concurrent_pair_info_buffer.hpp (Add + InsertWithConj), index_point.hpp (RawGapPoint Shrink/Expand)},
common/assembly_graph/core/basic_graph_stats.hpp (Nx), common/modules/alignment/sequence_mapper.hpp (BasicSequenceMapper), configs/debruijn/{config.info (min_edge_length_for_is_count 0),
distance_estimation.info (de: raw_filter_threshold 2, max_distance_coeff 2, rounding_coeff 0.5, rounding_threshold 0)}.

The graph is built by `spades_oracle.spades` (the independent graph-simplification transcription, `LAST_GRAPH`), the mapper is `spades_oracle.map_read` (BasicSequenceMapper) over an index of all
edges; everything below the mapper is transcribed here.  Declared deviations: the counting Bloom filter of DEFilter (2-bit counters) is an exact counter; "Edge pairs" (a HyperLogLog estimate)
is the exact number of distinct edge pairs; libraries whose reads are all shorter than k (BWA-mem mapper) are not generated.

Usage: spades_pairinfo_oracle.py gen SEED N OUT.jsonl"""
import json, math, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_oracle as so
import spades_covmodel_oracle as cm
import spades_paired_real as sp

rc = so.rc
FLAGS = {'fr': (False, True), 'rf': (True, False), 'ff': (False, False), 'rr': (True, True)}


def round_half_away(x):
    return math.floor(x + 0.5) if x >= 0 else -math.floor(-x + 0.5)


# ---------------------------------------------------------------- insert_size_refiner.hpp
def get_median(hist):
    S = float(sum(hist.values()))
    s = S
    for key in sorted(hist):
        s -= hist[key]
        if s <= S / 2:
            return float(key)
    return -1.0


def get_mad(hist, median):
    h2 = {}
    for key in sorted(hist):
        h2[abs(key - int(median))] = hist[key]        # hist2[x] = count (assignment: a later key overwrites)
    return get_median(h2)


def find_median(hist):
    median = get_median(hist)
    mad = get_mad(hist, median)
    low, high = median - 5. * 1.4826 * mad, median + 5. * 1.4826 * mad
    cropped = {k: v for k, v in hist.items() if low <= k <= high}
    return get_median(cropped), get_mad(cropped, get_median(cropped)), cropped


def find_mean(hist):
    median = get_median(hist)
    mad = get_mad(hist, median)
    low, high = median - 5. * 1.4826 * mad, median + 5. * 1.4826 * mad

    def moments(lo, hi):
        n, s, s2 = 0, 0., 0.
        for key in sorted(hist):
            if key < lo or key > hi:
                continue
            n += hist[key]
            s += hist[key] * 1. * key
            s2 += hist[key] * 1. * key * key
        m = s / n
        return m, math.sqrt(s2 / n - m * m)
    mean, delta = moments(low, high)
    return moments(mean - 5 * delta, mean + 5 * delta)


def is_interval(quantile, hist):
    S = float(sum(hist.values()))
    lval, rval = S * (1 - quantile) / 2, S * (1 + quantile) / 2
    is_min, is_max = float(min(hist)), float(max(hist))
    cS = 0.
    for key in sorted(hist):
        if cS <= lval:
            is_min = float(key)
        elif cS <= rval:
            is_max = float(key)
        cS += hist[key]
    return is_min, is_max


# ---------------------------------------------------------------- stage
def nx(g, percent):
    lengths = sorted(g.length(e) for e in g.E)
    total = sum(lengths)
    len_perc = (1.0 - percent * 0.01) * float(total)
    for l in lengths:
        if float(l) >= len_perc:
            return l
        len_perc -= float(l)
    return 0


def pair_info_count(g, libs, de=None, min_edge=0):
    """libs: list of {'pairs': [(r1, r2)] on one strand}. Returns (edge length threshold, [per library dict])."""
    de = de or dict(raw_filter_threshold=2, max_distance_coeff=2.0, rounding_coeff=0.5, rounding_threshold=0.0)
    k, k1 = g.k, g.k + 1
    thr = max(min_edge, nx(g, 50))
    # normalised kmer map (EnsureBasicMapping), EdgeIndex of all edges
    km = {}
    for key in list(g.kmap):
        km[key] = g.substitute(key)
    g.kmap = km
    index = so.TipIndex(g, sorted(g.E), k1)
    out = []
    for li, lib in enumerate(libs):
        mapped = [(so.map_read(g, a, k1, index), so.map_read(g, b, k1, index), len(b)) for a, b in lib['pairs']]
        total = counted = negative = 0
        hist = {}
        distinct = set()
        for p1, p2, l2 in mapped:
            total += 1
            for a in p1:
                for b in p2:
                    distinct.add((a[0], b[0]))
            if len(p1) == 1 and len(p2) == 1 and p1[0][0] == p2[0][0] and g.length(p1[0][0]) >= thr:
                r1 = p1[0][3] - p1[0][1]          # mapped.start - initial.start
                r2 = p2[0][3] - p2[0][1]
                ins = r2 - r1 + l2 + 0
                if ins > 0:
                    hist[ins] = hist.get(ins, 0) + 1
                    counted += 1
                else:
                    negative += 1
        res = dict(total=total, mapped=counted, negative=negative, distinct=len(distinct), usable=False, estimate=None, raw=[])
        out.append(res)
        if counted == 0:
            continue
        mean, delta = find_mean(hist)
        median, mad, cropped = find_median(hist)
        if median < k + 2:
            continue
        left, right = is_interval(0.8, cropped)
        if not cropped:
            continue
        res['usable'] = True
        res['estimate'] = dict(mean=mean, deviation=delta, median=median, mad=mad, left=left, right=right, dist=sorted(cropped.items()))
        # DEFilter
        thr_f = de['raw_filter_threshold']
        filt = None
        if thr_f:
            filt = {}
            for p1, p2, _ in mapped:
                for a in p1:
                    for b in p2:
                        filt[(a[0], b[0])] = filt.get((a[0], b[0]), 0) + 1
                        c = (g.conj(b[0]), g.conj(a[0]))
                        filt[c] = filt.get(c, 0) + 1
        round_thr = 0 if filt is None else int(min(de['max_distance_coeff'] * delta * de['rounding_coeff'], de['rounding_threshold']))
        read_distance = int(mean)
        raw = {}

        def put(key, d, w):
            raw.setdefault(key, {})
            raw[key][d] = raw[key].get(d, 0.0) + w
        for p1, p2, l2 in mapped:
            for a in p1:
                for b in p2:
                    w = 1.0 if (filt is None or filt.get((a[0], b[0]), 0) > thr_f) else 0.0
                    if not w > 0.0:
                        continue
                    # PairedRead::distance() = corrected_insert_size() - second.size(), the insert being (size_t) mean_insert_size (pair_info_filler.hpp, paired_read.hpp)
                    kmer_distance = read_distance - l2 + b[2] - a[1]
                    d = kmer_distance + a[3] - b[4]
                    if round_thr > 1:
                        d = int(round_half_away(d / float(round_thr))) * round_thr
                    e1, e2 = a[0], b[0]
                    selfconj = e1 == g.conj(e2)
                    put((e1, e2), d, 2 * w if selfconj else w)
                    if not selfconj:
                        put((g.conj(e2), g.conj(e1)), d - g.length(e1) + g.length(e2), w)
        eidx = {seq: i for i, seq in enumerate(sorted(g.E[e]['seq'] for e in g.E))}
        res['raw'] = sorted([eidx[g.E[e1]['seq']], eidx[g.E[e2]['seq']], d, w] for (e1, e2), h in raw.items() for d, w in h.items())
    return thr, out, sorted(g.E[e]['seq'] for e in g.E)


def lib_pairs(reads, lib):
    f = FLAGS[lib['orientation']]
    idx = lib['pairs'] if lib['pairs'] is not None else [[i, i + 1] for i in range(0, len(reads) - 1, 2)]
    return [(rc(reads[a]) if f[0] else reads[a], rc(reads[b]) if f[1] else reads[b]) for a, b in idx]


def run_case(reads, ks, libs, opt=None):
    """The full oracle: the SPAdes graph of the last k + PairInfoCount for every library."""
    opt = dict(opt or so.DEFAULT_OPT)
    opt['gc'] = dict(so.DEFAULT_GC)
    opt['correctMismatches'] = True
    so.VERIFY_FAIL[0] = False
    so.STATS.clear()
    L = so.Libs([lib_pairs(reads, l) for l in libs])
    contigs, skipped = so.spades(reads, ks, None, None, False, opt, cm.fit, L, driver=True)
    g = so.LAST_GRAPH[0]
    thr, stats, edges = pair_info_count(g, [dict(pairs=p) for p in L])
    return contigs, thr, stats, skipped, edges


def sim_case(rng):
    rl = rng.choice([50, 60, 70])
    ks = rng.choice([[15], [17], [21], [15, 21], [17, 25], [21]])
    ks = [k for k in ks if k + 6 < rl] or [17]
    genome, segs = sp.make_genome(rng, 'ins' if rng.random() < 0.5 else 'rr', 21)
    # scale the genome down so that the Python transcription stays fast
    cut = rng.randint(500, 1100)
    genome = genome[:cut]
    segs = [[0, len(genome)]]
    nl = rng.choice([1, 1, 2])
    reads, libs, specs = [], [], []
    for _ in range(nl):
        orient = 'fr' if rng.random() < 0.6 else rng.choice(['rf', 'ff', 'rr'])
        mean_ins = rng.choice([150, 200, 250])
        sd = rng.choice([8, 15, 25])
        pairs = sp.sim_pairs(rng, genome, segs, rl, mean_ins, sd, rng.choice([25, 35]), rng.choice([0.0, 0.0, 0.004]), orient, 0)
        start = len(reads) // 2
        for a, b in pairs:
            specs += [a, b]
            reads += [sp.materialize(genome, rl, a), sp.materialize(genome, rl, b)]
        libs.append(dict(insert=float(mean_ins), sd=float(sd), orientation=orient, pairs=[[2 * j, 2 * j + 1] for j in range(start, start + len(pairs))]))
    return genome, reads, ks, libs, specs, rl


def gen(seed, n, out):
    sys.setrecursionlimit(100000)
    rng = random.Random(seed)
    rows = []
    while len(rows) < n:
        genome, reads, ks, libs, specs, rl = sim_case(rng)
        try:
            contigs, thr, stats, sk, edges = run_case(reads, ks, libs)
        except (AssertionError, ZeroDivisionError, ValueError, KeyError):
            continue
        if sk or so.VERIFY_FAIL[0] or not any(s['usable'] for s in stats):
            continue
        rows.append(dict(id=len(rows), genome=genome, readLength=rl, specs=specs, ks=ks, libs=libs, contigs=contigs, minEdge=thr, edges=edges, expected=stats))
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print('rows', len(rows), 'libs', sum(len(r['libs']) for r in rows), 'usable', sum(s['usable'] for r in rows for s in r['expected']),
          'raw points', sum(len(s['raw']) for r in rows for s in r['expected']))


if __name__ == '__main__':
    if sys.argv[1] == 'gen':
        gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
