"""PredictGBands oracle: in silico Giemsa staining (Niimura Y, Gojobori T (2002), PNAS 99:797-802, PMC117385).

Independent implementation (numpy, cumulative counts) of the published method on the UCSC hg38 assembly, compared with the
UCSC cytoBand track. Per chromosomal arm: a 10-kb step is dark when the GC content of the 2.5-Mb window around it is lower
than that of the 9.3-Mb window. Prints the similarity score S of the paper (Needleman-Wunsch alignment of dark bands,
L = 4.0 Mb), its value for shuffled 10-kb fragments, the fraction of bases with the same dark/light call, and for the
sequence that is dark in both the agreement of the intensity (nearest of the four mean GC contents given in the paper).

  curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit
  curl -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz
  python3 -I gband_oracle.py hg38.2bit cytoBand.txt.gz [--shuffles 200] [--out bands.tsv]
"""
import argparse
import gzip
import struct

import numpy as np

STEP, LOCAL, REGIONAL, L = 10_000, 2_500_000, 9_300_000, 4e6
STAINS = {"gpos100": 0.365, "gpos75": 0.380, "gpos50": 0.403, "gpos25": 0.418}
CHROMOSOMES = [f"chr{c}" for c in [*range(1, 23), "X", "Y"]]


def read_2bit(path, name):
    """(is G/C, is A/C/G/T) as boolean arrays."""
    with open(path, "rb") as f:
        _, _, count, _ = struct.unpack("<4I", f.read(16))
        for _ in range(count):
            size = f.read(1)[0]
            key = f.read(size).decode()
            offset, = struct.unpack("<I", f.read(4))
            if key == name:
                break
        else:
            raise KeyError(name)
        f.seek(offset)
        length, blocks = struct.unpack("<2I", f.read(8))
        starts = np.frombuffer(f.read(4 * blocks), "<u4")
        sizes = np.frombuffer(f.read(4 * blocks), "<u4")
        masked, = struct.unpack("<I", f.read(4))
        f.seek(8 * masked + 4, 1)
        packed = np.frombuffer(f.read((length + 3) // 4), np.uint8)
    # T=0 C=1 A=2 G=3: C and G are the odd codes.
    gc = np.empty(len(packed) * 4, bool)
    for i in range(4):
        gc[i::4] = (packed >> (6 - 2 * i)) & 1
    gc = gc[:length]
    valid = np.ones(length, bool)
    for s, n in zip(starts, sizes):
        valid[s:s + n] = False
    return gc & valid, valid


def counts(flags):
    """Cumulative counts at multiples of STEP / 2 and at the end."""
    edges = np.arange(0, len(flags), STEP // 2)
    return np.concatenate([[0], np.cumsum(np.add.reduceat(flags, edges, dtype=np.int64))])


def stain(gc, valid):
    """1 dark, 0 light, -1 no call, per 10-kb step of one arm (windows centred on the step, cut at the arm ends)."""
    length = len(gc)
    cg, cv = counts(gc), counts(valid)
    last = len(cg) - 1
    centre = 2 * np.arange(-(-length // STEP)) + 1

    def window(size):
        half = size // STEP  # half the window in units of STEP / 2
        lo, hi = np.clip(centre - half, 0, last), np.clip(centre + half, 0, last)
        return cg[hi] - cg[lo], cv[hi] - cv[lo], lo, hi

    g1, n1, a1, b1 = window(LOCAL)
    g2, n2, a2, b2 = window(REGIONAL)
    call = (g1 * n2 < g2 * n1).astype(int)
    call[(n1 == 0) | ((a1 == a2) & (b1 == b2))] = -1
    return call


def runs(call):
    """(first step, end step, value) of every run."""
    edges = np.flatnonzero(np.diff(call)) + 1
    bounds = [0, *edges, len(call)]
    return [(a, b, int(call[a])) for a, b in zip(bounds, bounds[1:])]


def similarity(a, b):
    """Score S of the paper for two lists of dark bands (start, end)."""
    f = [-sum(e - s for s, e in b[:j]) / L for j in range(len(b) + 1)]
    for s1, e1 in a:
        row = [f[0] - (e1 - s1) / L]
        for j, (s2, e2) in enumerate(b, 1):
            local = 1 - (abs(s1 - s2) + abs(e1 - e2) + abs((e1 - s1) - (e2 - s2))) / (2 * L)
            row.append(max(f[j - 1] + local, f[j] - (e1 - s1) / L, row[j - 1] - (e2 - s2) / L))
        f = row
    return f[-1]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("genome")
    parser.add_argument("bands")
    parser.add_argument("--shuffles", type=int, default=200)
    parser.add_argument("--chromosomes", nargs="*", default=CHROMOSOMES)
    parser.add_argument("--out", help="write the predicted bands (chromosome, start, end, stain, GC) here")
    args = parser.parse_args()

    ideogram = {}
    for line in gzip.open(args.bands, "rt"):
        chrom, start, end, name, colour = line.rstrip("\n").split("\t")
        ideogram.setdefault(chrom, []).append((int(start), int(end), name, colour))

    rng = np.random.default_rng(1)
    out = open(args.out, "w") if args.out else None
    total, stains = np.zeros((2, 2), np.int64), np.zeros((4, 4))
    shuffled_total, score_total, expected_total, significant, arms = np.zeros((2, 2)), 0, 0, 0, 0
    print("arm\tMb\tS\tS_shuffled\tsd\tz\tconcordance")
    for chrom in args.chromosomes:
        gc, valid = read_2bit(args.genome, chrom)
        acen = [b for b in ideogram[chrom] if b[3] == "acen"]
        c0, c1 = min(b[0] for b in acen), max(b[1] for b in acen)
        for arm, lo, hi in (("p", 0, c0), ("q", c1, len(gc))):
            g, v = gc[lo:hi], valid[lo:hi]
            truth = [(b[0] - lo, b[1] - lo, b[3]) for b in ideogram[chrom] if lo <= b[0] < hi]
            dark = []
            for s, e, colour in truth:
                if colour.startswith("gpos"):
                    if dark and dark[-1][1] == s:
                        dark[-1] = (dark[-1][0], e)  # neighbouring dark bands are one dark run
                    else:
                        dark.append((s, e))
            # Per step: 1 dark, 0 light, -1 stalk/heteromorphic (not compared).
            reference = np.full(-(-(hi - lo) // STEP), -1)
            for s, e, colour in truth:
                if colour == "gneg" or colour.startswith("gpos"):
                    reference[s // STEP:-(-e // STEP)] = colour != "gneg"

            def evaluate(call):
                bands = [(a * STEP, min(b * STEP, hi - lo)) for a, b, value in runs(call) if value == 1]
                ok = (call >= 0) & (reference >= 0)
                table = np.zeros((2, 2), np.int64)
                np.add.at(table, (reference[ok], call[ok]), 1)
                return similarity(dark, bands), table

            call = stain(g, v)
            for a, b, value in runs(call):
                a, b = a * STEP, min(b * STEP, hi - lo)
                n = np.count_nonzero(v[a:b])
                if value < 0 or n == 0:
                    continue
                content = np.count_nonzero(g[a:b]) / n
                colour = min(STAINS, key=lambda x: abs(STAINS[x] - content)) if value else "gneg"
                if out:
                    print(chrom, lo + a, lo + b, colour, f"{content:.9f}", sep="\t", file=out)
                for s, e, expected in truth if value else ():
                    if expected in STAINS and min(b, e) > max(a, s):
                        stains[[*STAINS].index(expected), [*STAINS].index(colour)] += min(b, e) - max(a, s)
            s, table = evaluate(call)
            total += table
            if not table.sum():
                continue

            # Null model of the paper: 10-kb fragments of the arm in random order.
            fragments = (hi - lo) // STEP
            null = []
            fg = np.add.reduceat(g, np.arange(0, fragments * STEP, STEP // 2), dtype=np.int64)[:fragments * 2].reshape(-1, 2)
            fv = np.add.reduceat(v, np.arange(0, fragments * STEP, STEP // 2), dtype=np.int64)[:fragments * 2].reshape(-1, 2)
            keep = fv.sum(1) > 0
            for _ in range(args.shuffles):
                order = np.arange(fragments)
                order[keep] = rng.permutation(np.flatnonzero(keep))
                sg, sv = (np.concatenate([[0], np.cumsum(x[order].ravel())]) for x in (fg, fv))
                centre = 2 * np.arange(fragments) + 1

                def window(size, c):
                    half = size // STEP
                    return c[np.clip(centre + half, 0, 2 * fragments)] - c[np.clip(centre - half, 0, 2 * fragments)]

                shuffled = np.full(len(reference), -1)
                n1, n2 = window(LOCAL, sv), window(REGIONAL, sv)
                shuffled[:fragments] = np.where(n1 > 0, window(LOCAL, sg) * n2 < window(REGIONAL, sg) * n1, -1)
                score, t = evaluate(shuffled)
                shuffled_total += t / args.shuffles
                null.append(score)
            mean, sd = np.mean(null), np.std(null)
            z = (s - mean) / sd if sd else float("nan")
            arms, significant = arms + 1, significant + (z > 1.645)
            score_total, expected_total = score_total + s, expected_total + mean
            print(f"{chrom}{arm}\t{(hi - lo) / 1e6:.0f}\t{s:.2f}\t{mean:.2f}\t{sd:.2f}\t{z:.1f}\t"
                  f"{np.trace(table) / table.sum():.3f}")

    print(f"total S {score_total:.2f}, shuffled {expected_total:.2f}; {significant} of {arms} arms P < 0.05 (one-sided)")
    for name, t in (("observed", total), ("shuffled", shuffled_total)):
        n = t.sum()
        chance = (t.sum(0) * t.sum(1)).sum() / n ** 2
        print(f"{name}: concordance {np.trace(t) / n:.4f}, sensitivity (dark) {t[1, 1] / t[1].sum():.4f}, "
              f"specificity {t[0, 0] / t[0].sum():.4f}, kappa {(np.trace(t) / n - chance) / (1 - chance):.4f}, steps {n:.0f}")
    n = stains.sum()
    print(f"intensity: same level {np.trace(stains) / n:.4f} (by chance {(stains.sum(0) * stains.sum(1)).sum() / n ** 2:.4f}), "
          f"same or next {sum(np.trace(stains, k) for k in (-1, 0, 1)) / n:.4f}; Mb, rows UCSC gpos100/75/50/25")
    print(np.round(stains / 1e6, 1))


if __name__ == "__main__":
    main()
