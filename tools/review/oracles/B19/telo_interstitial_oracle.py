#!/usr/bin/env python3
"""B19 CHROM-TELO-001 oracle: variant repeats in AnalyzeTelomeres and FindInterstitialTelomericRepeats.

Usage: telo_interstitial_oracle.py OUT.tsv [TELOSCOPE_BINARY SEQTK_BINARY]

* terminal(): seqtk 1.5-r133 `stk_telo` scan (github.com/lh3/seqtk, MIT) with an extended k-mer set for variants.
* interstitial(): maximal scoring segments straight from the definition of Ruzzo & Tompa (1999): take the best segment
  (the shortest on a tie), then the same left and right of it. Quadratic, no code shared with the C# linear algorithm.
OUT.tsv: sequence, variants, terminal (len5 purity5 len3 purity3), arrays (start-end strand units hits/kmers).
With the binaries: terminal() is compared with `seqtk telo`; intact arrays with `teloscope -i` (vgl-hub, MIT), which counts
whole units only, so partial units at the edges (up to k - 1 bp) are the only difference allowed.
"""
import os
import random
import subprocess
import sys
import tempfile

UNIT, VARIANTS = "TTAGGG", ["TCAGGG", "TGAGGG", "TTGGGG"]


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def rotations(units):
    return {u[r:] + u[:r] for u in units for r in range(len(u))}


def terminal(seq, units, penalty=1, drop=2000, accepted=500):
    """[(length, purity) of the 5' end, of the 3' end]; the 3' scan stops at a 5' tract of the accepted length."""
    k, n, out = len(units[0]), len(seq), []
    for s, kmers in ((seq, rotations(map(rc, units))), (seq[::-1], {x[::-1] for x in rotations(units)})):
        # seqtk scores the 5' end from i >= k, the 3' end from the first complete k-mer
        first = k if s is seq else k - 1
        score = best = hits = best_hits = 0
        at = -1
        for i in range(n - (out[0][0] if out and out[0][0] >= accepted else 0)):
            hit = i >= k - 1 and s[i - k + 1:i + 1] in kmers
            if i >= first:
                score += 1 if hit else -penalty
                hits += hit
            if score > best:
                best, at, best_hits = score, i, hits
            elif best - score > drop:
                break
        out.append((at + 1, best_hits / (at - first + 1) if best else 0.0))
    return out


def segments(scores, lo, hi):
    best = None
    for a in range(lo, hi):
        total = 0
        for b in range(a, hi):
            total += scores[b]
            if total > 0 and (best is None or (total, a - b) > best[0]):
                best = ((total, a - b), a, b)
    if best is None:
        return []
    return segments(scores, lo, best[1]) + [best[1:]] + segments(scores, best[2] + 1, hi)


def interstitial(seq, units, penalty=1, min_units=4):
    k = len(units[0])
    (len5, _), (len3, _) = terminal(seq, units, penalty)
    found = []
    for strand, us in (("+", units), ("-", [rc(u) for u in units])):
        kmers = rotations(us)
        scores = [1 if seq[i:i + k] in kmers else -penalty for i in range(len(seq) - k + 1)]
        for a, b in segments(scores, 0, len(scores)):
            end, count = b + k, seq[a:b + k].count(us[0])
            is_end = end > len(seq) - len3 if strand == "+" else a < len5
            if count >= min_units and not is_end:
                found.append((a, end, strand, count, sum(s > 0 for s in scores[a:b + 1]), b - a + 1))
    return sorted(found)


def tract(rng, units, count, error):
    s = list("".join(rng.choice(units) if len(units) > 1 and rng.random() < 0.3 else UNIT for _ in range(count)))
    for i in range(len(s)):
        if rng.random() < error:
            s[i] = rng.choice("ACGTN")
    s = "".join(s)
    return s[rng.randrange(6):len(s) - rng.randrange(6)]


def cases(rng, number):
    for case in range(number):
        units = [UNIT] + (VARIANTS if case % 2 else [])
        random_dna = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
        parts = [rc(tract(rng, units, rng.randrange(1, 25), 0.02)) if rng.random() < 0.6 else ""]
        for _ in range(rng.randrange(4)):
            array = tract(rng, units, rng.randrange(2, 14), rng.choice([0, 0.02, 0.06]))
            parts += [random_dna(rng.choice([0, 2, 10, 60])), array if rng.random() < 0.5 else rc(array)]
        parts += [random_dna(rng.randrange(40)), tract(rng, units, rng.randrange(1, 25), 0.02) if rng.random() < 0.6 else ""]
        seq = "".join(parts)
        if seq:
            yield seq, units


def check_seqtk(binary, seqs):
    with tempfile.NamedTemporaryFile("w", suffix=".fa") as fa:
        fa.write("".join(f">{i}\n{s}\n" for i, s in enumerate(seqs)))
        fa.flush()
        rows = subprocess.run([binary, "telo", "-s", "1", fa.name], capture_output=True, text=True, check=True).stdout.split("\n")
    got = {tuple(map(int, r.split("\t")[:3])) for r in rows if r.count("\t") >= 3}
    want = set()
    for i, s in enumerate(seqs):
        (a, _), (b, _) = terminal(s, [UNIT], accepted=1)
        want |= {(i, 0, a)} if a else set()
        want |= {(i, len(s) - b, len(s))} if b else set()
    print(f"seqtk telo: {len(want)} tracts expected, {len(got ^ want)} differences")


def check_teloscope(binary, rng, number=60):
    ok = arrays = 0
    with tempfile.TemporaryDirectory() as tmp:
        path, expected = os.path.join(tmp, "a.fa"), {}
        with open(path, "w") as fa:
            for i in range(number):
                units = [UNIT] + VARIANTS
                parts, pos, want = [], 0, []
                for _ in range(3):
                    gap = "".join(rng.choice("AC") for _ in range(700)) + "A"
                    array = "TTAGGG" + "".join(rng.choice(units) if rng.random() < 0.2 else UNIT for _ in range(rng.randrange(6, 40))) + "TTAGGG"
                    want.append((pos + len(gap), pos + len(gap) + len(array), array))
                    parts += [gap, array]
                    pos += len(gap) + len(array)
                parts.append("CA" * 2000)
                fa.write(f">s{i}\n{''.join(parts)}\n")
                expected[f"s{i}"] = ("".join(parts), units)
        subprocess.run([binary, path, "-o", tmp, "-i", "-c", UNIT, "-p", ",".join([UNIT] + VARIANTS)], capture_output=True, check=True)
        rows = [r.split("\t") for r in open(os.path.join(tmp, "a.fa_interstitial_telomeres.bed")) if r.strip() and r[0] != "#"]
        for name, (seq, units) in expected.items():
            ours = interstitial_fast(seq, units)
            theirs = sorted((int(r[1]), int(r[2])) for r in rows if r[0] == name)
            arrays += len(theirs)
            ok += len(ours) == len(theirs) and all(0 <= t[0] - o[0] <= 5 and 0 <= o[1] - t[1] <= 5 for o, t in zip(ours, theirs))
    print(f"teloscope -i: {ok}/{number} sequences agree ({arrays} arrays)")


def interstitial_fast(seq, units):
    """interstitial() on windows around the hits (gaps of the synthetic genomes hold no hit)."""
    kmers, k = rotations(units), len(units[0])
    hits = [i for i in range(len(seq) - k + 1) if seq[i:i + k] in kmers]
    groups = []
    for h in hits:
        if groups and h - groups[-1][1] < 300:
            groups[-1][1] = h
        else:
            groups.append([h, h])
    pad = "C" * 300  # longer than any array here, so that no array is taken for a telomere
    return [(a + s - len(pad), e + s - len(pad))
            for s, t in groups for a, e, *_ in interstitial(pad + seq[s:t + k] + pad, units)]


if __name__ == "__main__":
    rng = random.Random(19)
    data = list(cases(rng, 400))
    with open(sys.argv[1], "w") as out:
        for seq, units in data:
            ends = " ".join(f"{n} {p!r}" for n, p in terminal(seq, units))
            its = ";".join(f"{a}-{b} {s} {c} {h}/{m}" for a, b, s, c, h, m in interstitial(seq, units))
            out.write("\t".join([seq, ",".join(units[1:]), ends, its]) + "\n")
    print(f"{len(data)} cases, {sum(len(interstitial(s, u)) for s, u in data)} interstitial arrays")
    if len(sys.argv) > 3:
        check_seqtk(sys.argv[3], [s for s, u in data])
        check_teloscope(sys.argv[2], rng)
