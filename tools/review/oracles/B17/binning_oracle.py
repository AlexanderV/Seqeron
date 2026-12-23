#!/usr/bin/env python3
"""Expected values for the META-BIN-001 tests of BinContigs / TETRA z-scores / BinContigsMetaBat2.

`python3 -I tools/review/oracles/B17/binning_oracle.py` (metabat2 2.15 on PATH for the last section).
1. Teeling et al. 2004 z-scores (words containing a non-ACGT symbol are not words, as in pyani/tetra.py and
   MetaBAT; strands counted separately, see tetra_oracle.py) and their Pearson correlation (scipy).
2. The former BinContigs distance (strand-specific 4-mer frequencies over observed words) on the test community,
   showing that it splits genomes by strand.
3. The partitions metabat2 gives for the deterministic test communities (same generator as the C# tests).
"""
import itertools, os, subprocess, tempfile
from scipy.stats import pearsonr

WORDS = ["".join(p) for p in itertools.product("ACGT", repeat=4)]
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMPLEMENT)[::-1]


def zscores(seq):
    seq = "".join(c if c in "ACGT" else "N" for c in seq.upper())
    # Strands are counted separately (pyani/tetra.py): the N keeps words from spanning the junction.
    ext = seq + "N" + "".join(c if c == "N" else c.translate(COMPLEMENT) for c in seq[::-1])
    def count(k):
        d = {}
        for i in range(len(ext) - k + 1):
            w = ext[i:i + k]
            if "N" not in w:
                d[w] = d.get(w, 0) + 1
        return d
    n2, n3, n4 = count(2), count(3), count(4)
    z = []
    for w in WORDS:
        m, p, s = n2.get(w[1:3], 0), n3.get(w[:3], 0), n3.get(w[1:], 0)
        if m == 0:
            z.append(0.0)
            continue
        e = p * s / m
        v = e * (m - p) * (m - s) / (m * m)
        z.append((n4.get(w, 0) - e) / v ** 0.5 if v > 0 else 0.0)
    return z


class Lcg:
    """MINSTD (x -> 48271 x mod 2^31-1), mirrored in the C# tests."""
    def __init__(self, seed):
        self.x = seed

    def next(self, n):
        self.x = self.x * 48271 % 2147483647
        return self.x % n


def genome_contig(rng, genome, length):
    """Order-1 chain: genome g prefers the successor (previous + g + 1) % 4 (g < 3); g = 3 prefers a repeat."""
    prev, out = 0, []
    for _ in range(length):
        r = rng.next(10)
        nxt = (prev + genome + 1) % 4 if r < 5 else rng.next(4)
        out.append("ACGT"[nxt])
        prev = nxt
    return "".join(out)


def community(seed, sizes, depths, lengths):
    rng = Lcg(seed)
    contigs = []
    for g, size in enumerate(sizes):
        for i in range(size):
            length = lengths[i % len(lengths)]
            seq = genome_contig(rng, g, length)
            mean = [d * (95 + rng.next(11)) / 100 for d in depths[g]]
            contigs.append((f"g{g}_{i}", seq, mean))
    return contigs


def skewed_contig(rng, weights, length):
    """Independent bases with per-mille weights of A, C, G, T (strand-asymmetric composition)."""
    out = []
    for _ in range(length):
        r, i = rng.next(1000), 0
        while r >= weights[i]:
            r -= weights[i]
            i += 1
        out.append("ACGT"[i])
    return "".join(out)


def metabat(contigs, min_contig, min_size, seed=1, depth_text=None):
    """Bins (sorted by first contig) and the --unbinned / tooShort / lowDepth lists of metabat2 -l."""
    with tempfile.TemporaryDirectory() as work:
        with open(f"{work}/a.fa", "w") as f:
            f.writelines(f">{n}\n{s}\n" for n, s, _ in contigs)
        cmd = ["metabat2", "-i", f"{work}/a.fa", "-o", f"{work}/cls", "--saveCls", "--unbinned", "--noBinOut",
               "-l", "-v", "-t", "1", "-m", str(min_contig), "-s", str(min_size), "--seed", str(seed)]
        samples = len(contigs[0][2])
        if depth_text is not None:
            open(f"{work}/d.tsv", "w").write(depth_text)
            cmd += ["-a", f"{work}/d.tsv"]
        elif samples:
            with open(f"{work}/d.tsv", "w") as f:
                f.write("contigName\t" + "\t".join(f"s{i}" for i in range(samples)) + "\n")
                f.writelines(n + "\t" + "\t".join(repr(x) for x in m) + "\n" for n, _, m in contigs)
            cmd += ["-a", f"{work}/d.tsv", "--cvExt"]
        subprocess.run(cmd, check=True, capture_output=True)
        clusters = {}
        for line in open(f"{work}/cls"):
            name, label = line.split()
            if label != "0":
                clusters.setdefault(label, []).append(name)

        def labels(suffix):
            path = f"{work}/cls.{suffix}"
            return open(path).read().split() if os.path.exists(path) else []

        return (sorted(clusters.values(), key=lambda m: m[0]),
                {k: labels(k) for k in ("unbinned", "tooShort", "lowDepth")})


def strands(seed, per_genome, length):
    """Two genomes of equal GC, every second contig reverse complemented; one coverage."""
    rng = Lcg(seed)
    out = []
    for genome, weights in (("a", [400, 200, 300, 100]), ("b", [300, 100, 400, 200])):
        for i in range(per_genome):
            s = skewed_contig(rng, weights, length)
            out.append((f"{genome}{i}", rc(s) if i % 2 else s, [10]))
    return out


def jgi_table(contigs):
    """Layout of jgi_summarize_bam_contig_depths (printDepthTable)."""
    n = len(contigs[0][2])
    rows = ["contigName\tcontigLen\ttotalAvgDepth\t" + "\t".join(f"s{i}.bam\ts{i}.bam-var" for i in range(n))]
    for name, s, mean in contigs:
        rows.append("\t".join([name, str(len(s)), repr(sum(mean))] + [f"{m!r}\t{2 * m!r}" for m in mean]))
    return "\n".join(rows) + "\n"


def old_distance(a, b):
    def freq(s):
        d = {}
        for i in range(len(s) - 3):
            d[s[i:i + 4]] = d.get(s[i:i + 4], 0) + 1
        return {k: v / sum(d.values()) for k, v in d.items()}
    fa, fb = freq(a), freq(b)
    keys = sorted(set(fa) | set(fb))
    return (1 - pearsonr([fa.get(k, 0) for k in keys], [fb.get(k, 0) for k in keys])[0]) / 2


def main():
    seq = "ACGTTGCAAGGCTNNACGATCGATTTACGGGATCCATGCARTTAGGC" * 3
    z = zscores(seq)
    for w in ("ACGT", "GCAA", "CGAT", "CCGG", "TTAC"):
        print("z", w, repr(z[WORDS.index(w)]))
    print("r", repr(pearsonr(z, zscores("AAGGCCTTACGGATCCGATCGTACGATCAGGCTTAACCGGTTGCAGT" * 3))[0]))

    rng = Lcg(11)
    a = [skewed_contig(rng, [400, 200, 300, 100], 4000) for _ in range(2)]
    b = skewed_contig(rng, [300, 100, 400, 200], 4000)
    print("old distance: same genome same strand", old_distance(a[0], a[1]), "same genome opposite strand",
          old_distance(a[0], rc(a[1])), "different genome", old_distance(a[0], b))

    depths4 = [[10, 40, 5, 22], [60, 8, 30, 3]]
    print("A", metabat(community(5, [8, 8, 8], [[], [], []], [3000, 6000, 12000]), 2500, 50000))
    print("B", metabat(community(9, [30, 30], depths4, [3000, 5000, 4000, 6000, 1800]), 2500, 20000))
    print("C", metabat(community(9, [30, 30], [[], []], [3000, 5000, 4000, 6000, 1800]), 2500, 20000))

    for per_genome, length in ((12, 5000), (20, 5000)):
        print("strands", per_genome, metabat(strands(21, per_genome, length), 2500, 20000))

    # Unbinned output: community B plus a short, a too-low-depth and a recruit-only contig.
    d = community(9, [30, 30], depths4, [3000, 5000, 4000, 6000, 1800])
    rng = Lcg(3)
    d += [("tiny", genome_contig(rng, 0, 999), [10, 40, 5, 22]), ("faint", genome_contig(rng, 0, 4000), [0.5, 0.2, 0.9, 0.1])]
    print("D jgi", metabat(d, 2500, 20000, depth_text=jgi_table(d)))

    # Snapshot and metamorphic-test community (one sample).
    bins, _ = metabat(community(13, [30, 30], [[10], [45]], [3000, 5000, 4000, 6000]), 2500, 20000)
    sizes = {n: len(s) for n, s, _ in community(13, [30, 30], [[10], [45]], [3000, 5000, 4000, 6000])}
    gc = {n: (s.count("G") + s.count("C")) / len(s) for n, s, _ in community(13, [30, 30], [[10], [45]], [3000, 5000, 4000, 6000])}
    print("E", [(len(b), sum(sizes[x] for x in b), round(sum(gc[x] for x in b) / len(b), 4)) for b in bins])


if __name__ == "__main__":
    main()
