"""B10 R3-WP11 (A20-10 remainder, F460) oracle: the hit-saving cut-off of tblastn 2.12.0 is BLAST_SpougeEtoS with the constant subject length 3.

For random protein queries against random nucleotide databases (1-3 contigs) the lowest `-evalue` e*(U) at which a weak HSP whose
ungapped score equals its gapped score U is reported by tblastn (`-comp_based_stats 0 -seg no -sum_stats false`) is found by bisection
(0.05 %), and compared with the independent Python implementation of NCBI's `BLAST_SpougeStoE` (BLOSUM62 11/1 Gumbel parameters of
`blast_stat.c`, scipy-free erfc from math): e*(U) = Spouge(U + 1; m, n = 3, db = total nt / 3).
Usage: tblastn_cutoff_oracle.py SEED_FROM SEED_TO [query_length] [contig_lengths,comma]   (needs blast+ on PATH).
Prints one line per HSP: seed U e* model ratio.  Reference run of the WP: 80 HSPs, 14 databases, max |ratio - 1| 0.3 %."""
import math, os, random, re, subprocess, sys, tempfile

AA = "ACDEFGHIKLMNPQRSTVWY"
LAMBDA, K, A, B, ALPHA_V, BETA_V, SIGMA, TAU = 0.267, 0.041, 1.9, -26.6016, 42.6028, -903.31536, 43.6362, -928.11696


def spouge_e(score, m, n, db):
    """BLAST_SpougeStoE (blast_stat.c) for BLOSUM62 gap 11/1 with the unscaled Gumbel block."""
    c = 0.3989422804014327
    m_li = m - (A * score + B)
    v = max(2.0 * ALPHA_V / LAMBDA, ALPHA_V * score + BETA_V)
    sv = math.sqrt(v)
    mf = m_li / sv
    pm = math.erfc(-mf / math.sqrt(2)) / 2
    p1 = m_li * pm + sv * c * math.exp(-0.5 * mf * mf)
    n_lj = n - (A * score + B)
    nf = n_lj / sv
    pn = math.erfc(-nf / math.sqrt(2)) / 2
    p2 = n_lj * pn + sv * c * math.exp(-0.5 * nf * nf)
    cy = max(2.0 * SIGMA / LAMBDA, SIGMA * score + TAU)
    return (p1 * p2 + cy * pm * pn) * K * math.exp(-LAMBDA * score) * (db / n)


def tblastn(d, evalue, extra=()):
    return subprocess.run(["tblastn", "-query", d + "/q.faa", "-db", d + "/db", "-seg", "no", "-comp_based_stats", "0", "-sum_stats", "false",
                           "-outfmt", "6 qstart qend score", "-evalue", str(evalue), *extra], capture_output=True, text=True).stdout.splitlines()


def appears(d, evalue, qstart):
    return any(l.split("\t")[0] == str(qstart) for l in tblastn(d, evalue))


def threshold(d, qstart, hi=600.0):
    lo = 0.05
    if not appears(d, hi, qstart):
        return None
    while hi / lo > 1.0005:
        mid = math.sqrt(lo * hi)
        if appears(d, mid, qstart):
            hi = mid
        else:
            lo = mid
    return hi


def main():
    s0, s1 = int(sys.argv[1]), int(sys.argv[2])
    m = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    lens = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else [450]
    with tempfile.TemporaryDirectory() as d:
        for seed in range(s0, s1):
            rng = random.Random(seed)
            q = "".join(rng.choice(AA) for _ in range(m))
            open(d + "/q.faa", "w").write(">q\n" + q + "\n")
            open(d + "/s.fna", "w").write("".join(f">c{i}\n" + "".join(rng.choice("ACGT") for _ in range(L)) + "\n" for i, L in enumerate(lens)))
            subprocess.run(["makeblastdb", "-in", d + "/s.fna", "-dbtype", "nucl", "-out", d + "/db"], check=True, capture_output=True)
            ungapped = {}
            for l in tblastn(d, 1e5, ["-ungapped"]):
                a, _, c = l.split("\t")
                ungapped.setdefault(int(a), []).append(int(c))
            for l in tblastn(d, 600):
                a, _, c = l.split("\t")
                qs, sc = int(a), int(c)
                if sc > 24 or len(ungapped.get(qs, [])) != 1 or ungapped[qs][0] != sc:
                    continue
                e = threshold(d, qs)
                db = sum(lens) // 3
                model = spouge_e(sc + 1, m, 3, db)
                if e and e > spouge_e(sc, m, max(sum(lens) // 3, 1), db) * 1.03:   # gated by the cut-off, not by the final E-value
                    print(f"seed {seed} U {sc} e* {e:.4f} model {model:.4f} ratio {e / model:.4f}")


if __name__ == "__main__":
    main()
