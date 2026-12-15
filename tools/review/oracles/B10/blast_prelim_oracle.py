"""B10 R10-WP12 (A22-10) oracle: BlastProteinExtension.PreliminaryFrame / CompareByScore and BlastCompositionRedo.ReapContained.
* ScoreCompareHSPs (blast_hits.c) and s_HitlistReapContained / CONTAINED_IN_HSP (blast_kappa.c) are transcribed from the NCBI C text
  (functools.cmp_to_key for the comparator; the reap loop verbatim).
* The preliminary gapped stage is checked against Biopython 1.88 PairwiseAligner local alignment (BLOSUM62, gap of length k costs 11 + k,
  i.e. open -12 / extend -1): a planted homologous region (substitutions + one gap) inside random flanks, word hits = every identical 3-mer;
  cases with several optimal alignments (alignments != 1) are discarded so coordinates are unambiguous.
Usage: python3 -I blast_prelim_oracle.py OUT.jsonl SEED   (needs Biopython)."""
import functools, json, random, sys
from Bio import Align
from Bio.Align import substitution_matrices

AA = "ARNDCQEGHILKMFPSTWYV"
ROB = dict(A=78.05, C=19.25, D=53.64, E=62.95, F=38.56, G=73.77, H=21.99, I=51.42, K=57.44, L=90.19, M=22.43, N=44.87, P=52.03, Q=42.64, R=51.29, S=71.20, T=58.41, V=64.41, W=13.30, Y=32.16)

def bl(a, b): return (a > b) - (a < b)

def score_compare(h1, h2):
    """ScoreCompareHSPs: score desc, subject.offset asc, subject.end desc, query.offset asc, query.end desc."""
    r = bl(h2["score"], h1["score"])
    if r == 0: r = bl(h1["so"], h2["so"])
    if r == 0: r = bl(h2["se"], h1["se"])
    if r == 0: r = bl(h1["qo"], h2["qo"])
    if r == 0: r = bl(h2["qe"], h1["qe"])
    return r

def contained(a, b, c, d, e, f): return (a <= c and b >= c) and (d <= f and e >= f)

def reap(arr):
    arr = list(arr)
    for iread in range(1, len(arr)):
        h1 = arr[iread]
        for back in range(iread):
            if h1 is None: break
            h2 = arr[back]
            if h2 is None: continue
            if h2["frame"] == h1["frame"] and contained(h2["qo"], h2["qe"], h1["qo"], h2["so"], h2["se"], h1["so"]) \
               and contained(h2["qo"], h2["qe"], h1["qe"], h2["so"], h2["se"], h1["se"]) and h1["score"] <= h2["score"]:
                arr[iread] = h1 = None
    return [x for x in arr if x is not None]

def rand_hsps(rng, n):
    out = []
    for _ in range(n):
        qo = rng.randint(0, 60); so = rng.randint(0, 60)
        out.append(dict(score=rng.choice([30, 40, 50, 50, 60]), qo=qo, qe=qo + rng.randint(3, 40), so=so, se=so + rng.randint(3, 40), frame=rng.choice([1, 1, -2])))
    return out

def main():
    outp, seed = sys.argv[1], int(sys.argv[2])
    rng = random.Random(seed)
    rows = []
    for _ in range(40):
        hs = rand_hsps(rng, rng.randint(2, 14))
        srt = sorted(hs, key=functools.cmp_to_key(score_compare))
        rows.append(dict(op="cmp", hsps=hs, order=[hs.index(h) if hs.count(h) == 1 else -1 for h in srt], sorted=srt))
        rows.append(dict(op="reap", hsps=srt, kept=reap(srt)))
    al = Align.PairwiseAligner()
    al.mode = "local"; al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -12; al.extend_gap_score = -1
    w = [ROB[a] for a in AA]
    made = 0
    while made < 12:
        n = rng.randint(70, 140)
        q = "".join(rng.choices(AA, weights=w, k=n))
        reg = list(q[10:n - 10])
        for _ in range(rng.randint(2, 6)):
            reg[rng.randrange(len(reg))] = rng.choice(AA)
        if rng.random() < 0.7:
            p = rng.randrange(20, len(reg) - 20)
            reg[p:p + rng.randint(1, 3)] = [] if rng.random() < 0.5 else rng.choices(AA, k=rng.randint(1, 3))
        left = "".join(rng.choices(AA, weights=w, k=rng.randint(10, 60))); right = "".join(rng.choices(AA, weights=w, k=rng.randint(10, 60)))
        s = left + "".join(reg) + right
        alns = al.align(q, s)
        if len(alns) != 1: continue
        a = alns[0]
        qb, sb = a.aligned
        rows.append(dict(op="prelim", query=q, subject=s, score=a.score, qs=int(qb[0][0]), qe=int(qb[-1][1]), ss=int(sb[0][0]), se=int(sb[-1][1])))
        made += 1
    with open(outp, "w") as fh:
        for r in rows: fh.write(json.dumps(r) + "\n")

if __name__ == "__main__":
    main()
