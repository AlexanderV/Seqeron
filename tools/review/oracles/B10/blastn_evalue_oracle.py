#!/usr/bin/env python3
"""Oracle for R1-WP12 (A11-3a): Karlin-Altschul E-value / bit score of a blastn hit.

Ports NCBI blast_stat.c BLAST_ComputeLengthAdjustment + the blastn gapped table row for
reward 2 / penalty -3 / gap open 5 / extend 2 (lambda .625, K .41, H .78, alpha .8, beta -2) and compares
with the real NCBI BLAST+ blastn (-task blastn) run on a random synthetic subject.
Usage: python3 -I blastn_evalue_oracle.py [seed]    (needs ncbi-blast+ on PATH; prints a table; exit 1 on mismatch)
Also: python3 -I blastn_evalue_oracle.py --table  prints the pure-formula reference values used by the C# tests.
"""
import math, os, random, subprocess, sys, tempfile

LAMBDA, K, H, ALPHA, BETA = 0.625, 0.41, 0.78, 0.8, -2.0


def length_adjustment(m, n, N, K=K, alpha_d_lambda=ALPHA / LAMBDA, beta=BETA):
    logK = math.log(K)
    c = n * m - max(m, n) / K
    if c < 0:
        return 0
    ell_max = 2 * c / ((m * N + n) + math.sqrt((m * N + n) ** 2 - 4 * N * c))
    ell_min, ell_next, converged = 0.0, 0.0, False
    for i in range(1, 21):
        ell = ell_next
        ss = (m - ell) * (n - N * ell)
        ell_bar = alpha_d_lambda * (logK + math.log(ss)) + beta
        if ell_bar >= ell:
            ell_min = ell
            if ell_bar - ell_min <= 1.0:
                converged = True
                break
            if ell_min == ell_max:
                break
        else:
            ell_max = ell
        if ell_min <= ell_bar <= ell_max:
            ell_next = ell_bar
        else:
            ell_next = ell_max if i == 1 else (ell_min + ell_max) / 2
    res = int(ell_min)
    if converged:
        ell = math.ceil(ell_min)
        if ell <= ell_max:
            ss = (m - ell) * (n - N * ell)
            if alpha_d_lambda * (logK + math.log(ss)) + beta >= ell:
                res = int(ell)
    return res


def evalue(score, m, n, N):
    score -= score % 2  # blastn_values_2_3 "can only be applied to even scores": odd raw score rounded down (blast_stat.c round_down)
    la = length_adjustment(m, n, N)
    m_eff = m - la
    n_eff = max(n - N * la, 1)
    return K * m_eff * n_eff * math.exp(-LAMBDA * score), la


def bits(score):  # bit score uses the raw (unrounded) score; only the E-value rounds odd scores down
    return (LAMBDA * score - math.log(K)) / math.log(2)


def main():
    if "--table" in sys.argv:
        for (m, n, N, s) in [(1000, 5_000_000, 3, 100), (300, 1_000_000, 1, 60), (500, 10_000_000, 20, 120), (100, 100_000, 2, 40)]:
            e, la = evalue(s, m, n, N)
            print(m, n, N, s, la, repr(e), repr(bits(s)))
        return 0
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    rng = random.Random(seed)
    rnd = lambda L: "".join(rng.choice("ACGT") for _ in range(L))
    d = tempfile.mkdtemp()
    subj = [rnd(40000), rnd(25000)]
    q = rnd(400)
    mut = list(q)
    for i in range(len(mut)):
        if rng.random() < 0.12:
            mut[i] = rng.choice("ACGT")
    subj[0] = subj[0][:10000] + "".join(mut) + subj[0][10400:]
    with open(d + "/db.fa", "w") as f:
        for i, s in enumerate(subj):
            f.write(f">s{i}\n{s}\n")
    open(d + "/q.fa", "w").write(f">q\n{q}\n")
    subprocess.run(["makeblastdb", "-in", d + "/db.fa", "-dbtype", "nucl", "-out", d + "/db"], check=True, capture_output=True)
    out = subprocess.run(["blastn", "-task", "blastn", "-query", d + "/q.fa", "-db", d + "/db", "-reward", "2", "-penalty", "-3",
                          "-gapopen", "5", "-gapextend", "2", "-dust", "no", "-evalue", "1000", "-word_size", "11",
                          "-outfmt", "6 sseqid sstart send score bitscore evalue"], check=True, capture_output=True, text=True).stdout
    n, N, m = sum(map(len, subj)), len(subj), len(q)
    bad = 0
    for line in out.strip().splitlines():
        sid, ss, se, sc, bs, ev = line.split("\t")
        sc = int(sc)
        e, la = evalue(sc, m, n, N)
        # blastn truncates bit scores >= 100 to integers and prints 2 significant digits of the E-value
        ok = (0 <= bits(sc) - float(bs) < 1.0 or abs(bits(sc) - float(bs)) <= 0.06) and abs(e - float(ev)) <= 0.06 * max(e, float(ev))
        bad += not ok
        print(f"{sid} score={sc} blast bits={bs} e={ev} | oracle bits={bits(sc):.2f} e={e:.3g} lenadj={la} {'OK' if ok else 'MISMATCH'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
