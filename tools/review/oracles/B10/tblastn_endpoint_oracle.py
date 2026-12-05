"""B10 R4-WP13 (F640) oracle: planted HSP pairs that share a query/subject END or START offset across strands, run with the installed
BLAST+ tblastn 2.12.0 (-seg no -evalue 10, -comp_based_stats 0, sum statistics on = key `cbs0`, off = `cbs0_nosum`; modes 1-3 too: cbs1..cbs3).

Why: the biased corpus case 41 showed that the traceback purge `Blast_HSPListPurgeHSPsWithCommonEndpoints` of the installed 2.12.0 does not
compare the subject frame (the master text of blast_hits.c does): a weak HSP of one strand whose (query end, subject end) or (query start,
subject start) offsets in its own frame coincide numerically with those of a better HSP of the other strand is purged.
Layout of a case (all on one contig of L = 900-1100 nt, plus 0-2 decoy contigs): a strong homologue of marker[a:b] on the forward strand
whose frame offsets end at aa position E (shared END) or start at aa position E (shared START), and a weak homologue on the reverse
strand placed so that its frame offsets end/start at the same aa position E and query b/a; "none" controls shift the weak HSP by 4-9 aa;
the contig is reverse-complemented in half of the cases (the weak and strong strands swap).
Usage: tblastn_endpoint_oracle.py OUT.jsonl SEED N   (needs blast+ on PATH and Biopython)."""
import json, os, random, subprocess, sys, tempfile
from Bio.Seq import Seq
from Bio.Data import CodonTable

AA = "ACDEFGHIKLMNPQRSTVWY"
CODON = {}
for c, a in CodonTable.unambiguous_dna_by_id[1].forward_table.items():
    CODON.setdefault(a, []).append(c)


def revcomp(s):
    return str(Seq(s).reverse_complement())


def rnd(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def back(rng, prot):
    return "".join(rng.choice(CODON[a]) for a in prot)


def mutate(rng, seg, ident):
    return "".join(ch if rng.random() < ident else rng.choice(AA) for ch in seg)


def make_case(rng):
    m = rng.randint(90, 170)
    marker = "".join(rng.choice(AA) for _ in range(m))
    kind = rng.choice(["end", "end", "start", "none"])
    L = rng.randint(900, 1100)
    fwd_frame = rng.randint(0, 2)          # strong strand: forward, frame offset
    rev_frame = rng.randint(0, 2)          # weak strand: reverse, frame offset
    n_strong = rng.randint(55, 95)
    n_weak = rng.randint(14, 26)
    if kind in ("end", "none"):
        b = m                               # shared query end (marker end)
        a = b - n_strong
        d, c = b, b - n_weak
        E = rng.randint(n_strong + 10, n_strong + 60)   # shared subject end (aa, exclusive) in both frames
        shift = 0 if kind == "end" else rng.choice([4, 5, 7, 9])
        strong_aa = (E - n_strong, E)
        weak_aa = (E - n_weak - shift, E - shift)
        wq = (c, d)
    else:                                   # shared start
        a = 0
        c = 0
        E = rng.randint(5, 40)              # shared subject start
        strong_aa = (E, E + n_strong)
        weak_aa = (E, E + n_weak)
        wq = (c, c + n_weak)
    contig = list(rnd(rng, L))
    # forward strand strong homologue of marker[a:a+n_strong] at frame fwd_frame
    sq = marker[a:a + n_strong]
    s_nt = fwd_frame + 3 * strong_aa[0]
    gene = back(rng, mutate(rng, sq, rng.choice([0.5, 0.65, 0.8])))
    contig[s_nt:s_nt + 3 * len(sq)] = gene
    # reverse strand weak homologue; frame aa i of the reverse frame k covers forward nt [L-k-3i-3, L-k-3i)
    wseq = marker[wq[0]:wq[1]]
    w_start_nt = L - rev_frame - 3 * weak_aa[1]
    wgene = revcomp(back(rng, mutate(rng, wseq, rng.choice([0.45, 0.6]))))
    contig[w_start_nt:w_start_nt + 3 * len(wseq)] = wgene
    contig = "".join(contig)
    if rng.random() < 0.5:
        contig = revcomp(contig)
    contigs = [("c0", contig)]
    for i in range(rng.randint(0, 2)):
        contigs.append((f"c{i + 1}", rnd(rng, rng.randint(200, 600))))
    return kind, marker, contigs


FMT = "6 sseqid qstart qend sstart send score bitscore evalue nident length"


def run(marker, contigs, d, extra):
    fa, qa, db = os.path.join(d, "s.fa"), os.path.join(d, "q.fa"), os.path.join(d, "db")
    open(fa, "w").write("".join(f">{i}\n{s}\n" for i, s in contigs))
    open(qa, "w").write(f">q\n{marker}\n")
    subprocess.run(["makeblastdb", "-in", fa, "-dbtype", "nucl", "-out", db], check=True, capture_output=True)
    out = subprocess.run(["tblastn", "-query", qa, "-db", db, "-evalue", "10", "-seg", "no", "-outfmt", FMT] + extra,
                         check=True, capture_output=True, text=True).stdout.strip().splitlines()
    hsps = []
    for line in out:
        f = line.split("\t")
        hsps.append(dict(sseqid=f[0], qstart=int(f[1]), qend=int(f[2]), sstart=int(f[3]), send=int(f[4]), score=int(f[5]),
                         bitscore=float(f[6]), evalue=float(f[7]), nident=int(f[8]), length=int(f[9])))
    return hsps


def main():
    out, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    cases = []
    with tempfile.TemporaryDirectory() as d:
        while len(cases) < n:
            kind, marker, contigs = make_case(rng)
            res = {f"cbs{c}": run(marker, contigs, d, ["-comp_based_stats", str(c)]) for c in range(4)}
            res["cbs0_nosum"] = run(marker, contigs, d, ["-comp_based_stats", "0", "-sum_stats", "false"])
            if not any(res.values()):
                continue
            cases.append(dict(kind=kind, marker=marker, contigs=contigs, **res))
    with open(out, "w") as fh:
        for c in cases:
            fh.write(json.dumps(c) + "\n")


main()
