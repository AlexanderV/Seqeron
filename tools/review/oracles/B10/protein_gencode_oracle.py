"""B10 R2-WP5 A19-17 oracle: protein / ORF / spliced searches with a non-Standard genetic code.

Independent of the C# code: translation by Biopython 1.88 CodonTable ids 1, 2, 4, 11 (NCBI gc.prt), best marker hit by real NCBI
BLAST+ `tblastn -db_gencode N -comp_based_stats 0 -seg no` and Biopython PairwiseAligner (BLOSUM62, gap 11 + k) over the six-frame
translation with that table. Planted genes are back-translated with the table's own codons, with the table-specific codons
forced in (table 4 / 2: TGA = W; table 2 also ATA = M), so that the Standard-code search (TGA = stop) fragments the gene.
Kinds (jsonl, one case per line):
  tblastn : marker, contigs, table, best (tblastn HSP with the table), std_best / std_max_cov (tblastn -db_gencode 1), bp_best, bp_std_best
  orf     : contigs, table, orfs [[contig, start1, end1, strand, frame, protein]] (six-frame translation split at '*', min length 1)
  spliced : planted 2-exon gene (GT..AG intron), table, exon1 / exon2 1-based forward coordinates, protein
Usage: protein_gencode_oracle.py OUT.jsonl SEED   (48 tblastn + 24 orf + 24 spliced cases; needs blast+ and Biopython)."""
import json, os, random, subprocess, sys, tempfile
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data import CodonTable
from Bio.Seq import Seq

AA = "ACDEFGHIKLMNPQRSTVWY"
TABLES = (1, 2, 4, 11)

def codons(table):
    d = {}
    for c, a in CodonTable.unambiguous_dna_by_id[table].forward_table.items():
        d.setdefault(a, []).append(c)
    return d

def aligner():
    a = PairwiseAligner(); a.substitution_matrix = substitution_matrices.load("BLOSUM62"); a.mode = "local"
    a.open_gap_score = -12; a.extend_gap_score = -1
    return a

def revcomp(s): return str(Seq(s).reverse_complement())

def back_translate(prot, table, rng):
    cd = codons(table); out = []
    for a in prot:
        opts = cd[a]
        if table in (2, 4) and a == "W" and rng.random() < 0.7: out.append("TGA")
        elif table == 2 and a == "M" and rng.random() < 0.5: out.append("ATA")
        else: out.append(rng.choice(opts))
    return "".join(out)

def rnd(rng, n): return "".join(rng.choice("ACGT") for _ in range(n))

def marker_for(table, rng):
    m = rng.randint(70, 200)
    p = [rng.choice(AA) for _ in range(m)]
    if table in (2, 4):                      # plant tryptophans so the Standard code meets TGA stops
        for pos in rng.sample(range(5, m - 5), 4): p[pos] = "W"
    return "".join(p)

def tblastn(marker, contigs, gencode, d):
    fa, qa, db = os.path.join(d, "s.fa"), os.path.join(d, "q.fa"), os.path.join(d, "db")
    open(fa, "w").write("".join(f">{i}\n{s}\n" for i, s in contigs)); open(qa, "w").write(f">q\n{marker}\n")
    subprocess.run(["makeblastdb", "-in", fa, "-dbtype", "nucl", "-out", db], check=True, capture_output=True)
    out = subprocess.run(["tblastn", "-query", qa, "-db", db, "-db_gencode", str(gencode), "-comp_based_stats", "0", "-seg", "no",
                          "-evalue", "10", "-sum_stats", "false",
                          "-outfmt", "6 sseqid qstart qend sstart send score bitscore evalue nident length"],
                         check=True, capture_output=True, text=True).stdout.strip().splitlines()
    hs = []
    for line in out:
        f = line.split("\t")
        hs.append(dict(sseqid=f[0], qstart=int(f[1]), qend=int(f[2]), sstart=int(f[3]), send=int(f[4]), score=int(f[5]),
                       bitscore=float(f[6]), evalue=float(f[7]), nident=int(f[8]), length=int(f[9])))
    return hs

def bp_best(al, marker, contigs, table):
    best = 0
    for _, seq in contigs:
        for strand in (seq, revcomp(seq)):
            for off in range(3):
                sub = str(Seq(strand[off:len(strand) - ((len(strand) - off) % 3)]).translate(table=table))
                best = max(best, int(al.score(marker, sub)))
    return best

def tblastn_case(rng, al, table, d):
    while True:
        marker = marker_for(table, rng)
        planted = back_translate(marker, table, rng)
        if rng.random() < 0.5: planted = revcomp(planted)
        k = rng.randint(1, 3); host = rng.randrange(k); contigs = []
        for i in range(k):
            l, r = rnd(rng, rng.randint(30, 300)), rnd(rng, rng.randint(30, 300))
            contigs.append((f"c{i}", l + planted + r if i == host else l + r))
        hs = tblastn(marker, contigs, table, d)
        if not hs: continue
        best = max(hs, key=lambda h: h["score"])
        std = tblastn(marker, contigs, 1, d)
        std_best = max(std, key=lambda h: h["score"])["score"] if std else 0
        std_cov = max(((h["qend"] - h["qstart"] + 1) / len(marker) for h in std), default=0.0)
        return dict(kind="tblastn", table=table, marker=marker, contigs=contigs, best=best, std_best=std_best, std_max_cov=std_cov,
                    bp_best=bp_best(al, marker, contigs, table), bp_std_best=bp_best(al, marker, contigs, 1))

def orf_case(rng, table):
    contigs = []
    for i in range(rng.randint(1, 2)):
        pieces = []
        for _ in range(rng.randint(3, 6)):
            pieces.append(rnd(rng, rng.randint(10, 60)))
            if rng.random() < 0.8: pieces.append(rng.choice(["TGA", "TAA", "TAG", "AGA", "AGG", "TGG", "ATA"]))
        contigs.append((f"c{i}", "".join(pieces) + rnd(rng, rng.randint(0, 5))))
    orfs = []
    for cid, seq in contigs:
        L = len(seq)
        for frame in (1, 2, 3, -1, -2, -3):
            off = abs(frame) - 1
            s = seq if frame > 0 else revcomp(seq)
            prot = str(Seq(s[off:len(s) - ((len(s) - off) % 3)]).translate(table=table))
            a = 0
            while a <= len(prot):
                b = prot.find("*", a)
                if b < 0: b = len(prot)
                if b - a >= 1:
                    if frame > 0: fs, fe = off + 3 * a, off + 3 * b - 1
                    else: fs, fe = L - (off + 3 * b), L - 1 - (off + 3 * a)
                    orfs.append([cid, fs + 1, fe + 1, "+" if frame > 0 else "-", frame, prot[a:b]])
                a = b + 1
    return dict(kind="orf", table=table, contigs=contigs, orfs=orfs)

def spliced_case(rng, table):
    m = rng.randint(80, 140); p = [rng.choice(AA) for _ in range(m)]
    for pos in rng.sample(range(5, m - 5), 4): p[pos] = "W"
    prot = "".join(p); k = rng.randint(30, m - 30)
    e1 = back_translate(prot[:k], table, rng); e2 = back_translate(prot[k:], table, rng)
    intron = "GT" + "".join(rng.choice("ACT") for _ in range(rng.randint(70, 110))) + "AG"   # > 57 nt: an intron must cost less than a 19-codon protein gap (11 + k) in the miniprot model
    left, right = rnd(rng, rng.randint(40, 200)), rnd(rng, rng.randint(40, 200))
    gene = e1 + intron + e2
    seq = left + gene + right; rev = rng.random() < 0.5
    s1, e1end = len(left) + 1, len(left) + len(e1); s2, e2end = len(left) + len(e1) + len(intron) + 1, len(left) + len(gene)
    if rev:
        L = len(seq); seq = revcomp(seq)
        s1, e1end, s2, e2end = L - e2end + 1, L - s2 + 1, L - e1end + 1, L - s1 + 1   # forward coordinates of exon2, exon1
        ex = [[s1, e1end], [s2, e2end]]                                                  # forward-strand order
    else:
        ex = [[s1, e1end], [s2, e2end]]
    return dict(kind="spliced", table=table, protein=prot, contigs=[["c0", seq]], strand="-" if rev else "+", exons_fwd=ex)

def main():
    out, seed = sys.argv[1], int(sys.argv[2]); rng = random.Random(seed); al = aligner(); cases = []
    with tempfile.TemporaryDirectory() as d:
        for i in range(48): cases.append(tblastn_case(rng, al, TABLES[i % 4], d))
    for i in range(24): cases.append(orf_case(rng, TABLES[i % 4]))
    for i in range(24): cases.append(spliced_case(rng, (2, 4)[i % 2] if i % 3 else 11))
    with open(out, "w") as fh:
        for c in cases: fh.write(json.dumps(c, separators=(",", ":")) + "\n")

main()
