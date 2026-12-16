"""B10 R13 (A22-10) oracle: raw scores -> E-values of linked HSP sets, measured with the installed NCBI BLAST+ tblastn (2.12.0), for the three
sum-statistics functions of blast_stat.c (BLAST_UnevenGapSumE, BLAST_SmallGapSumE, BLAST_LargeGapSumE).
Which function tblastn applies (NCBI source reading only: blast_parameters.c BlastHitSavingParametersNew / link_hsps.c BLAST_LinkHsps):
  * gapped search, -sum_stats true: longest_intron > 0 -> s_BlastUnevenGapLinkHSPs -> BLAST_UnevenGapSumE (gap_decay_rate 0.1);
  * -ungapped -sum_stats true (-max_intron_length default 0): longest_intron = 0 -> s_BlastEvenGapLinkHSPs -> the better (smaller) of
    BLAST_SmallGapSumE / gap_prob and BLAST_LargeGapSumE / (1 - gap_prob), gap_prob 0.5, gap_decay_rate 0.5 (BLAST_GAP_PROB, BLAST_GAP_DECAY_RATE).
Every case is a random protein marker with a planted multi-exon gene (introns 15-150 nt "near", 400-2500 nt "far"), run through
`makeblastdb` + `tblastn -outfmt 5 -comp_based_stats 0 -seg no -evalue 10 -sum_stats true [-ungapped]`.  XML gives the scores, E-values (6 significant digits),
Karlin lambda/K, the length adjustment (hsp-len), the effective search space and the subject length.  HSPs of one hit with the same E-value form a set.
Usage: python3 -I tblastn_gapsume_real_oracle.py OUT.jsonl SEED N   (needs blast+ on PATH and Biopython)."""
import json, random, subprocess, sys, tempfile, os
import xml.etree.ElementTree as ET
from Bio.Seq import Seq
from Bio.Data import CodonTable

AA = "ACDEFGHIKLMNPQRSTVWY"
CODON = {}
for c, a in CodonTable.unambiguous_dna_by_id[1].forward_table.items():
    CODON.setdefault(a, []).append(c)

def revcomp(s): return str(Seq(s).reverse_complement())
def rnd(rng, n): return "".join(rng.choice("ACGT") for _ in range(n))

def make_case(rng, far):
    m = rng.randint(100, 260)
    marker = "".join(rng.choice(AA) for _ in range(m))
    nex = rng.choice([2, 2, 3, 4])
    cuts = sorted(rng.sample(range(25, m - 25), nex - 1))
    bounds = [0] + cuts + [m]
    parts = []
    for i in range(nex):
        seg = marker[bounds[i]:bounds[i + 1]]
        rate = rng.choice([0.0, 0.1, 0.2, 0.3])
        seg = "".join(rng.choice(AA) if rng.random() < rate else ch for ch in seg)
        parts.append("".join(rng.choice(CODON[a]) for a in seg))
    gene = parts[0]
    for p in parts[1:]:
        gene += rnd(rng, rng.randint(400, 2500) if far else rng.randint(15, 150)) + p
    if rng.random() < 0.5: gene = revcomp(gene)
    contigs = [("c0", rnd(rng, rng.randint(30, 300)) + gene + rnd(rng, rng.randint(30, 300))), ("c1", rnd(rng, rng.randint(200, 900)))]
    return marker, contigs

def run(marker, contigs, d, extra):
    fa, qa, db = os.path.join(d, "s.fa"), os.path.join(d, "q.fa"), os.path.join(d, "db")
    open(fa, "w").write("".join(f">{i}\n{s}\n" for i, s in contigs))
    open(qa, "w").write(f">q\n{marker}\n")
    subprocess.run(["makeblastdb", "-in", fa, "-dbtype", "nucl", "-out", db], check=True, capture_output=True)
    xml = subprocess.run(["tblastn", "-query", qa, "-db", db, "-evalue", "10", "-comp_based_stats", "0", "-seg", "no", "-sum_stats", "true",
                          "-outfmt", "5"] + extra, check=True, capture_output=True, text=True).stdout
    root = ET.fromstring(xml)
    it = root.find(".//Iteration")
    st = it.find("Iteration_stat/Statistics")
    info = dict(queryLength=int(it.findtext("Iteration_query-len")), lengthAdjustment=int(st.findtext("Statistics_hsp-len")),
                effSpace=float(st.findtext("Statistics_eff-space")), lambda_=float(st.findtext("Statistics_lambda")),
                kappa=float(st.findtext("Statistics_kappa")), hits=[])
    for hit in it.findall("Iteration_hits/Hit"):
        hsps = []
        for h in hit.findall("Hit_hsps/Hsp"):
            hsps.append(dict(score=int(h.findtext("Hsp_score")), evalue=float(h.findtext("Hsp_evalue")), qfrom=int(h.findtext("Hsp_query-from")),
                             qto=int(h.findtext("Hsp_query-to")), sfrom=int(h.findtext("Hsp_hit-from")), sto=int(h.findtext("Hsp_hit-to")),
                             frame=int(h.findtext("Hsp_hit-frame"))))
        info["hits"].append(dict(len=int(hit.findtext("Hit_len")), hsps=hsps))
    return info

def main():
    out, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    rows = []
    with tempfile.TemporaryDirectory() as d:
        k = 0
        while len(rows) < n:
            k += 1
            far = k % 2 == 0
            marker, contigs = make_case(rng, far)
            for mode, extra in (("gapped", []), ("ungapped", ["-ungapped"])):
                info = run(marker, contigs, d, extra)
                if any(len(h["hsps"]) > 1 for h in info["hits"]):
                    rows.append(dict(id=len(rows), mode=mode, far=far, **info))
    with open(out, "w") as fh:
        for r in rows[:n]: fh.write(json.dumps(r) + "\n")
    print("rows", min(n, len(rows)))

if __name__ == "__main__":
    main()
