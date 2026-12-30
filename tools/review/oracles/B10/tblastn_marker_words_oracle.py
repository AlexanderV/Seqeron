"""B10 P2 oracle: the protein marker search (FindProteinMarkerHits) vs real NCBI BLAST+ 2.12.0 `tblastn -db` where the word
lookup matrix, the translation of ambiguous codons and the sum-statistics reap matter.

Case kinds: 'xbz' (query with X/B/Z residues), 'ambig' (contigs with N / R / Y / S / M / H codons), 'weak' (2-4 short,
diverged segments of the marker: HSPs that pass only when linked), 'plain', and four fixed cases ('fixed').
Every case is run with -evalue {1e-3, 1, 10} (one per case, by seed), -comp_based_stats 0 and 2, -sum_stats true (and false for
every 4th case), -seg no.  Every case is also run through BlastTranslatedSearch against `tblastn -subject -dbsize 1000000` with
word size 3 (kind '/s3') and `-task tblastn-fast -word_size 5 -threshold 19.3` (kind '/s5': the ordinary BLOSUM62 words in 2.12.0, run with BlastLongWordRules.BlastPlus212).  Compared per HSP: contig, strand, nucleotide range, query range, bit score, E-value, identity.
A fifth argument 'juo' makes every case a 'juo' one (marker with J, U, O, B and Z).
Usage: tblastn_marker_words_oracle.py DRIVER.dll SEED N [dump.jsonl [juo]]   (needs blast+ and Biopython; DRIVER = tblastn_marker_driver.cs)."""
import json, random, subprocess, sys, tempfile, os
from Bio.Data import CodonTable

AA = "ACDEFGHIKLMNPQRSTVWY"
CODON = {}
for c, a in CodonTable.unambiguous_dna_by_id[1].forward_table.items():
    CODON.setdefault(a, []).append(c)
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")

def revcomp(s): return s.translate(COMP)[::-1]
def rnd(rng, n): return "".join(rng.choice("ACGT") for _ in range(n))
def back(rng, p): return "".join(rng.choice(CODON[a]) if a in CODON else "NNN" for a in p)
def mutate(rng, seg, sub): return "".join(rng.choice(AA) if rng.random() < sub else a for a in seg)

def make_case(rng, kinds=("xbz", "xbz", "ambig", "ambig", "weak", "weak", "weak", "plain")):
    kind = rng.choice(kinds)
    m = rng.randint(30, 80) if kind == "xbz" else rng.randint(80, 200)
    marker = "".join(rng.choice(AA) for _ in range(m))
    if kind == "weak":
        parts = []
        nex = rng.choice([2, 3, 4])
        step = m // nex
        for i in range(nex):
            ln = rng.randint(14, min(30, step))
            lo = i * step + rng.randint(0, step - ln)
            parts.append(back(rng, mutate(rng, marker[lo:lo + ln], rng.choice([0.3, 0.4, 0.5]))))
        gene = parts[0]
        for p in parts[1:]:
            gene += rnd(rng, rng.randint(6, 200)) + p
    else:
        gene = back(rng, mutate(rng, marker, rng.choice([0.2, 0.35, 0.5])))
    if kind == "xbz":
        marker = "".join(rng.choice("XXXBZ") if rng.random() < rng.choice([0.1, 0.25]) else a for a in marker)
    if kind == "juo":  # J scores with its own row, U as C, O as X; contigs keep the unambiguous residues
        rate = rng.choice([0.03, 0.1, 0.25])
        marker = "".join(("J" if a in "IL" else "U" if a == "C" else rng.choice("JUOBZ")) if rng.random() < rate else a
                         for a in marker)
    if kind == "ambig":
        g = list(gene)
        for i in range(0, len(g) - 2, 3):
            if rng.random() < 0.2:
                g[i:i + 3] = rng.choice(["NNN", "NNN", "RAY", "SAR", "MTH", "GCN", "CTN", "TAR", "YTR", "GAN", "CAN"])
        gene = "".join(g)
    contigs = [rnd(rng, rng.randint(0, 300)) + gene + rnd(rng, rng.randint(0, 300))]
    if rng.random() < 0.4:
        contigs.append(rnd(rng, rng.randint(50, 600)))
    contigs = [revcomp(c) if rng.random() < 0.5 else c for c in contigs]
    return dict(kind=kind, marker=marker, contigs=contigs)

def fixed_cases():
    bt = lambda p: "".join("NNN" if a == "X" else CODON[a][0] for a in p)
    out = [("WWWDDDDCSA", bt("WWWGGGGCXA")), ("WWWDDDDCSA", bt("WWWGGGGCSA")), ("WWXDDDDWWW", bt("WWAGGGGWWW")),
           ("WWWKDNEIQLWWW", bt("WWWKD") + "RAY" + "SAR" + "MTH" + bt("QLWWW"))]
    return [dict(kind="fixed", marker=q, contigs=[s + "TAATAATAA"], evalue=1000.0) for q, s in out]

def tblastn(case, cbs, sum_stats, work, mode=None):
    q, s, db = (os.path.join(work, n) for n in ("q.fa", "s.fa", "db"))
    open(q, "w").write(">q\n" + case["marker"] + "\n")
    open(s, "w").write("".join(f">c{i}\n{c}\n" for i, c in enumerate(case["contigs"])))
    if mode is None:
        subprocess.run(["makeblastdb", "-in", s, "-dbtype", "nucl", "-out", db], check=True, capture_output=True)
        target = ["-db", db]
    else:
        target = ["-subject", s, "-dbsize", "1000000"] + (["-task", "tblastn-fast", "-word_size", "5", "-threshold", "19.3"] if mode == 5 else [])
    r = subprocess.run(["tblastn", "-query", q, *target, "-seg", "no", "-comp_based_stats", str(cbs),
                        "-sum_stats", "true" if sum_stats else "false", "-evalue", str(case["evalue"]), "-outfmt",
                        "6 sseqid sframe qstart qend sstart send bitscore evalue nident length"], check=True, capture_output=True, text=True)
    hits = []
    for line in r.stdout.split("\n"):
        if not line:
            continue
        sid, frame, qs, qe, ss, se, bits, ev, ni, ln = line.split("\t")
        lo, hi = sorted((int(ss), int(se)))
        hits.append((sid.split("|")[-1], "+" if int(frame) > 0 else "-", lo - 1, hi - 1, int(qs) - 1, int(qe) - 1, float(bits), float(ev), int(ni) / int(ln)))
    return sorted(set(hits))

# blast_format/tabular.cpp number formats
def fmt_e(e):
    if e < 1e-180: return "0.0"
    if e < 0.0009: return "%.2e" % e
    if e < 0.1: return "%.3f" % e
    if e < 1: return "%.2f" % e
    if e < 10: return "%.1f" % e
    return "%.0f" % e

def fmt_b(b):
    return "%d" % int(b) if b > 99.9 else "%.1f" % b

def same(a, b):  # a = port hit, b = BLAST+ hit
    return (a[:6] == b[:6] and fmt_b(a[6]) == fmt_b(b[6]) and float(fmt_e(a[7])) == b[7] and abs(a[8] - b[8]) < 1e-9)

def main():
    driver, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    special = len(sys.argv) > 5 and sys.argv[5] == "juo"
    cases = [] if special else fixed_cases()
    for i in range(n):
        c = make_case(rng, ("juo",)) if special else make_case(rng)
        c["evalue"] = rng.choice([1e-3, 1.0, 10.0])
        cases.append(c)
    runs = []
    with tempfile.TemporaryDirectory() as work:
        for i, c in enumerate(cases):
            for cbs in (0, 2):
                for sum_stats in (True, False) if i % 4 == 0 else (True,):
                    runs.append(dict(c, id=i, cbs=cbs, sum=sum_stats, blast=tblastn(c, cbs, sum_stats, work)))
            for mode in (3, 5):
                runs.append(dict(c, id=i, cbs=0, sum=True, mode=mode, kind=f"{c['kind']}/s{mode}",
                                 blast=tblastn(c, 0, True, work, mode)))
        inp, outp = os.path.join(work, "in.jsonl"), os.path.join(work, "out.jsonl")
        open(inp, "w").write("".join(json.dumps(r) + "\n" for r in runs))
        subprocess.run(["dotnet", driver, inp, outp], check=True)
        ports = [json.loads(l) for l in open(outp)]
    stats, bad = {}, []
    for r, p in zip(runs, ports):
        port = sorted(tuple(h) for h in p)
        blast = [tuple(h) for h in r["blast"]]
        ok = len(port) == len(blast) and all(same(x, y) for x, y in zip(port, blast))
        s = stats.setdefault((r["kind"], r["cbs"]), [0, 0, 0])
        s[0] += 1; s[1] += ok; s[2] += len(blast)
        if not ok:
            bad.append(dict(r, port=port))
    for k, v in sorted(stats.items()):
        print(f"kind={k[0]:9} cbs={k[1]} identical {v[1]}/{v[0]} runs ({v[2]} BLAST+ HSPs)")
    print(f"TOTAL identical {len(runs) - len(bad)}/{len(runs)}")
    if len(sys.argv) > 4:
        open(sys.argv[4], "w").write("".join(json.dumps(b) + "\n" for b in bad))

main()
