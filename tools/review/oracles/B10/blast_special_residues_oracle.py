"""B10 F4300 oracle: the special letters J, U, O, B, Z, X and * in protein searches of BlastProteinSearch and
BlastTranslatedSearch against NCBI BLAST+ 2.12.0 (`blastp -db`, `tblastn -subject`).  BLAST+ scores J with its own BLOSUM62
row, U as C and O as X (BlastScoreBlkProteinMatrixLoad, blast_stat.c); B, Z, '*' have rows of their own.

Queries (and blastp database sequences) carry these letters at 2-30 % of the positions, partly aligned to I / L (J) and C (U);
tblastn subjects are unambiguous codons.  Word sizes 3 (default), 5, 6, 7; blastp -comp_based_stats 0-3; -seg yes / no.
Compared per HSP: subject, ranges, bit score, E-value, identity and (blastp) positives.
Usage: blast_special_residues_oracle.py DRIVER.dll SEED N [mismatches.jsonl [corpus.jsonl]]   (needs blast+; DRIVER = blast_special_residues_driver.cs)."""
import json, os, random, subprocess, sys, tempfile

AA = "ARNDCQEGHILKMFPSTWYV"
SPECIAL = "JJJUUUOBZX*"
CODONS = {"A": "GCT", "R": "CGT", "N": "AAT", "D": "GAT", "C": "TGT", "Q": "CAA", "E": "GAA", "G": "GGT", "H": "CAT", "I": "ATT",
          "L": "CTG", "K": "AAA", "M": "ATG", "F": "TTT", "P": "CCG", "S": "TCT", "T": "ACC", "W": "TGG", "Y": "TAT", "V": "GTT"}
COMP = str.maketrans("ACGT", "TGCA")

def mutate(rng, p, sub):
    out = []
    for a in p:
        r = rng.random()
        if r < 0.01: continue
        if r < 0.02: out.append(rng.choice(AA))
        out.append(rng.choice(AA) if rng.random() < sub else a)
    return "".join(out)

def specials(rng, p, rate):
    out = []
    for a in p:
        if rng.random() < rate:
            pick = rng.choice(SPECIAL)
            if a in "IL" and rng.random() < 0.8: pick = "J"
            elif a == "C" and rng.random() < 0.8: pick = "U"
            out.append(pick)
        else:
            out.append(a)
    return "".join(out)

def make_case(rng):
    m = rng.choice([rng.randint(8, 30), rng.randint(40, 90), rng.randint(100, 250)])
    query = "".join(rng.choice(AA + "CCIL") for _ in range(m))
    subjects = []
    for _ in range(rng.choice([1, 1, 2, 3])):
        parts = []
        for _ in range(rng.choice([1, 2, 3])):
            ln = rng.randint(min(m, 8), min(m, 60))
            lo = rng.randint(0, m - ln)
            parts.append("".join(rng.choice(AA) for _ in range(rng.randint(0, 60))))
            parts.append(mutate(rng, query[lo:lo + ln], rng.choice([0.05, 0.2, 0.35, 0.45])))
        parts.append("".join(rng.choice(AA) for _ in range(rng.randint(0, 60))))
        subjects.append("".join(parts))
    rate = rng.choice([0.02, 0.05, 0.1, 0.3])
    mode = rng.choice(["query", "both", "both", "subject"])
    q = specials(rng, query, rate) if mode != "subject" else query
    s = [specials(rng, x, rate) for x in subjects] if mode != "query" else subjects
    return q, subjects, s

def run(program, query, subjects, word, cbs, seg, evalue, work):
    q, s = os.path.join(work, "q.fa"), os.path.join(work, "s.fa")
    open(q, "w").write(">q\n" + query + "\n")
    open(s, "w").write("".join(f">c{i}\n{c}\n" for i, c in enumerate(subjects)))
    args = [program, "-query", q, "-seg", seg, "-comp_based_stats", str(cbs), "-evalue", str(evalue),
            "-outfmt", "6 sseqid sframe qstart qend sstart send bitscore evalue nident length positive"]
    if program == "tblastn":
        args += ["-subject", s, "-dbsize", "1000000"]
    else:
        db = os.path.join(work, "db")
        # stdin: makeblastdb guesses the format of a file from its letters and rejects J, U, O
        subprocess.run(["makeblastdb", "-in", "-", "-title", "t", "-dbtype", "prot", "-out", db], check=True, capture_output=True,
                       input=open(s, "rb").read())
        args += ["-db", db]
    if word != 3: args += ["-word_size", str(word)]
    r = subprocess.run(args, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(r.stderr)
    hits = []
    for line in r.stdout.split("\n"):
        if not line: continue
        sid, frame, qs, qe, ss, se, bits, ev, ni, ln, pos = line.split("\t")
        lo, hi = sorted((int(ss), int(se)))
        strand = "-" if program == "tblastn" and int(frame) < 0 else "+"
        hits.append((sid.split("|")[-1], strand, lo - 1, hi - 1, int(qs) - 1, int(qe) - 1, float(bits), float(ev),
                     int(ni) / int(ln), int(pos) if program == "blastp" else 0))
    return sorted(set(hits))

def fmt_e(e):
    if e < 1e-180: return "0.0"
    if e < 0.0009: return "%.2e" % e
    if e < 0.1: return "%.3f" % e
    if e < 1: return "%.2f" % e
    if e < 10: return "%.1f" % e
    return "%.0f" % e

def fmt_b(b): return "%d" % int(b) if b > 99.9 else "%.1f" % b

def same(a, b):
    return (a[:6] == b[:6] and fmt_b(a[6]) == fmt_b(b[6]) and float(fmt_e(a[7])) == b[7] and abs(a[8] - b[8]) < 1e-9
            and a[9] == b[9])

def main():
    driver, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    runs = []
    with tempfile.TemporaryDirectory() as work:
        for i in range(n):
            query, clean, subjects = make_case(rng)
            nucleotide = []
            for p in clean:
                c = "".join(CODONS[a] for a in p) + "TAATAA"
                c = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 5))) + c
                nucleotide.append(c.translate(COMP)[::-1] if rng.random() < 0.5 else c)
            evalue = rng.choice([1e-3, 1.0, 10.0, 1000.0])
            for program, targets in (("tblastn", nucleotide), ("blastp", subjects)):
                word = [3, 3, 3, 5, 6, 7][(i + (program == "blastp")) % 6]
                cbs = 0 if program == "tblastn" else rng.choice([0, 0, 1, 2, 2, 3])
                seg = rng.choice(["no", "no", "yes"]) if program == "blastp" else "no"
                runs.append(dict(program=program, query=query, subjects=targets, word=word, evalue=evalue, cbs=cbs, seg=seg,
                                 blast=run(program, query, targets, word, cbs, seg, evalue, work)))
        inp, outp = os.path.join(work, "in.jsonl"), os.path.join(work, "out.jsonl")
        open(inp, "w").write("".join(json.dumps(r) + "\n" for r in runs))
        subprocess.run(["dotnet", driver, inp, outp], check=True)
        ports = [json.loads(l) for l in open(outp)]
    stats, bad = {}, []
    for r, p in zip(runs, ports):
        port = sorted(tuple(h) for h in p)
        blast = [tuple(h) for h in r["blast"]]
        ok = len(port) == len(blast) and all(same(x, y) for x, y in zip(port, blast))
        s = stats.setdefault((r["program"], r["word"], r["cbs"], r["seg"]), [0, 0, 0])
        s[0] += 1; s[1] += ok; s[2] += len(blast)
        if not ok: bad.append(dict(r, port=port))
    for k, v in sorted(stats.items()):
        print(f"{k[0]:8} word {k[1]} cbs {k[2]} seg {k[3]:3} identical {v[1]}/{v[0]} runs ({v[2]} BLAST+ HSPs)")
    print(f"TOTAL identical {len(runs) - len(bad)}/{len(runs)}, {sum(len(r['blast']) for r in runs)} BLAST+ HSPs")
    if len(sys.argv) > 4:
        open(sys.argv[4], "w").write("".join(json.dumps(b) + "\n" for b in bad))
    if len(sys.argv) > 5:  # the corpus of the unit test: two agreeing runs with hits of every program, word size and cbs
        kept, count = [], {}
        for r, p in zip(runs, ports):
            k = (r["program"], r["word"], r["cbs"])
            if r["blast"] and r not in bad and count.get(k, 0) < 2 and sum(map(len, r["subjects"])) < 900 \
                    and any(c in "JUO" for c in r["query"]):
                count[k] = count.get(k, 0) + 1
                kept.append(r)
        open(sys.argv[5], "w").write("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in kept))

main()
