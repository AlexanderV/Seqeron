"""B10 P7 oracle: BlastTranslatedSearch / BlastProteinSearch with word sizes 5, 6 and 7 against NCBI BLAST+ 2.12.0
(`tblastn -subject`, `blastp -db`), run with BlastLongWordRules.BlastPlus212.  In BLAST+ 2.12.0 word size 5 indexes the
ordinary BLOSUM62 words (blast_options_local_priv.hpp SetWordSize: compressed only above 5), 6 / 7 the compressed alphabets;
without -threshold the program default holds (tblastn 13, blastp 11) and `-task *-fast` is word size 6, threshold 21.

Queries are diverged segments scattered over the subjects (30 % of the cases with X, B, Z or * residues; J and U are left out: the port reads them as X, the documented
alphabet limit of BlastProteinSearch, while BLAST+ scores J with its own row and U as C).  Compared per
HSP: subject, query and subject ranges, bit score, E-value, identity.
Usage: blast_long_words_oracle.py DRIVER.dll SEED N [dump.jsonl [corpus.jsonl]]   (needs blast+; DRIVER = blast_long_words_driver.cs)."""
import json, os, random, subprocess, sys, tempfile

AA = "ARNDCQEGHILKMFPSTWYV"
CODONS = {"A": "GCT", "R": "CGT", "N": "AAT", "D": "GAT", "C": "TGT", "Q": "CAA", "E": "GAA", "G": "GGT", "H": "CAT", "I": "ATT",
          "L": "CTG", "K": "AAA", "M": "ATG", "F": "TTT", "P": "CCG", "S": "TCT", "T": "ACC", "W": "TGG", "Y": "TAT", "V": "GTT"}
COMP = str.maketrans("ACGT", "TGCA")
# (word_size, -threshold or None, task or None); word_size None = only -task
SETTINGS = [(5, 19.3, None), (5, None, None), (5, 16, None), (6, 21, None), (6, None, None), (6, 19, None),
            (7, 20.25, None), (7, None, None), (None, None, "fast"), (5, None, "fast")]

def mutate(rng, p, sub):
    out = []
    for a in p:
        r = rng.random()
        if r < 0.01: continue
        if r < 0.02: out.append(rng.choice(AA))
        out.append(rng.choice(AA) if rng.random() < sub else a)
    return "".join(out)

def make_case(rng):
    m = rng.choice([rng.randint(8, 30), rng.randint(40, 90), rng.randint(100, 250)])
    query = "".join(rng.choice(AA) for _ in range(m))
    subjects = []
    for _ in range(rng.choice([1, 1, 2, 3])):
        parts = []
        for _ in range(rng.choice([1, 2, 3])):
            ln = rng.randint(min(m, 8), min(m, 60))
            lo = rng.randint(0, m - ln)
            parts.append("".join(rng.choice(AA) for _ in range(rng.randint(0, 60))))
            parts.append(mutate(rng, query[lo:lo + ln], rng.choice([0.2, 0.35, 0.45, 0.55])))
        parts.append("".join(rng.choice(AA) for _ in range(rng.randint(0, 60))))
        subjects.append("".join(parts))
    if rng.random() < 0.3:
        query = "".join(rng.choice("XXXBZ*") if rng.random() < 0.08 else a for a in query)
    return query, subjects

def run(program, query, subjects, setting, evalue, cbs, work):
    q, s = os.path.join(work, "q.fa"), os.path.join(work, "s.fa")
    open(q, "w").write(">q\n" + query + "\n")
    open(s, "w").write("".join(f">c{i}\n{c}\n" for i, c in enumerate(subjects)))
    size, threshold, task = setting
    args = [program, "-query", q, "-seg", "no", "-comp_based_stats", str(cbs), "-evalue", str(evalue),
            "-outfmt", "6 sseqid sframe qstart qend sstart send bitscore evalue nident length"]
    if program == "tblastn":
        args += ["-subject", s, "-dbsize", "1000000"]
    else:
        db = os.path.join(work, "db")
        subprocess.run(["makeblastdb", "-in", s, "-dbtype", "prot", "-out", db], check=True, capture_output=True)
        args += ["-db", db]
    if task: args += ["-task", f"{program}-{task}"]
    if size: args += ["-word_size", str(size)]
    if threshold is not None: args += ["-threshold", str(threshold)]
    r = subprocess.run(args, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(r.stderr)
    hits = []
    for line in r.stdout.split("\n"):
        if not line: continue
        sid, frame, qs, qe, ss, se, bits, ev, ni, ln = line.split("\t")
        lo, hi = sorted((int(ss), int(se)))
        strand = "-" if program == "tblastn" and int(frame) < 0 else "+"
        hits.append((sid.split("|")[-1], strand, lo - 1, hi - 1, int(qs) - 1, int(qe) - 1, float(bits), float(ev), int(ni) / int(ln)))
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
    return a[:6] == b[:6] and fmt_b(a[6]) == fmt_b(b[6]) and float(fmt_e(a[7])) == b[7] and abs(a[8] - b[8]) < 1e-9

def main():
    driver, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    runs = []
    with tempfile.TemporaryDirectory() as work:
        for i in range(n):
            query, subjects = make_case(rng)
            nucleotide = []
            for p in subjects:
                c = "".join(CODONS[a] for a in p) + "TAATAA"
                c = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 5))) + c
                nucleotide.append(c.translate(COMP)[::-1] if rng.random() < 0.5 else c)
            evalue = rng.choice([1e-3, 1.0, 10.0, 1000.0])
            for program, targets in (("tblastn", nucleotide), ("blastp", subjects)):
                size, threshold, task = setting = SETTINGS[(i + (program == "blastp")) % len(SETTINGS)]
                cbs = 0 if program == "tblastn" else rng.choice([0, 0, 2])
                if size == 5 and task:  # -task *-fast -word_size 5: the task's threshold 21 stays
                    expected = (5, 21)
                elif task:
                    expected = (6, 21)
                else:
                    expected = (size, threshold)
                runs.append(dict(program=program, query=query, subjects=targets, word=expected[0], threshold=expected[1],
                                 evalue=evalue, cbs=cbs, setting=str(setting),
                                 blast=run(program, query, targets, setting, evalue, cbs, work)))
        inp, outp = os.path.join(work, "in.jsonl"), os.path.join(work, "out.jsonl")
        open(inp, "w").write("".join(json.dumps(r) + "\n" for r in runs))
        subprocess.run(["dotnet", driver, inp, outp], check=True)
        ports = [json.loads(l) for l in open(outp)]
    stats, bad = {}, []
    for r, p in zip(runs, ports):
        port = sorted(tuple(h) for h in p)
        blast = [tuple(h) for h in r["blast"]]
        ok = len(port) == len(blast) and all(same(x, y) for x, y in zip(port, blast))
        s = stats.setdefault((r["program"], r["setting"]), [0, 0, 0])
        s[0] += 1; s[1] += ok; s[2] += len(blast)
        if not ok: bad.append(dict(r, port=port))
    for k, v in sorted(stats.items()):
        print(f"{k[0]:8} {k[1]:20} identical {v[1]}/{v[0]} runs ({v[2]} BLAST+ HSPs)")
    print(f"TOTAL identical {len(runs) - len(bad)}/{len(runs)}, {sum(len(r['blast']) for r in runs)} BLAST+ HSPs")
    if len(sys.argv) > 4:
        open(sys.argv[4], "w").write("".join(json.dumps(b) + "\n" for b in bad))
    if len(sys.argv) > 5:  # the corpus of the unit test: the first two agreeing runs with hits of every program and setting
        kept, count = [], {}
        for r, p in zip(runs, ports):
            k = (r["program"], r["setting"])
            if r["blast"] and r not in bad and count.get(k, 0) < 2 and sum(map(len, r["subjects"])) < 900:
                count[k] = count.get(k, 0) + 1
                kept.append(r)
        open(sys.argv[5], "w").write("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in kept))

main()
