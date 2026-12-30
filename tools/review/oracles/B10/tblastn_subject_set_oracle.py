"""B10 F4303 oracle: what `tblastn -subject` takes from the subjects as a whole, against BlastTranslatedSearch.Search.
NCBI BLAST+ 2.12.0 runs -subject in database-scan mode: the word and linking cut-offs are set once from
max(shortest subject, 10) / 3 and the length adjustment of the linked E-values counts all subjects.
Cases: 1-60 subjects (long ones with several segments of the query, to link HSPs; short ones down to 1 codon),
-dbsize 3000 to 1e6, word sizes 3 / 5 / 6 / 7.  Compared per HSP as in blast_special_residues_oracle.py.
Usage: tblastn_subject_set_oracle.py DRIVER.dll SEED N [mismatches.jsonl [corpus.jsonl]]
(needs blast+; DRIVER = blast_special_residues_driver.cs)."""
import importlib.util, json, os, random, subprocess, sys, tempfile

_spec = importlib.util.spec_from_file_location("base", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                   "blast_special_residues_oracle.py"))
src = open(_spec.origin).read().rsplit("main()", 1)[0]
base = {}
exec(src, base)
AA, CODONS, COMP, mutate = base["AA"], base["CODONS"], base["COMP"], base["mutate"]

def nucleotide(rng, protein):
    c = "".join(CODONS[a] for a in protein) + "TAA" * rng.randint(0, 2)
    c = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 5))) + c
    return c.translate(COMP)[::-1] if rng.random() < 0.5 else c

def random_protein(rng, lo, hi):
    return "".join(rng.choice(AA) for _ in range(rng.randint(lo, hi)))

def make_case(rng):
    m = rng.choice([rng.randint(20, 60), rng.randint(60, 150), rng.randint(150, 400)])
    query = "".join(rng.choice(AA) for _ in range(m))
    subjects = []
    for _ in range(rng.choice([1, 2, 5, 15, 40, 60])):
        kind = rng.random()
        if subjects and kind < 0.25:  # a short subject, without or with a fragment of the query
            p = random_protein(rng, 1, 30)
            if rng.random() < 0.5:
                lo = rng.randint(0, max(m - 30, 0))
                p = mutate(rng, query[lo:lo + rng.randint(5, 30)], 0.2) or p
        else:
            parts = []
            for _ in range(rng.choice([1, 2, 3, 4])):
                ln = rng.randint(8, min(m, 60))
                lo = rng.randint(0, m - ln)
                parts.append(random_protein(rng, 0, 80))
                parts.append(mutate(rng, query[lo:lo + ln], rng.choice([0.2, 0.35, 0.45, 0.55])))
            parts.append(random_protein(rng, 0, 80))
            p = "".join(parts)
        subjects.append(nucleotide(rng, p))
    rng.shuffle(subjects)
    return query, subjects

def run(query, subjects, word, evalue, dbsize, work):
    q, s = os.path.join(work, "q.fa"), os.path.join(work, "s.fa")
    open(q, "w").write(">q\n" + query + "\n")
    open(s, "w").write("".join(f">c{i}\n{c}\n" for i, c in enumerate(subjects)))
    args = ["tblastn", "-query", q, "-subject", s, "-seg", "no", "-comp_based_stats", "0", "-evalue", str(evalue),
            "-dbsize", str(dbsize), "-max_target_seqs", "500",
            "-outfmt", "6 sseqid sframe qstart qend sstart send bitscore evalue nident length"]
    if word != 3: args += ["-word_size", str(word)]
    r = subprocess.run(args, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(r.stderr)
    hits = []
    for line in r.stdout.split("\n"):
        if not line: continue
        sid, frame, qs, qe, ss, se, bits, ev, ni, ln = line.split("\t")
        lo, hi = sorted((int(ss), int(se)))
        hits.append((sid, "-" if int(frame) < 0 else "+", lo - 1, hi - 1, int(qs) - 1, int(qe) - 1, float(bits), float(ev),
                     int(ni) / int(ln), 0))
    return sorted(set(hits))

def main():
    driver, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    runs = []
    with tempfile.TemporaryDirectory() as work:
        for i in range(n):
            query, subjects = make_case(rng)
            word = [3, 3, 3, 5, 6, 7][i % 6]
            evalue = rng.choice([1.0, 10.0, 100.0, 1000.0, 10000.0])
            dbsize = rng.choice([3000, 10000, 100000, 1000000])
            runs.append(dict(program="tblastn", query=query, subjects=subjects, word=word, evalue=evalue, dbsize=dbsize,
                             blast=run(query, subjects, word, evalue, dbsize, work)))
        inp, outp = os.path.join(work, "in.jsonl"), os.path.join(work, "out.jsonl")
        open(inp, "w").write("".join(json.dumps(r) + "\n" for r in runs))
        subprocess.run(["dotnet", driver, inp, outp], check=True)
        ports = [json.loads(l) for l in open(outp)]
    bad, hsps = [], 0
    for r, p in zip(runs, ports):
        port = sorted(tuple(h) for h in p)
        blast = [tuple(h) for h in r["blast"]]
        hsps += len(blast)
        if not (len(port) == len(blast) and all(base["same"](x, y) for x, y in zip(port, blast))):
            bad.append(dict(r, port=port))
    print(f"TOTAL identical {n - len(bad)}/{n}, {hsps} BLAST+ HSPs")
    if len(sys.argv) > 4:
        open(sys.argv[4], "w").write("".join(json.dumps(b) + "\n" for b in bad))
    if len(sys.argv) > 5:  # corpus of the unit test: small agreeing runs with several subjects of unequal length and hits
        kept = [r for r in runs if r not in bad and r["blast"] and len(r["subjects"]) > 1 and sum(map(len, r["subjects"])) < 1500]
        open(sys.argv[5], "w").write("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in kept))

main()
