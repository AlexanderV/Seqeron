#!/usr/bin/env python3
"""Deterministic inputs for the B10 binary-parity run (standard library only).

  gen_inputs.py musket  OUTDIR      reads + parameter table for Musket
  gen_inputs.py bowtie2 OUTDIR      reference + reads (mismatches, indels, junk ends, repeats) for Bowtie 2
  gen_inputs.py miniprot OUTDIR     genome with spliced genes + their proteins for miniprot
  gen_inputs.py cutadapt OUTDIR     reads (indels, IUPAC/N, quality tails, linked, revcomp, X/$/^ ...) + cutadapt_cases.json
                                    (every case: exact cutadapt command line AND the equivalent C# TrimAdapters parameters)
  gen_inputs.py nucmer OUTDIR       references with planted SNPs / indels / inversions / translocations / repeats + query contigs
  gen_inputs.py aux OUTDIR          genome, paired reads, assembly (with planted misassemblies), HMM family for hmmer/velvet/idba/spades/jellyfish/quast
"""
import json, os, random, sys

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, c in enumerate(_aa):
    CODON[_b[i // 16] + _b[(i // 4) % 4] + _b[i % 4]] = c
RC = str.maketrans("ACGT", "TGCA")

def rnd(r, n): return "".join(r.choice("ACGT") for _ in range(n))
def rc(s): return s.translate(RC)[::-1]
def mutate(r, s, sub=0.0):
    return "".join(r.choice([x for x in "ACGT" if x != c]) if r.random() < sub else c for c in s)

def musket(out):
    os.makedirs(out, exist_ok=True)
    cases = []
    for seed in range(1, 7):
        for k in (11, 15, 21):
            r = random.Random(seed * 100 + k)
            genome = rnd(r, 1500)
            reads = []
            for i in range(int(1500 * 30 / 60)):
                p = r.randrange(0, len(genome) - 60 + 1)
                s = genome[p:p + 60]
                if r.random() < 0.5: s = rc(s)
                reads.append(mutate(r, s, 0.01))
            name = f"musket_s{seed}_k{k}"
            with open(f"{out}/{name}.fq", "w") as f:
                for i, s in enumerate(reads):
                    f.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
            cases.append({"name": name, "k": k, "reads": len(reads)})
    json.dump(cases, open(f"{out}/musket_cases.json", "w"), indent=1)

def bowtie2(out):
    os.makedirs(out, exist_ok=True)
    r = random.Random(20261204)
    ref = rnd(r, 3000)
    ref = ref[:1200] + ref[1000:1100] + ref[1200:]        # a 100 bp repeat -> second-best alignments (XS:i)
    open(f"{out}/ref.fa", "w").write(">ref\n" + ref + "\n")
    reads, meta = [], []
    for i in range(600):
        p = r.randrange(0, len(ref) - 100)
        s = ref[p:p + 100]
        kind = r.choice(["exact", "sub", "sub", "del", "ins", "junk", "repeat"])
        if kind == "sub": s = mutate(r, s, 0.04)
        elif kind == "del": q = r.randrange(20, 80); s = s[:q] + s[q + r.randint(1, 3):]
        elif kind == "ins": q = r.randrange(20, 80); s = s[:q] + rnd(r, r.randint(1, 3)) + s[q:]
        elif kind == "junk": s = rnd(r, 12) + s[12:88] + rnd(r, 12)
        elif kind == "repeat": p = r.randrange(1000, 1100 - 60); s = ref[p:p + 80]
        if r.random() < 0.5: s = rc(s)
        qual = "".join(chr(33 + r.choice([10, 20, 30, 40])) for _ in s)
        reads.append((f"r{i}_{kind}", s, qual))
    with open(f"{out}/reads.fq", "w") as f:
        for n, s, q in reads: f.write(f"@{n}\n{s}\n+\n{q}\n")

def miniprot(out):
    os.makedirs(out, exist_ok=True)
    r = random.Random(7)
    genome, prots, truth = "", [], []
    for g in range(6):
        nexon = r.choice([1, 2, 3, 4])
        exons = []
        for e in range(nexon):
            L = r.randrange(30, 90) // 3 * 3 + (0 if e == nexon - 1 else r.choice([0, 1, 2]))
            exons.append(rnd(r, L))
        cds = "ATG" + "".join(exons)
        cds += "TAA"
        cds = cds[:len(cds) // 3 * 3]
        # protein from the concatenated CDS; ensure no internal stop by re-rolling stops
        cdsl = [cds[i:i + 3] for i in range(0, len(cds) - 3, 3)]
        cdsl = [c if CODON[c] != "*" else "GCT" for c in cdsl]
        cds = "".join(cdsl) + "TAA"
        prot = "".join(CODON[c] for c in cdsl)
        # split CDS at random positions into exons, join with GT..AG introns
        cuts = sorted(r.sample(range(15, len(cds) - 15), nexon - 1)) if nexon > 1 else []
        parts, last = [], 0
        for c in cuts: parts.append(cds[last:c]); last = c
        parts.append(cds[last:])
        gene = parts[0]
        for p in parts[1:]:
            gene += "GT" + rnd(r, r.randrange(40, 120)) + "AG" + p
        strand = r.choice("+-")
        genome += rnd(r, r.randrange(200, 600)) + (gene if strand == "+" else rc(gene))
        prots.append(prot)
        truth.append({"gene": g, "strand": strand, "exons": len(parts)})
    genome += rnd(r, 300)
    open(f"{out}/genome.fa", "w").write(">chr\n" + genome + "\n")
    with open(f"{out}/proteins.fa", "w") as f:
        for i, p in enumerate(prots): f.write(f">p{i}\n{p}\n")
    json.dump(truth, open(f"{out}/truth.json", "w"), indent=1)


# --------------------------------------------------------------------------------------------------------------------
# cutadapt corpus (A21-23): each case carries the cutadapt command line (`args`) and the C# parameters (`cs`).
# --------------------------------------------------------------------------------------------------------------------
A1, A2, A3 = "AGATCGGAAGAGC", "TGGAATTCTCGGGTGCCAAGG", "CTGTCTCTTATACACATCT"
IUPAC_PICK = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC", "N": "ACGT"}

def _qual(r, n, tail=0, lo=(20, 30, 40)):
    q = [r.choice(lo) for _ in range(n)]
    for i in range(max(0, n - tail), n): q[i] = r.choice([2, 5, 8])
    return "".join(chr(33 + x) for x in q)

def _write_fq(path, recs):
    with open(path, "w") as f:
        for name, s, q in recs: f.write(f"@{name}\n{s}\n+\n{q}\n")

def _indel(r, s, k=1):
    s = list(s)
    for _ in range(k):
        p = r.randrange(2, len(s) - 2)
        if r.random() < 0.5: del s[p]
        else: s.insert(p, r.choice("ACGT"))
    return "".join(s)

def _readset(r, n, make):
    return [(f"r{i}", *make(i)) for i in range(n)]

def cutadapt(out):
    os.makedirs(out, exist_ok=True)
    r = random.Random(5)
    adapters = {"a1": A1, "a2": A2, "a3": A3}
    # --- legacy corpus (reads3/reads5): substitutions and partial adapters
    rec3, rec5 = [], []
    for i in range(300):
        name = r.choice(list(adapters)); ad = adapters[name]
        ins = rnd(r, r.randrange(15, 60)); k = r.randrange(3, len(ad) + 1)
        piece = mutate(r, ad[:k], 0.08)
        s3 = ins + piece + rnd(r, r.randrange(0, 5)) if r.random() < 0.8 else ins
        s5 = (mutate(r, ad[len(ad) - k:], 0.08) + ins) if r.random() < 0.8 else ins
        rec3.append((f"r{i}_{name}", s3, _qual(r, len(s3)))); rec5.append((f"r{i}_{name}", s5, _qual(r, len(s5))))
    _write_fq(f"{out}/reads3.fq", rec3); _write_fq(f"{out}/reads5.fq", rec5)
    # --- indels inside the adapter (full 21-nt A2 / 19-nt A3 with 1-2 indels, 0-2 mismatches, optional partial end)
    def mk_indel(i):
        ad = r.choice([A2, A3]); ins = rnd(r, r.randrange(10, 50))
        piece = mutate(r, _indel(r, ad, r.choice([1, 1, 2])), 0.03)
        if r.random() < 0.3: piece = piece[:r.randrange(8, len(piece))]
        s = ins + piece + (rnd(r, r.randrange(0, 4)) if len(piece) > 15 else "")
        return s, _qual(r, len(s))
    _write_fq(f"{out}/reads_indel.fq", _readset(r, 200, mk_indel))
    # --- N / IUPAC symbols in reads and adapters
    AD_N = "CTGTCTCTNATACACATCT"          # adapter wildcard N
    def mk_iupac(i):
        ins = list(rnd(r, r.randrange(15, 45)))
        for _ in range(r.randrange(0, 3)): ins[r.randrange(len(ins))] = "N"
        piece = list(A3[:r.randrange(10, len(A3) + 1)])
        for _ in range(r.choice([0, 1, 1, 2])):
            p = r.randrange(len(piece)); piece[p] = r.choice("NRYSWKM")      # IUPAC symbol in the READ at an adapter position
        s = "".join(ins) + "".join(piece) + rnd(r, r.randrange(0, 3))
        return s, _qual(r, len(s))
    _write_fq(f"{out}/reads_iupac.fq", _readset(r, 200, mk_iupac))
    # --- quality tails, NextSeq two-colour G tails, poly-A tails
    def mk_q(i):
        L = r.randrange(40, 90); s = rnd(r, L); tail = r.randrange(0, 20)
        return s, _qual(r, L, tail)
    _write_fq(f"{out}/reads_q.fq", _readset(r, 300, mk_q))
    def mk_ns(i):
        L = r.randrange(40, 80); s = rnd(r, L); g = r.randrange(0, 25)
        s = s[:L - g] + "G" * g
        q = [r.choice([30, 36, 40]) for _ in s]
        for j in range(L - g, L): q[j] = r.choice([30, 36, 40])           # NextSeq reports high quality for the dark-cycle G
        for j in range(max(0, L - g - r.randrange(0, 6)), L - g): q[j] = r.choice([3, 8, 12])
        return s, "".join(chr(33 + x) for x in q)
    _write_fq(f"{out}/reads_nextseq.fq", _readset(r, 300, mk_ns))
    def mk_pa(i):
        L = r.randrange(30, 70); s = rnd(r, L); a = r.choice([0, 0, 2, 3, 5, 10, 20])
        s = s + "A" * a
        if a and r.random() < 0.5 and len(s) > 8: p = r.randrange(len(s) - a, len(s)); s = s[:p] + r.choice("CGT") + s[p + 1:]
        return s, _qual(r, len(s))
    _write_fq(f"{out}/reads_polya.fq", _readset(r, 300, mk_pa))
    # --- -b: adapter at 5' end or at 3' end
    def mk_b(i):
        ins = rnd(r, r.randrange(15, 50)); k = r.randrange(5, len(A1) + 1)
        m = r.random()
        if m < 0.4: s = mutate(r, A1[len(A1) - k:], 0.05) + ins
        elif m < 0.8: s = ins + mutate(r, A1[:k], 0.05) + rnd(r, r.randrange(0, 4))
        else: s = ins
        return s, _qual(r, len(s))
    _write_fq(f"{out}/reads_b.fq", _readset(r, 200, mk_b))
    # --- linked A...B: front adapter F, back adapter B (A1 / A3), each present or absent
    F, B = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT", A3
    def mk_linked(i):
        core = rnd(r, r.randrange(20, 60)); s = core
        if r.random() < 0.8: s = mutate(r, F, 0.03) + s
        if r.random() < 0.8: s = s + mutate(r, B[:r.randrange(6, len(B) + 1)], 0.03)
        return s, _qual(r, len(s))
    _write_fq(f"{out}/reads_linked.fq", _readset(r, 200, mk_linked))
    # --- --revcomp: adapter at the 3' end of the read or of its reverse complement
    def mk_rc(i):
        s = rnd(r, r.randrange(20, 50)) + mutate(r, A2[:r.randrange(8, len(A2) + 1)], 0.04)
        if r.random() < 0.5: s = rc(s)
        return s, _qual(r, len(s))
    _write_fq(f"{out}/reads_rc.fq", _readset(r, 200, mk_rc))
    # --- --times 2: two adapter copies in a row (A1 then A3 partial) / same adapter twice
    def mk_times(i):
        s = rnd(r, r.randrange(15, 40)) + mutate(r, A1, 0.04) + rnd(r, r.randrange(0, 6)) + mutate(r, A3[:r.randrange(6, len(A3) + 1)], 0.04)
        return s, _qual(r, len(s))
    _write_fq(f"{out}/reads_times.fq", _readset(r, 150, mk_times))
    # --- non-internal X and $ / ^ anchoring: adapters in the middle, at the end and partially at the end
    def mk_anchor(i):
        m = r.choice(["mid", "end", "partial", "start", "pstart", "none"]); ins = rnd(r, r.randrange(12, 40))
        if m == "mid": s = ins + A1 + rnd(r, r.randrange(3, 20))
        elif m == "end": s = ins + A1
        elif m == "partial": s = ins + A1[:r.randrange(3, len(A1))]
        elif m == "start": s = A1 + ins
        elif m == "pstart": s = A1[r.randrange(1, len(A1) - 3):] + ins
        else: s = ins
        if r.random() < 0.3: s = mutate(r, s, 0.03)
        return s, _qual(r, len(s))
    _write_fq(f"{out}/reads_anchor.fq", _readset(r, 240, mk_anchor))
    open(f"{out}/adapters.fa", "w").write(f">ad1\n{A1}\n>ad2 second\n{A2}\n>ad3\n{A3}\n")

    D = dict(e=0.1, O=3, times=1, indels=True, aw=True, rw=False, action="trim", revcomp=False)
    cases = []
    def add(name, inp, adapters=(), **kw):
        c = dict(D); c.update(kw); c.update(name=name, input=inp, adapters=[list(a) for a in adapters]); cases.append(c)
    for n, ad in adapters.items():                       # legacy 4 modes x 3 adapters
        add(f"3p_{n}", "reads3.fq", [("a", ad)]); add(f"5p_{n}", "reads5.fq", [("g", ad)])
        add(f"3pend_{n}", "reads3.fq", [("a", ad + "$")]); add(f"5panch_{n}", "reads5.fq", [("g", "^" + ad)])
    add("indel_a2", "reads_indel.fq", [("a", A2)]); add("indel_a3", "reads_indel.fq", [("a", A3)])
    add("indel_a3_e2", "reads_indel.fq", [("a", A3)], e=0.2)
    add("indel_a2_noindels", "reads_indel.fq", [("a", A2)], indels=False)
    add("indel_multi", "reads_indel.fq", [("a", A2), ("a", A3)])
    add("iupac_adapterN", "reads_iupac.fq", [("a", AD_N)])
    add("iupac_adapterN_noN", "reads_iupac.fq", [("a", AD_N)], aw=False)
    add("iupac_readwc", "reads_iupac.fq", [("a", A3)], rw=True)
    add("iupac_readwc_adapterN", "reads_iupac.fq", [("a", AD_N)], rw=True)
    add("iupac_plain", "reads_iupac.fq", [("a", A3)])
    add("iupac_plain_noN", "reads_iupac.fq", [("a", A3)], aw=False)
    for q in ([0, 10], [5, 10], [0, 20], [15, 15]):
        add(f"q_{q[0]}_{q[1]}", "reads_q.fq", q=q)
    add("nextseq_20", "reads_nextseq.fq", nextseq=20); add("nextseq_10", "reads_nextseq.fq", nextseq=10)
    add("polya", "reads_polya.fq", polya=True)
    add("b_a1", "reads_b.fq", [("b", A1)]); add("b_a1_o5", "reads_b.fq", [("b", A1)], O=5)
    add("linked_a", "reads_linked.fq", [("a", F + "..." + B)]); add("linked_g", "reads_linked.fq", [("g", F + "..." + B)])
    add("linked_anch", "reads_linked.fq", [("a", "^" + F + "..." + B + "$")])
    add("revcomp_a2", "reads_rc.fq", [("a", A2)], revcomp=True); add("revcomp_off_a2", "reads_rc.fq", [("a", A2)])
    for act in ("trim", "retain", "mask", "lowercase", "crop", "none"):
        add(f"action_{act}", "reads3.fq", [("a", A1)], action=act)
    add("action_mask_5p", "reads5.fq", [("g", A1)], action="mask"); add("action_lowercase_linked", "reads_linked.fq", [("a", F + "..." + B)], action="lowercase")
    add("times2", "reads_times.fq", [("a", A1)], times=2); add("times2_two_adapters", "reads_times.fq", [("a", A1), ("a", A3)], times=2)
    add("times1_two_adapters", "reads_times.fq", [("a", A1), ("a", A3)])
    add("noindels_a1", "reads3.fq", [("a", A1)], indels=False); add("noindels_g_a2", "reads5.fq", [("g", A2)], indels=False)
    add("nonint_a_X", "reads_anchor.fq", [("a", A1 + "X")]); add("nonint_g_X", "reads_anchor.fq", [("g", "X" + A1)])
    add("anch_a_dollar", "reads_anchor.fq", [("a", A1 + "$")]); add("anch_g_caret", "reads_anchor.fq", [("g", "^" + A1)])
    add("regular_a_anchorset", "reads_anchor.fq", [("a", A1)])
    add("fasta_file_a", "reads3.fq", [("a", "file:cutadapt_in/adapters.fa")])
    add("fasta_file_g", "reads5.fq", [("g", "file:cutadapt_in/adapters.fa")])
    add("fasta_file_a_dollar", "reads3.fq", [("a", "file$:cutadapt_in/adapters.fa")])
    add("fasta_file_g_caret", "reads5.fq", [("g", "^file:cutadapt_in/adapters.fa")])
    for c in cases: c["args"] = cutadapt_args(c)
    json.dump({"adapters": adapters, "cases": cases}, open(f"{out}/cutadapt_cases.json", "w"), indent=1)

def cutadapt_args(c):
    a = []
    for opt, spec in c["adapters"]: a += ["-" + opt, spec]
    a += ["-e", str(c["e"]), "-O", str(c["O"])]
    if c["times"] != 1: a += ["--times", str(c["times"])]
    if not c["indels"]: a += ["--no-indels"]
    if not c["aw"]: a += ["-N"]
    if c["rw"]: a += ["--match-read-wildcards"]
    if c["action"] != "trim": a += ["--action=" + c["action"]]
    if c["revcomp"]: a += ["--revcomp"]
    if c.get("q"): a += ["-q", ",".join(str(x) for x in c["q"]) if c["q"][0] else str(c["q"][1])]
    if c.get("nextseq"): a += ["--nextseq-trim=%d" % c["nextseq"]]
    if c.get("polya"): a += ["--poly-a"]
    return a

# --------------------------------------------------------------------------------------------------------------------
# nucmer / delta-filter / dnadiff inputs
# --------------------------------------------------------------------------------------------------------------------
def nucmer(out):
    os.makedirs(out, exist_ok=True)
    names = []
    for seed, (l1, l2) in enumerate([(24000, 9000), (30000, 12000), (18000, 15000)], start=1):
        r = random.Random(900 + seed)
        c1, c2 = rnd(r, l1), rnd(r, l2)
        rep = rnd(r, 700)                                   # a 700-bp repeat family planted 3x in c1 and 1x in c2
        c1 = c1[:3000] + rep + c1[3700:9000] + rep + c1[9700:15000] + mutate(r, rep, 0.02) + c1[15700:]
        c2 = c2[:2000] + rep + c2[2700:]
        ref = {"ref1": c1, "ref2": c2}
        def snps(s, rate): return mutate(r, s, rate)
        def indels(s, n):
            s = list(s)
            for _ in range(n):
                p = r.randrange(200, len(s) - 200)
                if r.random() < 0.5: del s[p:p + r.randint(1, 8)]
                else: s[p:p] = list(rnd(r, r.randint(1, 8)))
            return "".join(s)
        q1 = indels(snps(c1[:12000], 0.004), 8)                                     # SNPs + indels
        q1 += rc(c1[12000:15500])                                                    # inversion
        q1 += rnd(r, 600) + c1[15500:]                                               # novel insertion, then the rest
        q2 = c2[:5000] + c1[1000:2200] + c2[5000:]                                   # translocated fragment inserted into ref2
        q2 = indels(snps(q2, 0.003), 4)
        q3 = rnd(r, 3000)                                                            # unaligned query contig
        q4 = c1[20000:] + c2[7000:] if len(c1) > 20000 else c2[7000:]                # chimeric contig (ref1 tail + ref2 tail)
        q5 = c1[6000:9500] + c1[6000:9500]                                           # duplicated segment
        qry = {"q1": q1, "q2": q2, "q3": q3, "q4": q4, "q5": q5, "q6_rc": rc(c2[:4000])}
        n = f"nuc{seed}"; names.append(n)
        with open(f"{out}/{n}_ref.fa", "w") as f:
            for k, v in ref.items(): f.write(f">{k}\n" + "\n".join(v[i:i + 70] for i in range(0, len(v), 70)) + "\n")
        with open(f"{out}/{n}_qry.fa", "w") as f:
            for k, v in qry.items(): f.write(f">{k}\n" + "\n".join(v[i:i + 70] for i in range(0, len(v), 70)) + "\n")
    filters = [
        {"name": "one", "args": ["-1"], "opts": {"OneToOne": True}},
        {"name": "many", "args": ["-m"], "opts": {"ManyToMany": True}},
        {"name": "q", "args": ["-q"], "opts": {"QueryLis": True}},
        {"name": "r", "args": ["-r"], "opts": {"ReferenceLis": True}},
        {"name": "g", "args": ["-g"], "opts": {"GlobalLis": True}},
        {"name": "i95l500", "args": ["-i", "95", "-l", "500"], "opts": {"MinIdentity": 95, "MinLength": 500}},
        {"name": "u50", "args": ["-u", "50"], "opts": {"MinUnique": 50}},
    ]
    json.dump({"cases": names, "filters": filters}, open(f"{out}/nucmer_cases.json", "w"), indent=1)

# --------------------------------------------------------------------------------------------------------------------
# inputs for tools whose C# comparators are FUTURE work (hmmer, velvet, idba, spades, jellyfish, quast)
# --------------------------------------------------------------------------------------------------------------------
AA = "ACDEFGHIKLMNPQRSTVWY"

def aux(out):
    os.makedirs(out, exist_ok=True)
    r = random.Random(20261205)
    genome = rnd(r, 40000)
    open(f"{out}/genome.fa", "w").write(">genome\n" + "\n".join(genome[i:i + 70] for i in range(0, len(genome), 70)) + "\n")
    ins, rl, n = 300, 100, 40000 * 40 // 200
    with open(f"{out}/r1.fq", "w") as f1, open(f"{out}/r2.fq", "w") as f2, open(f"{out}/interleaved.fa", "w") as fa:
        for i in range(n):
            p = r.randrange(0, len(genome) - ins); frag = genome[p:p + ins]
            if r.random() < 0.5: frag = rc(frag)
            a, b = mutate(r, frag[:rl], 0.004), mutate(r, rc(frag)[:rl], 0.004)
            q = "I" * rl
            f1.write(f"@p{i}/1\n{a}\n+\n{q}\n"); f2.write(f"@p{i}/2\n{b}\n+\n{q}\n")
            fa.write(f">p{i}/1\n{a}\n>p{i}/2\n{b}\n")
    # assembly with planted misassemblies (QUAST): contig A = genome[0:15000]; B = relocation; C = inversion; D = translocation-like chimera
    a = genome[:15000]; b = genome[15000:22000] + genome[30000:33000]; c = genome[22000:26000] + rc(genome[26000:28000]) + genome[28000:30000]
    d = mutate(r, genome[33000:40000], 0.002)
    with open(f"{out}/assembly.fa", "w") as f:
        for k, v in (("contigA", a), ("contigB_reloc", b), ("contigC_inv", c), ("contigD_snps", d)):
            f.write(f">{k}\n" + "\n".join(v[i:i + 70] for i in range(0, len(v), 70)) + "\n")
    # hmmer: a protein family from one ancestor (12 members, 15% substitutions, no indels -> gapless Stockholm), plus a protein set
    anc = "".join(r.choice(AA) for _ in range(80))
    def mut(s, rate): return "".join(r.choice(AA) if r.random() < rate else c for c in s)
    fam = [mut(anc, 0.15) for _ in range(12)]
    with open(f"{out}/family.sto", "w") as f:
        f.write("# STOCKHOLM 1.0\n#=GF ID fam1\n")
        for i, s in enumerate(fam): f.write(f"member{i} {s}\n")
        f.write("//\n")
    with open(f"{out}/proteins.fa", "w") as f:
        for i in range(10): f.write(f">hit{i}\n{'M' + mut(anc, 0.25)}\n")
        for i in range(40): f.write(f">rand{i}\n{''.join(r.choice(AA) for _ in range(r.randrange(60, 200)))}\n")

if __name__ == "__main__":
    {"musket": musket, "bowtie2": bowtie2, "miniprot": miniprot, "cutadapt": cutadapt, "nucmer": nucmer, "aux": aux}[sys.argv[1]](sys.argv[2])
