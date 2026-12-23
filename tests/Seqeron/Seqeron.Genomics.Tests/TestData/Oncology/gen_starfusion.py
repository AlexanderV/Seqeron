"""STAR-Fusion / FusionFilter oracles of the OncologyAnalyzer_DetectFusions_*_Tests classes (see README.md).
gen_starfusion.py <STAR-Fusion dir> <FusionFilter dir> <AnnotFilterRule.pm> [suite ...]
Every suite draws its random input (fixed seed), runs starfusion_oracle.pl and compares the C# data lines with those in the test class. "print:" before a suite name writes the lines to stdout instead."""
import os, random, re, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); TESTS = os.path.join(HERE, "..", "..", "Unit", "Oncology")
SF, FF, RULE = map(os.path.abspath, sys.argv[1:4])
work = tempfile.TemporaryDirectory()

def perl(mode, rows, dies=None, **options):
    env = dict(os.environ, PERL_HASH_SEED="0", PERL_PERTURB_KEYS="0")   # the EM sums over hash keys: the order changes the last bits
    r = subprocess.run(["perl", os.path.join(HERE, "starfusion_oracle.pl"), SF, FF, RULE, mode] + [f"{k}={v}" for k, v in options.items()],
                       input="".join("\t".join(map(str, x)) + "\n" for x in rows), capture_output=True, text=True, env=env)
    if r.returncode and dies and dies in r.stderr: return None
    if r.returncode: raise SystemExit(r.stderr[-800:])
    return r.stdout.rstrip("\n")
def fields(out, *index): return ";".join("|".join(x.split("|")[i] for i in index) for x in out.split(";")) if out else ""
def q(s): return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'
def b(x): return "true" if x else "false"
LDAS = {"YES_LDAS": "true", "NO_LDAS": "false", "-": "null"}
SPLICE = ["ONLY_REF_SPLICE", "ONLY_REF_SPLICE", "INCL_NON_REF_SPLICE"]
def nonref(splice): return b(splice != "ONLY_REF_SPLICE")
def thresholds(p): return dict(zip(("minJ", "minSum", "minSpan", "ldas", "single"), p))

def cascade(_):   # input rows of the test class itself (the first oracle of the review); the junction-reads exception was a stub for EXC1--EXC2
    text = open(os.path.join(TESTS, "OncologyAnalyzer_DetectFusions_Reference_Tests.cs"), encoding="utf-8-sig").read()
    block = text[text.index("StarFusionPerlInput ="):text.index("StarFusionPerlExpected =")]
    rows = [(f"{a}--{c}", SPLICE[2 if n == "true" else 0], j, s, "chr1:1:+", "chr1:2:+", "YES_LDAS", "", "", "", "-", "-") for a, c, j, s, n in re.findall(r'\("(\w+)","(\w+)",(\d+),(\d+),(true|false)\)', block)]
    for p in ((1, 2, 5, 10, 20), (0, 2, 5, 10, 20), (0, 1, 1, 3, 20)):
        out = perl("pipeline", rows, minJ=p[0], minSum=p[1], minSpan=p[2], maxProm=p[3], minPct=p[4], single=0, exception="EXC1--EXC2")
        found = sorted(x.split("|")[0].replace("--", "-") + "=" + x.split("|")[9] for x in out.split(";"))
        yield f'        ({", ".join(map(str, p))}, new[] {{ {", ".join(map(q, found))} }}),'

def support(rng):
    genes = ["A", "B", "C", "D", "E", "F", "G", "H", "IGH", "IGHV1", "CRLF2", "P2RY8", "ABL1", "BCR", "KMT2A"]
    brk = ["chr1:100:+", "chr1:100:-", "chr10:5:+", "chr2:7:+", "chr2:70:-", "chrX:9:+"]; expected = []
    for t in range(3):
        rows = []
        for _ in range(40):
            a, c = rng.sample(genes, 2)
            if rng.random() < .15: a, c = rng.choice([("IGH", "CRLF2"), ("IGHV1", "CRLF2"), ("CRLF2", "IGH"), ("CRLF2", "IGHV1"), ("XIGH", "CRLF2"), ("IGH", "CRLF2X")])
            sp = rng.choice(SPLICE); j = rng.choice([0, 0, 1, 1, 2, 3, 4, 6]); s = rng.choice([0, 0, 0, 1, 2, 3, 5, 7]); l = rng.choice(["YES_LDAS", "NO_LDAS", "-"])
            rows.append((f"{a}--{c}", sp, j, s, rng.choice(brk), rng.choice(brk), l))
        yield from (f'            ({q(n)}, {nonref(sp)}, {j}, {s}, {q(x)}, {q(y)}, {LDAS[l]}),' for n, sp, j, s, x, y, l in rows)
        for p in ((1, 2, 5, 1, 1), (0, 2, 5, 1, 1), (0, 1, 1, 0, 0), (1, 2, 5, 0, 1), (0, 1, 1, 1, 0), (2, 3, 2, 1, 1)):
            out = perl("pipeline", [r + ("", "", "", "-", "-") for r in rows], until="support", **thresholds(p))
            expected.append(f'        ({t}, {p[0]}, {p[1]}, {p[2]}, {b(p[3])}, {b(p[4])}, "{";".join("|".join(x.split("|")[:3]) + "=" + x.split("|")[9] for x in out.split(";") if x)}"),')
    yield from expected

DINUC = [("GT", "AG"), ("GC", "AG"), ("AT", "AC"), ("gt", "ag"), ("AA", "TT"), ("GT", "TT"), ("?", "?"), ("CT", "AC")]
def order(rng):
    genes = ["A", "B", "C", "D", "E", "F", "G", "H", "IGH", "IGHV1", "IGKC", "IGLL5", "CRLF2", "DUX4", "HLA-A", "MT-ND1", "ABL1", "BCR", "KMT2A", "TP53"]
    brk = ["chr1:100:+", "chr1:100:-", "chr10:5:+", "chr2:7:+", "chr2:70:-", "chrX:9:+", "chrM:50:+", "chrm:60:-"]
    annots = ["", "", "", '["Mitelman"]', '["BodyMap","GTEx_recurrent_StarF2019"]', '["ChimerKB","BodyMap"]', '["DGD_PARALOGS"]', '["INTRACHROMOSOMAL[chr1:2.00Mb]"]', '["HaasMedCancer"]', '["NotMitelmanX"]', "0", '["ConjoinG","Babiceanu_Normal"]']
    sets = []
    for _ in range(4):
        rows = []
        for _ in range(45):
            a, c = rng.sample(genes, 2)
            if rng.random() < .12: a, c = rng.choice([("IGH", "CRLF2"), ("CRLF2", "IGHV1"), ("IGHV1", "IGKC"), ("IGKC", "IGLL5"), ("TP53", "DUX4")])
            sp = rng.choice(SPLICE); j = rng.choice([0, 1, 1, 2, 2, 3, 4, 6, 6, 9]); s = rng.choice([0, 1, 2, 3, 5, 7]); l = rng.choice(["YES_LDAS", "YES_LDAS", "NO_LDAS"]); d = rng.choice(DINUC)
            rows.append((f"{a}--{c}", sp, j, s, rng.choice(brk), rng.choice(brk), l, rng.choice(annots), d[0], d[1]))
        sets.append(rows)
        yield from (f'            ({q(n)}, {nonref(sp)}, {j}, {s}, {q(x)}, {q(y)}, {LDAS[l]}, {q(an)}, {q(d1)}, {q(d2)}),' for n, sp, j, s, x, y, l, an, d1, d2 in rows)
    for i, rows in enumerate(sets):
        for p in ((1, 2, 5, 1, 1, 10, 20, 0, 0, 1, 1), (0, 1, 1, 0, 0, 10, 20, 1000000, 0.1, 1, 1), (1, 2, 5, 1, 1, 3, 20, 2000000, 2, 1, 1), (0, 2, 2, 1, 1, 2, 50, 0, 0, 0, 1), (1, 2, 5, 1, 0, 10, 20, 500000, 5, 1, 0), (0, 1, 1, 0, 0, 10, 20, 100000, 0.1, 0, 0)):
            out = perl("pipeline", [r + ("-", "-") for r in rows], maxProm=p[5], minPct=p[6], total=p[7], minFfpm=p[8], annot=p[9], rt=p[10], **thresholds(p))
            yield f'        ({i}, {p[0]}, {p[1]}, {p[2]}, {b(p[3])}, {b(p[4])}, {p[5]}, {p[6]}, {p[7]}L, {p[8]}, {b(p[9])}, {b(p[10])}, "{fields(out, 0, 1, 2, 3, 4, *([8] if p[7] else []))}"),'
    names = ["A--B", "IGHV1--IGKC", "IGH--CRLF2", "HLA-A--B", "B--HLA-C", "IGL--IGK", "IGKC--A", "A--IGLL5", "IG--IGH", "IGH-- ", "X"]
    tags = ["UNDEF", "", "0", '["Mitelman"]', '["BodyMap"]', '["BodyMap","ConjoinG"]', '["ChimerPub","BodyMap"]', '["xMitelmanx"]', '["INTRACHROMOSOMAL"]', '["HGNC_GENEFAM","DGD_PARALOGS","Greger_Normal","Babiceanu_Normal","GTEx_recurrent_StarF2019"]']
    ends = ["UNDEF", "chr1:1:+", "chrM:5:-", "CHRM:5:-", "chrMx:5", "chr2:9:+"]
    rows = [(rng.choice(names), rng.choice(tags), rng.choice(ends), rng.choice(ends)) for _ in range(60)]
    yield from (f'        ({", ".join(map(q, r))}, {q(e)}),' for r, e in zip(rows, perl("annot", rows).split("\n")))
    for _ in range(8):
        rows = []
        for i in range(14):
            a, c = rng.choice([("A", "B"), ("C", "D"), ("E", "F"), ("IGH", "X"), ("DUX4", "Y"), ("K@", "Z"), ("CRLF2", "IGHV2"), ("G", "H")]); d = rng.choice(DINUC)
            an = rng.choice(["", '["Mitelman"]', '["Mitelmanx"]', '["ChimerKB","BodyMap"]', '["pre_ChimerPub"]', '["HaasMedCancer"]'])
            rows.append((i, f"{a}--{c}", rng.choice([1, 2, 2, 3, 3, 5, 8]), an, d[0], d[1]))
        yield from (f'            ({i}, {q(n)}, {j}, {q(an)}, {q(d1)}, {q(d2)}),' for i, n, j, an, d1, d2 in rows)
        yield f'        }}, "{perl("rt", rows)}"),'

def read_sets(rng, count, params, suffixes, run):
    genes = list("ABCDEFGH"); sets = []
    for _ in range(count):
        spans = []
        for g in genes:
            c = rng.choice(["chr1", "chr1", "chr2"]); l = rng.choice([100, 150, 200, 400, 1000]); spans.append((g, c, l, l + rng.choice([100, 300, 800])))
        pairs = {"--".join(rng.sample(genes, 2)) for _ in range(rng.randint(3, 9))}; rows = []
        for _ in range(rng.randint(14, 34)):
            a, c = rng.sample(genes, 2); sp = rng.choice(["ONLY_REF_SPLICE", "INCL_NON_REF_SPLICE", "INCL_NON_REF_SPLICE"]); x = rng.choice([100, 102, 104, 107, 110, 300]); y = rng.choice([500, 503, 505, 509, 900])
            left = f"{rng.choice(['chr1', 'chr1', 'chr2'])}:{x}:{rng.choice('+-')}"; right = f"chr3:{y}:{rng.choice('+-')}"
            nj = rng.choice([0, 1, 2, 2, 3, 4, 5]); ns = rng.choice([0, 0, 1, 2, 3, 4]); pool = [f"r{k}" for k in range(14)]; rng.shuffle(pool)
            junction = [r + rng.choice(["", "", "/1", "/2"]) for r in pool[:nj]] if suffixes else pool[:nj]
            rows.append((f"{a}--{c}", sp, left, right, rng.choice(["YES_LDAS", "NO_LDAS", "-"]), junction, pool[nj:nj + ns]))
        sets.append((spans, sorted(pairs), rows))
    names = lambda reads: f'new[] {{ {", ".join(map(q, reads))} }}' if reads else "Array.Empty<string>()"
    for spans, pairs, rows in sets:
        yield f'        new PerlSet(new (string, string, long, long)[] {{ {", ".join(f"({q(g)}, {q(c)}, {l}, {r})" for g, c, l, r in spans)} }}, new[] {{ {", ".join(map(q, pairs))} }}, new (string, bool, string, string, bool?, string[], string[])[]'
        for i, (n, sp, x, y, l, jr, fr) in enumerate(rows):
            yield f'            ({q(n)}, {nonref(sp)}, {q(x)}, {q(y)}, {LDAS[l]}, {names(jr)}, {names(fr)})' + ("," if i + 1 < len(rows) else "")
    for i, (spans, pairs, rows) in enumerate(sets):
        files = [os.path.join(work.name, n) for n in ("spans", "pairs")]
        open(files[0], "w").write("".join(f"{g}\t{c}\t{l}\t{r}\t+\t{g}\n" for g, c, l, r in spans)); open(files[1], "w").write("\n".join(pairs) + "\n")
        full = [(n, sp, 0, 0, x, y, l, "", "", "", ",".join(jr) or ".", ",".join(fr) or ".") for n, sp, x, y, l, jr, fr in rows]
        for p in params:
            yield run(i, p, full, dict(maxProm=p[5], minPct=p[6], dist=p[7], pairs=files[1], spans="" if p[8] else files[0], **thresholds(p)))

def merge(rng):
    params = [(1, 1, 0, 1, 1, 1000, 20, 5, 0), (1, 2, 1, 0, 1, 3, 20, 5, 0), (1, 1, 0, 1, 0, 1000, 20, 2, 1), (0, 1, 1, 0, 1, 2, 30, 0, 0), (1, 3, 0, 1, 1, 4, 20, 5, 0), (1, 1, 0, 1, 1, 1000, 20, 5, 0)]
    return read_sets(rng, 30, params, False, lambda i, p, rows, o: f'        ({i}, new[] {{ {", ".join(map(str, p))} }}, "{fields(perl("pipeline", rows, **o), 0, 1, 2, 3, 4)}"),')

def em(rng):
    params = [(1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 0, 0), (1, 2, 1, 0, 1, 3, 20, 5, 0, 10, 0, 1000000), (1, 1, 0, 1, 0, 1000, 20, 2, 1, 30, 0, 123456), (0, 1, 1, 0, 1, 2, 30, 0, 0, 10, 0, 50000000), (1, 3, 0, 1, 1, 4, 20, 5, 0, 0.001, 0, 1000000),
              (1, 1, 0, 1, 1, 1000, 20, 5, 0, 10, 1, 1000000), (1, 1, 0, 1, 0, 1000, 20, -1, 1, 50, 0, 7)]
    def run(i, p, rows, o):
        out = perl("pipeline", rows, dies="division by zero", minAlt=p[9], em=1 - p[10], total=p[11], **o)
        return f'        ({i}, new double[] {{ {", ".join(map(str, p))} }}, "{"DIED" if out is None else fields(out, 0, 1, 2, 3, 4, 6, 7, 8)}"),'
    return read_sets(rng, 25, params, True, run)

SUITES = {"cascade": (cascade, None, "Reference"), "support": (support, 20261223, "Reference"), "order": (order, 20261224, "Reference"), "merge": (merge, 20261225, "MergeBlast"), "em": (em, 20261226, "ReadAssignmentEm")}
bad = 0
for name in sys.argv[4:] or SUITES:
    generate, seed, test = SUITES[name.removeprefix("print:")]
    lines = generate(random.Random(seed))
    if name.startswith("print:"): print("\n".join(lines)); continue
    stored = [x.rstrip().rstrip(",") for x in open(os.path.join(TESTS, f"OncologyAnalyzer_DetectFusions_{test}_Tests.cs"), encoding="utf-8-sig")]; total = missing = 0; counts = {}
    for x in stored: counts[x] = counts.get(x, 0) + 1
    for x in lines:
        total += 1; x = x.rstrip(",")
        if counts.get(x, 0) == 0: missing += 1; print("not in the test class:", x[:300], file=sys.stderr)
        else: counts[x] -= 1
    print(f"{name}: {total} lines, {missing} differ from OncologyAnalyzer_DetectFusions_{test}_Tests.cs"); bad += missing
sys.exit(bad > 0)
