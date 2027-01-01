#!/usr/bin/env python3
"""F5800-F5804: real spades.py 3.15.5 (-t 1, --only-assembler) and sga 0.10.15 rows for the audit-22 differences.

Usage: spades_p29_real.py freeze <work dir>
Writes tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/spades_f5800_real.jsonl.gz.
The inputs are random sequences from fixed seeds (no downloaded data); the sga rows are the ASQG graphs below (delta-minimised from a random run).
"""
import gzip, json, os, random, re, shutil, subprocess, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../.."))
OUT = os.path.join(ROOT, "tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/spades_f5800_real.jsonl.gz")
FILES = ["before_rr.fasta", "contigs.fasta", "scaffolds.fasta", "assembly_graph.fastg", "contigs.paths", "scaffolds.paths",
         "assembly_graph_with_scaffolds.gfa", "assembly_graph_after_simplification.gfa"]


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def dna(r, n):
    return "".join(r.choice("ACGT") for _ in range(n))


def sub(path, pattern, repl):
    text, n = re.subn(pattern, repl, open(path).read(), count=1, flags=re.S)
    assert n == 1, (path, pattern)
    open(path, "w").write(text)


def configs(work, name):
    """A copy of the installed configs with one value that a VERIFY of the reference excludes."""
    d = os.path.join(work, "configs-" + name)
    shutil.rmtree(d, ignore_errors=True)
    shutil.copytree("/usr/share/spades/configs", d)
    D = d + "/debruijn/"
    if name == "gap":
        sub(D + "config.info", r"before_simplify\s+false", "before_simplify true")
    if name == "red":
        sub(D + "meta_mode.info", r"(red\s*\{.*?diff_mult\s+)[0-9.]+", r"\g<1>0.5")
    if name == "redu":
        sub(D + "meta_mode.info", r"(unconditional_diff_mult\s+)[0-9.]+", r"\g<1>0.5")
    if name == "rccg":
        sub(D + "meta_mode.info", r"(coverage_gap\s+)[0-9.]+", r"\g<1>0.5")
    if name == "rcct":
        sub(D + "meta_mode.info", r"(max_length_with_tips_coeff\s+)[0-9.]+", r"\g<1>0.5")
    if name.startswith("mfec"):
        u, p = (100, 200) if name == "mfecu" else (1500, 20)
        block = ("topology_simplif_enabled true\n    mfec\n    {\n        enabled true\n        max_ec_length_coefficient 30\n"
                 "        uniqueness_length %d\n        plausibility_length %d\n    }\n" % (u, p))
        sub(D + "mda_mode.info", r"topology_simplif_enabled\s+true", lambda m: block)
    return d


def spades(work, name, r1, r2, k, mode, cfg=None):
    d = os.path.join(work, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    for f, reads in (("1.fa", r1), ("2.fa", r2)):
        open(os.path.join(d, f), "w").write("".join(f">r{i}\n{x}\n" for i, x in enumerate(reads)))
    cmd = ["spades.py", "--only-assembler", "-t", "1", "-m", "8", "-o", d + "/out", "-1", d + "/1.fa", "-2", d + "/2.fa", "-k", str(k)]
    if mode == "SingleCell":
        cmd.append("--sc")
    if mode == "Meta":
        cmd.append("--meta")
    if cfg:
        cmd += ["--configs-dir", configs(work, cfg)]
    code = subprocess.run(cmd, capture_output=True).returncode
    assert code == 0, (name, code)
    files = {f: open(f"{d}/out/{f}").read() for f in FILES if os.path.exists(f"{d}/out/{f}")}
    return {"kind": "spades", "name": name, "k": k, "mode": mode, "cfg": cfg, "r1": r1, "r2": r2, "files": files}


def gap_closer_reads(seed):
    """120 bp genome, 30 pairs of 30 bp reads, insert 80."""
    r = random.Random(seed)
    g = dna(r, 120)
    r1, r2 = [], []
    for _ in range(30):
        p = r.randrange(0, 41)
        r1.append(g[p:p + 30])
        r2.append(rc(g[p + 50:p + 80]))
    return r1, r2


def short_insert_reads(seed):
    """Reads and fragments only a few bases longer than k: the estimated insert size does not exceed k + 2 + deviation."""
    r = random.Random(seed)
    k = r.choice([9, 11, 15, 21, 33])
    n = r.choice([200, 500, 1000])
    rl = k + r.choice([1, 2, 3, 5])
    cov = r.choice([30, 60, 100])
    g = dna(r, n)
    if r.random() < 0.6:
        u = dna(r, r.randint(k, 3 * k))
        p, q = r.randrange(n // 2), r.randrange(n // 2, n)
        g = g[:p] + u + g[p:q] + u + g[q:]
    frags = r.choice([[k + 2], [k + 1, k + 2], [k + 2, k + 3], [k + 1, k + 2, k + 3], [k + 2, k + 2, k + 2, k + 20]])
    r1, r2 = [], []
    for _ in range(len(g) * cov // (2 * rl)):
        fl = max(rl, r.choice(frags))
        p = r.randrange(0, len(g) - fl + 1)
        r1.append(g[p:p + rl])
        r2.append(rc(g[p + fl - rl:p + fl]))
    mode = r.choice(["SingleCell", "SingleCell", "Default"])
    return r1, r2, k, mode


def config_reads(seed):
    """Two replicons sharing a repeat, a second strain with SNPs, sequencing errors."""
    r = random.Random(seed)
    gs = [dna(r, 700), dna(r, 400)]
    u = dna(r, 90)
    for i in range(2):
        p = r.randrange(len(gs[i]))
        gs[i] = gs[i][:p] + u + gs[i][p:]
    h = list(gs[0])
    for _ in range(6):
        h[r.randrange(len(h))] = r.choice("ACGT")
    r1, r2 = [], []
    err = lambda s: "".join(c if r.random() >= 0.005 else r.choice("ACGT") for c in s)
    for g, cov in ((gs[0], 30), ("".join(h), 5), (gs[1], 10)):
        for _ in range(len(g) * cov // 120):
            fl = r.randint(150, 220)
            p = r.randrange(0, len(g) - fl + 1)
            r1.append(err(g[p:p + 60]))
            r2.append(err(rc(g[p + fl - 60:p + fl])))
    return r1, r2


# sga assemble -x 0 -l 150 -b 0 -r 20 inputs: (name, d, g, max-indel, ASQG)
def sga(work, name, asqg, opts):
    d = os.path.join(work, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    gzip.open(d + "/in.asqg.gz", "wt").write(asqg)
    cmd = ["sga", "assemble", "--max-edges", "128", "-x", "0", "-l", "150", "-b", "0", "-d", str(opts["d"]), "-g", str(opts["g"]),
           "--max-indel", str(opts["indel"]), "-r", str(opts["rs"]), "-o", "a", "in.asqg.gz"]
    subprocess.run(cmd, cwd=d, check=True, capture_output=True)
    graph = [line for line in gzip.open(d + "/a-graph.asqg.gz", "rt").read().splitlines() if not line.startswith("HT")]
    return {"kind": "sga", "name": name, "asqg": asqg, "graph": graph, "contigs": open(d + "/a-contigs.fa").read(), **opts}


SGA_CASES = [
    ("sga_resolve_four_reads", {"d": 0.02, "g": 0.0, "indel": 50, "rs": 20}, [
        ("r62", "AAAGCAGATTGGAATACCGCTACACTGGGTCGTGGACTAA"),
        ("r142", "ATACCGCTACACTGGGTCGTGGACTAAGAACTCAACCGAAACCTCGTTGATGTGTTCGTG"),
        ("r145", "TTGGAATACCGCTACACTGGGTCGTGGACTAAGAACTCAACCGAAACC"),
        ("r150", "CTGGGTCGTGGACTAAGAACTCAACCGAAACCTCGTTGATGTGTTCGTGTGGCGGGGA")],
        ["r62 r145 8 39 40 0 31 48 0 0", "r145 r142 5 47 48 0 42 60 0 0", "r150 r145 0 31 58 16 47 48 0 0", "r150 r142 0 48 58 11 59 60 0 0"]),
]


def main():
    work = os.path.abspath(sys.argv[2])
    os.makedirs(work, exist_ok=True)
    rows = []
    # F5800: a (k+1)-mer met twice in the tip area (22 pairs of 36 bp, delta-minimised from a random run)
    here = os.path.dirname(os.path.abspath(__file__))
    data = json.load(open(os.path.join(here, "spades_p29_gap_index_pairs.json")))
    rows.append(spades(work, "gap_index_repeated_kmer", [a for a, _ in data], [b for _, b in data], 33, "SingleCell"))
    # F5801: paired input with k <= minimal_intersection
    for seed, k in ((1, 5), (106, 7), (107, 9)):
        r1, r2 = gap_closer_reads(seed)
        rows.append(spades(work, f"gap_closer_k{k}", r1, r2, k, "SingleCell"))
    # F5802: insert size at or below k + 2 + deviation
    for seed in (1, 2, 14, 25):
        r1, r2, k, mode = short_insert_reads(seed)
        rows.append(spades(work, f"short_insert_{seed}", r1, r2, k, mode))
    # F5803: configuration values excluded by a VERIFY
    for cfg in ("gap", "red", "redu", "rccg", "rcct", "mfecu", "mfecp"):
        r1, r2 = config_reads(7)
        mode = {"gap": "Default", "mfecu": "SingleCell", "mfecp": "SingleCell"}.get(cfg, "Meta")
        rows.append(spades(work, f"config_{cfg}", r1, r2, 21, mode, cfg))
    # F5804: sga assemble --resolve-small without --transitive-reduction
    for name, opts, vertices, edges in SGA_CASES:
        asqg = "HT\tVN:i:1\tER:f:0\tOL:i:31\tIN:Z:pp.fa\tCN:i:1\tTE:i:1\n"
        asqg += "".join(f"VT\t{i}\t{s}\tSS:i:0\n" for i, s in vertices)
        asqg += "".join(f"ED\t{e}\n" for e in edges)
        rows.append(sga(work, name, asqg, opts))
    with gzip.GzipFile(OUT, "wb", mtime=0) as f:
        for row in rows:
            f.write((json.dumps(row) + "\n").encode())
    print(len(rows), "rows", os.path.getsize(OUT), "bytes")


if __name__ == "__main__":
    assert sys.argv[1] == "freeze"
    main()
