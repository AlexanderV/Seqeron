#!/usr/bin/env python3
"""Differential oracle: Seqeron SgaRmdup / SgaFmMerge / SgaCorrect vs the installed `sga` 0.10.15.

Usage: sga_tools_real_oracle.py HARNESS_DLL WORKDIR {rmdup|rmdupr|overlapr|fmmerge|correct} N [SEED]
HARNESS_DLL is a console program that reads a batch file ("dir cmd key=value ...") and writes dir/our.out (and our.dups, our.metrics).
Random genomes (with repeats) and reads with substitutions, both strands, duplicates and substrings are written per case; both tools run; outputs are compared byte for byte.
`--emit FILE` (env EMIT) appends the real program's outputs of the first cases as a JSON-lines corpus.
"""
import gzip, json, os, random, subprocess, sys

COMP = str.maketrans("ACGT", "TGCA")
def rc(s): return s.translate(COMP)[::-1]

def genome(rng, n):
    g = "".join(rng.choice("ACGT") for _ in range(n))
    if rng.random() < 0.5:  # repeat
        a = rng.randrange(0, n // 2); L = rng.randrange(20, max(21, n // 6))
        b = rng.randrange(n // 2, n - L)
        g = g[:b] + g[a:a + L] + g[b + L:]
    if rng.random() < 0.3:  # heterozygous second haplotype region
        a = rng.randrange(0, n - 80); h = list(g[a:a + 80]); h[40] = rng.choice("ACGT"); g = g + "".join(h)
    return g

def mutate(rng, s, rate):
    return "".join(rng.choice([c for c in "ACGT" if c != ch]) if rng.random() < rate else ch for ch in s)

def repeat_reads(rng):
    """Reads dominated by short tandem repeats: many search seeds share a BWT interval, so the std::sort + std::unique of
    findOverlapBlocksInexact (which of those seeds survives) decides NumDuplicates and the reported error counts."""
    unit = rng.choice(["GC", "AT", "A", "CAG", "GCGCGT"])
    g = genome(rng, 120)[:40] + unit * (160 // len(unit)) + genome(rng, 120)[:40]
    L = rng.choice([30, 40, 50, 70]); reads = []
    for i in range(rng.randrange(2, 90)):
        a = rng.randrange(0, len(g) - L); s = g[a:a + L]
        if reads and rng.random() < 0.15: s = rng.choice(reads)
        if rng.random() < 0.5: s = rc(s)
        if rng.random() < 0.4: s = mutate(rng, s, 0.05)
        reads.append(s)
    return reads

def make(rng, kind):
    if kind in ("rmdupr", "overlapr"):
        e = rng.choice([0.02, 0.05, 0.1, 0.15])
        reads = repeat_reads(rng)
        if kind == "rmdupr": return reads, None, {"e": e}, ["-e", str(e)]
        m = rng.randrange(15, 30)
        return reads, None, {"m": m, "e": e}, ["-m", str(m), "-e", str(e), "-t", "1"]
    if kind == "rmdup":
        g = genome(rng, rng.randrange(100, 300))
        e = rng.choice([0, 0, 0.02, 0.05, 0.1])
        L = rng.randrange(20, 60); reads = []
        for i in range(rng.randrange(2, 60)):
            r = rng.random()
            if reads and r < 0.2: s = rng.choice(reads)
            elif reads and r < 0.3: s = rc(rng.choice(reads))
            elif reads and r < 0.4:
                t = rng.choice(reads); a = rng.randrange(0, len(t) // 3 + 1); s = t[a:a + max(8, len(t) // 2)]
                if rng.random() < 0.5: s = rc(s)
            else:
                l = L if rng.random() < 0.8 else rng.randrange(8, 60)
                a = rng.randrange(0, max(1, len(g) - l)); s = g[a:a + l]
                if rng.random() < 0.5: s = rc(s)
            if rng.random() < 0.15: s = mutate(rng, s, 0.03)
            reads.append(s)
        opts = {"e": e} if e else {}
        args = ["-e", str(e)] if e else []
        return reads, None, opts, args
    if kind == "fmmerge":
        g = genome(rng, rng.randrange(150, 1500))
        L = rng.randrange(40, 100); m = rng.randrange(12, max(13, L - 8))
        n = int(len(g) * rng.uniform(1.5, 8) / L) + 2
        reads = []
        for i in range(n):
            a = rng.randrange(0, len(g) - L + 1); s = g[a:a + L]
            if rng.random() < 0.5: s = rc(s)
            if rng.random() < 0.03: s = mutate(rng, s, 0.01)
            if rng.random() < 0.1 and reads: s = rng.choice(reads)
            reads.append(s)
        return reads, None, {"m": m}, ["-m", str(m)]
    # correct
    algo = rng.choice(["kmer", "kmer", "hybrid", "overlap"])
    g = genome(rng, rng.randrange(150, 800))
    L = rng.randrange(50, 120)
    cov = rng.uniform(3, 30); n = int(len(g) * cov / L) + 2
    err = rng.choice([0.003, 0.01, 0.02, 0.05])
    reads = []; quals = [] if rng.random() < 0.4 else None
    for i in range(n):
        l = L if rng.random() < 0.9 else rng.randrange(10, L)
        a = rng.randrange(0, len(g) - l + 1); s = g[a:a + l]
        if rng.random() < 0.5: s = rc(s)
        s = mutate(rng, s, err)
        if rng.random() < 0.05 and len(s) > 30:
            p = rng.randrange(5, len(s) - 5); s = s[:p] + s[p + 1:] if rng.random() < 0.5 else s[:p] + rng.choice("ACGT") + s[p:]
        reads.append(s)
        if quals is not None: quals.append("".join(chr(33 + rng.choice([2, 10, 19, 20, 30, 40])) for _ in s))
    k = rng.choice([15, 21, 31])
    opts = {"a": algo, "k": k}; args = ["-a", algo, "-k", str(k)]
    def opt(name, sw, val):
        opts[name] = val; args.extend([sw, str(val)])
    if rng.random() < 0.4: opt("x", "-x", rng.randrange(1, 6))
    if rng.random() < 0.3: opt("i", "-i", rng.randrange(1, 5))
    if rng.random() < 0.2: opt("O", "-O", rng.randrange(1, 4))
    if algo != "kmer":
        opt("m", "-m", rng.randrange(20, 46))
        if rng.random() < 0.5: opt("c", "-c", rng.randrange(2, 8))
        if rng.random() < 0.3: opt("r", "-r", rng.randrange(1, 4))
        if rng.random() < 0.3: opt("e", "-e", rng.choice([0.02, 0.08, 0.15]))
        if rng.random() < 0.3: opt("M", "-M", rng.randrange(1, 7))
        if rng.random() < 0.3: opt("X", "-X", rng.randrange(1, 5))
    if rng.random() < 0.3:
        opts["discard"] = 1; args.append("--discard")
    args.extend(["--metrics", "real.metrics"])
    return reads, quals, opts, args

def write_reads(path, reads, quals):
    with open(path, "w") as f:
        for i, s in enumerate(reads):
            f.write(f">r{i}\n{s}\n" if quals is None else f"@r{i}\n{s}\n+\n{quals[i]}\n")

def read(path):
    return open(path).read() if os.path.exists(path) else ""

def main():
    dll, work, kind, n = sys.argv[1], os.path.abspath(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    cases, batch = [], []
    for c in range(n):
        rng = random.Random(seed * 100000 + c)
        d = os.path.join(work, f"{kind}{c}"); os.makedirs(d, exist_ok=True)
        for f in os.listdir(d): os.remove(os.path.join(d, f))
        reads, quals, opts, args = make(rng, kind)
        write_reads(d + "/reads.fa", reads, quals)
        sub = {"rmdup": "rmdup", "rmdupr": "rmdup", "fmmerge": "fm-merge", "correct": "correct", "overlapr": "overlap"}[kind]
        idx = subprocess.run(["sga", "index", "-a", "sais", "reads.fa"], cwd=d, capture_output=True, text=True)
        assert idx.returncode == 0, idx.stderr
        out = [] if kind == "overlapr" else ["-o", "real.out"]
        p = subprocess.run(["sga", sub] + args + out + ["reads.fa"], cwd=d, capture_output=True, text=True, timeout=600)
        cases.append((d, p, reads, quals, opts, args))
        batch.append(d + " " + kind.rstrip("r") + " " + " ".join(f"{k}={v}" for k, v in opts.items()))
    open(work + f"/{kind}.batch", "w").write("\n".join(batch) + "\n")
    subprocess.run(["dotnet", dll, work + f"/{kind}.batch"], check=True)
    ok = fail = crashed = 0
    emit = os.environ.get("EMIT"); emitted = []
    for d, p, reads, quals, opts, args in cases:
        err = read(d + "/our.err")
        if p.returncode != 0:
            crashed += 1
            if not err: print("real failed, ours did not:", d, p.stderr[-200:])
            continue
        rmd = kind.startswith("rmdup")
        real_out = read(d + ("/real.fa" if rmd else "/real.out"))
        real_dups = read(d + "/real.dups.fa") if rmd else read(d + "/reads.discard.fa") if kind == "correct" else ""
        our = (read(d + "/our.out"), read(d + "/our.dups") if kind != "fmmerge" else "")
        if kind == "overlapr":  # VT and ED records of the ASQG (the HT line carries the file name)
            body = lambda t: [l for l in t.split("\n") if l[:2] in ("VT", "ED")]
            with gzip.open(d + "/reads.asqg.gz", "rt") as f: real_out = f.read()
            same = not err and body(our[0]) == body(real_out)
        else:
            same = not err and our == (real_out, real_dups)
        if same and kind == "correct": same = read(d + "/our.metrics") == read(d + "/real.metrics")
        if same:
            ok += 1
            if emit and len(emitted) < int(os.environ.get("EMIT_N", "30")):
                e = {"cmd": kind, "reads": reads, "opts": opts, "out": real_out, "dups": real_dups}
                if quals is not None: e["quals"] = quals
                if kind == "correct": e["metrics"] = read(d + "/real.metrics")
                emitted.append(e)
        else:
            fail += 1
            if fail <= 5: print("DIFF", d, args, err[:200])
    if emit:
        with open(emit, "a") as f:
            for e in emitted: f.write(json.dumps(e, separators=(",", ":")) + "\n")
    print(f"{kind}: equal {ok}, different {fail}, real program failed {crashed}, of {n}")

main()
