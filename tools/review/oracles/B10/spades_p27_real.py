"""B10 P27 (F5600-F5601): apt spades 3.15.5 (-t 1, --only-assembler) on (near-)degenerate k-mer coverage histograms.

generate OUTDIR FIRST LAST   one directory per seed (case.json, reads.txt, ref/) and the list file OUTDIR/list
freeze OUT.jsonl.gz DIR...   runs spades.py on the case directories and writes the frozen rows (spades_f5600_real.jsonl.gz)
Reads are error-free copies of short random genomes at (nearly) exact multiplicities, so the fitted mean coverage lands on or next to
an integer (init_clean.activation_cov = 10, error-threshold steps) and the likelihood has flat directions (NLopt stop rule).
"""
import gzip, json, os, random, re, shutil, subprocess, sys, tempfile


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def dna(r, n):
    return "".join(r.choice("ACGT") for _ in range(n))


def reads_of(seed):
    r = random.Random(seed)
    k = r.choice([21, 33, 55])
    depth = r.choice([5, 6, 8, 10, 10, 10, 11, 12, 20])
    g = dna(r, r.randint(k + 60, 400))
    reads = [g] * depth
    for _ in range(r.randint(1, 6)):                          # side pieces: tips, bulges, isolated edges at other multiplicities
        kind = r.randrange(3)
        n = r.randint(k + 2, k + 60)
        if kind == 0:                                          # tip: genome prefix with a foreign tail
            p = r.randrange(0, len(g) - n)
            piece = g[p:p + k + 1] + dna(r, n - k)
        elif kind == 1:                                        # one substitution (bulge)
            p = r.randrange(0, max(1, len(g) - 2 * k - 2))
            piece = list(g[p:p + 2 * k + 2])
            if len(piece) > k:
                piece[k] = "ACGT"[("ACGT".index(piece[k]) + 1) % 4]
            piece = "".join(piece)
        else:
            piece = dna(r, n)
        reads += [piece] * r.randint(1, depth + 3)
    if r.random() < 0.5:
        reads = [x if r.random() < 0.5 else rc(x) for x in reads]
    r.shuffle(reads)
    return k, reads


def run(outdir, seed):
    k, reads = reads_of(seed)
    d = f"{outdir}/{seed}"
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    json.dump(dict(k=[k], paired=False, mode="Default", t=0), open(d + "/case.json", "w"))
    open(d + "/reads.txt", "w").write("\n".join(reads) + "\n")
    with open(d + "/s.fq", "w") as f:
        for i, s in enumerate(reads):
            f.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")
    p = subprocess.run(["spades.py", "--only-assembler", "-t", "1", "-k", str(k), "-s", d + "/s.fq", "-o", d + "/ref"], capture_output=True)
    return d if p.returncode == 0 and os.path.exists(d + "/ref/before_rr.fasta") else None


NAMES = ["before_rr.fasta", "contigs.fasta", "scaffolds.fasta", "assembly_graph_with_scaffolds.gfa", "contigs.paths", "scaffolds.paths"]


def freeze(casedirs, path):
    """Runs the apt binary on case directories (case.json + reads.txt: 2*npairs mates, then merged, then single reads) and freezes inputs and outputs."""
    rows = []
    for d in casedirs:
        c = json.load(open(d + "/case.json"))
        reads = open(d + "/reads.txt").read().split()
        n, m, s = c["npairs"], c["nmerged"], c["nsingle"]
        with tempfile.TemporaryDirectory() as t:
            def fq(name, rs):
                p = f"{t}/{name}.fq"
                open(p, "w").write("".join(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n" for i, r in enumerate(rs)))
                return p
            args = ["-1", fq("1", [reads[2 * i] for i in range(n)]), "-2", fq("2", [reads[2 * i + 1] for i in range(n)])]
            if m:
                args += ["--merged", fq("m", reads[2 * n:2 * n + m])]
            if s:
                args += ["-s", fq("s", reads[2 * n + m:2 * n + m + s])]
            mode = ["--isolate"] if c["mode"] == "Isolate" else []
            careful = ["--careful"] if c.get("careful") else []
            subprocess.run(["spades.py", "--only-assembler", "-t", "1", "-k", ",".join(map(str, c["k"])), *mode, *careful, *args, "-o", t + "/o"],
                           capture_output=True, check=True)
            log = open(t + "/o/spades.log").read()
            rows.append(dict(name=os.path.basename(d), k=c["k"], mode=c["mode"], npairs=n, nmerged=m, nsingle=s, reads=reads,
                             log_mean=re.findall(r"Fitted mean coverage: (\S+?)\. ", log),
                             log_ec=[int(x) for x in re.findall(r"EC coverage threshold value was calculated as (\d+)", log)],
                             files={x: open(f"{t}/o/{x}").read() for x in NAMES}))
            print(d, rows[-1]["log_mean"], rows[-1]["log_ec"])
    with gzip.GzipFile(path, "wb", mtime=0) as f:
        f.write("".join(json.dumps(r) + "\n" for r in rows).encode())


if __name__ == "__main__":
    if sys.argv[1] == "freeze":
        freeze(sys.argv[3:], sys.argv[2])
        sys.exit(0)
    out, first, last = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    os.makedirs(out, exist_ok=True)
    ok = [d for d in (run(out, s) for s in range(first, last)) if d]
    open(out + "/list", "w").write("\n".join(ok) + "\n")
    print(len(ok), "cases")
