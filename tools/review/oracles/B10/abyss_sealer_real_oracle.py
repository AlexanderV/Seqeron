#!/usr/bin/env python3
"""Differential oracle for the port of ABySS 2.3.7 abyss-sealer (B10 P35): random scaffolds with gaps and random reads are
run through the installed /usr/lib/abyss/abyss-sealer (-j1) and every file it writes is recorded.

usage: abyss_sealer_real_oracle.py OUT.jsonl[.gz] [--cases N] [--seed S]
Needs the apt package abyss 2.3.7. All work happens in a temporary directory that is removed; outputs are a few kB per case.
"""
import argparse, base64, gzip, json, os, random, shutil, subprocess, sys, tempfile

LIB = "/usr/lib/abyss/"
IUPAC = "RYSWKMBDHV"


def rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTacgtN", "TGCAtgcaN"))


def genome(rng, n):
    """Random sequence with repeats, near-copies (several paths), tandem repeats and low-complexity runs (cycles)."""
    g = rand(rng, n)
    for _ in range(rng.randint(0, 4)):
        kind = rng.choice(["repeat", "variant", "tandem", "homopolymer", "variant"])
        length = rng.randint(40, 200)
        a, b = rng.randrange(0, n - length), rng.randrange(0, n - length)
        piece = g[a:a + length]
        if kind == "variant":
            p = list(piece)
            for _ in range(rng.randint(1, 3)):
                i = rng.randrange(length // 4, 3 * length // 4)
                op = rng.choice("sdi")
                if op == "s":
                    p[i] = rng.choice("ACGT")
                elif op == "d":
                    p[i] = ""
                else:
                    p[i] += rand(rng, rng.randint(1, 5))
            piece = "".join(p)
        elif kind == "tandem":
            piece = rand(rng, rng.randint(2, 60)) * rng.randint(2, 6)
        elif kind == "homopolymer":
            piece = rng.choice("ACGT") * rng.randint(20, 80)
        g = (g[:b] + piece + g[b + len(piece):])[:n]
    return g


def make_reads(rng, sources, fastq):
    length = rng.choice([50, 75, 100, 100, 150])
    coverage = rng.choice([3, 6, 12, 20])
    error = rng.choice([0, 0, 0.002, 0.01])
    reads = []
    for g in sources:
        step = max(1, length // coverage)
        for i in range(0, len(g) - length + 1, step):
            s = list(g[i:i + length])
            for j in range(length):
                if rng.random() < error:
                    s[j] = rng.choice("ACGTN")
            s = "".join(s)
            if rng.random() < 0.5:
                s = revcomp(s)
            if rng.random() < 0.02:
                cut = rng.randint(1, 20)
                s = s[:cut].lower() + s[cut:] if rng.random() < 0.5 else s[:-cut] + s[-cut:].lower()
            q = None
            if fastq:
                q = "".join(chr(33 + (rng.randint(0, 5) if rng.random() < 0.04 else rng.randint(20, 40))) for _ in range(length))
            reads.append([s, q, fastq and rng.random() < 0.01])
    return reads


def make_scaffolds(rng, sources):
    records = []
    for index, g in enumerate(sources):
        pos, parts = 0, []
        if rng.random() < 0.05:
            parts.append("N" * rng.randint(1, 20))
        while pos < len(g):
            contig = rng.choice([rng.randint(100, 400), rng.randint(100, 400), rng.randint(5, 100), rng.randint(200, 600)])
            parts.append(g[pos:pos + contig])
            pos += contig
            if pos >= len(g):
                break
            gap = rng.choice([rng.randint(1, 30), rng.randint(20, 150), rng.randint(100, 400)])
            shown = max(1, gap + rng.choice([0, 0, rng.randint(-gap, 40)]))
            parts.append(("n" if rng.random() < 0.05 else "N") * shown)
            pos += gap
        if rng.random() < 0.05:
            parts.append("N" * rng.randint(1, 20))
        s = "".join(parts)
        if rng.random() < 0.06:
            i = rng.randrange(len(s))
            s = s[:i] + rng.choice(IUPAC) + s[i + 1:]
        if rng.random() < 0.04:
            s = s[:30].lower() + s[30:]
        if rng.random() < 0.04:
            i = rng.randrange(len(s))
            s = s[:i] + s[i:i + 60].lower() + s[i + 60:]
        comment = rng.choice(["", "%d 10 1" % len(s), "some comment  here", "1:N:0:1"])
        records.append(">%s%s\n%s\n" % (rng.choice(["s%d", "%d", "scaf_%d"]) % index, " " + comment if comment else "", s))
    return "".join(records)


def options(rng):
    o = {}
    n = rng.choice([1, 1, 1, 2, 3, 7])
    base = [90, 80, 70, 60, 50, 40, 30]
    o["k"] = base if n == 7 else rng.sample([15, 21, 25, 31, 33, 40, 48, 55, 64, 80, 96], n)
    o["b"] = rng.choice(["1M", "500k", "100k", "20k", "5k", "2k", "3000"])
    def maybe(p, name, value):
        if rng.random() < p:
            o[name] = value
    maybe(.12, "L", rng.choice([50, 70, 150, 300]))
    maybe(.12, "G", rng.choice([0, 50, 100, 300, 2000]))
    maybe(.05, "F", rng.choice([150, 500, 1000]))
    maybe(.35, "P", rng.choice([0, 1, 3, 5, 10, 13, 20, 50, 97, 100, 150, 1000]))
    maybe(.12, "M", rng.choice([0, 1, 3, 10, "nolimit"]))
    maybe(.08, "m", rng.choice([0, 2, "nolimit"]))
    maybe(.18, "C", rng.choice([0, 1, 10, 100, 500, 2000, "nolimit"]))
    maybe(.05, "B", rng.choice([1, 2, 5]))
    maybe(.12, "s", rng.choice(["0", "2k", "20k", "60k", "150k"]))
    maybe(.15, "e", True)
    maybe(.08, "mask", True)
    maybe(.05, "lower", True)
    maybe(.05, "no-trim-masked", True)
    maybe(.06, "no-chastity", True)
    maybe(.25, "q", rng.choice([3, 10, 25]))
    maybe(.04, "f", rng.choice([100, 300]))
    maybe(.12, "i", True)
    return o


def bubbly(rng, o):
    """Many small variants between copies and a high path limit: consensus over many paths, whose order follows the hash set."""
    o["k"] = [rng.choice([15, 21, 25, 31])] + ([15] if rng.random() < 0.2 else [])
    o["P"] = rng.choice([3, 5, 10, 13, 16, 20, 50, 97, 100, 150, 1000, 5000, 100000])
    o["b"] = rng.choice(["1M", "100k", "5k"])
    for key in ("C", "B", "s"):
        o.pop(key, None)


def run(rng, work, profile, longest):
    o = options(rng)
    if profile == "bubbly":
        bubbly(rng, o)
    sources = [genome(rng, rng.randint(600, longest)) for _ in range(rng.choice([1, 1, 2, 3]))]
    variants = []
    if profile == "bubbly":
        for g in sources:
            sites = [rng.randrange(len(g)) for _ in range(rng.randint(4, 30))]
            for _ in range(rng.randint(1, 3)):
                p = list(g)
                for i in sites:
                    if rng.random() < 0.5:
                        p[i] = rng.choice("ACGT") if rng.random() < 0.7 else rng.choice(["", p[i] + rand(rng, 3)])
                variants.append("".join(p))
    elif rng.random() < 0.25:  # heterozygous copies: bubbles in the graph
        for g in sources:
            p = list(g)
            for _ in range(rng.randint(1, 8)):
                i = rng.randrange(len(p))
                p[i] = rng.choice("ACGT") if rng.random() < 0.6 else rng.choice(["", p[i] + rand(rng, 2)])
            variants.append("".join(p))
    fastq = "q" in o or rng.random() < 0.2
    reads = make_reads(rng, sources + variants, fastq)
    scaffolds = make_scaffolds(rng, sources)
    open(os.path.join(work, "s.fa"), "w").write(scaffolds)
    name = "r.fq" if fastq else "r.fa"
    with open(os.path.join(work, name), "w") as f:
        for i, (s, q, unchaste) in enumerate(reads):
            comment = " 1:Y:0:A" if unchaste else ""
            f.write("@r%d%s\n%s\n+\n%s\n" % (i, comment, s, q) if q is not None else ">r%d%s\n%s\n" % (i, comment, s))
    cmd = [LIB + "abyss-sealer", "-j1", "--print-flanks", "-o", "x", "-S", "s.fa", "-g", "gaps.fa", "-t", "trace.tsv"]
    cmd += ["-k%d" % k for k in o["k"]]
    row = {"kind": "sealer", "scaffolds": scaffolds, "reads": reads, "o": o}
    prebuilt = "i" in o
    if prebuilt:
        blooms = []
        for k in o["k"]:
            subprocess.run([LIB + "abyss-bloom", "build", "-k%d" % k, "-b", o["b"], "-l2", "k%d.bloom" % k, name],
                           cwd=work, check=True, capture_output=True)
            blooms.append(open(os.path.join(work, "k%d.bloom" % k), "rb").read())
            cmd += ["-i", "k%d.bloom" % k]
        row["bloom0"] = base64.b64encode(blooms[0]).decode() if len(blooms[0]) < 3000 else None
        import hashlib
        row["bloomsha"] = [hashlib.sha256(b).hexdigest() for b in blooms]
    else:
        cmd += ["-b", o["b"]]
    for key in ("L", "G", "F", "P", "M", "m", "C", "B", "s", "q", "f"):
        if key in o:
            cmd += ["-" + key, str(o[key])]
    for key in ("e",):
        if key in o:
            cmd.append("-e")
    for key in ("mask", "lower", "no-trim-masked", "no-chastity"):
        if key in o:
            cmd.append("--" + key)
    if not prebuilt:
        cmd.append(name)
    p = subprocess.run(cmd, cwd=work, capture_output=True, text=True, timeout=300)
    row["rc"] = p.returncode
    if p.returncode != 0:
        row["stderr"] = p.stderr[-300:]
    else:
        row["files"] = {f: open(os.path.join(work, f)).read() for f in
                        ("x_scaffold.fa", "x_merged.fa", "x_log.txt", "x_flanks_1.fa", "x_flanks_2.fa", "gaps.fa", "trace.tsv")}
    return row


def bloom(rng, work):
    """abyss-bloom build -t konnector: the file itself."""
    import hashlib
    k, levels, seed = rng.randint(1, 192), rng.choice([1, 1, 2, 3, 4]), rng.choice([0, 7, 12345])
    size = rng.choice(["4000", "5k", "64k", "100001"])
    reads = [r for r in make_reads(rng, [genome(rng, 600)], False)][:80]
    reads.append(["A" * 250, None, False])
    with open(os.path.join(work, "r.fa"), "w") as f:
        for i, (s, _, _) in enumerate(reads):
            f.write(">r%d\n%s\n" % (i, s))
    subprocess.run([LIB + "abyss-bloom", "build", "-k%d" % k, "-b", size, "-l%d" % levels, "-h%d" % seed, "f.bloom", "r.fa"],
                   cwd=work, check=True, capture_output=True)
    data = open(os.path.join(work, "f.bloom"), "rb").read()
    return {"kind": "bloom", "k": k, "levels": levels, "seed": seed, "b": size, "reads": reads,
            "sha": hashlib.sha256(data).hexdigest(), "header": data[:80].decode("latin1").rsplit("\n", 1)[0]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--cases", type=int, default=75, help="mixed-profile cases")
    ap.add_argument("--bubbly", type=int, default=35, help="cases with many variant copies and a high -P")
    ap.add_argument("--blooms", type=int, default=24, help="abyss-bloom build files")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--max-length", type=int, default=1100, help="longest random genome")
    a = ap.parse_args()
    opener = gzip.open if a.out.endswith(".gz") else open
    with opener(a.out, "wt") as out:
        for c in range(a.cases + a.bubbly):
            profile = "mixed" if c < a.cases else "bubbly"
            work = tempfile.mkdtemp(prefix="sealer")
            try:
                row = run(random.Random(a.seed * 100003 + c), work, profile, a.max_length)
                row["case"] = c
                out.write(json.dumps(row, separators=(",", ":")) + "\n")
            finally:
                shutil.rmtree(work)
        for c in range(a.blooms):
            work = tempfile.mkdtemp(prefix="sealer")
            try:
                out.write(json.dumps(bloom(random.Random(a.seed * 31 + c), work), separators=(",", ":")) + "\n")
            finally:
                shutil.rmtree(work)


if __name__ == "__main__":
    main()
