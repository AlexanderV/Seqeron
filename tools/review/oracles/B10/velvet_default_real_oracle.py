#!/usr/bin/env python3
"""R24a default-option corpus: real velveth/velvetg 1.2.10 (Debian 1.2.10+dfsg1-8) run with NO option beyond the ones that
describe the data: velvetg gets only -exp_cov (number or auto) and, for part of the paired rows, -ins_length / -ins_length_sd.
No -cov_cutoff, -coverage_mask, -min_contig_lgth, -scaffolding or any other switch. The port must reproduce contigs.fa (letter
case included, strand-canonical) calling its entry points with the same arguments only.

Usage: python3 velvet_default_real_oracle.py OUT.jsonl.gz"""
import gzip, json, os, random, subprocess, sys, tempfile

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def rc(s):
    return s.translate(COMP)[::-1]


def seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def genome(rng):
    repeat = seq(rng, rng.randrange(30, 140))
    parts = [seq(rng, rng.randrange(90, 320))]
    for _ in range(rng.randrange(1, 4)):
        parts += [repeat, seq(rng, rng.randrange(90, 320))]
    return "".join(parts)


def mutate(rng, s, rate):
    return "".join(rng.choice([c for c in "ACGT" if c != b]) if rng.random() < rate else b for b in s)


def sample(rng, g, length, n, rate):
    out = []
    for _ in range(n):
        p = rng.randrange(0, len(g) - length + 1)
        s = mutate(rng, g[p:p + length], rate)
        out.append(rc(s) if rng.random() < 0.5 else s)
    return out


def canon(s):
    r = rc(s)
    return r if r.upper() < s.upper() else s


def fasta(path):
    out, cur = [], None
    for line in open(path):
        if line.startswith(">"):
            if cur is not None:
                out.append("".join(cur))
            cur = []
        else:
            cur.append(line.strip())
    if cur is not None:
        out.append("".join(cur))
    return out


def run(k, files, options):
    with tempfile.TemporaryDirectory() as d:
        args = ["velveth", d + "/asm", str(k), "-fasta"]
        for i, (flag, reads) in enumerate(files):
            path = f"{d}/r{i}.fa"
            with open(path, "w") as f:
                f.write("".join(f">r{j}\n{r}\n" for j, r in enumerate(reads)))
            args += [flag, path]
        subprocess.run(args, check=True, capture_output=True)
        subprocess.run(["velvetg", d + "/asm"] + options, check=True, capture_output=True)
        return sorted(canon(c) for c in fasta(d + "/asm/contigs.fa"))


def case(i):
    rng = random.Random(240000 + i)
    kind = ("pairs", "long", "single", "polya")[i % 4] if i % 16 != 15 else "pairs"
    g = genome(rng)
    k = rng.choice([15, 17, 19, 21, 21, 25, 31, 22])
    length = rng.randrange(max(45, k + 14), 90)
    depth = rng.choice([6, 10, 18, 30, 45])
    rate = rng.choice([0.0, 0.003, 0.01, 0.02])
    exp = "auto" if rng.random() < 0.55 else str(round(max(3.0, depth * (length - k + 1) / length) * rng.uniform(0.7, 1.3), 1))
    row = {"name": f"{kind}-{i}", "kind": kind, "k": k, "exp": exp}
    opts = ["-exp_cov", exp]
    if kind == "pairs":
        ins = rng.randrange(max(150, 2 * length + 10), 360)
        reads = []
        for _ in range(max(10, int(len(g) * depth / (2 * length)))):
            frag = max(length + 5, int(rng.gauss(ins, ins * 0.05)))
            frag = min(frag, len(g))
            p = rng.randrange(0, len(g) - frag + 1)
            f = g[p:p + frag]
            if rng.random() < 0.5:
                f = rc(f)
            reads += [mutate(rng, f[:length], rate), mutate(rng, rc(f)[:length], rate)]
        if rng.random() < 0.7:
            row["ins"], row["sd"] = ins, max(1, ins // rng.choice([10, 20]))
            opts += ["-ins_length", str(ins)]
            if rng.random() < 0.6:
                opts += ["-ins_length_sd", str(row["sd"])]
            else:
                row["sd"] = None
        row["reads"] = reads
        files = [("-shortPaired", reads)]
    else:
        n = max(10, int(len(g) * depth / length))
        reads = sample(rng, g, length, n, rate)
        if kind == "polya":
            # reads that start with an A^k stretch: the packaged binary's unguarded cleanUpRedundancy read (F1190)
            a = "A" * rng.randrange(k, k + 12)
            g = a + g
            reads = sample(rng, g, length, n, rate) + [mutate(rng, g[:length], rate) for _ in range(rng.randrange(1, 8))]
        row["reads"] = reads
        files = [("-short", reads)]
        if kind in ("long", "polya"):
            ln = rng.randrange(150, min(520, len(g)))
            longs = sample(rng, g, ln, rng.randrange(2, 12), rng.choice([0.0, 0.005]))
            row["longs"] = longs
            files.append(("-long", longs))
    row["options"] = opts
    row["contigs"] = run(k, files, opts)
    return row


if __name__ == "__main__":
    with gzip.GzipFile(sys.argv[1], "wb", mtime=0) as out:
        for i in range(320):
            out.write((json.dumps(case(i), separators=(",", ":")) + "\n").encode())
