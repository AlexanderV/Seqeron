#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt): which runs abort with "Invalid kmer coverage histogram" (kmer_coverage_model.cpp: cov_.size() > 10), and the
contigs of the runs that finish. Output: one JSON line per run (fixture spades_coverage_abort_real.jsonl of the F3900 tests).
usage: python3 -I spades_coverage_abort_real.py <workdir> <out.jsonl>"""
import json, os, random, shutil, subprocess, sys

work, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
os.makedirs(work, exist_ok=True)

def genome(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))

def sample(rng, g, n, rl):
    return [g[p:p + rl] for p in (rng.randrange(len(g) - rl + 1) for _ in range(n))]

datasets = []
rng = random.Random(3900)
read = genome(rng, 100)
for copies in (1, 3, 9, 10, 11, 12, 20):          # one read repeated: maximal (k+1)-mer coverage = copies
    datasets.append((f"copies{copies}", [read] * copies, ["21"]))
rng = random.Random(5)
g = genome(rng, 200)
datasets.append(("audit200", sample(rng, g, 3, 100), ["21"]))
for i, (glen, n, rl, ks) in enumerate([
        (300, 20, 60, "21"), (300, 30, 60, "21"), (300, 45, 60, "21"), (300, 60, 60, "21"), (300, 100, 60, "21"),
        (400, 60, 70, "21,33"), (400, 75, 70, "21,33"), (400, 90, 70, "21,33"), (400, 160, 70, "21,33"),
        (400, 200, 50, "21,55"), (400, 200, 50, "55"), (100, 30, 21, "21"), (500, 40, 100, "21,33,55"), (500, 250, 100, "21,33,55")]):
    rng = random.Random(3901 + i)
    g = genome(rng, glen)
    datasets.append((f"sim{i}", sample(rng, g, n, rl), ks.split(",")))

for i, (glen, n, rl) in enumerate([(300, 60, 45), (300, 70, 45), (300, 90, 45), (250, 80, 45)]):   # enough depth at k = 21, not at k = 41
    rng = random.Random(3950 + i)
    g = genome(rng, glen)
    datasets.append((f"laterk{i}", sample(rng, g, n, rl), ["21", "41"]))

variants = [("default", []), ("careful", ["--careful"]), ("isolate", ["--isolate"]), ("plasmid", ["--plasmid"]), ("sc", ["--sc"]),
            ("cut2", ["--cov-cutoff", "2"]), ("cutauto", ["--cov-cutoff", "auto"]), ("norr", ["--disable-rr"])]

with open(out, "w") as sink:
    for name, reads, ks in datasets:
        fa = os.path.join(work, name + ".fa")
        with open(fa, "w") as f:
            f.write("".join(f">r{i}\n{r}\n" for i, r in enumerate(reads)))
        for variant, args in variants:
            if variant not in ("default", "cut2") and name not in ("copies10", "copies11", "audit200", "sim3", "sim6"):
                continue
            d = os.path.join(work, f"o_{name}_{variant}")
            shutil.rmtree(d, ignore_errors=True)
            p = subprocess.run(["spades.py", "--only-assembler", "-t", "1", "-k", ",".join(ks), *args, "-s", fa, "-o", d],
                               capture_output=True, text=True)
            log = p.stdout + p.stderr
            abort = "Invalid kmer coverage histogram" in log
            assert p.returncode == 0 or abort, (name, variant, log[-2000:])
            contigs = []
            path = os.path.join(d, "before_rr.fasta" if variant == "norr" else "contigs.fasta")
            if not abort and os.path.exists(path):
                for line in open(path):
                    if line.startswith(">"):
                        contigs.append("")
                    else:
                        contigs[-1] += line.strip()
            sink.write(json.dumps({"name": name, "variant": variant, "k": [int(k) for k in ks], "reads": reads,
                                   "abort": abort, "exit": p.returncode, "contigs": contigs}) + "\n")
            print(name, variant, p.returncode, abort, len(contigs))
