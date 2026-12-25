#!/usr/bin/env python3
"""Reference for MetagenomicsAnalyzer.BwaMapReadsToSam: bwa (apt 0.7.17-7, "0.7.17-r1188") run with the command lines of
RGI 6.0.8 app/BWT.py (arpcard/rgi c3b6446): `bwa index`, then `bwa mem -t T ref r1 r2` (paired) or `bwa mem -M -t T ref r1`.

Stress inputs: gene families with repeats and inverted copies, ambiguity codes, chimeric and long reads (supplementary and
secondary records), indels, N reads, FASTA reads, names with comments and /1 /2 suffixes, unequal and empty read files, and
batches larger than 10,000,000 bases (-t 1 and -t 3).
  python3 -I rgi_bwa_sam_oracle.py <new work dir> <cases> [seed] [big cases]
  dotnet run -c Release rgi_bwa_sam_driver.cs -- <work dir>/cases.txt
  python3 -I rgi_bwa_sam_oracle.py --compare <work dir>
"""
import collections
import os
import random
import subprocess
import sys


def compare(work):
    bad = cases = records = 0
    flags = collections.Counter()
    for case in open(os.path.join(work, "cases.txt")).read().split():
        a, b = [[line for line in open(os.path.join(case, n), "rb").read().split(b"\n") if not line.startswith(b"@PG")]
                for n in ("expected.sam", "actual.sam")]
        cases += 1
        for line in a:
            if line and not line.startswith(b"@"):
                records += 1
                flag = int(line.split(b"\t")[1])
                for bit, name in ((1, "paired"), (2, "proper"), (4, "unmapped"), (0x100, "secondary"), (0x800, "supplementary")):
                    flags[name] += bool(flag & bit)
                flags["XA"] += b"\tXA:Z:" in line
                flags["SA"] += b"\tSA:Z:" in line
        if a != b:
            bad += 1
            i = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
            print("DIFFER", case, len(a), len(b), "\n  ", a[i:i + 1], "\n  ", b[i:i + 1])
    print(f"{cases} cases, {records} SAM records {dict(flags)}, {bad} differ")


if sys.argv[1] == "--compare":
    compare(os.path.abspath(sys.argv[2]))
    sys.exit()

work, count = os.path.abspath(sys.argv[1]), int(sys.argv[2])
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
big = int(sys.argv[4]) if len(sys.argv) > 4 else 0
os.makedirs(work)


def dna(r, n, alphabet="ACGT"):
    return "".join(r.choice(alphabet) for _ in range(n))


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


def mutate(r, s, rate, indel):
    out = []
    for c in s:
        x = r.random()
        if x < rate:
            out.append(r.choice("ACGT"))
        elif x < rate + indel:
            if r.random() < 0.5:
                out.append(c + dna(r, r.choice([1, 1, 2, 5, 12, 30])))
        else:
            out.append(c)
    return "".join(out)


def references(r, large):
    refs = []
    motif = dna(r, r.randint(20, 200))
    for g in range(r.randint(20, 60) if large else r.randint(1, 8)):
        kind = r.random()
        if refs and kind < 0.3:
            s = mutate(r, r.choice(refs)[1], r.choice([0, 0.002, 0.02, 0.08]), r.choice([0, 0.002]))
        elif kind < 0.4:
            s = motif * r.randint(1, 12) + dna(r, r.randint(0, 100))
        elif kind < 0.5:
            s = dna(r, r.randint(100, 500))
            s = s + rc(s)[:r.randint(50, len(s))]
        elif kind < 0.55:
            s = dna(r, r.choice([1, 2]) * r.randint(1, 8)) * r.randint(5, 80)
        else:
            s = dna(r, r.randint(30, 2500))
        if r.random() < 0.2:
            s = list(s)
            for _ in range(r.randint(1, 20)):
                s[r.randrange(len(s))] = r.choice("NRYKMacgtn")
            s = "".join(s)
        name = r.choice([f"gb|AB{g}|+|0-{len(s)}|ARO:{3000000 + g}|g{g}", f"g{g} a comment [E. coli]", f"g{g}\tx"])
        refs.append((name, s or "ACGT"))
    return refs


def read_pair(r, refs, i, length):
    g = r.choice(refs)[1]
    g = (dna(r, 80) + g + dna(r, 80)) if r.random() < 0.3 else g
    if len(g) < 3 * length:
        g += dna(r, 3 * length - len(g))
    insert = r.randint(length, min(len(g), 3 * length))
    start = r.randrange(0, len(g) - insert + 1)
    fragment = g[start:start + insert]
    la, lb = [max(1, length - r.choice([0, 0, 0, r.randint(0, length - 1)])) for _ in "ab"]
    rate, indel = r.choice([0, 0.005, 0.02, 0.06, 0.15]), r.choice([0, 0, 0.003, 0.02])
    a, b = mutate(r, fragment[:la], rate, indel), rc(mutate(r, fragment[-lb:], rate, indel))
    x = r.random()
    if x < 0.05:
        b = dna(r, lb)
    elif x < 0.07:
        a, b = dna(r, la), dna(r, lb)
    elif x < 0.17:
        other = r.choice(refs)[1]
        cut = r.randrange(0, len(a) + 1)
        a = a[:cut] + (rc(other) if r.random() < 0.5 else other)[:la]
    elif x < 0.19:
        a = dna(r, r.randint(1, 40), "ACGTN")
    elif x < 0.22:
        a, b = a + dna(r, r.randint(1, 60)), dna(r, r.randint(1, 60)) + b
    if r.random() < 0.05:
        a = "".join("N" if r.random() < 0.05 else c for c in a)
    if r.random() < 0.02:
        a = a.lower()
    if r.random() < 0.5:
        a, b = b, a
    return a or "A", b or "A"


done = []
for n in range(count + big):
    r = random.Random(seed * 100000 + n)
    large = n >= count
    paired = large or r.random() < 0.7
    threads = [1, 3][(n - count) % 2] if large else r.choice([1, 1, 2, 4])
    case = os.path.join(work, f"c{n}")
    os.makedirs(case)
    refs = references(r, large)
    length = 150 if large else r.choice([20, 36, 50, 75, 100, 150, 250, 600])
    pairs = 40000 if large else r.choice([1, 2, 5, 30, 200, 600])
    names = [r.choice([f"read{i}", f"r{i} 1:N:0:ACGT", f"r{i}/1", f"{i}:x\tc"]) for i in range(pairs)]
    records = [read_pair(r, refs, i, length) for i in range(pairs)]
    fasta_reads = r.random() < 0.15
    open(os.path.join(case, "reference.fasta"), "w").write("".join(f">{a}\n{b}\n" for a, b in refs))
    files = []
    for end in (0, 1) if paired else (0,):
        take = pairs - (r.randint(0, min(3, pairs - 1)) if paired and r.random() < 0.15 else 0)
        path = os.path.join(case, f"r{end + 1}.fq")
        with open(path, "w") as f:
            for name, rec in zip(names[:take], records[:take]):
                head = name if end == 0 else name.replace("/1", "/2")
                s = rec[end]
                if fasta_reads:
                    f.write(f">{head}\n{s}\n")
                else:
                    f.write(f"@{head}\n{s}\n+\n{''.join(chr(33 + r.randint(2, 40)) for _ in s)}\n")
        files.append(path)
    open(os.path.join(case, "options.txt"), "w").write(f"threads={threads}\n")
    prefix = os.path.join(case, "idx")
    subprocess.run(["bwa", "index", "-p", prefix, os.path.join(case, "reference.fasta")], check=True, capture_output=True)
    cmd = ["bwa", "mem"] + ([] if paired else ["-M"]) + ["-t", str(threads), prefix] + files
    out = subprocess.run(cmd, check=True, capture_output=True)
    open(os.path.join(case, "expected.sam"), "wb").write(out.stdout)
    done.append(case)
    open(os.path.join(work, "cases.txt"), "w").write("\n".join(done) + "\n")
print(len(done), "cases")
