#!/usr/bin/env python3
"""Differential oracle: Seqeron SequenceAssembler.SgaGapFill vs `sga gapfill` of the installed `sga` 0.10.15.

Usage: sga_gapfill_real_oracle.py HARNESS_DLL WORKDIR N [SEED] [--emit FILE] [--stress]
HARNESS_DLL is a console program that reads a batch file (lines "dir s e"), runs SgaGapFill on dir/reads.fa (index reads) and
dir/scaf.fa with StartKmer=s, EndKmer=e and writes dir/our.out and dir/our.stats ("attempted filled noanchor nopath searchaborted
walkfail badsize", or "ABORT" where sga dies with std::out_of_range). Per case `sga index --no-reverse` and `sga gapfill` are run;
the output file, the seven printed counters and the abort are compared exactly. --emit writes the real program's results as
JSON lines (test corpus).
"""
import json, os, random, re, subprocess, sys

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng, s, rate):
    return "".join(rng.choice([c for c in "ACGT" if c != x]) if rng.random() < rate else x for x in s)


def make_genome(rng):
    length = rng.choice([rng.randrange(200, 500), rng.randrange(500, 1500)])
    g = rand_seq(rng, length)
    for _ in range(rng.choice([0, 0, 1, 1, 2, 3])):          # interspersed repeats (branching / ambiguous walks)
        size = rng.randrange(15, min(150, length // 3))
        a, b = rng.randrange(0, length - size), rng.randrange(0, length - size)
        piece = g[a:a + size]
        if rng.random() < 0.3:
            piece = rc(piece)
        g = g[:b] + piece + g[b + size:]
    if rng.random() < 0.15:                                   # tandem repeat (cycles: search aborted)
        unit = rand_seq(rng, rng.choice([1, 2, 3, 5, 7, 20]))
        a = rng.randrange(0, length // 2)
        g = g[:a] + unit * rng.randrange(3, 120 // len(unit) + 4) + g[a:]
    return g


def make_reads(rng, g):
    haplotypes = [g]
    if rng.random() < 0.3:                                    # second haplotype: SNPs and indels (several walks)
        h = list(g)
        for _ in range(rng.randrange(1, 6)):
            p = rng.randrange(len(h))
            r = rng.random()
            if r < 0.6:
                h[p] = rng.choice("ACGT")
            elif r < 0.8:
                h[p] = h[p] + rand_seq(rng, rng.choice([1, 3, 30, 130]))
            else:
                for q in range(p, min(len(h), p + rng.choice([1, 3, 30, 130]))):
                    h[q] = ""
        haplotypes.append("".join(h))
    length = rng.choice([50, 70, 100, 100, 120, 150])
    error = rng.choice([0, 0, 0, 0.002, 0.01])
    coverage = rng.choice([4, 8, 15, 30, 50])
    reads = []
    for h in haplotypes:
        n = max(1, len(h) * coverage // length // len(haplotypes))
        for _ in range(n):
            a = rng.randrange(-length // 2, len(h) - length // 2)
            s = h[max(0, a):a + length]
            if not s:
                continue
            s = mutate(rng, s, error)
            if rng.random() < 0.5:
                s = rc(s)
            reads.append(s)
        if rng.random() < 0.6:                                # evenly tiled reads so that some gaps close for sure
            step = rng.choice([3, 7, 15])
            reads += [h[a:a + length] for a in range(0, max(1, len(h) - length), step)]
    return reads or [g]


def make_stress(rng):
    """Branch limits (many variants seen 3 times or more), more than 2000 extensions (very long gaps) and several walks."""
    kind = rng.randrange(3)
    if kind == 0:                                             # many haplotypes / errors: > 20 open or > 50 total branches
        g = rand_seq(rng, rng.randrange(400, 800))
        reads = []
        for _ in range(rng.randrange(150, 500)):
            a = rng.randrange(0, len(g) - 80)
            reads += [mutate(rng, g[a:a + 80], rng.choice([0.005, 0.02, 0.04]))] * rng.choice([1, 3, 3, 4])
        a = rng.randrange(100, 200)
        b = a + rng.randrange(10, 200)
        scaffold = g[:a] + "N" * (b - a) + g[b:]
    elif kind == 1:                                           # long gap: the 2000-extension limit
        g = rand_seq(rng, rng.randrange(2500, 3200))
        reads = [g[a:a + 100] for a in range(0, len(g) - 99, 5)]
        a = rng.randrange(120, 200)
        b = a + rng.randrange(1850, 2150)
        scaffold = g[:a] + "N" * (b - a + rng.randrange(-90, 90)) + g[b:]
    else:                                                     # alleles of different length: several walks, closest wins
        left, right = rand_seq(rng, 200), rand_seq(rng, 200)
        alleles = [rand_seq(rng, rng.randrange(20, 260)) for _ in range(rng.randrange(2, 5))]
        if rng.random() < 0.3:
            alleles.append(mutate(rng, alleles[0], 0.03))     # equal length: the first walk found wins
        reads = []
        for m in alleles:
            h = left + m + right
            reads += [h[a:a + 100] for a in range(0, len(h) - 99, 4)]
        size = max(1, rng.choice([len(m) for m in alleles]) + rng.randrange(-60, 61))
        scaffold = left + "N" * size + right
    reads = [rc(r) if rng.random() < 0.5 else r for r in reads]
    return reads, scaffold


def make_scaffold(rng, g):
    s = g
    if rng.random() < 0.3:
        s = rc(s)
    length = len(s)
    ngaps = rng.choice([1, 1, 1, 2, 2, 3, 5])
    out, pos = [], 0
    if rng.random() < 0.04:
        out.append("N" * rng.randrange(1, 40))
    for _ in range(ngaps):
        flank = rng.choice([rng.randrange(1, 60), rng.randrange(60, 250), rng.randrange(60, 400)])
        removed = rng.choice([0, 1, rng.randrange(1, 40), rng.randrange(40, 200), rng.randrange(1, 100)])
        if pos + flank + removed >= length:
            break
        out.append(s[pos:pos + flank])
        written = removed
        r = rng.random()
        if r < 0.25:
            written = max(1, removed + rng.randrange(-30, 31))
        elif r < 0.33:
            written = max(1, removed + rng.choice([-1, 1]) * rng.randrange(95, 140))
        out.append("N" * max(1, written))
        pos += flank + removed
    tail = s[pos:]
    if rng.random() < 0.15:
        tail = tail[:rng.randrange(0, 100)]
    out.append(tail)
    if rng.random() < 0.04:
        out.append("N" * rng.randrange(1, 40))
    s = "".join(out)
    if rng.random() < 0.25:
        s = mutate_keep_n(rng, s, rng.choice([0.003, 0.02]))
    r = rng.random()
    if r < 0.08:
        s = s.lower().replace("n", "N")
    elif r < 0.14:
        s = "".join(c.lower() if rng.random() < 0.1 else c for c in s)
    if rng.random() < 0.06:                                   # other symbols: kept, never part of an anchor
        chars = list(s)
        for _ in range(rng.randrange(1, 4)):
            chars[rng.randrange(len(chars))] = rng.choice("nRY-X.")
        s = "".join(chars)
    return s or "N"


def mutate_keep_n(rng, s, rate):
    return "".join(rng.choice("ACGT") if c != "N" and rng.random() < rate else c for c in s)


def make_file(rng, scaffolds):
    fastq = rng.random() < 0.08
    text = []
    for i, s in enumerate(scaffolds):
        head = f"scaffold-{i}" + rng.choice(["", "", " 123 x", "\tdesc"])
        if fastq:
            text.append(f"@{head}\n{s}\n+\n{'I' * len(s)}\n")
        elif rng.random() < 0.1:
            w = rng.randrange(10, 80)
            text.append(f">{head}\n" + "".join(s[j:j + w] + "\n" for j in range(0, len(s), w)))
        else:
            text.append(f">{head}\n{s}\n")
    text = "".join(text)
    r = rng.random()
    if r < 0.02:
        text = text[:-1]                                      # no final newline: last line dropped
    elif r < 0.03:
        text = ">empty\n\n" + text                            # empty record ends the input
    elif r < 0.05:
        text = "junk line\n\n" + text
    return text


def kmer_sizes(rng):
    r = rng.random()
    if r < 0.3:
        return 91, 51
    if r < 0.9:
        s = rng.choice([31, 41, 51, 61, 71, 91, 101, rng.randrange(10, 110)])
        e = rng.choice([s, max(10, s - 20), max(10, s - 40), 11, 21, 31, s + 10])
        return s, e
    s = rng.choice([1, 2, 3, 5, 9, 11, 15, 21, 25, 31])       # small k, including the wrap-around abort
    return s, rng.choice([1, 2, 5, 9, 10, 11])


FAILS = ["no anchor", "no haplotype path", "no haplotype, search aborted", "no haplotype, walk failed",
         "assembled size differs from estimate"]


def run_real(case, s, e):
    subprocess.run(["sga", "index", "--no-reverse", "-t", "1", "reads.fa"], cwd=case, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    p = subprocess.run(["sga", "gapfill", "-p", "reads", "-s", str(s), "-e", str(e), "-o", "real.out", "scaf.fa"],
                       cwd=case, capture_output=True, text=True, errors="replace", timeout=600)
    if p.returncode != 0:
        if "std::out_of_range" in p.stderr:
            return "", "ABORT"
        return "", f"ERR {p.returncode} {p.stderr[-200:]}"
    values = [re.search(r"Num gaps attempted: (\d+)", p.stdout).group(1), re.search(r"Num gaps filled: (\d+)", p.stdout).group(1)]
    values += [re.search(r"Failed -- " + re.escape(f) + r": (\d+)", p.stdout).group(1) for f in FAILS]
    return open(os.path.join(case, "real.out")).read(), " ".join(values)


def main():
    args = sys.argv[1:]
    emit = None
    if "--emit" in args:
        i = args.index("--emit")
        emit = args[i + 1]
        del args[i:i + 2]
    stress = "--stress" in args
    if stress:
        args.remove("--stress")
    harness, work, n = args[0], args[1], int(args[2])
    seed = int(args[3]) if len(args) > 3 else 1
    cases, batch = [], []
    for i in range(n):
        rng = random.Random(seed * 1_000_003 + i)
        case = os.path.abspath(os.path.join(work, f"c{i}"))
        os.makedirs(case, exist_ok=True)
        if stress:
            reads, sequence = make_stress(rng)
            scaffold = f">s\n{sequence}\n"
            s, e = rng.choice([(91, 51), (31, 31), (41, 21), (51, 31), (21, 21)])
        else:
            g = make_genome(rng)
            reads = make_reads(rng, g)
            scaffold = make_file(rng, [make_scaffold(rng, g) for _ in range(rng.choice([1, 1, 1, 2, 3]))])
            s, e = kmer_sizes(rng)
        with open(os.path.join(case, "reads.fa"), "w") as f:
            f.write("".join(f">r{j}\n{r}\n" for j, r in enumerate(reads)))
        with open(os.path.join(case, "scaf.fa"), "w") as f:
            f.write(scaffold)
        cases.append((case, reads, scaffold, s, e))
        batch.append(f"{case} {s} {e}\n")
    batch_file = os.path.join(work, "batch.txt")
    with open(batch_file, "w") as f:
        f.writelines(batch)
    subprocess.run(["dotnet", harness, batch_file], check=True)

    bad, totals, corpus = [], [0] * 7, []
    aborts = changed = 0
    for case, reads, scaffold, s, e in cases:
        out, stats = run_real(case, s, e)
        ours = open(os.path.join(case, "our.out")).read()
        ourstats = open(os.path.join(case, "our.stats")).read()
        if ours != out or ourstats != stats:
            bad.append((case, s, e, stats, ourstats))
        if stats == "ABORT":
            aborts += 1
        elif not stats.startswith("ERR"):
            totals = [a + int(b) for a, b in zip(totals, stats.split())]
        corpus.append({"reads": reads, "scaffolds": scaffold, "s": s, "e": e, "output": out, "stats": stats})
    print(f"cases {n}: equal {n - len(bad)}, different {len(bad)}; aborts {aborts}")
    print("attempted filled noanchor nopath searchaborted walkfail badsize:", *totals)
    for b in bad[:10]:
        print(b)
    if emit:
        with open(emit, "a") as f:
            for c in corpus:
                f.write(json.dumps(c, separators=(",", ":")) + "\n")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
