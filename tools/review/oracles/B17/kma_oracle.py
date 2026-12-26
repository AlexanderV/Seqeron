#!/usr/bin/env python3
"""Differential check of MetagenomicsAnalyzer.KmaMapReads against KMA 1.4.14 (Debian package `kma` 1.4.14-2).

Runs `kma -t_db DB -e E (-ipe r1 r2 | -i r) -apm p -cge -1t1 -t 1` (ResFinder's read-input command) on random
databases and reads and compares every .res line and .aln block with the C# result.

    python3 -I kma_oracle.py [cases] [first-seed] [--nanopore]

With --nanopore `-ont -md <0|5>` is appended (ResFinder --nanopore) and reads carry indels and low qualities.
"""
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
BASES = "ACGT"


def seq(rng, n):
    return "".join(rng.choice(BASES) for _ in range(n))


def mutate(rng, s, sub, indel):
    out = []
    i = 0
    while i < len(s):
        r = rng.random()
        if r < sub:
            out.append(rng.choice(BASES))
        elif r < sub + indel:
            length = 1 if rng.random() < 0.6 else rng.randint(2, 12)
            if rng.random() < 0.5:
                out.append(s[i])
                out.append(seq(rng, length))
            else:
                i += length - 1
        else:
            out.append(s[i])
        i += 1
    return "".join(out)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTNRYSWKMBDHV", "TGCANYRSWMKVHDB"))


def make_database(rng):
    templates = []
    families = rng.randint(1, 4)
    for f in range(families):
        length = rng.choice([rng.randint(17, 80), rng.randint(80, 400), rng.randint(300, 1500)])
        base = seq(rng, length)
        if rng.random() < 0.15:  # repeats and low complexity
            unit = seq(rng, rng.randint(1, 30))
            cut = rng.randrange(length)
            base = base[:cut] + unit * rng.randint(2, 8) + base[cut:]
        templates.append(base)
        for _ in range(rng.choice([0, 0, 1, 2, 4])):
            variant = mutate(rng, base, rng.choice([0.002, 0.01, 0.04]), rng.choice([0, 0, 0.003]))
            if rng.random() < 0.2:
                variant = variant[rng.randrange(len(variant) // 2 + 1):]
            templates.append(variant)
        if rng.random() < 0.1:
            templates.append(base)  # identical template
    if rng.random() < 0.1:
        t = rng.randrange(len(templates))
        cut = rng.randrange(len(templates[t]))
        templates[t] = templates[t][:cut] + "N" * rng.choice([1, 3, 20]) + templates[t][cut:]
    rng.shuffle(templates)
    return [("g%d" % i, s) for i, s in enumerate(templates)]


def qualities(rng, n, poor):
    if not poor:
        return "I" * n
    q = [rng.choice("IIIIIIIFFF:5") for _ in range(n)]
    for end in (0, 1):
        if rng.random() < 0.5:
            for i in range(rng.randint(1, max(1, n // 3))):
                q[i if end else n - 1 - i] = rng.choice("#+0234")
    for i in range(n):
        if rng.random() < 0.02:
            q[i] = "#"
    return "".join(q)


def make_case(seed, nanopore=False):
    rng = random.Random(seed)
    database = make_database(rng)
    # the sample: variants of some templates
    sources = []
    for _ in range(rng.randint(1, 3)):
        name, s = rng.choice(database)
        s = s.replace("N", "A")
        s = mutate(rng, s, rng.choice([0, 0.003, 0.02, 0.1]), rng.choice([0, 0, 0.002, 0.01]))
        if rng.random() < 0.15:
            cut = rng.randrange(len(s) + 1)
            s = s[:cut] + seq(rng, rng.randint(1, 200)) + s[cut:]
        flank = rng.choice([0, 0, 50, 300])
        sources.append(seq(rng, flank) + s + seq(rng, flank))
    paired = rng.random() < 0.55
    fastq = rng.random() < 0.7
    poor = rng.random() < 0.4
    read_length = rng.choice([rng.randint(17, 60), 100, 150, 150, 250, rng.randint(300, 900)])
    depth = rng.choice([0.5, 2, 5, 15, 40])
    error = rng.choice([0, 0.001, 0.01, 0.03])
    indel = rng.choice([0, 0, 0.001, 0.01])
    reads, mates = [], []

    def finish(s):
        s = mutate(rng, s, error, indel)
        if s and rng.random() < 0.05:
            cut = rng.randrange(len(s))
            s = s[:cut] + rng.choice(["N", "NNN", "R", "Y", "n" * 20]) + s[cut + 1:]
        if rng.random() < 0.02:
            s = seq(rng, len(s))
        s = s or "A"
        return [s, qualities(rng, len(s), poor) if fastq else None]

    for source in sources:
        count = max(1, int(depth * len(source) / read_length / (2 if paired else 1)))
        for _ in range(min(count, 600)):
            if not paired:
                start = rng.randint(-read_length // 3, max(0, len(source) - read_length * 2 // 3))
                r = source[max(0, start):max(0, start) + read_length]
                if rng.random() < 0.5:
                    r = revcomp(r)
                reads.append(finish(r))
            else:
                insert = rng.choice([rng.randint(read_length // 2, read_length * 2), rng.randint(read_length, read_length * 4)])
                start = rng.randint(-insert // 3, max(0, len(source) - insert // 2))
                fragment = source[max(0, start):max(0, start) + insert]
                a, b = fragment[:read_length], revcomp(fragment)[:read_length]
                if rng.random() < 0.5:
                    a, b = b, a
                if rng.random() < 0.03:
                    b = seq(rng, read_length)
                if rng.random() < 0.03:
                    b = revcomp(b)
                if rng.random() < 0.05:  # a mate from another source
                    other = rng.choice(sources)
                    at = rng.randrange(len(other))
                    b = other[at:at + read_length]
                reads.append(finish(a or "A"))
                mates.append(finish(b or "A"))
    md = None
    if nanopore:
        md = rng.choice([0, 5, 5, 2.5])
        mean = rng.choice([8, 10, 11, 14, 30])
        for r in reads + mates:
            if fastq and rng.random() < 0.7:
                r[1] = "".join(chr(33 + max(2, min(60, mean + rng.randint(-8, 16)))) for _ in r[0])
            if rng.random() < 0.7:
                r[0] = mutate(rng, r[0], rng.choice([0, 0.01, 0.04]), rng.choice([0.002, 0.01, 0.03])) or "A"
                if fastq:
                    r[1] = (r[1] + "5" * len(r[0]))[:len(r[0])]
    order = list(range(len(reads)))
    rng.shuffle(order)
    return {
        "nanopore": nanopore,
        "md": md,
        "seed": seed,
        "database": database,
        "reads": [reads[i] for i in order],
        "mates": [mates[i] for i in order] if paired else None,
        "evalue": rng.choice([1.0, 1.0, 1.0, 0.05]),
    }


def run_kma(case, work):
    d = os.path.join(work, str(case["seed"]))
    os.makedirs(d)
    with open(os.path.join(d, "db.fsa"), "w") as f:
        for name, s in case["database"]:
            f.write(">%s\n%s\n" % (name, s))
    if subprocess.run(["kma", "index", "-i", "db.fsa", "-o", "db"], cwd=d, capture_output=True).returncode != 0:
        return {"error": "kma index failed"}

    def write(path, reads):
        with open(os.path.join(d, path), "w") as f:
            for i, (s, q) in enumerate(reads):
                f.write(">r%d\n%s\n" % (i, s) if q is None else "@r%d\n%s\n+\n%s\n" % (i, s, q))

    write("r1", case["reads"])
    if case["mates"] is None:
        inputs = ["-i", "r1"]
    else:
        write("r2", case["mates"])
        inputs = ["-ipe", "r1", "r2"]
    run = subprocess.run(["kma", "-t_db", "db", "-o", "out", "-e", str(case["evalue"])] + inputs +
                         ["-apm", "p", "-cge", "-1t1", "-t", "1"] +
                         (["-ont", "-md", str(case["md"])] if case["nanopore"] else []), cwd=d, capture_output=True, text=True, timeout=300)
    if run.returncode != 0:
        return {"error": run.stderr[-2000:]}
    hits = []
    with open(os.path.join(d, "out.res")) as f:
        for line in f.read().split("\n")[1:]:
            if line:
                hits.append({"res": "\t".join(x.strip() for x in line.split("\t")), "t": "", "s": "", "q": ""})
    blocks = {}
    name = None
    with open(os.path.join(d, "out.aln")) as f:
        for line in f.read().split("\n"):
            if line.startswith("# "):
                name = line[2:]
                blocks[name] = {"t": "", "s": "", "q": ""}
            elif line.startswith("template:"):
                blocks[name]["t"] += line.split("\t")[-1]
            elif line.startswith("query:"):
                blocks[name]["q"] += line.split("\t")[-1]
            elif name is not None and "\t" in line:
                blocks[name]["s"] += line.split("\t")[-1]
    for hit in hits:
        hit.update(blocks.get(hit["res"].split("\t")[0], {}))
    shutil.rmtree(d)
    return hits


def main():
    nanopore = "--nanopore" in sys.argv
    args = [a for a in sys.argv[1:] if a != "--nanopore"]
    count = int(args[0]) if args else 300
    first = int(args[1]) if len(args) > 1 else 0
    work = tempfile.mkdtemp(prefix="kma_oracle_")
    cases = [make_case(first + i, nanopore) for i in range(count)]
    expected = [run_kma(c, work) for c in cases]
    with open(os.path.join(work, "cases.json"), "w") as f:
        json.dump(cases, f)
    driver = open(os.path.join(HERE, "kma_driver.cs")).read().replace("../../../../", os.path.abspath(os.path.join(HERE, "../../../..")) + "/")
    with open(os.path.join(work, "kma_driver.cs"), "w") as f:
        f.write(driver)
    subprocess.run(["dotnet", "run", "-c", "Release", "kma_driver.cs", "--", "cases.json", "results.json"], cwd=work, check=True)
    with open(os.path.join(work, "results.json")) as f:
        actual = json.load(f)

    failures, lines, bases, crashed = [], 0, 0, []
    for case, want, got in zip(cases, expected, actual):
        if isinstance(want, dict):  # kma itself died: nothing to compare with
            crashed.append(case["seed"])
            continue
        lines += len(want)
        bases += sum(len(h["q"]) for h in want)
        if want != got:
            failures.append((case["seed"], want, got))
    print("cases %d, .res lines %d, .aln columns %d, mismatching cases %d" % (len(cases), lines, bases, len(failures)))
    print("kma crashed on %d cases %s" % (len(crashed), crashed[:20]))
    print("work directory", work)
    for seed, want, got in failures[:5]:
        print("--- seed", seed)
        print(" kma:", json.dumps(want)[:1500])
        print(" C# :", json.dumps(got)[:1500])
    with open(os.path.join(work, "failures.json"), "w") as f:
        json.dump([s for s, _, _ in failures], f)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
