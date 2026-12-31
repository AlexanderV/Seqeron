#!/usr/bin/env python3
"""Differential oracle: Seqeron SgaAStat / SgaBamToDe vs `sga-astat` and `sga-bam2de` of the installed `sga` 0.10.15 package.

Usage: sga_bamtools_real_oracle.py HARNESS_DLL WORKDIR {astat|b2d} N [SEED] [--emit FILE]
Needs samtools, abyss (abyss-fixmate, DistanceEst) and python3-pysam (sga-astat is run with /usr/bin/python3.12, the interpreter
the distribution's pysam was built for). Each case writes a random SAM, converts it with `samtools view -b` and runs the script on
the BAM; the harness runs the port on the SAM. sga-astat: standard output compared byte for byte (a script exception = ERROR).
sga-bam2de: prefix.de and prefix.hist compared byte for byte (no histogram left / fixmate failure = ERROR).
"""
import json, os, random, subprocess, sys

COMP = str.maketrans("ACGT", "TGCA")


def header(contigs):
    return ["@HD\tVN:1.0"] + [f"@SQ\tSN:{n}\tLN:{l}" for n, l in contigs]


def rec(name, flag, ref, pos, mapq, cigar, seqlen):
    seq = "A" * seqlen if seqlen else "*"
    qual = "I" * seqlen if seqlen else "*"
    return "\t".join([name, str(flag), ref, str(pos), str(mapq), cigar, "*", "0", "0", seq, qual])


def astat_case(rng):
    n = rng.choice([1, 2, 3, 5, 10, 25, 40])
    read = rng.choice([36, 50, 75, 100])
    contigs = []
    for i in range(n):
        length = rng.choice([rng.randrange(20, read + 30), rng.randrange(read, 600), rng.randrange(600, 5000), 1000])
        contigs.append((f"contig-{i}", length))
    cover = rng.choice([0.5, 2, 8, 20])
    records = []
    for i, (name, length) in enumerate(contigs):
        copies = rng.choice([1, 1, 1, 1, 2, 5]) if rng.random() < 0.9 else 0
        count = int(length * cover * copies / read * rng.uniform(0.7, 1.3))
        for _ in range(count):
            pos = rng.randrange(1, max(2, length - read + 2))
            flag = rng.choice([0, 16, 99, 147, 256, 1024])
            l = read if rng.random() < 0.9 else rng.randrange(20, read + 1)
            cigar = f"{l}M"
            if rng.random() < 0.05:
                cigar = f"5S{l - 5}M"
            seqlen = 0 if rng.random() < 0.02 else l
            records.append((i, pos, rec("r", flag, name, pos, rng.randrange(61), cigar if seqlen else "*", seqlen)))
    if rng.random() < 0.6:
        records.sort(key=lambda r: (r[0], r[1]))
    else:
        rng.shuffle(records)
    lines = [r[2] for r in records]
    for _ in range(rng.choice([0, 0, 5, 50])):
        lines.insert(rng.randrange(len(lines) + 1), rec("u", 4, "*", 0, 0, "*", read))
    m = rng.choice([0, 0, 100, 200, 1000])
    b = rng.choice([20, 20, 1, 3, 100])
    it = rng.choice([3, 3, 0, 1, 5])
    g = rng.choice([0, 0, 0, sum(l for _, l in contigs), 100000])
    nodup = int(rng.random() < 0.25)
    return header(contigs) + lines, [m, b, it, g, nodup]


def b2d_case(rng):
    glen = rng.randrange(3000, 9000)
    pieces, at = [], 0
    while at < glen - 100:
        length = rng.choice([rng.randrange(100, 250), rng.randrange(250, 1500), rng.randrange(1500, 3000)])
        pieces.append((at, min(glen, at + length), rng.random() < 0.4))
        at += length + rng.randrange(-40, 150)
    order = list(range(len(pieces)))
    rng.shuffle(order)
    contigs = [(f"contig-{i}", pieces[order[i]][1] - pieces[order[i]][0]) for i in range(len(pieces))]
    where = {order[i]: i for i in range(len(pieces))}
    read = rng.choice([36, 60, 100, 120])
    mean = rng.randrange(max(150, 2 * read), 600)
    sd = rng.choice([5, 20, 50])
    rf = rng.random() < 0.15
    pairs = rng.choice([100, 500, 2000, 5000])

    def place(a, forward):
        hits = [k for k, (s, e, _) in enumerate(pieces) if min(e, a + read) - max(s, a) >= read // 2]
        if not hits:
            return None
        k = rng.choice(hits)
        s, e, flipped = pieces[k]
        lo, hi = max(s, a), min(e, a + read)
        left, right, aligned = lo - a, a + read - hi, hi - lo
        pos = lo - s
        fwd = forward
        if flipped:
            pos = (e - s) - (pos + aligned)
            left, right = right, left
            fwd = not fwd
        cigar = (f"{left}S" if left else "") + f"{aligned}M" + (f"{right}S" if right else "")
        return contigs[where[k]][0], pos + 1, cigar, fwd

    lines = []
    for i in range(pairs):
        ins = max(2 * read, int(rng.gauss(mean, sd))) if rng.random() < 0.98 else rng.randrange(2 * read, 3000)
        if ins >= glen:
            continue
        a = rng.randrange(0, glen - ins)
        ends = [(a, not rf), (a + ins - read, rf)]
        hits = [place(*end) for end in ends]
        out = []
        for k, hit in enumerate(hits):
            flag = 1 | (64 if k == 0 else 128)
            if hit is None or rng.random() < 0.01:
                out.append(rec(f"p{i}", flag | 4, "*", 0, 0, "*", read))
            else:
                name, pos, cigar, fwd = hit
                mapq = rng.choice([60, 60, 60, 37, 11, 10, 9, 0]) if rng.random() < 0.3 else 60
                out.append(rec(f"p{i}", flag | (0 if fwd else 16), name, pos, mapq, cigar, read))
        if rng.random() < 0.01:
            out = out[:1]
        lines += out
    if rng.random() < 0.3:
        rng.shuffle(lines)
    n = rng.choice([5, 5, 1, 3, 10])
    m = rng.choice([200, 200, 100, 500, 1])
    mind = rng.choice([-99, -99, -99, 0, -30, -500])
    mina = rng.choice([min(100, read), 40, 1, 20, 100] if rng.random() < 0.9 else [100])
    k = rng.choice([99, 99, 31, 1])
    return header(contigs) + lines, [n, m, mind, mina, k]


def run_real(kind, case, opts):
    subprocess.run("samtools view -b a.sam > a.bam", shell=True, cwd=case, check=True, stderr=subprocess.DEVNULL)
    if kind == "astat":
        m, b, it, g, nodup = opts
        cmd = ["/usr/bin/python3.12", "-I", "/usr/bin/sga-astat", "-m", str(m), "-b", str(b), "-n", str(it)]
        if g:
            cmd += ["-g", str(g)]
        if nodup:
            cmd += ["--no-duplicates"]
        p = subprocess.run(cmd + ["a.bam"], cwd=case, capture_output=True, text=True)
        return (p.stdout if p.returncode == 0 else "ERROR"), ""
    n, m, mind, mina, k = opts
    for name in os.listdir(case):
        if name.startswith("lib."):
            os.remove(os.path.join(case, name))
    subprocess.run(["sga-bam2de", "-n", str(n), "-m", str(m), "--mind", str(mind), "--mina", str(mina), "-k", str(k), "--prefix", "lib", "a.bam"],
                   cwd=case, capture_output=True, text=True, timeout=600)
    read = lambda name: open(os.path.join(case, name)).read() if os.path.exists(os.path.join(case, name)) else ""
    hist = read("lib.hist")
    if not hist:
        return "ERROR", ""
    return read("lib.de"), hist


def main():
    args = sys.argv[1:]
    emit = None
    if "--emit" in args:
        i = args.index("--emit")
        emit = args[i + 1]
        del args[i:i + 2]
    harness, work, kind, n = args[0], args[1], args[2], int(args[3])
    seed = int(args[4]) if len(args) > 4 else 1
    make = astat_case if kind == "astat" else b2d_case
    cases, batch = [], []
    for i in range(n):
        rng = random.Random(seed * 1_000_003 + i)
        case = os.path.abspath(os.path.join(work, f"{kind}{i}"))
        os.makedirs(case, exist_ok=True)
        lines, opts = make(rng)
        with open(os.path.join(case, "a.sam"), "w") as f:
            f.write("\n".join(lines) + "\n")
        cases.append((case, lines, opts))
        batch.append(f"{case} {kind} {' '.join(map(str, opts))}\n")
    batch_file = os.path.join(work, f"batch_{kind}.txt")
    with open(batch_file, "w") as f:
        f.writelines(batch)
    subprocess.run(["dotnet", harness, batch_file], check=True)

    bad, errors, nonempty, total_lines, corpus = [], 0, 0, 0, []
    for case, lines, opts in cases:
        out, hist = run_real(kind, case, opts)
        ours = open(os.path.join(case, "our.out")).read()
        ourhist = open(os.path.join(case, "our.hist")).read() if kind == "b2d" and not ours.startswith("ERROR") else ""
        if out == "ERROR":
            errors += 1
            same = ours.startswith("ERROR")
        else:
            same = ours == out and ourhist == hist
            nonempty += bool(out)
            total_lines += out.count("\n")
        if not same:
            bad.append((case, opts, out[:200], ours[:300]))
        corpus.append({"cmd": kind, "sam": lines, "opts": opts, "out": out, "hist": hist})
    print(f"{kind}: cases {n}: equal {n - len(bad)}, different {len(bad)}; script errors {errors}; non-empty outputs {nonempty}; output lines {total_lines}")
    for b in bad[:5]:
        print(b)
    if emit:
        with open(emit, "a") as f:
            for c in corpus:
                f.write(json.dumps(c, separators=(",", ":")) + "\n")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
