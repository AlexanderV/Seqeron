#!/usr/bin/env python3
"""Oracle for the port of `bwa bwasw` (installed Ubuntu bwa 0.7.17-7): random and repetitive references, single and paired reads.

Usage: bwa_sw_real_oracle.py OUT.jsonl [seed] [cases]
One JSON object per line: contigs, reads [name, sequence, quality|null, comment|null], reads2 (paired mode) or null, args, out (stdout of `bwa bwasw`),
index (small many-contig references only: the files of `bwa index`, base64).
Frozen corpus of the tests: seed 1, 90 cases (BwaSw_Tests)."""
import base64, json, os, random, subprocess, sys, tempfile

COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
rc = lambda s: s.translate(COMP)[::-1]
rnd = lambda r, n: "".join(r.choice("ACGT") for _ in range(n))


def mutate(r, s, sub, indel, long_gap=0.0):
    out = []
    for c in s:
        x = r.random()
        if x < sub:
            out.append(r.choice("ACGT"))
        elif x < sub + indel / 2:
            pass
        elif x < sub + indel:
            out.append(c)
            out.append(rnd(r, r.choice([1, 1, 2, 3, 7])))
        else:
            out.append(c)
    s = "".join(out)
    if len(s) > 80 and r.random() < long_gap:
        p = r.randrange(30, len(s) - 30)
        s = s[:p] + (s[p + r.randrange(5, 30):] if r.random() < .5 else rnd(r, r.randrange(5, 30)) + s[p:])
    return s


def reference(r, kind):
    if kind == "random":
        return [rnd(r, r.choice([300, 1500, 6000, 20000])) for _ in range(r.choice([1, 1, 2, 4]))]
    if kind == "tandem":
        unit = rnd(r, r.choice([2, 3, 7, 31, 90, 170]))
        return [rnd(r, 200) + mutate(r, unit * (1500 // len(unit) + 1), r.choice([0, .005, .03]), .002) + rnd(r, 200)
                for _ in range(r.choice([1, 2]))]
    if kind == "duplicated":
        block = rnd(r, r.choice([120, 400, 900]))
        parts = []
        for _ in range(r.choice([3, 6, 12])):
            parts.append(mutate(r, block if r.random() < .7 else rc(block), r.choice([0, 0, .01, .05]), .003))
            parts.append(rnd(r, r.choice([0, 20, 300])))
        s = "".join(parts)
        cut = len(s) // 2
        return [s] if r.random() < .5 else [s[:cut], s[cut:]]
    # many short contigs, some with ambiguous runs
    out = []
    for _ in range(r.choice([3, 8, 20])):
        s = list(rnd(r, r.randrange(60, 700)))
        if r.random() < .5:
            p = r.randrange(len(s))
            s[p:p + r.randrange(1, 25)] = r.choice(["N", "n", "R"]) * r.randrange(1, 25)
        out.append("".join(s))
    return out


def fragment(r, contigs, n):
    c = r.choice(contigs)
    n = min(n, len(c))
    p = r.randrange(len(c) - n + 1)
    return c, p, n


def read(r, contigs, profile):
    length = r.choice(profile["lengths"])
    x = r.random()
    if x < .05:
        return rnd(r, length)
    c, p, n = fragment(r, contigs, length)
    s = c[p:p + n]
    if x < .17:                                  # chimera
        d, q, m = fragment(r, contigs, r.choice(profile["lengths"]))
        part = d[q:q + m]
        s = s + (rc(part) if r.random() < .5 else part)
    elif x < .24:                                # junction of two contigs
        i = r.randrange(len(contigs))
        j = contigs[i][-r.randrange(20, 200):] + contigs[(i + 1) % len(contigs)][:r.randrange(20, 200)]
        s = j
    elif x < .28:
        s = rnd(r, r.randrange(5, 60)) + s + rnd(r, r.randrange(5, 60))
    s = mutate(r, s, profile["sub"], profile["indel"], .15)
    if r.random() < .5:
        s = rc(s)
    if r.random() < .06:
        t = list(s)
        for _ in range(r.randrange(1, 12)):
            if t:
                t[r.randrange(len(t))] = r.choice("Nn")
        s = "".join(t)
    if r.random() < .04:
        s = s.lower()
    return s or "A"


def qual(r, s):
    return "".join(chr(r.randrange(33, 74)) for _ in s)


def options(r):
    if r.random() < .55:
        return []
    pool = [["-a", "2"], ["-a", "1", "-b", "5", "-q", "2", "-r", "1", "-z", "10"], ["-b", "1"], ["-q", "2"], ["-r", "1"], ["-T", "20"], ["-T", "50"], ["-w", "5"],
            ["-w", "200"], ["-z", "2"], ["-z", "100"], ["-s", "1"], ["-s", "20"], ["-N", "0"], ["-N", "1"], ["-N", "20"], ["-c", "0"], ["-c", "2.5"], ["-m", "0.9"], ["-m", "0.05"],
            ["-M"], ["-H"], ["-C"], ["-G", "50"], ["-S"], ["-I", "300"]]
    out = []
    for o in r.sample(pool, r.choice([1, 1, 2, 3])):
        out += o
    return out


def case(r, work):
    kind = r.choice(["random", "tandem", "duplicated", "contigs"])
    contigs = reference(r, kind)
    paired = r.random() < .4
    profile = {"sub": r.choice([0, .01, .03, .08]), "indel": r.choice([0, .003, .02]),
               "lengths": r.choice([[36, 50, 75], [70, 100, 150], [200, 400], [600, 1200, 2500]])}
    fastq = r.random() < .65
    args = options(r)
    reads, reads2 = [], [] if paired else None
    if paired:
        profile["lengths"] = r.choice([[50], [75, 100], [150]])
        insert = r.choice([180, 300, 500])
        for i in range(r.choice([4, 12, 30])):
            c = r.choice(contigs)
            n = max(60, int(r.gauss(insert, insert * r.choice([.05, .15]))))
            n = min(n, len(c))
            p = r.randrange(len(c) - n + 1)
            m = r.choice(profile["lengths"])
            a, b = c[p:p + n][:m], rc(c[p:p + n][-m:])
            a = mutate(r, a, profile["sub"], profile["indel"])
            b = mutate(r, b, r.choice([profile["sub"], profile["sub"], .12]), profile["indel"], .1)
            if r.random() < .12:
                a = read(r, contigs, profile)
            if r.random() < .12:
                b = read(r, contigs, profile)
            if r.random() < .3:
                a, b = b, a
            for mate, s, target in ((1, a or "A", reads), (2, b or "A", reads2)):
                target.append([f"p{i}/{mate}", s, qual(r, s) if fastq else None, None])
    else:
        for i in range(r.choice([3, 8, 25])):
            s = read(r, contigs, profile)
            comment = r.choice([None, None, "BC:Z:ACGT", "plain words"])
            reads.append([f"r{i}" + r.choice(["", "", "/1", "/7"]), s, qual(r, s) if fastq else None, comment])

    fa = os.path.join(work, "ref.fa")
    with open(fa, "w") as f:
        f.write("".join(f">c{i}\n{c}\n" for i, c in enumerate(contigs)))
    subprocess.run(["bwa", "index", fa], check=True, capture_output=True)
    files = []
    for k, rs in enumerate([reads] + ([reads2] if paired else [])):
        path = os.path.join(work, f"r{k}.fq")
        with open(path, "w") as f:
            for name, s, q, comment in rs:
                head = name + ("" if comment is None else " " + comment)
                f.write(f"@{head}\n{s}\n+\n{q}\n" if q is not None else f">{head}\n{s}\n")
        files.append(path)
    run = subprocess.run(["bwa", "bwasw", *args, fa, *files], capture_output=True, text=True, timeout=600)
    if run.returncode != 0:
        return None
    row = {"kind": kind, "contigs": contigs, "reads": reads, "reads2": reads2, "args": args, "out": run.stdout.splitlines()}
    if kind == "contigs" and sum(map(len, contigs)) < 3000:     # the files of `bwa index`, for the tests of BwaMemIndex.Load (XN reads .amb)
        row["index"] = {x: base64.b64encode(open(fa + "." + x, "rb").read()).decode() for x in ("amb", "ann", "bwt", "pac", "sa")}
    return row


def main():
    out, seed, cases = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 1, int(sys.argv[3]) if len(sys.argv) > 3 else 90
    r = random.Random(seed)
    skipped = 0
    with tempfile.TemporaryDirectory() as work, open(out, "w") as f:
        done = 0
        while done < cases:
            row = case(r, work)
            if row is None:
                skipped += 1
                continue
            f.write(json.dumps(row, separators=(",", ":")) + "\n")
            done += 1
    print(f"{cases} cases, {skipped} skipped (bwa exit != 0), seed {seed}")


if __name__ == "__main__":
    main()
