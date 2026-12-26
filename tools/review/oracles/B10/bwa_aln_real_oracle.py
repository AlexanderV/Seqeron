#!/usr/bin/env python3
"""Oracle for the port of `bwa index`, `bwa aln`, `bwa samse` and `bwa sampe` (BwaAln.cs, BwaSamsePe.cs, BwaMemIndexFiles.cs).

Runs the real binaries of the distribution package (apt bwa 0.7.17-r1188) on generated data with random option sets.
  bwa_aln_real_oracle.py cases SEED N DIR   write N case directories with the real outputs (ref.fa.*, r*.sai, out.sam, case.json)
  bwa_aln_real_oracle.py freeze DIR OUT     pack the case directories into the corpus OUT (jsonl.gz) read by BwaAln_Tests
"""
import base64, gzip, json, os, random, struct, subprocess, sys

BASES = "ACGT"
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def rand_seq(r, n):
    return "".join(r.choice(BASES) for _ in range(n))


def reference(r):
    motif = rand_seq(r, r.randint(60, 200))
    micro = rand_seq(r, r.randint(1, 5))
    contigs = []
    for i in range(r.randint(1, 4)):
        parts = []
        for _ in range(r.randint(2, 7)):
            k = r.random()
            if k < 0.25:
                parts.append(mutate(r, motif, r.choice([0, 0, 0.01, 0.03]), 0))
            elif k < 0.32:
                parts.append(micro * r.randint(5, 30))
            elif k < 0.40:
                parts.append(r.choice(["N", "n", "R"]) * r.randint(1, 25))
            elif k < 0.45:
                parts.append(rc(motif))
            else:
                parts.append(rand_seq(r, r.randint(60, 700)))
        contigs.append(("c%d" % i, r.choice(["", "", "some comment", "len=5 x:y"]), "".join(parts)))
    return contigs


def mutate(r, s, sub, indel):
    out = []
    for c in s:
        k = r.random()
        if k < indel / 2:
            continue
        if k < indel:
            out.append(c)
            out.append(rand_seq(r, 1 if r.random() < 0.7 else r.randint(2, 5)))
            continue
        out.append(r.choice(BASES) if r.random() < sub else c)
    return "".join(out)


def make_read(r, genome, start, length, reverse, noise):
    s = genome[max(0, start):max(0, start) + length]
    if reverse:
        s = rc(s)
    s = mutate(r, s, noise, r.choice([0, 0, 0, 0.01, 0.03]))
    k = r.random()
    if k < 0.06:
        s = rand_seq(r, r.randint(3, 25)) + s[r.randint(3, 25):]
    elif k < 0.12:
        s = s[:-r.randint(3, 25)] + rand_seq(r, r.randint(3, 25))
    elif k < 0.15:
        s = rand_seq(r, length)
    elif k < 0.19:
        p = r.randrange(max(1, len(s)))
        s = s[:p] + "N" * r.randint(1, 8) + s[p + 3:]
    return s or "A"


def quality(r, n):
    q = [chr(33 + r.randint(20, 40)) for _ in range(n)]
    if r.random() < 0.4:
        t = r.randint(1, max(1, n))
        q[-t:] = [chr(33 + r.randint(2, 15)) for _ in range(len(q[-t:]))]
    return "".join(q)


def aln_options(r):
    o = []
    if r.random() < 0.45:
        return o
    pool = [
        lambda: ["-n", str(r.choice([0, 1, 2, 4, 6]))], lambda: ["-n", r.choice(["0.01", "0.2", "0.001"])],
        lambda: ["-o", str(r.choice([0, 2, 3]))], lambda: ["-e", str(r.choice([1, 3, 8]))], lambda: ["-i", str(r.choice([0, 2, 10]))],
        lambda: ["-d", str(r.choice([0, 1, 100]))], lambda: ["-l", str(r.choice([16, 20, 25, 60]))], lambda: ["-k", str(r.choice([0, 1, 3]))],
        lambda: ["-m", str(r.choice([50, 500]))], lambda: ["-t", "2"], lambda: ["-M", str(r.choice([1, 5]))], lambda: ["-O", str(r.choice([2, 6, 20]))],
        lambda: ["-E", str(r.choice([1, 2, 9]))], lambda: ["-R", str(r.choice([0, 1, 3]))], lambda: ["-q", str(r.choice([10, 20, 30]))],
        lambda: ["-L"], lambda: ["-I"], lambda: ["-Y"], lambda: ["-B", str(r.choice([4, 8]))],
    ]
    for f in r.sample(pool, r.randint(1, 4)):
        o += f()
    if r.random() < 0.05:
        o += ["-N", "-n", "2"]
    return o


def write_bam(path, records):
    """records: (name, flag, seq, qual); gzip is what bamlite reads."""
    out = bytearray(b"BAM\x01" + struct.pack("<i", 0) + struct.pack("<i", 0))
    codes = {"A": 1, "C": 2, "G": 4, "T": 8}
    for name, flag, seq, qual in records:
        if flag & 16:
            seq, qual = rc(seq), qual[::-1]
        n = name.encode() + b"\x00"
        packed = bytearray((len(seq) + 1) // 2)
        for i, c in enumerate(seq):
            packed[i // 2] |= codes.get(c, 15) << (4 if i % 2 == 0 else 0)
        body = struct.pack("<iiIIiiii", -1, -1, len(n), flag << 16, len(seq), -1, -1, 0) + n + bytes(packed) + bytes(ord(c) - 33 for c in qual)
        out += struct.pack("<i", len(body)) + body
    with gzip.GzipFile(path, "wb", mtime=0) as f:
        f.write(bytes(out))


def make_case(seed, d):
    r = random.Random(seed)
    os.makedirs(d, exist_ok=True)
    contigs = reference(r)
    with open(os.path.join(d, "ref.fa"), "w") as f:
        for name, comment, seq in contigs:
            width = r.choice([50, 70, 10000])
            f.write(">%s%s\n" % (name, " " + comment if comment else ""))
            f.write("".join(seq[i:i + width] + "\n" for i in range(0, len(seq), width)))
    genome = "".join(c[2] for c in contigs)
    pe = r.random() < 0.55
    opts = aln_options(r)
    bam = r.random() < 0.06
    length = r.choice([20, 30, 36, 50, 70, 100, 150, 260])
    insert = r.randint(length + 10, 3 * length + 150)
    sd = r.choice([3, 15, 40])
    noise = r.choice([0, 0.005, 0.02, 0.05])
    n = r.randint(25, 120) if pe else r.randint(5, 60)
    ends = [[], []]
    barcode = int(opts[opts.index("-B") + 1]) if "-B" in opts else 0
    for i in range(n):
        ln = length if r.random() < 0.8 else r.randint(10, length + 20)
        start = r.randrange(max(1, len(genome) - ln))
        flip = r.random() < 0.5
        if pe:
            size = max(ln, int(r.gauss(insert, sd)))
            if r.random() < 0.05:
                size = r.randint(ln, len(genome) + ln)
            left = make_read(r, genome, start, ln, False, noise)
            right = make_read(r, genome, start + size - ln, ln, True, noise if r.random() < 0.75 else r.choice([0.08, 0.12]))
            if r.random() < 0.04:
                right = rc(right)
            pair = [right, left] if flip else [left, right]
        else:
            pair = [make_read(r, genome, start, ln, flip, noise)]
        name = "read%d" % i
        for e, s in enumerate(pair):
            if barcode:
                s = rand_seq(r, barcode) + s
            comment = r.choice(["", "", "1:Y:0:ACGT", "1:N:0:ACGT"])
            ends[e].append((name, "/%d" % (e + 1) if r.random() < 0.5 else "", comment, s, quality(r, len(s))))
    if "-I" in opts:
        ends = [[(a, b, c, s, "".join(chr(ord(x) + 31) for x in q)) for a, b, c, s, q in end] for end in ends]
    for e in range(2 if pe else 1):
        fasta = r.random() < 0.08 and "-I" not in opts
        with open(os.path.join(d, "r%d.fq" % (e + 1)), "w") as f:
            for name, suffix, comment, s, q in ends[e]:
                title = name + suffix + (" " + comment if comment else "")
                f.write(">%s\n%s\n" % (title, s) if fasta else "@%s\n%s\n+\n%s\n" % (title, s, q))
    if bam:
        records = []
        for i in range(len(ends[0])):
            for e in range(2 if pe else 1):
                name, _, _, s, q = ends[e][i]
                records.append((name, (65 if e == 0 else 129) * pe + (16 if r.random() < 0.5 else 0), s, q))
        write_bam(os.path.join(d, "in.bam"), records)

    def bwa(args, out=None):
        p = subprocess.run(["bwa"] + args, cwd=d, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
        if p.returncode != 0:
            raise RuntimeError(p.stderr.decode()[-500:])
        if out:
            open(os.path.join(d, out), "wb").write(p.stdout)

    bwa(["index", "ref.fa"])
    error = None
    sam = []
    cl = ""
    try:
        for e in range(2 if pe else 1):
            if bam:
                bwa(["aln"] + opts + ["-b"] + ([["-1"], ["-2"]][e] if pe else []) + ["ref.fa", "in.bam"], "r%d.sai" % (e + 1))
            else:
                bwa(["aln"] + opts + ["ref.fa", "r%d.fq" % (e + 1)], "r%d.sai" % (e + 1))
        if r.random() < 0.2:
            sam += ["-r", "@RG\\tID:g%d\\tSM:s" % r.randint(0, 9)]
        if r.random() < 0.5:
            if pe:
                pool = [["-a", str(r.choice([100, 300, 100000]))], ["-o", str(r.choice([1, 5]))], ["-n", str(r.choice([0, 1, 20]))],
                        ["-N", str(r.choice([0, 1, 50]))], ["-c", r.choice(["0.01", "1e-3"])], ["-s"], ["-A"]]
                for x in r.sample(pool, r.randint(1, 2)):
                    sam += x
            else:
                sam += ["-n", str(r.choice([0, 1, 10, 100]))]
        first = "in.bam" if bam else "r1.fq"
        second = "in.bam" if bam else "r2.fq"
        args = (["sampe"] + sam + ["ref.fa", "r1.sai", "r2.sai", first, second]) if pe else (["samse"] + sam + ["ref.fa", "r1.sai", first])
        cl = "bwa " + " ".join(args)
        bwa(args, "out.sam")
    except (RuntimeError, subprocess.TimeoutExpired) as ex:
        error = str(ex)
    json.dump({"seed": seed, "pe": pe, "aln": opts + (["-b"] if bam else []), "sam": sam, "cl": cl, "load": r.random() < 0.5, "error": error},
              open(os.path.join(d, "case.json"), "w"))


def freeze(root, out):
    rows = []
    for name in sorted(os.listdir(root), key=lambda x: int(x)):
        d = os.path.join(root, name)
        case = json.load(open(os.path.join(d, "case.json")))
        files = {}
        for f in ["ref.fa", "r1.fq", "r2.fq", "in.bam", "r1.sai", "r2.sai", "out.sam", "ref.fa.amb", "ref.fa.ann", "ref.fa.bwt", "ref.fa.pac", "ref.fa.sa"]:
            p = os.path.join(d, f)
            if os.path.exists(p):
                files[f] = base64.b64encode(open(p, "rb").read()).decode()
        case["files"] = files
        rows.append(json.dumps(case, separators=(",", ":")))
    with gzip.GzipFile(out, "wb", mtime=0) as f:
        f.write(("\n".join(rows) + "\n").encode())
    print(len(rows), os.path.getsize(out))


if __name__ == "__main__":
    if sys.argv[1] == "cases":
        seed, n, root = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
        for i in range(n):
            make_case(seed * 100000 + i, os.path.join(root, str(seed * 100000 + i)))
    else:
        freeze(sys.argv[2], sys.argv[3])
