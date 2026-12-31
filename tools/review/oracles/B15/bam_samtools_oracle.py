#!/usr/bin/env python3
"""R6-A1 oracle: 42 generated + 15 Bismark SAM files and what samtools 1.x makes of them.

For every case: `samtools view --no-PG -b` (BAM, the reader input; its decompressed bytes are the writer oracle) and `samtools view --no-PG -h` of that BAM (the reader oracle text). Output: one JSON row per case,
`bam_samtools_oracle.jsonl` (the caller gzips it into tests/.../TestData/Bam/). Usage: bam_samtools_oracle.py OUT.jsonl
"""
import base64, json, random, subprocess, sys

rng = random.Random(20261230)
SEQ = "ACGT"
IUPAC = "ACMGRSVTWYHKDBN="


def run(args, data):
    r = subprocess.run(args, input=data, capture_output=True)
    if r.returncode:
        raise SystemExit("samtools failed: %s\n%s" % (r.stderr.decode()[:500], data.decode()[:300]))
    return r.stdout


def rand_cigar(rng, with_clips=True, with_n=True):
    ops = []
    if with_clips and rng.random() < 0.4:
        ops.append((rng.randint(1, 6), rng.choice("SH")))
    body = rng.randint(1, 5)
    for i in range(body):
        op = rng.choice("MMMMIDX=" + ("N" if with_n else "") + "P" * 0)
        if i == 0 or i == body - 1:
            op = rng.choice("M=X")
        ops.append((rng.randint(1, 30), op))
    if with_clips and rng.random() < 0.4:
        ops.append((rng.randint(1, 6), rng.choice("SH")))
    # merge neighbours of the same kind
    out = []
    for n, o in ops:
        if out and out[-1][1] == o:
            out[-1] = (out[-1][0] + n, o)
        else:
            out.append((n, o))
    return out


def qlen(c):
    return sum(n for n, o in c if o in "MIS=X")


def tags(rng, level):
    t = []
    if rng.random() < 0.6:
        t.append("NM:i:%d" % rng.randint(0, 5))
    if rng.random() < 0.4:
        t.append("MD:Z:%d" % rng.randint(1, 50))
    if level >= 1:
        t.append("XS:A:%s" % rng.choice("+-."))
        t.append("RG:Z:grp%d" % rng.randint(1, 3))
    if level >= 2:
        for name, lo, hi in [("I1", -2**31, 2**31 - 1), ("I2", 0, 2**32 - 1)]:
            t.append("%s:i:%d" % (name, rng.randint(lo, hi)))
        t.append("F1:f:%s" % rng.choice(["0", "1.5", "-2.25", "3.14159265", "1e10", "123456789", "0.0001", "0.00001", "-1e-05"]))
        t.append("H1:H:%s" % "".join(rng.choice("0123456789ABCDEF") for _ in range(2 * rng.randint(1, 4))))
        sub = rng.choice("cCsSiIf")
        rngs = {"c": (-128, 127), "C": (0, 255), "s": (-32768, 32767), "S": (0, 65535), "i": (-2**31, 2**31 - 1), "I": (0, 2**32 - 1)}
        if sub == "f":
            vals = [rng.choice(["0.5", "-1.25", "100"]) for _ in range(rng.randint(0, 4))]
        else:
            vals = [str(rng.randint(*rngs[sub])) for _ in range(rng.randint(0, 5))]
        t.append("B1:B:%s" % ",".join([sub] + vals))
        t.append("Z1:Z:%s" % rng.choice(["", "x", "hello world", "a:b:c"]))
    return t


def header(refs, extra=True):
    h = ["@HD\tVN:1.6\tSO:%s" % rng.choice(["unsorted", "coordinate", "queryname"])]
    for n, l in refs:
        h.append("@SQ\tSN:%s\tLN:%d" % (n, l))
    if extra:
        h.append("@RG\tID:grp1\tSM:s1")
        h.append("@CO\tgenerated for the BAM oracle")
    return h


def make_se(i):
    refs = [("chr%d" % (k + 1), rng.randint(500, 3000)) for k in range(rng.randint(1, 3))]
    lines = header(refs, extra=i % 2 == 0)
    for r in range(rng.randint(5, 12)):
        c = rand_cigar(rng)
        L = qlen(c)
        seq = "".join(rng.choice(SEQ if i % 3 else IUPAC) for _ in range(L))
        qual = "".join(chr(33 + rng.randint(0, 41)) for _ in range(L))
        flag = rng.choice([0, 16, 0, 16, 256, 272, 1024, 2048, 512])
        ref = rng.choice(refs)[0]
        lines.append("\t".join(["read%d_%d" % (i, r), str(flag), ref, str(rng.randint(1, 400)), str(rng.choice([0, 1, 30, 60, 255])),
                                "".join("%d%s" % x for x in c), "*", "0", "0", seq, qual] + tags(rng, i % 3)))
    return lines


def make_pe(i):
    refs = [("ref%d" % (k + 1), rng.randint(2000, 5000)) for k in range(rng.randint(1, 3))]
    lines = header(refs)
    for r in range(rng.randint(4, 9)):
        ref = rng.choice(refs)[0]
        p1 = rng.randint(1, 800)
        ins = rng.randint(100, 400)
        p2 = p1 + ins - 50
        n = rng.randint(30, 50)
        c1, c2 = "%dM" % n, "%dM%dS" % (n - 5, 5)
        s1 = "".join(rng.choice(SEQ) for _ in range(n))
        s2 = "".join(rng.choice(SEQ) for _ in range(n))
        q = "".join(chr(33 + rng.randint(2, 40)) for _ in range(n))
        name = "pair%d_%d" % (i, r)
        f1, f2 = rng.choice([(99, 147), (83, 163), (97, 145), (65, 129), (113, 177)])
        mate_ref = "=" if rng.random() < 0.9 else rng.choice(refs)[0]
        lines.append("\t".join([name, str(f1), ref, str(p1), "60", c1, mate_ref, str(p2), str(ins), s1, q] + tags(rng, 1)))
        lines.append("\t".join([name, str(f2), ref, str(p2), "42", c2, mate_ref if mate_ref == "=" else ref, str(p1), str(-ins), s2, q] + tags(rng, 0)))
    return lines


def make_odd(i):
    refs = [("chrA", 1000), ("chrB", 70000000)]
    lines = header(refs, extra=False)
    mk = lambda name, flag, ref, pos, mq, cig, rn, pn, tl, seq, qual, *t: "\t".join([name, str(flag), ref, str(pos), str(mq), cig, rn, str(pn), str(tl), seq, qual, *t])
    variants = [
        mk("unm", 4, "*", 0, 0, "*", "*", 0, 0, "ACGTN", "IIIII"),
        mk("unm_placed", 4, "chrA", 100, 0, "*", "*", 0, 0, "ACGTN", "IIIII"),
        mk("unm_mate", 69, "chrA", 100, 0, "*", "=", 100, 0, "ACGT", "!!!!"),
        mk("noseq", 0, "chrA", 5, 10, "10M", "*", 0, 0, "*", "*"),
        mk("noqual", 0, "chrA", 5, 10, "5M", "*", 0, 0, "ACGTA", "*"),
        mk("odd_len", 16, "chrA", 7, 10, "7M", "*", 0, 0, "ACGTACG", "ABCDEFG"),
        mk("iupac", 0, "chrB", 69999990, 10, "10M", "*", 0, 0, "=ACMGRSVTW", "IIIIIIIIII"),
        mk("big_pos", 0, "chrB", 40000000, 3, "2M100N3M", "chrA", 5, -7, "ACGTA", "IIIII"),
        mk("pad", 0, "chrA", 20, 3, "3M2P3M", "*", 0, 0, "ACGTAC", "IIIIII"),
        mk("hard", 0, "chrA", 21, 3, "2H3M1I2M2D4M3H", "*", 0, 0, "AAACGTAAAA", "IIIIIIIIII"),
        mk("maxflag", 4095, "chrA", 300, 255, "4M", "chrB", 1, 2147483647, "ACGT", "IIII"),
        mk("neg_tlen", 1, "chrA", 300, 0, "4M", "chrA", 200, -100, "ACGT", "IIII"),
    ]
    if i % 2:
        variants = variants[::-1]
    return lines + variants


def make_tags(i):
    refs = [("chr1", 5000)]
    lines = header(refs, extra=False)
    base = ["t%d" % i, "0", "chr1", "10", "20", "4M", "*", "0", "0", "ACGT", "IIII"]
    ints = [0, 1, 127, 128, 255, 256, 32767, 32768, 65535, 65536, 2**31 - 1, 2**31, 2**32 - 1, -1, -128, -129, -32768, -32769, -2**31]
    groups = [["I%s:i:%d" % ("abcdefghijklmnopqrstuvwxyz"[k], v) for k, v in enumerate(ints)]]
    groups.append(["F%s:f:%s" % ("abcdefghi"[k], v) for k, v in enumerate( ["0", "-0.5", "1e-10", "1e+38", "3.4e38", "16777217", "0.1", "1234567.5", "123456.7"])])
    groups.append(["Ba:B:c,-128,127", "Bb:B:C,0,255", "Bc:B:s,-32768,32767", "Bd:B:S,0,65535", "Be:B:i,-2147483648,2147483647",
                   "Bf:B:I,0,4294967295", "Bg:B:f,0.1,-3.5e-7", "Bh:B:c", "Bi:B:f"])
    groups.append(["Aa:A:x", "Ab:A:!", "Zb:Z:", "Zc:Z:with spaces and : colons", "Hb:H:", "Hc:H:DEADBEEF", "Hd:H:00FF"])
    for g in groups:
        lines.append("\t".join(base[:0] + ["t%d_%d" % (i, len(lines))] + base[1:] + g))
    # all groups together
    lines.append("\t".join(["t%d_all" % i] + base[1:] + sum(groups, [])))
    return lines


def make_misc(i):
    if i == 0:
        return ["@HD\tVN:1.6", "u1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII", "u2\t77\t*\t0\t0\t*\t*\t0\t0\tTTTT\t!!!!\tXX:Z:q"]
    if i == 1:
        return ["u3\t4\t*\t0\t0\t*\t*\t0\t0\tN\t#"]
    if i == 2:
        return ["@SQ\tSN:c1\tLN:100", "@SQ\tSN:c2\tLN:200", "@SQ\tSN:c3\tLN:300"]
    if i == 3:
        L = 100
        return ["@SQ\tSN:c1\tLN:100000", "x\t0\tc1\t99990\t5\t%dM\t*\t0\t0\t%s\t%s" % (L, "A" * L, "I" * L)]
    return ["@SQ\tSN:c1\tLN:10", "@SQ\tSN:c1_alt\tLN:20", "y\t0\tc1_alt\t1\t5\t3M\t=\t1\t0\tACG\t***"]


cases = []
for i in range(10):
    cases.append(("se_%02d" % i, make_se(i)))
for i in range(10):
    cases.append(("pe_%02d" % i, make_pe(i)))
for i in range(4):
    cases.append(("odd_%02d" % i, make_odd(i)))
for i in range(4):
    cases.append(("tags_%02d" % i, make_tags(i)))
for i in range(5):
    cases.append(("misc_%02d" % i, make_misc(i)))
# more sequence-heavy cases: long reads and many records (several BGZF blocks of the writer)
for i in range(8):
    refs = [("big%d" % k, 10_000_000) for k in range(2)]
    lines = header(refs)
    for r in range(300 if i in (1, 5) else 30):
        L = rng.randint(100, 250)
        lines.append("\t".join(["long%d_%d" % (i, r), str(rng.choice([0, 16])), rng.choice(refs)[0], str(rng.randint(1, 9_000_000)), "60", "%dM" % L, "*", "0", "0",
                                "".join(rng.choice(SEQ) for _ in range(L)), "".join(chr(33 + rng.randint(0, 41)) for _ in range(L))] + tags(rng, 2)))
    cases.append(("long_%02d" % i, lines))

# more than 65535 CIGAR operations: BAM stores kSmN and a CG:B:I tag (SAMv1 4.2.2)
cases.append(("longcigar", ["@SQ\tSN:c1\tLN:100000", "@SQ\tSN:c2\tLN:10",
                           "lc\t0\tc1\t5\t7\t%s\t*\t0\t0\t%s\t%s\tNM:i:3" % ("1M1D" * 32800, "ACGT" * 8200, "I" * 32800)]))

# the SAM text of the real `bismark` v0.24.2 runs of the B15 oracle (TestData/Epigenetics/bismark_main_oracle.tsv.gz, kind "sam"): what `bismark --bam` pipes through `samtools view -bSh`
import gzip, os
oracle = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", "tests", "Seqeron", "Seqeron.Genomics.Tests", "TestData", "Epigenetics", "bismark_main_oracle.tsv.gz")
runs = {}
for line in gzip.open(oracle, "rt"):
    if line.startswith("#") or not line.strip():
        continue
    f = line.rstrip("\n").split("\t", 3)
    if f[1] == "sam":
        runs.setdefault(f[0], []).append(f[3])
for run_name, lines in runs.items():
    if run_name.endswith("_nohd"):
        continue  # no @SQ lines: samtools cannot make a BAM of it
    cases.append(("bismark_" + run_name, lines))

with open(sys.argv[1], "w") as out:
    for name, lines in cases:
        sam = ("\n".join(lines) + "\n").encode()
        bam = run(["samtools", "view", "--no-PG", "-b", "-"], sam)
        view = run(["samtools", "view", "--no-PG", "-h", "-"], bam)
        if name.startswith("bismark_"):
            # the SAM text of a Bismark run is stored once, in bismark_main_oracle.tsv.gz; samtools gives it back unchanged (checked here), so only the BAM is kept
            assert view == sam, name
            out.write(json.dumps({"name": name, "bam": base64.b64encode(bam).decode()}) + "\n")
            continue
        out.write(json.dumps({"name": name, "sam": sam.decode(), "bam": base64.b64encode(bam).decode(),
                              "view": view.decode()}) + "\n")
print(len(cases), "cases")
