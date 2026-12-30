#!/usr/bin/env python3
"""R6-A1 oracle: `macs3 callpeak -f BAM | BAMPE` (3.1.0) and `macs3 filterdup -f BAM | BAMPE` on BAM files made by samtools.

Usage: macs3_bam_input_oracle.py OUT.jsonl   (needs macs3 3.1.0 and samtools on PATH; runs in a scratch directory)
Each row: name, format, args, bam_t and bam_c (base64; null without control) of treatment and control, the tag size macs3 reports (tsize),
d, the tag / fragment totals (t, c), the narrowPeak rows (';'-joined, ','-separated fields) and the 5' end of every read / fragment
`filterdup --keep-dup all` writes (chrom:position:strand, or chrom:left:right for BAMPE; sorted).
"""
import base64, json, os, random, re, shutil, subprocess, sys, tempfile

rng = random.Random(20261230)
SEQ = "ACGT"


def seq(n):
    return "".join(rng.choice(SEQ) for _ in range(n))


def header(suffix=""):
    return ["@HD\tVN:1.6\tSO:unsorted"] + ["@SQ\tSN:%s%s\tLN:100000" % (c, suffix) for c in ("chr1", "chr2")]


CIGARS = [("36M", 36, 36), ("30M2D6M", 36, 38), ("10M1I25M", 36, 36), ("5S31M", 36, 31), ("12M50N24M", 36, 86), ("3M1D3M2I28M", 36, 35), ("2S30M4S", 36, 30), ("7M1X28M", 36, 36), ("36=", 36, 36)]


def positions(n_bg, peaks, L, rl, frag):
    out = []
    for _ in range(n_bg):
        out.append((rng.randrange(0, L), rng.random() < 0.5))
    for c, h in peaks:
        for _ in range(h):
            mid = int(rng.gauss(c, 40))
            rev = rng.random() < 0.5
            out.append((mid + frag // 2 if rev else mid - frag // 2, rev))
    for _ in range(int(len(out) * 0.05)):
        out.append(rng.choice(out))
    rng.shuffle(out)
    return out


def se_sam(suffix="", noseq_after=None, junk_first=0, ratio=1.0, nbg=500):
    lines = header(suffix)
    n = 0
    for k in range(junk_first):  # records that macs3 skips but BAMParser.tsize still averages (first 10 records of the file)
        lines.append("\t".join(["junk%d" % k, str(rng.choice([4, 256, 512, 2048, 4 + 1])), "*" if k % 2 else "chr1" + suffix, "0" if k % 2 else "50", "0", "*", "*", "0", "0",
                                seq(50), "I" * 50]))
    for chrom in ("chr1", "chr2"):
        peaks = [(int((i + 0.5) * 60000 / 8) + rng.randint(-200, 200), max(1, int(rng.randint(10, 60) * ratio))) for i in range(8)]
        for five, rev in positions(int(nbg * ratio), peaks, 60000, 36, 150):
            cig, ql, rl = rng.choice(CIGARS)
            pos = max(1, five - rl + 1) if rev else max(1, five + 1)
            flag = 16 if rev else 0
            r = rng.random()
            sq = seq(ql)
            if r < 0.04: flag |= 256
            elif r < 0.07: flag |= 2048
            elif r < 0.09: flag |= 512
            elif r < 0.12: flag |= 1024  # duplicate flag does not filter
            elif r < 0.14: flag = 4
            elif r < 0.16: flag = 1 | 64 | 2 | 32 if not rev else 1 | 128 | 2 | 16
            elif r < 0.17: flag = 1 | 8 | 64
            n += 1
            s, q = sq, "".join(chr(33 + rng.randint(2, 40)) for _ in range(ql))
            if noseq_after is not None and n > noseq_after and rng.random() < 0.1:
                s, q = "*", "*"
                cig = "%dM" % rl if "S" in cig or "I" in cig else cig
            lines.append("\t".join(["rd%d" % n, str(flag), chrom + suffix, str(pos), "60", cig, "*", "0", "0", s, q]))
    # unmapped without a reference (refID -1)
    for k in range(10):
        lines.append("\t".join(["un%d" % k, "4", "*", "0", "0", "*", "*", "0", "0", seq(36), "I" * 36]))
    return "\n".join(lines) + "\n"


def pe_sam(suffix="", n=800, ratio=1.0):
    out = header(suffix)

    def rec(nm, flag, ch, pos, nx, pn, tl, cig="36M"):
        out.append("\t".join([nm, str(flag), ch + (suffix if ch != "*" else ""), str(pos), "60", cig, nx, str(pn), str(tl), seq(36), "*"]))

    i = 0
    for chrom in ("chr1", "chr2"):
        peaks = [(int((k + 0.5) * 60000 / 8) + rng.randint(-200, 200), max(1, int(rng.randint(10, 60) * ratio))) for k in range(8)]
        for five, rev in positions(int(n * ratio // 2), peaks, 60000, 36, 150):
            i += 1
            fl = rng.randint(90, 260)
            left = max(0, five - fl // 2)
            right = left + fl - 36
            junk = rng.random()
            if junk < 0.04: rec("q%d" % i, 77, "*", 0, "*", 0, 0); rec("q%d" % i, 141, "*", 0, "*", 0, 0); continue
            if junk < 0.07: rec("q%d" % i, 65, chrom, left + 1, "=", right + 1, fl); rec("q%d" % i, 129, chrom, right + 1, "=", left + 1, -fl); continue
            if junk < 0.10: rec("q%d" % i, 1 + 2 + 8 + 64, chrom, left + 1, "=", 0, 0); continue
            if junk < 0.13: rec("q%d" % i, 256 + 1 + 2 + 64 + 32, chrom, left + 1, "=", right + 1, fl)
            if junk < 0.15: rec("q%d" % i, 2048 + 1 + 2 + 64 + 32, chrom, left + 1, "=", right + 1, fl)
            dup = 1024 if rng.random() < 0.05 else 0
            if rev:
                rec("q%d" % i, 1 + 2 + 16 + 64 + dup, chrom, right + 1, "=", left + 1, -fl); rec("q%d" % i, 1 + 2 + 32 + 128, chrom, left + 1, "=", right + 1, fl)
            else:
                rec("q%d" % i, 1 + 2 + 32 + 64 + dup, chrom, left + 1, "=", right + 1, fl); rec("q%d" % i, 1 + 2 + 16 + 128, chrom, right + 1, "=", left + 1, -fl)
    return "\n".join(out) + "\n"


def to_bam(sam):
    return subprocess.run(["samtools", "view", "--no-PG", "-b", "-"], input=sam.encode(), capture_output=True, check=True).stdout


def run(rows, name, fmt, args, sam_t, sam_c):
    d = tempfile.mkdtemp()
    try:
        paths = {}
        for tag, sam in (("t", sam_t), ("c", sam_c)):
            if sam is not None:
                paths[tag] = os.path.join(d, tag + ".bam")
                open(paths[tag], "wb").write(to_bam(sam))
        cmd = ["macs3", "callpeak", "-t", paths["t"], "-f", fmt, "-n", "x", "--outdir", d] + args.split()
        if "c" in paths:
            cmd += ["-c", paths["c"]]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            raise SystemExit(name + r.stderr[-3000:])
        m = re.search(r"tag size is determined as (\d+) bps|fragment size is determined as (\d+) bps", r.stderr)
        tsize = (m.group(1) or m.group(2)) if m else "-"
        info = {}
        for l in open(os.path.join(d, "x_peaks.xls")):
            if l.startswith("# d = "): info["d"] = l.split("=")[1].strip()
            if "after filtering in treatment" in l or "total tags in treatment" in l or "total fragments in treatment" in l: info["t"] = l.split(":")[1].strip()
            if "after filtering in control" in l or "total tags in control" in l or "total fragments in control" in l: info["c"] = l.split(":")[1].strip()
        peaks = [l.rstrip("\n").replace("\t", ",") for l in open(os.path.join(d, "x_peaks.narrowPeak"))]
        r = subprocess.run(["macs3", "filterdup", "-i", paths["t"], "-f", fmt, "--keep-dup", "all", "-g", "200000", "-o", os.path.join(d, "f.bed")], capture_output=True, text=True)
        if r.returncode:
            raise SystemExit(name + r.stderr[-3000:])
        ends = []
        for l in open(os.path.join(d, "f.bed")):
            f = l.rstrip("\n").split("\t")
            ends.append("%s:%s:%s" % (f[0], f[1], f[2]) if len(f) == 3 else "%s:%s:%s" % (f[0], f[2] if f[5] == "-" else f[1], f[5]))
        ends.sort()
        rows.append({"name": name, "format": fmt, "args": args, "bam_t": base64.b64encode(open(paths["t"], "rb").read()).decode(),
                     "bam_c": base64.b64encode(open(paths["c"], "rb").read()).decode() if "c" in paths else None,
                     "tsize": tsize, "d": info["d"], "t": info["t"], "c": info.get("c", "0"), "narrowPeak": ";".join(peaks), "ends": ";".join(ends)})
        print(name, tsize, info, len(peaks), len(ends))
    finally:
        shutil.rmtree(d, ignore_errors=True)


rows = []
G = "-g 200000 --nomodel --extsize 150"
run(rows, "bam_se_cigars_flags", "BAM", G, se_sam(), se_sam(ratio=0.8))
run(rows, "bam_se_no_control", "BAM", G, se_sam(), None)
run(rows, "bam_se_fa_names", "BAM", G, se_sam(".fa", nbg=200), None)
run(rows, "bam_se_junk_first_records", "BAM", G, se_sam(junk_first=10, nbg=200), None)
run(rows, "bam_se_noseq", "BAM", G, se_sam(noseq_after=15, nbg=300), se_sam(noseq_after=15, nbg=200))
run(rows, "bampe_flags", "BAMPE", "-g 200000", pe_sam(), pe_sam(ratio=0.8))
run(rows, "bampe_fa_names", "BAMPE", "-g 200000", pe_sam(".fa", n=400), None)


def hmmratac_row(rows):
    """`macs3 hmmratac -f BAMPE` on the BAM of the BEDPE fragments of the hmmratac oracle (dataset A of macs3_hmmratac_simulate.py)."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", "tests", "Seqeron", "Seqeron.Genomics.Tests", "TestData", "Epigenetics"))
    import macs3_hmmratac_simulate as sim
    py = random.Random(20261225)
    base = sim.simulate(2, [("chr10", 40000), ("chr2", 30000)], 7, 500)
    base += py.sample(base, 120)
    py.shuffle(base)
    lines = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr10\tLN:40000", "@SQ\tSN:chr2\tLN:30000"]
    for i, (c, l, r) in enumerate(base):
        fl = r - l
        left, right = l + 1, max(l + 1, r - 20 + 1)
        lines.append("\t".join(["f%d" % i, "99", c, str(left), "60", "20M", "=", str(right), str(fl), seq(20), "I" * 20]))
        lines.append("\t".join(["f%d" % i, "147", c, str(right), "60", "20M", "=", str(left), str(-fl), seq(20), "I" * 20]))
    d = tempfile.mkdtemp()
    try:
        path = os.path.join(d, "t.bam")
        open(path, "wb").write(to_bam("\n".join(lines) + "\n"))
        r = subprocess.run(["macs3", "hmmratac", "-i", path, "-f", "BAMPE", "-n", "h", "--outdir", d, "-l", "3", "-u", "30"], capture_output=True, text=True)
        if r.returncode:
            raise SystemExit("hmmratac" + r.stderr[-3000:])
        narrow = open(os.path.join(d, "h_accessible_regions.narrowPeak")).read().splitlines()
        rows.append({"name": "hmmratac_bampe", "format": "BAMPE", "args": "-l 3 -u 30", "bam_t": base64.b64encode(open(path, "rb").read()).decode(),
                     "bam_c": None, "tsize": "-", "d": "-", "t": str(len(base)), "c": "0", "narrowPeak": ";".join(x.replace("\t", ",") for x in narrow), "ends": ""})
        print("hmmratac_bampe", len(base), len(narrow))
    finally:
        shutil.rmtree(d, ignore_errors=True)


hmmratac_row(rows)
with open(sys.argv[1], "w") as out:
    for r in rows:
        out.write(json.dumps(r) + "\n")
print(len(rows), "cases")
