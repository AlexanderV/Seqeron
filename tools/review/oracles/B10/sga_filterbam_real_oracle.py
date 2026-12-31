#!/usr/bin/env python3
"""Differential oracle: Seqeron SgaFilterBam vs `sga filterBAM` of the installed `sga` 0.10.15 (BamTools 2.5.2).

Usage: sga_filterbam_real_oracle.py HARNESS_DLL WORKDIR N [SEED] [--emit FILE] [--stress]
Every case writes its own BAM bytes (so that tag types, stored bins, padding nibbles, missing qualities, CG long CIGARs and header
text are free), optionally an ASQG graph (-a, random dovetail topology) and an FM-index (`sga index`, -p/-x). The harness runs the
port; the decompressed output BAM and the "Total ..." lines are compared byte for byte; a program abort must be an error of the port.
--emit writes the real program's results as JSON lines (test corpus).
"""
import base64, gzip, json, os, random, struct, subprocess, sys, zlib

COMP = str.maketrans("ACGT", "TGCA")
CODES = "=ACMGRSVTWYHKDBN"


def rc(s):
    return s.translate(COMP)[::-1]


def bgzf(data):
    def block(b):
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        z = c.compress(b) + c.flush()
        return (b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", len(z) + 25) + z
                + struct.pack("<II", zlib.crc32(b), len(b)))
    return b"".join(block(data[i:i + 30000]) for i in range(0, len(data), 30000)) + block(b"")


def tag(name, kind, value):
    head = name.encode() + kind.encode()
    if kind == "Z" or kind == "H":
        return head + value.encode() + b"\0"
    if kind == "A":
        return head + value.encode()
    if kind == "B":
        sub, items = value
        fmt = {"c": "b", "C": "B", "s": "h", "S": "H", "i": "i", "I": "I", "f": "f"}[sub]
        return head + sub.encode() + struct.pack("<i", len(items)) + b"".join(struct.pack("<" + fmt, x) for x in items)
    fmt = {"c": "b", "C": "B", "s": "h", "S": "H", "i": "i", "I": "I", "f": "f"}[kind]
    return head + struct.pack("<" + fmt, value)


def record(rng, name, flag, ref, pos, mapq, cigar, seq, tags, long_cigar=False):
    n = name.encode() + b"\0"
    ops = [(length << 4) | "MIDNSHP=X".index(op) for length, op in cigar]
    packed = bytearray()
    for i in range(0, len(seq), 2):
        hi = CODES.index(seq[i])
        lo = CODES.index(seq[i + 1]) if i + 1 < len(seq) else (rng.randrange(16) if rng.random() < 0.2 else 0)
        packed.append(hi << 4 | lo)
    r = rng.random()
    if r < 0.08 and seq:
        qual = b"\xff" * len(seq)
    elif r < 0.09 and seq:
        qual = bytes([222]) + bytes(rng.randrange(40) for _ in range(len(seq) - 1))
    else:
        qual = bytes(rng.randrange(0, 42) for _ in range(len(seq)))
        if qual and qual[0] == 0xFF:
            qual = b"\x10" + qual[1:]
    aux = b"".join(tags)
    if long_cigar:
        span = sum(l for l, op in cigar if op in "MDN=X")
        aux += tag("CG", "B", ("I", ops))
        ops = [(len(seq) << 4) | 4, (span << 4) | 3]
    body = struct.pack("<iiIIiiii", ref, pos, (rng.randrange(0, 40000) << 16) | (mapq << 8) | len(n), (flag << 16) | len(ops),
                       len(seq), rng.choice([-1, ref, 0]), rng.randrange(-1, 3000), rng.choice([0, 1, -1]) * rng.randrange(0, 1500))
    body += n + b"".join(struct.pack("<I", o) for o in ops) + bytes(packed) + qual + aux
    return struct.pack("<i", len(body)) + body


def header_text(rng, names, lengths):
    lines = []
    if rng.random() < 0.8:
        fields = ["VN:1.4"]
        if rng.random() < 0.6:
            fields.insert(rng.randrange(2), "SO:coordinate")
        if rng.random() < 0.2:
            fields += ["zz:custom", "GO:query"]
        lines.append("@HD\t" + "\t".join(fields))
    sq = []
    for n, l in zip(names, lengths):
        f = [f"SN:{n}", f"LN:{l}"] + rng.choice([[], [], ["M5:abc"], ["xx:1", "AS:hg", "UR:", "SP:sp"], ["yy:"]])
        rng.shuffle(f)
        sq.append("@SQ\t" + "\t".join(f))
    if rng.random() < 0.15 and sq:
        sq.append(rng.choice(sq))
    lines += sq
    for i in range(rng.choice([0, 0, 1, 3])):
        f = [f"ID:rg{rng.randrange(2)}", "SM:s", "LB:lib", "PL:ILLUMINA", "DS:d e", "CN:x", "ab:c", "PI:300", "PU:u", "DT:2020", "FO:*", "KS:A", "PG:p"]
        rng.shuffle(f)
        lines.append("@RG\t" + "\t".join(f[:rng.randrange(1, len(f))] + [f"ID:r{i % 2}"]))
    for i in range(rng.choice([0, 1, 2])):
        f = [f"ID:p{rng.randrange(3)}", "PN:bwa", "VN:0.7", "CL:bwa aln x", "PP:p0", "qq:z"]
        rng.shuffle(f)
        lines.append("@PG\t" + "\t".join(f))
    for i in range(rng.choice([0, 0, 2])):
        lines.append("@CO\tfree\ttext " + str(i))
    if rng.random() < 0.15:
        lines.insert(rng.randrange(len(lines) + 1), rng.choice(["@XX\tab:c", "junk line here", "@SQ", "", "@HD\tSO:queryname\tVN:9"]))
    r = rng.random()
    if r < 0.03:
        lines.insert(rng.randrange(len(lines) + 1), rng.choice(["@SQ\tSN:x", "@RG\tSM:q", "@PG\tPN:q", "@HD\tSO:unsorted"]))
    elif r < 0.04:
        lines.insert(rng.randrange(len(lines) + 1), rng.choice(["@SQ\tSN:x\t\tLN:5", "@PG\tID:a\tb"]))
    if rng.random() < 0.3:
        rng.shuffle(lines)
    text = "".join(l + "\n" for l in lines)
    if text and rng.random() < 0.05:
        text = text[:-1]
    if rng.random() < 0.05:
        text += "\0\0"
    return text


def overlap_record(rng, lengths, i, j):
    """A dovetail ED line between contigs i and j (random ends and orientation)."""
    o = rng.randrange(20, min(lengths[i], lengths[j], 120))
    reverse = rng.randrange(2)
    end_i = rng.random() < 0.5
    s1 = (lengths[i] - o, lengths[i] - 1) if end_i else (0, o - 1)
    end_j = end_i if reverse else not end_i
    s2 = (lengths[j] - o, lengths[j] - 1) if end_j else (0, o - 1)
    return f"ED\tctg{i} ctg{j} {s1[0]} {s1[1]} {lengths[i]} {s2[0]} {s2[1]} {lengths[j]} {reverse} 0"


def make_case(rng, case):
    ncontig = rng.choice([1, 2, 3, 3, 4, 6])
    genome = "".join(rng.choice("ACGT") for _ in range(4000))
    lengths = [rng.choice([rng.randrange(200, 1100), rng.randrange(1100, 2500), rng.randrange(2500, 4000)]) for _ in range(ncontig)]
    seqs = [genome[:l] if rng.random() < 0.5 else genome[-l:] for l in lengths]
    names = [f"ctg{i}" for i in range(ncontig)]
    use_graph = rng.random() < 0.45
    use_index = rng.random() < 0.3
    d = rng.choice([700, 700, 50, 300, 1500, 2500, 4000, 8000])
    e = rng.choice(["1", "1", "0", "0.02", "0.05", "0.5"])
    q = rng.choice([10, 10, 0, 30, 61])
    x = rng.choice([-1, 1, 3, 10, 40]) if use_index else -1

    if use_graph:
        lines = ["HT\tVN:i:1\tER:f:0\tOL:i:20\tCN:i:0\tTE:i:0"]
        lines += [f"VT\t{n}\t{s}" for n, s in zip(names, seqs)]
        for _ in range(rng.randrange(0, 3 * ncontig)):
            i, j = rng.randrange(ncontig), rng.randrange(ncontig)
            if i != j:
                lines.append(overlap_record(rng, lengths, i, j))
        if rng.random() < 0.02 and ncontig > 1:
            lines.append(f"ED\tctg0 ctg1 0 {lengths[0] - 1} {lengths[0]} 0 {lengths[0] - 1} {lengths[1]} 0 0")
        with open(os.path.join(case, "g.asqg"), "w") as f:
            f.write("\n".join(lines) + "\n")

    reads = []
    if use_index:
        for _ in range(rng.randrange(20, 200)):
            a = rng.choice([rng.randrange(0, 3900), rng.randrange(1000, 1100)])
            s = genome[a:a + rng.choice([50, 80, 100])]
            reads.append(rc(s) if rng.random() < 0.5 else s)
        with open(os.path.join(case, "reads.fa"), "w") as f:
            f.write("".join(f">r{i}\n{s}\n" for i, s in enumerate(reads)))

    body = []

    def one(name, contig, flag):
        length = rng.choice([1, 2, 35, 36, 50, 76, 100])
        bases_from = rng.randrange(0, 3900)
        seq = genome[bases_from:bases_from + length]
        if rng.random() < 0.5:
            seq = rc(seq)
        if rng.random() < 0.05:
            seq = seq[:-1] + rng.choice("NRY=") if seq else seq
        if rng.random() < 0.03:
            seq = ""
        length = len(seq) or length
        r = rng.random()
        if r < 0.75 or length < 10:
            cigar = [(length, "M")]
        else:
            k = rng.randrange(1, length - 5)
            cigar = rng.choice([
                [(k, "S"), (length - k, "M")], [(length - k, "M"), (k, "S")], [(k, "M"), (3, "I"), (length - k - 3, "M")],
                [(k, "M"), (7, "D"), (length - k, "M")], [(k, "="), (2, "X"), (length - k - 2, "M")], [(4, "H"), (k, "M"), (500, "N"), (length - k, "M")],
                [(k, "M"), (2, "P"), (length - k, "M")], [(length, "S")], []])
        span = sum(l for l, op in cigar if op in "MDN=X")
        clen = lengths[contig]
        where = rng.random()
        if where < 0.45:
            pos = rng.randrange(500, max(501, clen - 500 - span))
        elif where < 0.6:
            pos = rng.choice([499, 500, 501, clen - span - 501, clen - span - 500, clen - span - 499])
        else:
            pos = rng.randrange(0, max(1, clen - span + 1))
        pos = max(0, min(pos, clen - 1))
        if rng.random() < 0.02:
            pos = rng.choice([16384, 131072, 1048576]) * rng.choice([1, 2])
        mapq = rng.choice([60, 60, 60, 37, 30, 29, 10, 9, 0, 255])
        tags = []
        if rng.random() < 0.3:
            tags.append(tag("XA", "Z", "ctg0,+5,50M,1;"))
        if rng.random() < 0.1:
            tags.append(tag("BC", "B", (rng.choice("cCsSiIf"), [1, 2, 3])))
        if rng.random() < 0.6:
            kind = rng.choice("cCsSiIAf" if rng.random() < 0.97 else "Z")
            value = rng.choice([0, 1, 2, 5, 20, 100])
            if kind == "A":
                tags.append(tag("NM", "A", rng.choice(" !0~")))
            elif kind == "Z":
                tags.append(tag("NM", "Z", "5"))
            else:
                if kind in "csi" and rng.random() < 0.1:
                    value = -3
                tags.append(tag("NM", kind, value))
        if rng.random() < 0.2:
            tags.append(tag("AS", "i", 70000))
        long_cigar = rng.random() < 0.02 and len(cigar) > 0 and len(seq) > 0
        return record(rng, name, flag, contig, pos, mapq, cigar, seq, tags, long_cigar)

    abort_names = rng.random() < 0.02
    for p in range(rng.choice([0, 1, 3, 10, 30, 80])):
        i = rng.randrange(ncontig)
        j = i if rng.random() < 0.4 else rng.randrange(ncontig)
        f1, f2 = 1 | 64, 1 | 128
        f1 |= rng.choice([0, 16])
        f2 |= rng.choice([0, 16])
        if rng.random() < 0.05:
            f1 |= 4
        if rng.random() < 0.05:
            f2 |= 4
        if rng.random() < 0.05:
            f2 |= 2048
        name = f"pair{p}"
        body.append(one(name, i, f1))
        if rng.random() < 0.06:
            body.append(one(name, i, f1 | 256))
        body.append(one(name + ("x" if abort_names and p == 0 else ""), j, f2))
    if rng.random() < 0.1:
        body.append(one("odd", 0, 65))

    text = header_text(rng, names, lengths).encode("latin-1")
    data = b"BAM\x01" + struct.pack("<i", len(text)) + text + struct.pack("<i", ncontig)
    for n, l in zip(names, lengths):
        data += struct.pack("<i", len(n) + 1) + n.encode() + b"\0" + struct.pack("<i", l)
    data += b"".join(body)
    with open(os.path.join(case, "a.bam"), "wb") as f:
        f.write(bgzf(data))
    return [d, e, q, x, int(use_graph), int(use_index)], reads


def make_stress_case(rng, case):
    """Pairs that pass the read filters: graph walks between two contigs, deep 31-mers, one CIGAR of more than 65535 operations."""
    ncontig = rng.choice([2, 3, 4, 6])
    genome = "".join(rng.choice("ACGT") for _ in range(4000))
    lengths = [rng.randrange(1100, 4000) for _ in range(ncontig)]
    names = [f"ctg{i}" for i in range(ncontig)]
    use_graph = rng.random() < 0.7
    use_index = not use_graph or rng.random() < 0.3
    d = rng.choice([1100, 1500, 2000, 2500, 3500, 5000, 9000])
    x = rng.choice([1, 3, 8, 20]) if use_index else -1
    reads = []
    if use_graph:
        lines = ["HT\tVN:i:1\tER:f:0\tOL:i:20\tCN:i:0\tTE:i:0"] + [f"VT\t{n}\t{genome[:l]}" for n, l in zip(names, lengths)]
        for _ in range(rng.randrange(ncontig - 1, 4 * ncontig)):
            i, j = rng.sample(range(ncontig), 2)
            lines.append(overlap_record(rng, lengths, i, j))
        with open(os.path.join(case, "g.asqg"), "w") as f:
            f.write("\n".join(lines) + "\n")
    if use_index:
        deep = rng.randrange(0, 1500)
        reads = [genome[a:a + 100] for a in range(0, 3900, 37)] + [genome[deep:deep + 60]] * rng.randrange(1, 30)
        reads = [rc(s) if rng.random() < 0.5 else s for s in reads]
        with open(os.path.join(case, "reads.fa"), "w") as f:
            f.write("".join(f">r{i}\n{s}\n" for i, s in enumerate(reads)))
    body = []
    big = rng.random() < 0.04
    for p in range(rng.randrange(20, 80)):
        i, j = rng.sample(range(ncontig), 2)
        long_pair = big and p == 0                 # one contig, both forward: passes the orientation and contig-end filters
        for k, contig in enumerate((i, i if long_pair else j)):
            flag = (64 if k == 0 else 128) | 1 | (0 if long_pair else rng.choice([0, 16]))
            a = rng.randrange(0, 3900)
            seq = genome[a:a + 76]
            seq = rc(seq) if rng.random() < 0.5 else seq
            cigar = [(len(seq), "M")]
            long_cigar = False
            if long_pair and k == 0:
                seq = "A" * 66000
                cigar = [(1, "M"), (1, "I")] * 33000
                long_cigar = True
            pos = rng.randrange(500, max(501, lengths[contig] - 580))
            body.append(record(rng, f"p{p}", flag, contig, pos, 60, cigar, seq, [], long_cigar))
    text = "".join(f"@SQ\tSN:{n}\tLN:{l}\n" for n, l in zip(names, lengths)).encode()
    data = b"BAM\x01" + struct.pack("<i", len(text)) + text + struct.pack("<i", ncontig)
    for n, l in zip(names, lengths):
        data += struct.pack("<i", len(n) + 1) + n.encode() + b"\0" + struct.pack("<i", l)
    with open(os.path.join(case, "a.bam"), "wb") as f:
        f.write(bgzf(data + b"".join(body)))
    return [d, "1", 10, x, int(use_graph), int(use_index)], reads


def run_real(case, opts):
    d, e, q, x, use_graph, use_index = opts
    cmd = ["sga", "filterBAM", "-d", str(d), "-e", e, "-q", str(q), "-x", str(x), "-o", "real.bam"]
    if use_graph:
        cmd += ["-a", "g.asqg"]
    if use_index:
        subprocess.run(["sga", "index", "-t", "1", "reads.fa"], cwd=case, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        cmd += ["-p", "reads"]
    p = subprocess.run(cmd + ["a.bam"], cwd=case, capture_output=True, timeout=300)
    if p.returncode != 0:
        return "ERROR", b""
    out = p.stdout.decode("latin-1")
    return out[out.index("Total pairs:"):], gzip.open(os.path.join(case, "real.bam")).read()


def main():
    args = sys.argv[1:]
    emit = None
    if "--emit" in args:
        i = args.index("--emit")
        emit = args[i + 1]
        del args[i:i + 2]
    make = make_case
    if "--stress" in args:
        args.remove("--stress")
        make = make_stress_case
    harness, work, n = args[0], args[1], int(args[2])
    seed = int(args[3]) if len(args) > 3 else 1
    cases, batch = [], []
    for i in range(n):
        rng = random.Random(seed * 1_000_003 + i)
        case = os.path.abspath(os.path.join(work, f"c{i}"))
        os.makedirs(case, exist_ok=True)
        opts, reads = make(rng, case)
        cases.append((case, opts, reads))
        batch.append(f"{case} fb {' '.join(map(str, opts))}\n")
    batch_file = os.path.join(work, "batch.txt")
    with open(batch_file, "w") as f:
        f.writelines(batch)
    subprocess.run(["dotnet", harness, batch_file], check=True)

    bad, errors, totals, corpus = [], 0, [0] * 9, []
    for case, opts, reads in cases:
        report, data = run_real(case, opts)
        ours = open(os.path.join(case, "our.out")).read()
        if report == "ERROR":
            errors += 1
            same = ours.startswith("ERROR")
            what = "abort"
        else:
            mine = gzip.open(os.path.join(case, "our.bam")).read() if not ours.startswith(("ERROR", "EXC")) else b""
            same = ours == report and mine == data
            what = "report" if ours != report else "bam"
            totals = [a + int(l.split(": ")[1]) for a, l in zip(totals, report.strip().split("\n"))]
        if not same:
            bad.append((case, opts, what, report, ours[:400]))
        corpus.append({
            "bam": base64.b64encode(open(os.path.join(case, "a.bam"), "rb").read()).decode(),
            "asqg": open(os.path.join(case, "g.asqg")).read() if opts[4] else None,
            "reads": reads if opts[5] else None,
            "opts": opts, "report": report, "out": base64.b64encode(data).decode()})
    print(f"cases {n}: equal {n - len(bad)}, different {len(bad)}; aborts {errors}")
    print("total written unmapped distance error quality depth orientation end:", *totals)
    for b in bad[:6]:
        print(b)
    if emit:
        with open(emit, "a") as f:
            for c in corpus:
                f.write(json.dumps(c, separators=(",", ":")) + "\n")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
