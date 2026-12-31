#!/usr/bin/env python3
"""Real-tool oracle (apt spades 3.15.5, -t 1) for F5300-: spades.py --assembly-graph, --read-cov-threshold, --series-analysis.

Usage: python3 -I spades_p24_real.py <workdir> <out.jsonl.gz>
Inputs are generated here (seeded); every row holds the inputs and the files spades.py wrote. The .kmm index of the series
analysis is written by this script (BooPHF layout with every key in the final hash map, XXH3 from the system libxxhash), so
the library's own writer and reader are not involved in producing the expected values.
"""
import base64, collections, ctypes, gzip, json, os, random, shutil, struct, subprocess, sys


class _H(ctypes.Structure):
    _fields_ = [("low", ctypes.c_uint64), ("high", ctypes.c_uint64)]


_XX = ctypes.CDLL("libxxhash.so.0")
_XX.XXH3_128bits.restype = _H
_XX.XXH3_128bits.argtypes = [ctypes.c_char_p, ctypes.c_size_t]


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def dna(rnd, n):
    return "".join(rnd.choice("ACGT") for _ in range(n))


def make(seed, scale=1.0):
    """A chromosome and up to two plasmids sharing repeats; FR pairs of 100 bp."""
    rnd = random.Random(seed)
    repeats = [dna(rnd, rnd.choice([60, 150, 300])) for _ in range(2)]

    def mosaic(total):
        s = ""
        while len(s) < total:
            s += dna(rnd, rnd.randint(150, 900))
            if rnd.random() < .6:
                s += rnd.choice(repeats)
        return s

    genomes = [(mosaic(int(rnd.randint(2000, 4000) * scale)), rnd.choice([12, 25]), False)]
    for _ in range(rnd.randint(1, 2)):
        genomes.append((mosaic(int(rnd.randint(1100, 2000) * scale)), rnd.choice([40, 90]), rnd.random() < .8))
    err = rnd.choice([0, 0.002, 0.01])
    pairs = []
    for seq, cov, circ in genomes:
        s = seq + seq[:600] if circ else seq
        for _ in range(int(len(seq) * cov / 200)):
            i = rnd.randrange(len(s) - 350)
            f = s[i:i + rnd.randint(280, 340)]
            if rnd.random() < .5:
                f = rc(f)

            def mut(x):
                return "".join(rnd.choice("ACGT") if rnd.random() < err else c for c in x)

            pairs.append((mut(f[:100]), mut(rc(f[-100:]))))
    rnd.shuffle(pairs)
    return genomes, [p[0] for p in pairs], [p[1] for p in pairs]


def fastq(path, reads):
    with open(path, "w") as o:
        for i, r in enumerate(reads):
            o.write(f"@r{i}\n{r}\n+\n{'I' * len(r)}\n")


def spades(args, out):
    shutil.rmtree(out, ignore_errors=True)
    p = subprocess.run(["spades.py", "--only-assembler", "-t", "1", "-o", out] + args, capture_output=True, text=True, timeout=1800)
    return p.returncode


def read(path):
    return open(path).read() if os.path.exists(path) else None


NAMES = ["contigs.fasta", "scaffolds.fasta", "contigs.paths", "scaffolds.paths", "before_rr.fasta", "assembly_graph.fastg",
         "assembly_graph_with_scaffolds.gfa", "assembly_graph_after_simplification.gfa", "raw_contigs.fasta", "raw_scaffolds.fasta",
         "raw_scaffolds.paths", "hmm_statistics.txt", "domain_graph.dot"]


def outputs(out):
    return {n: read(f"{out}/{n}") for n in NAMES if os.path.exists(f"{out}/{n}")}


def perturb(rnd, gfa):
    lines = []
    for l in gfa.split("\n"):
        if l.startswith("L") and rnd.random() < 0.08:
            continue
        if l.startswith("S") and rnd.random() < 0.2:
            l = "\t".join(x if not x.startswith("KC:") else "KC:i:%d" % int(int(x[5:]) * rnd.choice([0.02, 0.3, 3])) for x in l.split("\t"))
        lines.append(l)
    return "\n".join(lines)


def graph_rows(work, rows):
    modes = [("Default", []), ("Meta", ["--meta"]), ("SingleCell", ["--sc"]), ("Isolate", ["--isolate"]), ("Plasmid", ["--plasmid"]),
             ("MetaViral", ["--metaviral"]), ("MetaViral", ["--metaviral"]), ("MetaPlasmid", ["--metaplasmid"])]
    found = collections.Counter()
    for seed in list(range(16)) + list(range(100, 160)):
        extra = seed >= 100
        mode_extra = ("MetaViral", ["--metaviral"]) if seed % 3 else ("MetaPlasmid", ["--metaplasmid"])
        if extra and found[mode_extra[0]] >= 4:
            continue
        rnd = random.Random(seed * 13 + 5)
        genomes, r1, r2 = make(seed + 5300)
        d = f"{work}/g{seed}"
        os.makedirs(f"{d}/q", exist_ok=True)
        fastq(f"{d}/r1.fq", r1)
        fastq(f"{d}/r2.fq", r2)
        k = rnd.choice([21, 33, 55])
        if spades([rnd.choice(["--meta", "--isolate", "--sc"]), "-1", f"{d}/r1.fq", "-2", f"{d}/r2.fq", "-k", str(k)], f"{d}/src"):
            continue
        gfa = read(f"{d}/src/assembly_graph_with_scaffolds.gfa")
        if rnd.random() < 0.3:
            gfa = perturb(rnd, gfa)
        with open(f"{d}/graph.gfa", "w") as o:
            o.write(gfa)
        mode, flags = mode_extra if extra else modes[seed % len(modes)]
        query = None
        args = flags + ["-1", f"{d}/r1.fq", "-2", f"{d}/r2.fq", "-k", str(k), "--assembly-graph", f"{d}/graph.gfa"]
        if not mode.startswith("Meta") or mode == "Meta":
            query = ">q1\n" + genomes[-1][0][100:400] + "\n>q2\n" + genomes[0][0][500:800] + "\n"
            with open(f"{d}/q/q.fa", "w") as o:
                o.write(query)
            args += ["--custom-hmms", f"{d}/q"]
        code = spades(args, f"{d}/ref")
        if extra:
            if not read(f"{d}/ref/contigs.fasta"):
                continue        # keep only further runs that report a sequence
            found[mode] += 1
        rows.append({"kind": "graph", "name": f"graph_{seed}_{mode}_k{k}", "mode": mode, "k": k, "r1": r1, "r2": r2, "gfa": gfa,
                     "query": query, "exit": code, "files": outputs(f"{d}/ref")})


def refusal_rows(work, rows):
    """Command lines spades.py / spades-core refuses, with the message."""
    _, r1, r2 = make(5390, 0.5)
    d = f"{work}/bad"
    os.makedirs(d, exist_ok=True)
    fastq(f"{d}/r1.fq", r1)
    fastq(f"{d}/r2.fq", r2)
    seg = dna(random.Random(1), 200)
    good = f"S\t1\t{seg}\nL\t1\t+\t1\t+\t33M\n"
    cases = [("no_links", "Default", f"S\t1\t{seg}\n", 33, "Failed to determine GFA k-mer length"),
             ("mixed_overlaps", "MetaViral", f"S\t1\t{seg}\nS\t2\t{seg}\nL\t1\t+\t2\t+\t33M\nL\t2\t+\t1\t+\t31M\n", 33, "Failed to determine GFA k-mer length"),
             ("even_k", "MetaViral", f"S\t1\t{seg}\nL\t1\t+\t1\t+\t32M\n", 33, "GFA used k-mer length must be odd"),
             ("other_k", "MetaViral", good, 21, "must match the command line settings"),
             ("plain_mode", "Plain", good, 33, "supported only for plasmid")]
    for name, mode, gfa, k, message in cases:
        with open(f"{d}/{name}.gfa", "w") as o:
            o.write(gfa)
        flags = {"MetaViral": ["--metaviral"], "Default": [], "Plain": []}[mode]
        if name == "no_links":
            flags = ["--metaviral"]
        args = flags + ["-1", f"{d}/r1.fq", "-2", f"{d}/r2.fq", "-k", str(k), "--assembly-graph", f"{d}/{name}.gfa"]
        code = spades(args, f"{d}/{name}")
        log = read(f"{d}/{name}/spades.log") or ""
        assert code != 0 and message in log, (name, code, log[-600:])
        rows.append({"kind": "refusal", "name": name, "mode": "MetaViral" if mode != "Plain" else "Default", "k": k, "r1": r1, "r2": r2, "gfa": gfa, "message": message})


def coverage_rows(work, rows):
    for seed in range(14):
        rnd = random.Random(seed * 17 + 3)
        _, r1, r2 = make(seed + 5320)
        d = f"{work}/c{seed}"
        os.makedirs(d, exist_ok=True)
        fastq(f"{d}/r1.fq", r1)
        fastq(f"{d}/r2.fq", r2)
        ks = rnd.choice(["21", "33", "21,33", "21,33,55"])
        threshold = rnd.choice([1, 2, 3, 5, 8, 12, 20])
        mode, flags = rnd.choice([("Default", []), ("Default", []), ("Meta", ["--meta"]), ("Isolate", ["--isolate"]), ("SingleCell", ["--sc"])])
        paired = mode == "Meta" or rnd.random() < 0.7
        reads = ["-1", f"{d}/r1.fq", "-2", f"{d}/r2.fq"] if paired else ["-s", f"{d}/r1.fq"]
        code = spades(flags + reads + ["-k", ks, "--read-cov-threshold", str(threshold)], f"{d}/ref")
        if code:
            continue
        plain = spades(flags + reads + ["-k", ks], f"{d}/plain")
        files = outputs(f"{d}/ref")
        rows.append({"kind": "coverage", "name": f"cov_{seed}_{mode}_k{ks}_t{threshold}", "mode": mode, "k": ks, "threshold": threshold,
                     "r1": r1, "r2": r2 if paired else None, "files": files,
                     "changes": plain != 0 or files.get("assembly_graph.fastg") != read(f"{d}/plain/assembly_graph.fastg")})


def write_index(prefix, k, sample_counts):
    """<prefix>.kmm / <prefix>.bpr in the layout spades-core deserializes (one segment, all keys in the final hash)."""
    totals = collections.defaultdict(lambda: [0] * len(sample_counts))
    for s, counts in enumerate(sample_counts):
        for kmer, c in counts.items():
            totals[kmer][s] += c
    kmers = sorted(totals)
    n, width, gamma, levels = len(kmers), (k + 31) // 32, 2.0, 25

    def leb(v):
        out = bytearray()
        while True:
            b, v = v & 0x7f, v >> 7
            out.append(b | 0x80 if v else b)
            if not v:
                return bytes(out)

    def pack(kmer):
        words = [0] * width
        for i, c in enumerate(kmer):
            words[i // 32] |= "ACGT".index(c) << (i % 32 * 2)
        return struct.pack("<%dQ" % width, *words)

    out = bytearray(leb(n))
    for i in range(n):
        out += leb(i * len(sample_counts))
    out += struct.pack("<QdiQQ", 1, gamma, levels, 0, n)
    import math
    domain = math.ceil(n * gamma)
    collision = 1.0 - ((gamma * n - 1) / (gamma * n)) ** (n - 1)
    for level in range(levels):
        size = max(64, (int(domain * collision ** level) + 63) // 64 * 64)
        out += struct.pack("<QQ", size, 1 + size // 64) + bytes(8 * (1 + size // 64)) + struct.pack("<Q", 0)
    raw = [pack(x) for x in kmers]
    out += struct.pack("<Q", n)
    for i, packed in enumerate(raw):
        h = _XX.XXH3_128bits(packed, len(packed))
        out += struct.pack("<QQQ", h.high, h.low, i)
    blob = b"".join(raw)
    out += struct.pack("<QQQQ", 0, n, len(blob), width)
    position = (len(out) + 4096 - 1 + 8) // 4096 * 4096
    out += struct.pack("<Q", position - len(out))
    out += bytes(position - len(out)) + blob
    open(prefix + ".kmm", "wb").write(out)
    open(prefix + ".bpr", "wb").write(b"".join(struct.pack("<H", c & 0xffff) for x in kmers for c in totals[x]))


def series_rows(work, rows):
    for seed in range(8):
        rnd = random.Random(seed * 19 + 1)
        genomes, r1, r2 = make(seed + 5350, 0.7)
        d = f"{work}/s{seed}"
        os.makedirs(f"{d}/out", exist_ok=True)
        fastq(f"{d}/r1.fq", r1)
        fastq(f"{d}/r2.fq", r2)
        sk = rnd.choice([21, 31, 33, 55])
        samples = rnd.choice([1, 2, 3, 5])
        min_len = rnd.choice([sk, 100, 300])
        frag = rnd.choice([150, 500, 10000])
        k = rnd.choice([21, 33, 55])
        counts = []
        for _ in range(samples):
            c = collections.Counter()
            for g, _, circ in genomes:
                depth = rnd.choice([0, 1, 3, 20, 70000 if seed % 4 == 0 else 9])
                if not depth:
                    continue
                seq = g + g[:600] if circ else g
                cut = rnd.randrange(len(seq)) if rnd.random() < .4 else len(seq)
                for i in range(cut - sk + 1):
                    if rnd.random() < 0.02:
                        continue
                    m = seq[i:i + sk]
                    c[min(m, rc(m))] += max(1, int(depth * rnd.uniform(.5, 1.6)))
            counts.append(dict(c))
        write_index(f"{d}/mult", sk, counts)
        with open(f"{d}/s.yaml", "w") as o:
            o.write(f"k: {sk}\nsample_cnt: {samples}\nkmer_mult: {d}/mult\nbin: b\nbin_prof: none\nmin_len: {min_len}\n"
                    f"edges_sqn: {d}/out/sqn\nedges_mpl: {d}/out/mpl\nedge_fragments_mpl: {d}/out/frag\nfrag_size: {frag}\n")
        code = spades(["--meta", "-1", f"{d}/r1.fq", "-2", f"{d}/r2.fq", "-k", str(k), "--series-analysis", f"{d}/s.yaml"], f"{d}/ref")
        assert code == 0, (seed, code)
        # the k-mers of a sample are stored once with their counts in input order
        rows.append({"kind": "series", "name": f"series_{seed}_k{k}_sk{sk}_n{samples}", "k": k, "sk": sk, "min_len": min_len, "frag": frag,
                     "r1": r1, "r2": r2, "samples": counts,
                     "files": {n: read(f"{d}/out/{n}") for n in ("sqn", "mpl", "frag")}})
        if seed == 0:
            rows[-1]["kmm"] = base64.b64encode(open(f"{d}/mult.kmm", "rb").read()).decode()
            rows[-1]["bpr"] = base64.b64encode(open(f"{d}/mult.bpr", "rb").read()).decode()


def main():
    work, out = os.path.abspath(sys.argv[1]), sys.argv[2]
    rows = []
    for part in (refusal_rows, coverage_rows, series_rows, graph_rows):
        part(work, rows)
        print(part.__name__, len(rows), flush=True)
    with open(out, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", compresslevel=9, mtime=0) as o:
        for r in rows:
            o.write((json.dumps(r, sort_keys=True) + "\n").encode())


if __name__ == "__main__":
    main()
