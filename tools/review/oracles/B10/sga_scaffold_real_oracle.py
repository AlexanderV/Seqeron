#!/usr/bin/env python3
"""Differential oracle: Seqeron SgaScaffold / SgaScaffoldToFasta vs the installed `sga scaffold` / `sga scaffold2fasta` 0.10.15.

Usage: sga_scaffold_real_oracle.py HARNESS_DLL WORKDIR N [SEED]
Per case: a random genome is cut into contigs (gaps and overlaps, both strands, small bridge contigs, alternative alleles); ABySS-format distance
estimates (noisy, conflicting, spurious links), an A-statistic file and the contig string graph (ASQG) are written; `sga scaffold` and the port must write
the same .scaf, and `sga scaffold2fasta` (-f or -a, every -g mode, --use-overlap) the same FASTA. EMIT=FILE appends the real outputs as JSON lines.
"""
import json, os, random, subprocess, sys

COMP = str.maketrans("ACGT", "TGCA")
def rc(s): return s.translate(COMP)[::-1]
def dna(rng, n): return "".join(rng.choice("ACGT") for _ in range(n))

def make(rng):
    k = rng.randrange(25, 45)
    genome = dna(rng, rng.randrange(1500, 6000))
    if rng.random() < 0.3:
        L = rng.randrange(100, 300); a = rng.randrange(0, len(genome) // 2); b = rng.randrange(len(genome) // 2, len(genome) - L)
        genome = genome[:b] + genome[a:a + L] + genome[b + L:]
    # tiling of the genome: pieces that overlap the next one by k
    pieces, pos = [], 0
    while pos < len(genome) - k - 10:
        L = rng.randrange(k + 10, 200) if rng.random() < 0.45 else rng.randrange(200, 500)
        pieces.append([pos, min(len(genome), pos + L)])
        pos = pieces[-1][1] - k
    nodes, edges = [], []   # node: (id, seq, forward) ; chain[i] = list of node indices for piece i
    chain = []
    for i, (a, b) in enumerate(pieces):
        fwd = rng.random() < 0.5
        seq = genome[a:b]
        variants = [seq]
        if len(seq) < 200 and len(seq) > 2 * k + 6 and rng.random() < 0.35:
            p = rng.randrange(k + 1, len(seq) - k - 1)
            variants.append(seq[:p] + rng.choice([c for c in "ACGT" if c != seq[p]]) + seq[p + 1:])
        ids = []
        for v in variants:
            ids.append(len(nodes))
            nodes.append((f"contig-{len(nodes)}", v if fwd else rc(v), fwd, i))
        chain.append(ids)
    order = list(range(len(nodes))); rng.shuffle(order)
    names = {n: f"contig-{order[n]}" for n in range(len(nodes))}
    for i in range(len(chain) - 1):
        if rng.random() < 0.05: continue
        for x in chain[i]:
            for y in chain[i + 1]:
                sx, sy = nodes[x][1], nodes[y][1]; lx, ly = len(sx), len(sy)
                cx = (lx - k, lx - 1) if nodes[x][2] else (0, k - 1)
                cy = (0, k - 1) if nodes[y][2] else (ly - k, ly - 1)
                edges.append((names[x], names[y], cx, lx, cy, ly, int(nodes[x][2] != nodes[y][2])))
    seqs = {names[n]: nodes[n][1] for n in range(len(nodes))}
    asqg = "HT\tVN:i:1\tER:f:0\tOL:i:%d\tCN:i:0\tTE:i:0\n" % k
    for n in sorted(seqs, key=lambda s: int(s.split("-")[1])): asqg += f"VT\t{n}\t{seqs[n]}\n"
    for x, y, cx, lx, cy, ly, comp in edges:
        asqg += f"ED\t{x} {y} {cx[0]} {cx[1]} {lx} {cy[0]} {cy[1]} {ly} {comp} -1\n"

    # distance estimates between long pieces
    long_pieces = [i for i, c in enumerate(chain) if len(nodes[c[0]][1]) >= 150]
    def records(links):
        out = ""
        for n in sorted(seqs, key=lambda s: int(s.split("-")[1])):
            if n not in links: continue
            out += n + "".join(" " + r for r in links[n][0]) + " ;" + "".join(" " + r for r in links[n][1]) + "\n"
        return out
    def linkset(p_link, reach):
        links = {}
        def add(x, y, dist, sd, reverse_x_is_down):
            fx, fy = nodes[x][2], nodes[y][2]
            comp = "+" if fx == fy else "-"
            npairs = rng.randrange(3, 40)
            # x -> y lies downstream in the genome
            links.setdefault(names[x], ([], []))[0 if fx else 1].append(f"{names[y]}{comp},{dist},{npairs},{sd}")
            if rng.random() < 0.9:
                links.setdefault(names[y], ([], []))[1 if fy else 0].append(f"{names[x]}{comp},{dist},{npairs},{sd}")
        for a in range(len(long_pieces)):
            for b in range(a + 1, min(len(long_pieces), a + 1 + reach)):
                if rng.random() > p_link: continue
                i, j = long_pieces[a], long_pieces[b]
                x, y = chain[i][0], rng.choice(chain[j])
                gap = pieces[j][0] - pieces[i][1]
                noise = rng.choice([0, 0, 0, 1, 3, 10, 30, 150])
                dist = gap + rng.randrange(-noise, noise + 1)
                if dist <= -len(nodes[y][1]) + 1: continue
                add(x, y, dist, rng.choice(["1", "2.5", "5", "8.3", "17.4", "40", "0.5"]), True)
        for _ in range(rng.choice([0, 0, 1, 2, 4])):   # spurious links
            if len(long_pieces) < 3: break
            i, j = rng.sample(long_pieces, 2)
            add(chain[i][0], chain[j][0], rng.randrange(-20, 600), rng.choice(["5", "20"]), True)
        return links
    pe = records(linkset(rng.choice([1.0, 0.9, 0.7]), rng.choice([1, 2, 3])))
    mp = records(linkset(0.5, rng.choice([2, 4]))) if rng.random() < 0.4 else None
    astat = None
    if rng.random() < 0.6:
        astat = ""
        for n, s in seqs.items():
            cn = rng.choice([1.0, 1.0, 1.0, 0.9, 0.6, 0.4, 2.0])
            a = rng.choice([50.0, 40.0, 30.0, 25.0, 15.0, -5.0] if rng.random() < 0.3 else [50.0])
            astat += f"{n}\t{len(s)}\t{len(s)//10}\t{len(s)//12}\t{cn}\t{a}\n"
    contigs = "".join(f">{n}\n{seqs[n]}\n" for n in sorted(seqs, key=lambda s: int(s.split("-")[1])))
    opts, args = {}, []
    def opt(name, sw, val=None):
        opts[name] = 1 if val is None else val
        args.extend([sw] if val is None else [sw, str(val)])
    if rng.random() < 0.7: opt("m", "-m", rng.choice([100, 150, 200, 300]))
    if rng.random() < 0.25: opt("s", "-s", rng.choice([10, 50, 500, 5000]))
    if rng.random() < 0.2: opt("strict", "--strict")
    if rng.random() < 0.2: opt("rc", "--remove-conflicting")
    if astat is not None:
        opts["astat"] = 1; args.extend(["-a", "astat.txt"])
        if rng.random() < 0.3: opt("u", "-u", rng.choice([10, 26, 45]))
        if rng.random() < 0.3: opt("c", "-c", rng.choice([0.3, 0.7, 1.5]))
    f_opts, f_args = {}, []
    def fopt(name, sw, val=None):
        f_opts[name] = 1 if val is None else val
        f_args.extend([sw] if val is None else [sw, str(val)])
    use_asqg = rng.random() < 0.65
    if use_asqg:
        f_opts["asqg"] = 1; f_args.extend(["-a", "graph.asqg"])
        if rng.random() < 0.7:
            mode = rng.choice(["best-any", "best-unique", "unique", "none"])
            f_opts["g"] = mode.replace("-", ""); f_args.extend(["-g", mode])
        if rng.random() < 0.4: fopt("d", "-d", rng.choice([1, 2, 5, 10]))
    else:
        f_args.extend(["-f", "contigs.fa"])
    if rng.random() < 0.5: fopt("ov", "--use-overlap")
    if rng.random() < 0.3: fopt("gap", "--min-gap-length", rng.choice([1, 5, 50]))
    if rng.random() < 0.2: fopt("ns", "--no-singleton")
    if rng.random() < 0.3: fopt("wu", "--write-unplaced")
    if rng.random() < 0.4: fopt("wn", "--write-names")
    if rng.random() < 0.3: fopt("m", "-m", rng.choice([1, 100, 400]))
    return dict(contigs=contigs, pe=pe, mp=mp, astat=astat, asqg=asqg, opts=opts, args=args, f_opts=f_opts, f_args=f_args)

def read(p): return open(p).read() if os.path.exists(p) else ""

def main():
    dll, work, n = sys.argv[1], os.path.abspath(sys.argv[2]), int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    cases, batch = [], []
    for c in range(n):
        rng = random.Random(seed * 100000 + c)
        d = os.path.join(work, f"scaf{c}"); os.makedirs(d, exist_ok=True)
        for f in os.listdir(d): os.remove(os.path.join(d, f))
        k = make(rng)
        for name, key in (("contigs.fa", "contigs"), ("pe.de", "pe"), ("mp.de", "mp"), ("astat.txt", "astat"), ("graph.asqg", "asqg")):
            if k[key] is not None: open(f"{d}/{name}", "w").write(k[key])
        cmd = ["sga", "scaffold"] + k["args"] + ["--pe", "pe.de"] + (["--mate-pair", "mp.de"] if k["mp"] is not None else []) + ["-o", "real.scaf", "contigs.fa"]
        try:
            p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=60)
            rcode = p.returncode
        except subprocess.TimeoutExpired:
            rcode = -999
        batch.append(f"{d} scaffold " + " ".join(f"{a}={b}" for a, b in k["opts"].items()))
        d2 = os.path.join(work, f"s2f{c}"); os.makedirs(d2, exist_ok=True)
        for f in os.listdir(d2): os.remove(os.path.join(d2, f))
        frc = None
        if rcode == 0:
            scaf = read(f"{d}/real.scaf")
            open(f"{d2}/in.scaf", "w").write(scaf)
            open(f"{d2}/contigs.fa", "w").write(k["contigs"]); open(f"{d2}/graph.asqg", "w").write(k["asqg"])
            try:
                q = subprocess.run(["sga", "scaffold2fasta"] + k["f_args"] + ["-o", "real.fa", "in.scaf"], cwd=d2, capture_output=True, text=True, timeout=60)
                frc = q.returncode
            except subprocess.TimeoutExpired:
                frc = -999
            batch.append(f"{d2} s2f " + " ".join(f"{a}={b}" for a, b in k["f_opts"].items()))
        cases.append((d, d2, k, rcode, frc))
    open(work + "/scaf.batch", "w").write("\n".join(batch) + "\n")
    subprocess.run(["dotnet", dll, work + "/scaf.batch"], check=True, timeout=900)
    res = {"scaffold": [0, 0, 0], "s2f": [0, 0, 0]}
    emit = os.environ.get("EMIT"); emitted = []
    for d, d2, k, rcode, frc in cases:
        same_all = True
        for tag, dd, code, out in (("scaffold", d, rcode, "real.scaf"), ("s2f", d2, frc, "real.fa")):
            if code is None: continue
            err = read(dd + "/our.err")
            if code != 0:
                res[tag][2] += 1; same_all = False
                if not err: print("real failed", code, ", ours did not:", dd)
                continue
            if not err and read(dd + "/our.out") == read(f"{dd}/{out}"):
                res[tag][0] += 1
            else:
                res[tag][1] += 1; same_all = False
                if res[tag][1] <= 5: print("DIFF", dd, k["args"] if tag == "scaffold" else k["f_args"], err[:600])
        if emit and same_all and len(emitted) < int(os.environ.get("EMIT_N", "25")) and len(k["contigs"]) < 5000:
            e = {x: k[x] for x in ("contigs", "pe", "mp", "astat", "asqg", "opts", "f_opts")}
            e["scaf"] = read(d + "/real.scaf"); e["fasta"] = read(d2 + "/real.fa")
            if "asqg" not in k["f_opts"]: e["asqg"] = None
            emitted.append(e)
    if emit:
        with open(emit, "a") as f:
            for e in emitted: f.write(json.dumps(e, separators=(",", ":")) + "\n")
    for t, (eq, df, fl) in res.items():
        print(f"{t}: equal {eq}, different {df}, real program failed {fl}")

if __name__ == "__main__":
    main()
