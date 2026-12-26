#!/usr/bin/env python3
"""Differential oracle: Seqeron SgaPreqc vs the installed `sga preqc` 0.10.15 (standard output, byte for byte).

Usage: sga_preqc_real_oracle.py HARNESS_DLL WORKDIR N [SEED]
Paired reads of random genomes (repeats, heterozygous sites, errors, qualities). Every fifth case uses --simple or --diploid-reference-mode. EMIT=FILE appends
the real outputs as JSON lines.
"""
import concurrent.futures, json, os, random, subprocess, sys

COMP = str.maketrans("ACGT", "TGCA")
def rc(s): return s.translate(COMP)[::-1]

def make(rng, c):
    mode = "simple" if c % 7 == 5 else "diploid" if c % 7 == 6 else "full"
    g = "".join(rng.choice("ACGT") for _ in range(rng.randrange(700, 2500)))
    if rng.random() < 0.5:
        L = rng.randrange(80, 250); a = rng.randrange(0, len(g) // 2 - L if len(g) // 2 > L else 1); g = g + g[a:a + L]
    haps = [g]
    h = list(g)
    for p in range(rng.randrange(50, 150), len(g), rng.randrange(150, 400)):
        h[p] = rng.choice([x for x in "ACGT" if x != h[p]])
    haps.append("".join(h))
    if mode == "diploid":
        return mode, [haps[0], haps[1], rc(haps[0]), rc(haps[1])][: rng.choice([2, 4])], None, ["--diploid-reference-mode"]
    L = rng.choice([80, 100, 120]); cov = rng.uniform(30, 60) if os.environ.get("HICOV") else rng.uniform(8, 14); err = rng.choice([0.002, 0.005, 0.01])
    insert = rng.randrange(L + 20, 350)
    reads, quals = [], []
    for i in range(int(len(g) * cov / L / 2) + 1):
        hap = rng.choice(haps)
        a = rng.randrange(0, len(hap) - insert + 1)
        pair = [hap[a:a + L], rc(hap[a + insert - L:a + insert])]
        if rng.random() < 0.03 and reads: pair = reads[-2:]
        for s in pair:
            s = "".join(rng.choice([x for x in "ACGT" if x != ch]) if rng.random() < err else ch for ch in s)
            reads.append(s)
            quals.append("".join(chr(33 + rng.choice([2, 10, 25, 30, 35, 40])) for _ in s))
    if rng.random() < 0.3: quals = None
    return mode, reads, quals, ["--simple"] if mode == "simple" else []

def main():
    dll, work, n = sys.argv[1], os.path.abspath(sys.argv[2]), int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    ok = bad = failed = 0
    emit = os.environ.get("EMIT")
    def real(c):
        rng = random.Random(seed * 100000 + c)
        d = os.path.join(work, f"preqc{c}"); os.makedirs(d, exist_ok=True)
        for f in os.listdir(d): os.remove(os.path.join(d, f))
        mode, reads, quals, args = make(rng, c)
        with open(d + "/reads.fa", "w") as f:
            for i, s in enumerate(reads):
                f.write(f">r{i}\n{s}\n" if quals is None else f"@r{i}\n{s}\n+\n{quals[i]}\n")
        subprocess.run(["sga", "index", "-a", "sais", "reads.fa"], cwd=d, capture_output=True, check=True)
        p = subprocess.run(["sga", "preqc"] + args + ["reads.fa"], cwd=d, capture_output=True, text=True, timeout=7000)
        print("real done", c, flush=True)
        return d, mode, reads, quals, p
    with concurrent.futures.ThreadPoolExecutor(int(os.environ.get("JOBS", "3"))) as pool:
        for d, mode, reads, quals, p in pool.map(real, range(int(os.environ.get("FIRST", "0")), n)):
            opts = {"simple": "simple=1", "diploid": "diploid=1", "full": ""}[mode]
            batch = d + "/preqc.batch"
            open(batch, "w").write(f"{d} preqc {opts}\n")
            subprocess.run(["dotnet", dll, batch], check=True, timeout=900)
            err = open(d + "/our.err").read() if os.path.exists(d + "/our.err") else ""
            if p.returncode != 0:
                failed += 1
                if not err: print("real failed", p.returncode, "ours did not", d, p.stderr[-300:], flush=True)
                continue
            ours = open(d + "/our.out").read() if not err else ""
            if ours == p.stdout:
                ok += 1
                if emit:
                    with open(emit, "a") as f:
                        f.write(json.dumps({"mode": mode, "reads": reads, "quals": quals, "out": p.stdout}, separators=(",", ":")) + "\n")
                print("EQUAL", d, mode, len(reads), flush=True)
            else:
                bad += 1
                a, b = ours.split("\n"), p.stdout.split("\n")
                i = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
                print("DIFF", d, mode, "line", i, len(a), len(b), a[i:i + 3], b[i:i + 3], err[:500], flush=True)
    print(f"preqc: equal {ok}, different {bad}, real program failed {failed}, of {n}")

main()
