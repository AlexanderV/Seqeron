#!/usr/bin/env python3
"""End-to-end check of FindPointMutationsInReads / FindAntibioticResistanceGenesInReads against ResFinder 4.7.3 with
read input and KMA 1.4.14 (B17 WP22).

    python3 -I kma_resfinder_oracle.py resfinder_python pointfinder_db resfinder_db [work_dir] [seed] [cases] [-v] [--nanopore]

resfinder_python: the interpreter of a virtualenv with ``resfinder==4.7.3``, run unmodified as
``python -I -m resfinder -ifq r1.fq [r2.fq] -s <species> -c -acq -db_res .. -db_res_kma .. -db_point ..``; `kma` on
PATH. The KMA indexes are built in the database directories as their INSTALL.py does (when missing).
"""
import glob
import importlib.util
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("pf", HERE / "pointfinder_oracle.py")
sys.dont_write_bytecode = True
pf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pf)


def classes(res_db):
    return [line.split("\t")[0].strip() for line in (res_db / "config").read_text().splitlines()
            if line.strip() and not line.startswith("#")]


def index(point_db, res_db):
    for name in classes(res_db):
        if not (res_db / f"{name}.name").exists():
            subprocess.run(["kma", "index", "-i", str(res_db / f"{name}.fsa"), "-o", str(res_db / name)],
                           check=True, capture_output=True)
    for species in pf.SPECIES:
        d = point_db / species
        if not (d / f"{species}.name").exists():
            subprocess.run(["kma", "index", "-i", *sorted(glob.glob(str(d / "*.fsa"))), "-o", str(d / species)],
                           check=True, capture_output=True)


def reads_of(rng, source, read_length, depth, error, paired):
    reads, mates = [], []
    count = int(depth * len(source) / read_length / (2 if paired else 1)) + 1
    for _ in range(min(count, 3000)):
        def noisy(s):
            s = "".join(rng.choice("ACGT") if rng.random() < error else c for c in s) or "A"
            q = "".join(rng.choice("IIIIIIFF:") for _ in s)
            if rng.random() < 0.1:
                cut = rng.randrange(1, len(s) + 1)
                q = q[:cut] + "#" * (len(s) - cut)
            return [s, q]
        if paired:
            insert = rng.randint(read_length, read_length * 3)
            start = rng.randint(-insert // 2, max(0, len(source) - insert // 2))
            fragment = source[max(0, start):max(0, start) + insert]
            a, b = fragment[:read_length], pf.rc(fragment)[:read_length]
            if rng.random() < 0.5:
                a, b = b, a
            reads.append(noisy(a))
            mates.append(noisy(b))
        else:
            start = rng.randint(-read_length // 2, max(0, len(source) - read_length // 2))
            r = source[max(0, start):max(0, start) + read_length]
            reads.append(noisy(pf.rc(r) if rng.random() < 0.5 else r))
    return reads, mates


def long_reads(rng, source, depth, error):
    """Third-generation style reads: long, with substitutions, insertions, deletions and uneven qualities."""
    reads = []
    count = int(depth * len(source) / min(len(source), 700)) + 1
    for _ in range(min(count, 600)):
        length = rng.randint(150, 1500)
        start = rng.randint(-length // 3, max(0, len(source) - 2 * length // 3))
        out = []
        for base in source[max(0, start):max(0, start) + length]:
            r = rng.random()
            if r < error:
                out.append(rng.choice("ACGT"))
            elif r < 2 * error:
                out.append(base + rng.choice("ACGT"))
            elif r >= 3 * error:
                out.append(base)
        s = "".join(out) or "A"
        if rng.random() < 0.5:
            s = pf.rc(s)
        mean = rng.choice([8, 10, 12, 20, 30])
        q = "".join(chr(33 + max(2, min(60, mean + rng.randint(-6, 14)))) for _ in s)
        reads.append([s, q])
    return reads


def make_case(seed, roots, res_db, nanopore=False):
    rng = random.Random(seed)
    random.seed(seed)   # pointfinder_oracle.mutate uses the module generator
    species = rng.choice(list(pf.SPECIES))
    sp = roots[species]
    sources = []
    genes = [g for g in sp.genes if g in sp.records]
    for _ in range(rng.randint(1, 3)):
        gene = rng.choice(genes)
        _, ref = rng.choice(sp.records[gene])
        seq = pf.mutate(sp, gene, ref, rng.choice([0, 1, 1, 2, 3, 5]))
        if rng.random() < 0.15:
            a, b = sorted(rng.sample(range(len(seq)), 2))
            seq = seq[a:b + 1] if b - a > 60 else seq
        sources.append(seq)
    for _ in range(rng.choice([0, 1, 1, 2])):
        records = pf.read_fasta(res_db / f"{rng.choice(classes(res_db))}.fsa")
        _, ref = rng.choice(records)
        sub = rng.choice([0, 0, 0.002, 0.03, 0.12])
        seq = "".join(rng.choice("ACGT") if rng.random() < sub else c for c in ref)
        if rng.random() < 0.2:
            seq = seq[:rng.randint(len(seq) // 3, len(seq))]
        sources.append(seq)
    paired = rng.random() < 0.6 and not (nanopore and rng.random() < 0.9)
    read_length = rng.choice([75, 100, 150, 150, 250])
    depth = rng.choice([2, 5, 10, 25, 40])
    error = rng.choice([0, 0.002, 0.01])
    reads, mates = [], []
    for source in sources:
        flank = "".join(rng.choice("ACGT") for _ in range(rng.choice([0, 100, 250])))
        if nanopore and not paired:
            r, m = long_reads(rng, flank + source + flank, rng.choice([4, 8, 15, 30]), rng.choice([0, 0.005, 0.02, 0.04])), []
        else:
            r, m = reads_of(rng, flank + source + flank, read_length, depth, error, paired)
        reads += r
        mates += m
    order = list(range(len(reads)))
    rng.shuffle(order)
    return {"seed": seed, "nanopore": nanopore, "species": species, "reads": [reads[i] for i in order],
            "mates": [mates[i] for i in order] if paired else None,
            "unknown": rng.random() < 0.5, "ignoreIndels": rng.random() < 0.15, "ignoreStops": rng.random() < 0.15,
            "identity": rng.choice([0.8, 0.8, 0.9, 0.95]), "acqIdentity": rng.choice([0.8, 0.9, 0.98]),
            "acqCoverage": rng.choice([0.6, 0.6, 0.3, 0.9])}


def run_resfinder(python, point_db, res_db, c, work):
    work.mkdir(parents=True, exist_ok=True)

    def write(name, reads):
        (work / name).write_text("".join(f"@r{i}\n{s}\n+\n{q}\n" for i, (s, q) in enumerate(reads)))
        return str(work / name)

    inputs = [write("r1.fq", c["reads"])] + ([write("r2.fq", c["mates"])] if c["mates"] else [])
    # -t / -l apply to the acquired genes, -t_p to PointFinder.
    cmd = [python, "-I", "-W", "ignore", "-m", "resfinder", "-ifq", *inputs, "-o", str(work / "out"), "-c", "-acq",
           "-s", pf.SPECIES[c["species"]], "-db_point", str(point_db), "-db_res", str(res_db), "-db_res_kma", str(res_db),
           "-k", shutil.which("kma"), "-j", str(work / "out.json"), "-t", str(c["acqIdentity"]),
           "-l", str(c["acqCoverage"]), "-t_p", str(c["identity"])]
    for flag, key in (("--nanopore", "nanopore"), ("-u", "unknown"), ("--ignore_indels", "ignoreIndels"), ("--ignore_stop_codons", "ignoreStops")):
        if c[key]:
            cmd.append(flag)
    r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, "PYTHONWARNINGS": "ignore"}, cwd=work)
    if r.returncode != 0 or not (work / "out.json").exists():
        return {"ok": False, "err": (r.stderr or r.stdout)[-600:]}
    j = json.loads((work / "out.json").read_text())
    out = work / "out"

    def region(g):
        return [g["ref_id"], round(g["identity"], 6), round(g["coverage"], 6), g["depth"], g["ref_start_pos"],
                g["ref_end_pos"], g["alignment_length"], g["ref_seq_length"]]

    regions = list(j.get("seq_regions", {}).values())
    result = {
        "ok": True,
        "acquired": [region(g) for g in regions if g["ref_database"][0].startswith("ResFinder")],
        "regions": [region(g) for g in regions if g["ref_database"][0].startswith("PointFinder")],
        "variants": [[v["ref_id"], v["seq_var"], v["ref_start_pos"], v["ref_end_pos"], v["ref_codon"], v["var_codon"],
                      v["nuc_change"], v.get("ref_aa"), v.get("var_aa")] for v in j.get("seq_variations", {}).values()],
        "resistant": sorted(f'{p["key"]}|{",".join(sorted({pf.variant_ref(v) for v in p["seq_variations"]}))}'
                            for p in j.get("phenotypes", {}).values() if p.get("seq_variations") and p.get("amr_resistant")),
        "results": (out / "PointFinder_results.txt").read_text(),
        "table": (out / "PointFinder_table.txt").read_text(),
    }
    shutil.rmtree(work)
    return result


def number(x):
    return float(x) if isinstance(x, int) else x


def norm(r):
    return {k: sorted(json.dumps([number(x) for x in row]) for row in r.get(k, [])) if k in ("acquired", "regions", "variants") else r.get(k)
            for k in ("ok", "acquired", "regions", "variants", "resistant", "results", "table")}


def main():
    flags = [a for a in sys.argv[1:] if a in ("-v", "--nanopore")]
    args = [a for a in sys.argv[1:] if a not in flags]
    python, point_db, res_db = args[0], Path(args[1]).resolve(), Path(args[2]).resolve()
    work = Path(args[3]).resolve() if len(args) > 3 else Path(tempfile.mkdtemp())
    first = int(args[4]) if len(args) > 4 else 0
    count = int(args[5]) if len(args) > 5 else 100
    work.mkdir(parents=True, exist_ok=True)
    index(point_db, res_db)
    roots = {s: pf.Species(point_db, s) for s in pf.SPECIES}
    cases = [make_case(first + i, roots, res_db, "--nanopore" in flags) for i in range(count)]
    with ThreadPoolExecutor(4) as pool:
        expected = list(pool.map(lambda c: run_resfinder(python, point_db, res_db, c, work / f"case{c['seed']}"), cases))
    (work / "cases.json").write_text(json.dumps(cases))
    repo = HERE.parents[3]
    (work / "kma_resfinder_driver.cs").write_text(
        (HERE / "kma_resfinder_driver.cs").read_text().replace("../../../../", f"{repo}/"))
    subprocess.run(["dotnet", "run", "-c", "Release", "kma_resfinder_driver.cs", "--", str(point_db), str(res_db),
                    "cases.json", "results.json"], cwd=work, check=True)
    got = json.loads((work / "results.json").read_text())

    bad = failed = 0
    totals = {"acquired": 0, "regions": 0, "variants": 0, "resistant": 0}
    for case, want, mine in zip(cases, expected, got):
        if not want["ok"]:
            failed += 1
            if "-v" in flags:
                print("seed", case["seed"], "ResFinder fails:", want["err"].strip().splitlines()[-1:], "C# ok:", mine["ok"])
            continue
        for key in totals:
            totals[key] += len(want[key])
        a, b = norm(want), norm(mine)
        if a != b:
            bad += 1
            if "-v" in flags and bad <= 5:
                print("seed", case["seed"], case["species"], "paired", case["mates"] is not None)
                if not mine["ok"]:
                    print("  C# error:", mine["err"][:1500])
                for k in a:
                    if a[k] != b[k]:
                        if isinstance(a[k], list):
                            print("  ", k, "only rf:", [x for x in a[k] if x not in b[k]][:3], "only c#:", [x for x in b[k] if x not in a[k]][:3])
                        else:
                            print("  ", k, "\n   rf:", repr(a[k])[:900], "\n   c#:", repr(b[k])[:900])
    print(f"cases {len(cases)}, ResFinder fails {failed}, differing {bad}; ResFinder reported", totals)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
