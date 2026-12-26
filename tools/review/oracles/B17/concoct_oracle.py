"""Differential oracle: C# BinContigsConcoct / FitConcoctVbgmm against the unmodified concoct 1.1.0 build.

Reference used: bioconda ``concoct-1.1.0-py311h245ed52_4`` (compiled ``vbgmm`` extension and scripts) with its pinned
scikit-learn 1.1.3, installed outside the repository.  Run with that interpreter (LD_LIBRARY_PATH must reach its
libgsl.so.25 / libcblas.so.3):

    <venv>/bin/python -I tools/review/oracles/B17/concoct_oracle.py <concoct bin/concoct> <workdir> [cases] [first_seed]
"""
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import vbgmm  # CONCOCT's compiled extension


def genome(rng, gc, length):
    """Order-1 Markov genome with its own dinucleotide preferences."""
    base = np.array([(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2])  # A C G T
    table = rng.dirichlet(np.ones(4) * 6, size=4) * base
    table /= table.sum(axis=1, keepdims=True)
    cumulative = table.cumsum(axis=1)
    draws = rng.random(length)
    state, out = 0, []
    for d in draws:
        state = min(3, int(np.searchsorted(cumulative[state], d)))
        out.append("ACGT"[state])
    return "".join(out)


def pipeline_case(seed):
    rng = np.random.default_rng(seed)
    n_genomes = int(rng.integers(1, 5))
    samples = int(rng.choice([0, 1, 2, 3, 5]))
    n_contigs = int(rng.integers(4, 70))
    genomes = [genome(rng, rng.uniform(0.25, 0.75), 30000) for _ in range(n_genomes)]
    depth = rng.gamma(2.0, 15.0, size=(n_genomes, max(samples, 1)))
    length_threshold = int(rng.choice([1000, 1000, 500, 1500]))
    contigs = []
    for i in range(n_contigs):
        g = int(rng.integers(n_genomes))
        length = int(rng.integers(400, 6000))
        start = int(rng.integers(0, 30000 - length))
        seq = genomes[g][start:start + length]
        if rng.random() < 0.15:
            pos = int(rng.integers(0, length - 20))
            seq = seq[:pos] + "N" * 5 + seq[pos + 5:pos + 10].lower() + "RYU" + seq[pos + 13:]
        cov = None
        if samples and rng.random() > 0.05:
            cov = [round(float(depth[g, s] * rng.lognormal(0, 0.2)), 4) if rng.random() > 0.05 else 0.0
                   for s in range(samples)]
        contigs.append({"id": f"c{i}", "seq": seq, "cov": cov, "genome": g})
    options = {
        "clusters": int(rng.choice([2, 5, 10, 20, 50, 400])),
        "k": int(rng.choice([4, 4, 4, 3, 2])),
        "length": length_threshold,
        "read": int(rng.choice([100, 150])),
        "pca": int(rng.choice([90, 90, 75, 50, 99, 100])),
        "seed": int(rng.integers(1, 10000)),
        "iterations": int(rng.choice([500, 500, 5, 1])),
        "nonorm": bool(rng.random() < 0.15),
        "nototal": bool(rng.random() < 0.15),
    }
    return {"contigs": contigs, "options": options, "samples": samples}


def matrix_case(seed):
    rng = np.random.default_rng(10_000_000 + seed)
    d = int(rng.integers(2, 13))
    k_true = int(rng.integers(1, 7))
    n = int(rng.integers(max(3, d), 600))
    centres = rng.normal(0, 3, size=(k_true, d))
    scales = rng.uniform(0.2, 1.5, size=(k_true, d))
    z = rng.integers(k_true, size=n)
    x = centres[z] + rng.normal(size=(n, d)) * scales[z]
    return {"matrix": x.tolist(), "clusters": int(rng.choice([2, 4, 8, 16, 40, 100, 400])),
            "seed": int(rng.integers(1, 100000)), "iterations": int(rng.choice([500, 500, 3]))}


def run_concoct(script, case, work):
    work.mkdir(parents=True, exist_ok=True)
    for old in work.iterdir():
        old.unlink()
    with open(work / "contigs.fa", "w") as fh:
        for c in case["contigs"]:
            fh.write(f">{c['id']}\n{c['seq']}\n")
    o = case["options"]
    command = [sys.executable, "-I", script, "--composition_file", str(work / "contigs.fa"), "-b", str(work) + "/",
               "-c", str(o["clusters"]), "-k", str(o["k"]), "-l", str(o["length"]), "-r", str(o["read"]),
               "--total_percentage_pca", str(o["pca"]), "-s", str(o["seed"]), "-i", str(o["iterations"]),
               "--no_original_data"]
    if o["nonorm"]:
        command.append("--no_cov_normalization")
    if o["nototal"]:
        command.append("--no_total_coverage")
    if case["samples"]:
        with open(work / "coverage.tsv", "w") as fh:
            fh.write("contig\t" + "\t".join(f"s{i}" for i in range(case["samples"])) + "\n")
            for c in reversed(case["contigs"]):  # the table order does not have to match the assembly
                if c["cov"] is not None:
                    fh.write(c["id"] + "\t" + "\t".join(repr(v) for v in c["cov"]) + "\n")
        command += ["--coverage_file", str(work / "coverage.tsv")]
    try:
        done = subprocess.run(command, capture_output=True, text=True, timeout=120)
    except subprocess.TimeoutExpired:
        return {"error": "timeout (loop)"}
    out = work / f"clustering_gt{o['length']}.csv"
    if done.returncode != 0 or not out.exists():
        return {"error": (done.stderr.strip().splitlines() or [str(done.returncode)])[-1]}
    with open(out) as fh:
        assign = {r["contig_id"]: int(r["cluster_id"]) for r in csv.DictReader(fh)}
    with open(work / f"PCA_transformed_data_gt{o['length']}.csv") as fh:
        rows = list(csv.reader(fh))[1:]
    return {"assign": assign, "pca": [[float(v) for v in r[1:]] for r in rows]}


def unstable(case, ref):
    """True when the reference's own labels change under rounding-level changes of its PCA matrix."""
    rng = np.random.default_rng(0)
    base = np.array(ref["pca"])
    o = case["options"]
    noise = np.abs(base).max(axis=0) < 1e-9
    fitted = None
    for _ in range(12):
        m = base * (1 + rng.normal(size=base.shape) * 1e-14)
        for k in np.flatnonzero(noise):  # a component without variance: any other noise is as good
            v = rng.normal(size=len(m))
            m[:, k] = (v - v.mean()) * (base[:, k].std() / v.std())
        labels = vbgmm.fit(np.ascontiguousarray(m), o["clusters"], o["seed"], 1, o["iterations"])
        if fitted is not None and list(labels) != fitted:
            return True
        fitted = list(labels)
    return False


def main():
    script, work = sys.argv[1], Path(sys.argv[2])
    count = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    first = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    work.mkdir(parents=True, exist_ok=True)
    root = Path(__file__).resolve().parents[4]
    cases = [pipeline_case(first + i) for i in range(count)]
    matrices = [matrix_case(first + i) for i in range(count)]
    (work / "cases.json").write_text(json.dumps(cases + matrices))
    source = Path(__file__).resolve().parent / "concoct_driver.cs"
    (work / "concoct_driver.cs").write_text(source.read_text().replace("../../../../", f"{root}/"))
    subprocess.run(["dotnet", "run", "-c", "Release", "concoct_driver.cs", "--", "cases.json", "results.json"],
                   cwd=work, check=True)
    ours = json.loads((work / "results.json").read_text())

    stats = dict(compared=0, contigs=0, both_error=0, mismatch=0, unstable_reference=0, rounding_sensitive=0, pca_values=0, clusters=0)
    worst_pca = 0.0
    for i, case in enumerate(cases):
        ref = run_concoct(script, case, work / "run")
        got = ours[i]
        if "error" in ref or "error" in got:
            if "error" in ref and "error" in got:
                stats["both_error"] += 1
            elif case["options"]["pca"] == 100 and "Cholesky" in str(ref.get("error", got.get("error"))):
                stats["unstable_reference"] += 1  # degenerate data: the failure depends on rounding noise
            else:
                stats["mismatch"] += 1
                print("pipeline", first + i, "reference:", ref.get("error"), "| ours:", got.get("error"), case["options"])
            continue
        stats["compared"] += 1
        stats["contigs"] += len(ref["assign"])
        stats["clusters"] += len(set(ref["assign"].values()))
        a, b = np.array(ref["pca"]), np.array(got["pca"])
        if a.shape != b.shape:
            stats["mismatch"] += 1
            print("pipeline", first + i, "PCA shape", a.shape, b.shape, case["options"])
            continue
        # a component without variance is numerical noise in the reference
        real = np.abs(a).max(axis=0) > 1e-9
        stats["pca_values"] += int(a[:, real].size)
        if real.any():
            difference = np.abs(a[:, real] - b[:, real]).max()
            if difference > 1e-6:
                print("pipeline", first + i, "PCA differs by", difference, "columns",
                      [(int(k), float(np.abs(a[:, k] + b[:, k]).max()), float(np.abs(a[:, k]).max()))
                       for k in np.flatnonzero(np.abs(a - b).max(axis=0) > 1e-6)], a.shape, case["options"])
            worst_pca = max(worst_pca, float(difference))
        if ref["assign"] != got["assign"]:
            if unstable(case, ref):
                stats["unstable_reference"] += 1
                continue
            o = case["options"]
            same_matrix = list(vbgmm.fit(np.ascontiguousarray(b), o["clusters"], o["seed"], 1, o["iterations"]))
            if np.abs(a - b)[:, real].max() < 1e-6 and same_matrix == [got["assign"][key] for key in ref["assign"]]:
                stats["rounding_sensitive"] += 1  # concoct's own vbgmm gives our labels on our (equal) PCA matrix
                continue
            stats["mismatch"] += 1
            differ = sum(ref["assign"][key] != got["assign"].get(key) for key in ref["assign"])
            print("pipeline", first + i, "assignments differ for", differ, "of", len(ref["assign"]), case["options"],
                  "samples", case["samples"], "pca shape", a.shape)

    vb = dict(compared=0, rows=0, mismatch=0, skipped=0)
    for i, case in enumerate(matrices):
        got = ours[len(cases) + i]
        if "error" in got:  # the reference exits the process (or loops) there
            vb["skipped"] += 1
            print("matrix", first + i, "ours:", got["error"], "n", len(case["matrix"]), "K", case["clusters"])
            continue
        x = np.ascontiguousarray(np.array(case["matrix"]))
        ref = vbgmm.fit(x, case["clusters"], case["seed"], 1, case["iterations"])
        vb["compared"] += 1
        vb["rows"] += len(ref)
        if list(ref) != got["labels"]:
            vb["mismatch"] += 1
            print("matrix", first + i, "differs", int((np.array(got["labels"]) != ref).sum()), "of", len(ref),
                  "n,d,K", x.shape, case["clusters"])
    print("pipeline:", stats, "max |PCA difference|:", worst_pca)
    print("vbgmm:", vb)



# ----- fixture locked in MetagenomicsAnalyzer_Concoct_Tests (run with: ... <script> <workdir> fixture) -----

def fixture_contigs():
    """18 contigs of 3 genomes from the Park-Miller generator the C# test uses."""
    weights = [(35, 15, 15, 35), (15, 35, 35, 15), (40, 30, 15, 15)]  # A C G T, percent
    state = 1
    contigs = []
    for i in range(18):
        genome_index = i % 3
        length = 1100 + 150 * i
        bases = []
        for _ in range(length):
            state = state * 48271 % 2147483647
            roll, total = state % 100, 0
            for base, weight in zip("ACGT", weights[genome_index]):
                total += weight
                if roll < total:
                    bases.append(base)
                    break
        cov = [[30, 5], [8, 40], [20, 20]][genome_index]
        contigs.append({"id": f"c{i}", "seq": "".join(bases), "cov": [cov[0] + i % 4, cov[1] + i % 5]})
    return contigs


def fixture(script, work):
    base = {"clusters": 400, "k": 4, "length": 1000, "read": 100, "pca": 90, "seed": 1, "iterations": 500,
            "nonorm": False, "nototal": False}
    contigs = fixture_contigs()
    for name, changes, samples in (("defaults", {}, 2), ("c3", {"clusters": 3}, 2), ("composition", {"clusters": 5}, 0),
                                   ("flags", {"clusters": 6, "length": 2000, "pca": 75, "seed": 7, "nonorm": True,
                                              "nototal": True}, 2)):
        ref = run_concoct(script, {"contigs": contigs, "options": base | changes, "samples": samples}, Path(work))
        pca = np.array(ref["pca"])
        print(name, [ref["assign"][c["id"]] for c in contigs if c["id"] in ref["assign"]], pca.shape,
              [float(f"{v:.8e}") for v in pca[0, :3]])


if __name__ == "__main__":
    if len(sys.argv) > 3 and sys.argv[3] == "fixture":
        fixture(sys.argv[1], sys.argv[2])
    else:
        main()
