#!/usr/bin/env python3
"""Differential check of MetagenomicsAnalyzer.KmaMapReadsToSam against KMA 1.4.14 (Debian package `kma` 1.4.14-2).

Runs the command `rgi bwt -a kma` issues (arpcard/rgi c3b6446 app/BWT.py), single-threaded,

    kma -mem_mode -ex_mode -1t1 -vcf (-ipe r1 r2 | -int r) -t 1 -t_db DB -o out -sam

on the random databases and reads of kma_oracle.py and compares the SAM records (every line but @PG), the .res and
.fsa files and the .vcf rows, in order, with the C# result.

    python3 -I kma_sam_oracle.py [cases] [first-seed]
"""
import gzip
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("kma_oracle", os.path.join(HERE, "kma_oracle.py"))
kma_oracle = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kma_oracle)


def lines(text, skip):
    return [line for line in text.split("\n") if line and not line.startswith(skip)]


def run_kma(case, work):
    d = os.path.join(work, str(case["seed"]))
    os.makedirs(d)
    with open(os.path.join(d, "db.fsa"), "w") as f:
        for name, s in case["database"]:
            f.write(">%s\n%s\n" % (name, s))
    if subprocess.run(["kma", "index", "-i", "db.fsa", "-o", "db"], cwd=d, capture_output=True).returncode != 0:
        return {"error": "kma index failed"}

    def write(path, reads, mate):
        with open(os.path.join(d, path), "w") as f:
            for i, (s, q) in enumerate(reads):
                name = "r%d%s" % (i, mate)
                f.write(">%s\n%s\n" % (name, s) if q is None else "@%s\n%s\n+\n%s\n" % (name, s, q))

    if case["mates"] is None:
        write("r1", case["reads"], "")
        inputs = ["-int", "r1"]
    else:
        write("r1", case["reads"], "/1")
        write("r2", case["mates"], "/2")
        inputs = ["-ipe", "r1", "r2"]
    run = subprocess.run(["kma", "-mem_mode", "-ex_mode", "-1t1", "-vcf"] + inputs +
                         ["-t", "1", "-t_db", "db", "-o", "out", "-sam"], cwd=d, capture_output=True, text=True, timeout=600)
    if run.returncode != 0:
        return {"error": run.stderr[-2000:]}
    result = {"sam": lines(run.stdout, "@PG")}
    for key, name in (("res", "out.res"), ("fsa", "out.fsa")):
        with open(os.path.join(d, name)) as f:
            result[key] = lines(f.read(), "#")
    with gzip.open(os.path.join(d, "out.vcf.gz"), "rt") as f:
        result["vcf"] = lines(f.read(), "#")
    shutil.rmtree(d)
    return result


def main():
    count = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    first = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    work = tempfile.mkdtemp(prefix="kma_sam_oracle_")
    cases = [kma_oracle.make_case(first + i) for i in range(count)]
    expected = [run_kma(c, work) for c in cases]
    with open(os.path.join(work, "cases.json"), "w") as f:
        json.dump(cases, f)
    driver = open(os.path.join(HERE, "kma_sam_driver.cs")).read().replace(
        "../../../../", os.path.abspath(os.path.join(HERE, "../../../..")) + "/")
    with open(os.path.join(work, "kma_sam_driver.cs"), "w") as f:
        f.write(driver)
    subprocess.run(["dotnet", "run", "--no-cache", "-c", "Release", "kma_sam_driver.cs", "--", "cases.json", "results.json"],
                   cwd=work, check=True)
    with open(os.path.join(work, "results.json")) as f:
        actual = json.load(f)

    failures, crashed = [], []
    totals = {"sam": 0, "res": 0, "fsa": 0, "vcf": 0}
    for case, want, got in zip(cases, expected, actual):
        if "error" in want:  # kma itself died: nothing to compare with
            crashed.append(case["seed"])
            continue
        for key in totals:
            totals[key] += len(want[key])
        differing = [key for key in totals if want[key] != got.get(key)]
        if differing:
            failures.append((case["seed"], differing, want, got))
    print("cases %d, SAM lines %d, .res rows %d, .fsa lines %d, .vcf rows %d, mismatching cases %d"
          % (len(cases), totals["sam"], totals["res"], totals["fsa"], totals["vcf"], len(failures)))
    print("kma failed on %d cases %s" % (len(crashed), crashed[:20]))
    print("work directory", work)
    for seed, differing, want, got in failures[:8]:
        print("--- seed", seed, differing)
        if "error" in got:
            print(" C# error:", got["error"][:1500])
            continue
        for key in differing:
            a, b = want[key], got[key]
            i = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
            print(" ", key, "lines kma", len(a), "C#", len(b), "first difference at", i)
            print("   kma:", a[i][:300] if i < len(a) else None)
            print("   C# :", b[i][:300] if i < len(b) else None)
    with open(os.path.join(work, "failures.json"), "w") as f:
        json.dump([s for s, _, _, _ in failures], f)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
