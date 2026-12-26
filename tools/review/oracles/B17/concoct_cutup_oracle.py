"""Differential oracle: C# CutUpContigs / ToCutUpBed / MergeCutupClustering against the unmodified CONCOCT 1.1.0 scripts.

Reference: scripts/cut_up_fasta.py and scripts/merge_cutup_clustering.py of https://github.com/BinPro/CONCOCT tag 1.1.0,
kept outside the repository.  Needs biopython.

    python3 -I tools/review/oracles/B17/concoct_cutup_oracle.py <concoct scripts dir> <new workdir> [cases] [seed]
"""
import ast
import json
import os
import random
import subprocess
import sys
from pathlib import Path


def cut_case(rng):
    chunk = rng.choice([1, 2, 3, 7, 50, 100, 1999])
    overlap = rng.choice([0, 0, 0, 1, chunk // 2, chunk - 1, -3, rng.randrange(chunk)])
    if overlap >= chunk:
        overlap = chunk - 1
    contigs = []
    for i in range(rng.randrange(1, 7)):
        length = rng.choice([0, 1, chunk - 1, chunk, chunk + 1, 2 * chunk - 1, 2 * chunk, 2 * chunk + 1,
                             3 * chunk, rng.randrange(0, 8 * chunk + 2)])
        length = min(max(length, 0), 6000)
        contigs.append([f"contig_{i}.x", "".join(rng.choice("ACGTNacgt") for _ in range(length))])
    return {"contigs": contigs, "chunk": chunk, "overlap": overlap, "merge": rng.random() < 0.5}


def merge_case(rng):
    names = ["a", "b", "c.d", "k99_1", "x.concoct_part_2"]
    lines = []
    for _ in range(rng.randrange(1, 30)):
        name = rng.choice(names)
        part = rng.choice(["", ".concoct_part_0", ".concoct_part_1", ".concoct_part_2", ".concoct_part_3",
                           ".concoct_part_10", ".concoct_part_", ".concoct_part_01", ".concoct_part_1x", ".concoct_part1"])
        lines.append([name + part, rng.randrange(0, 4)])
    return {"lines": lines}


def reference(case, scripts, workdir):
    if "lines" in case:
        source = workdir / "clustering.csv"
        source.write_text("contig_id,cluster_id\n" + "".join(f"{a},{b}\n" for a, b in case["lines"]))
        run = subprocess.run([sys.executable, "-I", str(scripts / "merge_cutup_clustering.py"), str(source)],
                             capture_output=True, text=True, check=True)
        conflicts = []
        # (Python also warns on stderr about the non-raw regular expression of the script.)
        for line in (x for x in run.stderr.splitlines() if x.startswith("No consensus")):
            head, chosen = line.split("\t Chosen cluster: ")
            name, votes = head[len("No consensus cluster for contig "):].split(": ", 1)
            conflicts.append([name, [[int(a), b] for a, b in ast.literal_eval(votes)], int(chosen)])
        return {"csv": run.stdout, "conflicts": conflicts}
    fasta, bed = workdir / "contigs.fa", workdir / "contigs.bed"
    fasta.write_text("".join(f">{i} some description\n{s}\n" for i, s in case["contigs"]))
    command = [sys.executable, "-I", str(scripts / "cut_up_fasta.py"), str(fasta), "-c", str(case["chunk"]),
               f"--overlap_size={case['overlap']}", "-b", str(bed)]
    if case["merge"]:
        command.append("-m")
    run = subprocess.run(command, capture_output=True, text=True, check=True)
    return {"fasta": run.stdout, "bed": bed.read_text(), "starts": True}


def main():
    scripts, workdir = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    count = int(sys.argv[3]) if len(sys.argv) > 3 else 600
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    workdir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    cases = [merge_case(rng) if i % 2 else cut_case(rng) for i in range(count)]
    (workdir / "cases.json").write_text(json.dumps(cases))
    driver = Path(__file__).resolve().parent / "concoct_cutup_driver.cs"
    subprocess.run(["dotnet", "run", "-c", "Release", str(driver), "--",
                    str(workdir / "cases.json"), str(workdir / "results.json")], check=True, cwd=workdir,
                   env=dict(os.environ, DOTNET_CLI_TELEMETRY_OPTOUT="1", DOTNET_NOLOGO="1"))
    results = json.loads((workdir / "results.json").read_text())
    mismatches = parts = lines = conflicts = 0
    for index, (case, ours) in enumerate(zip(cases, results)):
        expected = reference(case, scripts, workdir)
        if expected != ours:
            mismatches += 1
            print("MISMATCH", index, json.dumps(case)[:400])
        elif "lines" in case:
            lines += len(case["lines"])
            conflicts += len(expected["conflicts"])
        else:
            parts += expected["fasta"].count(">")
    print(f"{count} cases (seed {seed}): {parts} parts, {lines} clustering lines, {conflicts} conflicts, "
          f"{mismatches} mismatches")
    sys.exit(1 if mismatches else 0)


if __name__ == "__main__":
    main()
