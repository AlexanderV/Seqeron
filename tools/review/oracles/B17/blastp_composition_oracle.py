#!/usr/bin/env python3
"""blastp (BLAST+) vs BlastProteinSearch for queries holding B, Z, X and a trailing stop '*' (query composition of the
ungapped Karlin block; NCBI blast_setup.c declares only X ambiguous for protein queries).
Usage: python3 -I blastp_composition_oracle.py [work_dir]"""
import random, subprocess, sys
from pathlib import Path

AA = "ACDEFGHIKLMNPQRSTVWY"
work = Path(sys.argv[1] if len(sys.argv) > 1 else "/tmp/blastp_composition").resolve()
work.mkdir(parents=True, exist_ok=True)
driver = Path(__file__).resolve().parent / "blastp_composition_driver.cs"


def rows(text):
    return {(p[0], p[1], *p[4:8]): (float(p[2]), float(p[3])) for p in (l.split() for l in text.splitlines()) if len(p) == 8}


total = bad = 0
for seed in (1, 2, 3, 4, 5):
    random.seed(seed)
    subjects = ["".join(random.choice(AA) for _ in range(200)) for _ in range(30)]
    (work / "db.faa").write_text("".join(f">s{i}\n{s}\n" for i, s in enumerate(subjects)))
    queries = []
    for j in range(20):
        q = list(random.choice(subjects)[20:170])
        for _ in range(len(q) // 3):
            q[random.randrange(len(q))] = random.choice(AA)
        for _ in range(random.randint(1, 25)):
            q[random.randrange(len(q))] = random.choice("BZX")
        queries.append(f">q{j}\n" + "".join(q) + ("*" if j % 2 else "") + "\n")
    (work / "q.faa").write_text("".join(queries))
    subprocess.run(["makeblastdb", "-in", "db.faa", "-dbtype", "prot"], cwd=work, check=True, capture_output=True)
    expected = rows(subprocess.run(["blastp", "-query", "q.faa", "-db", "db.faa", "-evalue", "100", "-outfmt",
                                    "6 qseqid sseqid evalue bitscore qstart qend sstart send"],
                                   cwd=work, check=True, capture_output=True, text=True).stdout)
    actual = rows(subprocess.run(["dotnet", "run", "-c", "Release", str(driver), "--", str(work / "q.faa"),
                                  str(work / "db.faa"), "100"], check=True, capture_output=True, text=True).stdout)
    total += len(expected)
    # printed precision: bit scores above 99.9 are truncated by BLAST+, E-values keep 2 significant digits or 3 decimals
    for k in expected.keys() | actual.keys():
        e, a = expected.get(k), actual.get(k)
        if e is None or a is None or abs(e[1] - a[1]) > 1.0 or abs(e[0] - a[0]) > max(0.06 * e[0], 0.0005):
            bad += 1
            print(seed, k, e, a)
print(f"blastp HSPs {total}, differing {bad}")
