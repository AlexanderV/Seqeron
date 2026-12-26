#!/usr/bin/env python3
"""Writes TestData/RgiBwt/bwa_mem_cases.json.gz of the BwaMapReadsToSam unit tests.

    python3 -I rgi_bwa_fixture.py <work dir of rgi_bwa_sam_oracle.py> <work dir of rgi_bwt_oracle.py (bwa)> <TestData/RgiBwt>

"sam": the smallest case of rgi_bwa_sam_oracle.py with each feature, with bwa's SAM. "rgi": the smallest paired and unpaired
case of rgi_bwt_oracle.py with at least three allele rows, with the reports RGI's app/BWT.py wrote from bwa's SAM.
"""
import gzip
import json
import os
import sys

REPORTS = ["allele_mapping_data.json", "allele_mapping_data.txt", "gene_mapping_data.txt", "reference_mapping_stats.txt",
           "overall_mapping_stats.txt", "artifacts_mapping_stats.txt"]


def read(path):
    with open(path, "rb") as f:
        return f.read().decode("utf-8")


def reads(path):
    if not os.path.exists(path):
        return None
    lines = read(path).split("\n")[:-1]
    step = 2 if lines and lines[0].startswith(">") else 4
    return [[lines[i][1:], lines[i + 1], lines[i + 3] if step == 4 else None] for i in range(0, len(lines), step)]


def case(d, threads):
    records = [r.split("\n", 1) for r in read(os.path.join(d, "reference.fasta")).split(">")[1:]]
    return {"database": [[h, s.replace("\n", "")] for h, s in records], "reads": reads(os.path.join(d, "r1.fq")),
            "mates": reads(os.path.join(d, "r2.fq")), "threads": threads}


sam_work, rgi_work, out = (os.path.abspath(a) for a in sys.argv[1:4])


def lines_of(d, name):
    return [line for line in read(os.path.join(d, name)).split("\n") if line and not line.startswith("@PG")]


def records_of(sam):
    return [line.split("\t") for line in sam if not line.startswith("@")]


features = {
    "paired_proper": lambda d, c, a: c["mates"] is not None and any(int(r[1]) & 2 for r in a),
    "paired_supplementary": lambda d, c, a: c["mates"] is not None and any(int(r[1]) & 0x800 for r in a),
    "paired_xa": lambda d, c, a: c["mates"] is not None and any("\tXA:Z:" in "\t".join(r) for r in a),
    "single_split_as_secondary": lambda d, c, a: c["mates"] is None and any(int(r[1]) & 0x100 for r in a),
    "fasta_reads": lambda d, c, a: c["reads"][0][2] is None and any(not int(r[1]) & 4 for r in a),
    "unequal_files": lambda d, c, a: c["mates"] is not None and len(c["mates"]) != len(c["reads"]),
    "ambiguous_reference": lambda d, c, a: any(set(s) - set("ACGT") for _, s in c["database"]),
}
candidates = []
for d in read(os.path.join(sam_work, "cases.txt")).split():
    size = sum(os.path.getsize(os.path.join(d, n)) for n in ("expected.sam", "reference.fasta"))
    candidates.append((size, d))
chosen, missing = {}, dict(features)
for _, d in sorted(candidates):
    if not missing:
        break
    c = case(d, int(read(os.path.join(d, "options.txt")).split("=")[1]))
    sam = lines_of(d, "expected.sam")
    found = [name for name, has in missing.items() if has(d, c, records_of(sam))]
    if found:
        chosen[d] = dict(c, features=found, sam=sam)
        for name in found:
            del missing[name]

rgi = []
dirs = [d for d in read(os.path.join(rgi_work, "cases.txt")).split() if d.endswith("_bwa")
        and read(os.path.join(d, "out.allele_mapping_data.txt")).count("\n") > 3]
dirs.sort(key=lambda d: os.path.getsize(os.path.join(d, "out.temp.sam")))
for paired in (True, False):
    d = next(d for d in dirs if os.path.exists(os.path.join(d, "r2.fq")) == paired)
    options = dict(line.split("=") for line in read(os.path.join(d, "options.txt")).split())
    rgi.append(dict(case(d, 1), other=options["other"] == "1",
                    wildcard=read(os.path.join(d, "index-for-model-sequences.txt")) if options["wildcard"] == "1" else None,
                    card=read(os.path.join(d, "card.json")),
                    reports={n: read(os.path.join(d, "out." + n)) for n in REPORTS}))

with open(os.path.join(out, "bwa_mem_cases.json.gz"), "wb") as f, gzip.GzipFile(fileobj=f, mode="wb", mtime=0, filename="") as z:
    z.write(json.dumps({"sam": list(chosen.values()), "rgi": rgi}, separators=(",", ":")).encode())
print("features", [c["features"] for c in chosen.values()], "missing", list(missing), "rgi", len(rgi))
