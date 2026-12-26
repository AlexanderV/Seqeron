#!/usr/bin/env python3
"""Writes the reference fixtures of the KMA SAM / rgi bwt unit tests (TestData/RgiBwt).

    python3 -I kma_sam_fixture.py <work dir of rgi_bwt_oracle.py> <new scratch dir> <TestData/RgiBwt>

kma_sam_cases.json.gz: a few cases of kma_oracle.py with the outputs of kma 1.4.14 (the command of kma_sam_oracle.py).
rgi_bwt_cases.json.gz: the smallest KMA and Bowtie2 / BWA cases of an rgi_bwt_oracle.py run with their inputs and the
reports RGI's app/BWT.py wrote.
"""
import gzip
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("kma_sam_oracle", os.path.join(HERE, "kma_sam_oracle.py"))
sam_oracle = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sam_oracle)

REPORTS = ["allele_mapping_data.json", "allele_mapping_data.txt", "gene_mapping_data.txt", "reference_mapping_stats.txt",
           "overall_mapping_stats.txt", "artifacts_mapping_stats.txt", "baits_mapping_stats.txt"]


def read(path):
    with open(path, "rb") as f:
        return f.read().decode("utf-8")


def pack(path, value):
    with open(path, "wb") as f, gzip.GzipFile(fileobj=f, mode="wb", mtime=0, filename="") as z:
        z.write(json.dumps(value, separators=(",", ":")).encode())


rgi_work, scratch, out = (os.path.abspath(a) for a in sys.argv[1:4])
os.makedirs(scratch)
os.makedirs(out, exist_ok=True)

# KMA: of the first 4000 cases, the smallest one with each feature.
features = {
    "paired": lambda c, r: c["mates"] is not None,
    "interleaved": lambda c, r: c["mates"] is None and len(c["reads"]) % 2 == 1,
    "fasta": lambda c, r: c["reads"][0][1] is None and len(r["res"]) > 0,
    "reverse_complement_hit": lambda c, r: any(l.split("\t")[1] in ("83", "99", "81", "97") for l in r["sam"] if l[0] != "@"),
    "soft_clip": lambda c, r: any("S" in l.split("\t")[5] for l in r["sam"] if l[0] != "@"),
    "rejected_template": lambda c, r: any(l.split("\t")[2] != "*" and l.split("\t")[5] == "*" for l in r["sam"] if l[0] != "@"),
    "inserted_position": lambda c, r: any(l.split("\t")[1] == "0" for l in r["vcf"]),
    "open_strand": lambda c, r: len(r["res"]) > 1 and any(int(l.split("\t")[-2][5:]) > 1 for l in r["sam"] if l[0] != "@"),
}
size = lambda c: sum(len(t[1]) for t in c["database"]) + sum(len(x[0]) for x in c["reads"] + (c["mates"] or []))
candidates = sorted((sam_oracle.kma_oracle.make_case(seed) for seed in range(4000)), key=size)
kma_cases, missing = {}, dict(features)
for case in candidates:
    if not missing:
        break
    result = sam_oracle.run_kma(case, scratch)
    if "error" in result or not result["res"]:
        continue
    found = [name for name, has in missing.items() if has(case, result)]
    if found:
        kma_cases[case["seed"]] = {"features": found, "database": case["database"], "reads": case["reads"],
                                   "mates": case["mates"], "expected": result}
        for name in found:
            del missing[name]
pack(os.path.join(out, "kma_sam_cases.json.gz"), list(kma_cases.values()))
print("kma cases", {seed: c["features"] for seed, c in kma_cases.items()}, "missing", list(missing))

# rgi bwt
rgi_cases = []
dirs = read(os.path.join(rgi_work, "cases.txt")).split()
for aligner, count in (("kma", 3), ("bowtie2", 2), ("bwa", 1)):
    mine = [d for d in dirs if d.endswith("_" + aligner) and os.path.exists(os.path.join(d, "out.allele_mapping_data.txt"))
            and read(os.path.join(d, "out.allele_mapping_data.txt")).count("\n") > 3]
    mine.sort(key=lambda d: os.path.getsize(os.path.join(d, "out.temp.sam")))
    if aligner == "bowtie2":  # one with baits
        mine = [d for d in mine if os.path.exists(os.path.join(d, "baits_genes.sam"))][:1] + mine
        mine = list(dict.fromkeys(mine))
    for d in mine[:count]:
        files = ["card.json", "out.temp.sam", "options.txt", "index-for-model-sequences.txt"]
        files += [n for n in ("kma.res", "kma.fsa", "kma.vcf", "baits_genes.sam", "reads_baits.sam")
                  if os.path.exists(os.path.join(d, n))]
        rgi_cases.append({
            "name": os.path.basename(d),
            "files": {n: read(os.path.join(d, n)) for n in files},
            "reports": {n: read(os.path.join(d, "out." + n)) for n in REPORTS if os.path.exists(os.path.join(d, "out." + n))},
        })
pack(os.path.join(out, "rgi_bwt_cases.json.gz"), rgi_cases)
print("rgi cases", [c["name"] for c in rgi_cases])
