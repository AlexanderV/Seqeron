#!/usr/bin/env python3
"""Writes the test fixture tests/.../TestData/Rgi/rgi_contig_cases.json.gz from runs of rgi_contig_oracle.py: the
smallest single-genome-mode cases (no Prodigal meta models involved) that together cover every nudge outcome and an
rRNA hit. The expected rows are RGI's own output.
Usage: python3 -I rgi_contig_fixture.py output.json.gz oracle_work_dir [oracle_work_dir ...]"""
import gzip, json, random, sys, tempfile
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parent))
import prodigal_oracle as po  # noqa: E402


def prodigal_case(case):
    """One single-genome run of the Prodigal binary (-m -n -p single) over two records cut from a fixture contig: a
    masked run of N inside a gene, IUPAC ambiguity codes (both strands) and record ends inside genes (partial)."""
    random.seed(1)
    contig = case["contigs"][0][1].upper()
    s = list(contig)
    s[9000:9080] = "N" * 80
    for p in random.sample(range(len(s)), len(s) // 150):
        if s[p] != "N":
            s[p] = random.choice("RYSWKMN")
    s = "".join(s)
    cut = len(s) * 2 // 3
    for start in range(cut - 450, cut + 3000, 37):  # until a record begins inside a gene that does not start with M
        records = [s[137:cut], s[start:]]
        with tempfile.TemporaryDirectory() as d:
            genes = po.run_prodigal(dict(records=records, meta=False, mask=True, nonsd=True), Path(d))
        if any(g[3][0] == "1" and not g[4].startswith("M") for per in genes for g in per):
            break
    else:
        raise RuntimeError("no left-partial gene")
    return dict(records=records, genes=genes)


def features(case, expected):
    found = set()
    for r in expected["protein"]:
        note = r[15] or ""
        kind = "extend" if "n-terminus" in note else "trim" if "contained" in note else "loose" if note else "none"
        found.add((r[3], kind, r[10]))
        if r[2] == 41091:
            found.add("overexpression")
        if r[5]:
            found.add("snp")
    if expected["rrna"]:
        found.add("rrna")
    return found


pool = []
for work in sys.argv[2:]:
    cases = json.loads((Path(work) / "cases.json").read_text())
    expected = json.loads((Path(work) / "expected.json").read_text())
    for case, result in zip(cases, expected):
        if not case["low_quality"] and min(len(s) for _, s in case["contigs"]) >= 20000 and result["protein"]:
            size = sum(len(s) for _, s in case["contigs"]) + 200 * len(result["protein"])
            pool.append((size, case, result, features(case, result)))
wanted = set().union(*(p[3] for p in pool))
chosen, covered = [], set()
while covered != wanted:
    best = max((p for p in pool if p[3] - covered), key=lambda p: len(p[3] - covered) / p[0])
    chosen.append(best)
    covered |= best[3]
data = dict(rgi=[dict(case=c, expected=e) for _, c, e, _ in chosen], prodigal=prodigal_case(chosen[0][1]))
with open(sys.argv[1], "wb") as handle, gzip.GzipFile(fileobj=handle, mode="wb", mtime=0) as zipped:
    zipped.write(json.dumps(data, separators=(",", ":")).encode())
print(len(chosen), "cases", sorted(map(str, covered)))
