"""Oracle for MetagenomicsAnalyzer.VoteBinTaxonomy against BAT's own weighted-LCA code.

    python3 bin_taxonomy_oracle.py /path/to/CAT_pack/tax.py [work_dir]

tax.py: https://raw.githubusercontent.com/MGXlab/CAT_pack/master/CAT_pack/tax.py (not redistributed here).
The three voting functions are taken unmodified from that file (the rest of the package is not needed) and compared
with the C# vote on random taxonomies: supported taxa, their order and their support fractions.
"""
import ast
import json
import logging
import random
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

import numpy as np


def load_cat(tax_py):
    wanted = {"sum_bitscores", "sum_taxid_bitscores", "find_weighted_LCA"}
    tree = ast.parse(Path(tax_py).read_text())
    body = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in wanted]
    assert {n.name for n in body} == wanted
    module = ast.Module(body=[ast.ImportFrom("__future__", [ast.alias("annotations")], 0)] + body, type_ignores=[])
    names = dict(np=np, log=logging.getLogger("cat"), perf_counter=perf_counter, Decimal=Decimal,
                 ORF=SimpleNamespace(NO_TAXID=-1), WeightedLCA=lambda **kw: SimpleNamespace(**kw))
    exec(compile(ast.fix_missing_locations(module), str(tax_py), "exec"), names)
    return names["find_weighted_LCA"]


class Taxonomy:
    def __init__(self, parent):  # parent[i] for ids 1..n; index 0 unused; the root is its own parent
        self.parents = np.array(parent, dtype=np.int64)
        self.depth = np.zeros(len(parent), dtype=np.int64)
        for i in range(2, len(parent)):
            self.depth[i] = self.depth[parent[i]] + 1

    def find_lineage(self, taxid):
        lineage = [int(taxid)]
        while self.parents[lineage[-1]] != lineage[-1]:
            lineage.append(int(self.parents[lineage[-1]]))
        return lineage


def main():
    find_weighted_lca = load_cat(sys.argv[1])
    work = Path(sys.argv[2] if len(sys.argv) > 2 else tempfile.mkdtemp())
    work.mkdir(parents=True, exist_ok=True)
    rng = random.Random(17)
    cases = []
    for _ in range(6000):
        n = rng.randint(1, 25)
        parent = [0, 1] + [rng.randint(max(1, i - 4), i - 1) for i in range(2, n + 1)]
        votes = [[rng.randint(1, n), rng.choice([0, rng.randint(1, 10), rng.randint(1, 1000)])]
                 for _ in range(rng.randint(0, 12))]
        f = rng.choice(["0", "0.01", "0.1", "0.3", "0.3", "0.5", "0.7", "0.99"])
        cases.append({"parent": parent, "votes": votes, "f": f})

    (work / "cases.json").write_text(json.dumps(cases))
    source = Path(__file__).resolve().parent / "bin_taxonomy_driver.cs"
    root = Path(__file__).resolve().parents[4]
    (work / "bin_taxonomy_driver.cs").write_text(source.read_text().replace("../../../../", f"{root}/"))
    subprocess.run(["dotnet", "run", "-c", "Release", "bin_taxonomy_driver.cs", "--", "cases.json", "results.json"],
                   cwd=work, check=True)
    results = json.loads((work / "results.json").read_text())

    mismatches, assigned, multiple, max_diff = 0, 0, 0, 0.0
    for case, got in zip(cases, results):
        votes = case["votes"]
        expected = []
        if any(w > 0 for _, w in votes):
            r = find_weighted_lca(
                Taxonomy(case["parent"]), np.zeros(len(votes), dtype=np.int64),
                np.array([t if w > 0 else -1 for t, w in votes], dtype=np.int32),
                np.array([w for _, w in votes], dtype=np.int64), Decimal(case["f"]), 1)
            for i, taxid in enumerate(r.assignment_taxon):
                start, end = r.lineage_offsets[i:i + 2]
                own = list(r.lineage_taxids[start:end]).index(taxid)
                expected.append((int(taxid), float(r.lineage_bitscores[start + own]) / float(r.total[0])))
        assigned += len(expected)
        multiple += len(expected) > 1
        if [t for t, _ in expected] != [a["t"] for a in got]:
            mismatches += 1
        else:
            max_diff = max([max_diff] + [abs(s - a["s"]) for (_, s), a in zip(expected, got)])
    print(f"cases={len(cases)} assignments={assigned} multi-assignment cases={multiple} "
          f"mismatches={mismatches} max support diff={max_diff}")
    shutil.rmtree(work / "bin", ignore_errors=True)
    sys.exit(1 if mismatches else 0)


if __name__ == "__main__":
    main()
