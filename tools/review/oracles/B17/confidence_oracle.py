"""Oracle for the confidence re-walk and paired-read pooling of MetagenomicsAnalyzer.ClassifyReads / ClassifyReadPairs.

    python3 confidence_oracle.py classify.cc kraken-filter [work_dir]

classify.cc: https://raw.githubusercontent.com/DerrickWood/kraken2/v2.1.3/src/classify.cc  (ResolveTree is compiled
unmodified, with a minimal Taxonomy class); kraken-filter:
https://raw.githubusercontent.com/DerrickWood/kraken/master/scripts/kraken-filter  (run unmodified with a stub
krakenlib.pm). Neither file is redistributed here. Needs g++, perl and dotnet. Q = non-ambiguous k-mers.
"""
import json
import random
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

HARNESS = r"""
#include <cmath>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using std::vector;
typedef uint64_t taxid_t;
typedef std::unordered_map<taxid_t, uint32_t> taxon_counts_t;
struct Options { double confidence_threshold; };
struct Node { taxid_t parent_id; };
struct Taxonomy {
  vector<Node> n;
  const vector<Node> &nodes() const { return n; }
  bool IsAAncestorOfB(taxid_t a, taxid_t b) const {
    if (!a || !b) return false;
    for (; b; b = n[b].parent_id) if (a == b) return true;
    return false;
  }
  taxid_t LowestCommonAncestor(taxid_t a, taxid_t b) const {
    if (!a || !b) return a ? a : b;
    while (a != b) { if (a > b) a = n[a].parent_id; else b = n[b].parent_id; }
    return a;
  }
};
@RESOLVE_TREE@
int main() {
  size_t cases, size, hits, total;
  std::cin >> cases;
  while (cases--) {
    Taxonomy tax; Options opts; taxon_counts_t counts;
    std::cin >> size; tax.n.resize(size);
    for (size_t i = 0; i < size; i++) std::cin >> tax.n[i].parent_id;
    std::cin >> opts.confidence_threshold >> total >> hits;
    while (hits--) { taxid_t t; uint32_t c; std::cin >> t >> c; counts[t] = c; }
    std::cout << ResolveTree(counts, tax, total, opts) << "\n";
  }
}
"""


def kmer(v):
    return "A" + "".join("ACGT"[(v >> (2 * i)) & 3] for i in range(8)) + "A"


def main():
    classify, kraken_filter = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    work = Path(sys.argv[3] if len(sys.argv) > 3 else tempfile.mkdtemp()).resolve()
    (work / "db/taxonomy").mkdir(parents=True, exist_ok=True)

    source = classify.read_text()
    start = source.rindex("taxid_t ResolveTree(")
    function = source[start:source.index("\n}\n", start) + 3]
    (work / "harness.cc").write_text(HARNESS.replace("@RESOLVE_TREE@", function))
    subprocess.run(["g++", "-O2", "-std=c++11", "-o", "harness", "harness.cc"], cwd=work, check=True)

    rng = random.Random(1716)
    cases = []
    for _ in range(3000):
        n = rng.randint(1, 20)
        parent = [0, 0] + [rng.randint(max(1, i - 4), i - 1) for i in range(2, n + 1)]
        focus = rng.sample(range(1, n + 1), min(n, rng.randint(1, 4)))
        labels = [rng.choice([0, "A"] + focus * 3) for _ in range(rng.randint(1, 30))]
        database, segments = {}, []
        for i, label in enumerate(labels):
            if label == "A":
                segments.append("N" * 10)
                continue
            segments.append(kmer(i))
            if label:
                database[kmer(i)] = label
        cut = rng.randint(0, len(segments))
        q = sum(label != "A" for label in labels)
        threshold = rng.choice([0, 1, round(rng.random(), 2), rng.randint(0, max(q, 1)) / max(q, 1)])
        cases.append({"parent": parent, "database": database, "threshold": threshold, "labels": labels,
                      "mate1": "N".join(segments[:cut]), "mate2": "N".join(segments[cut:])})

    (work / "cases.json").write_text(json.dumps(cases))
    driver = Path(__file__).with_name("confidence_driver.cs").read_text().replace(
        "../../../../src", str(Path(__file__).resolve().parents[4] / "src"))
    (work / "confidence_driver.cs").write_text(driver)
    subprocess.run(["dotnet", "run", "-c", "Release", "confidence_driver.cs", "--", "cases.json", "results.json"],
                   cwd=work, check=True)
    results = json.loads((work / "results.json").read_text())

    lines = [str(len(cases))]
    for case in cases:
        counts = Counter(x for x in case["labels"] if x not in (0, "A"))
        q = sum(x != "A" for x in case["labels"])
        lines.append(f"{len(case['parent'])} {' '.join(map(str, case['parent']))} {case['threshold']!r} {q} "
                     f"{len(counts)} " + " ".join(f"{t} {c}" for t, c in counts.items()))
    reference = list(map(int, subprocess.run([work / "harness"], input="\n".join(lines), text=True,
                                             capture_output=True, check=True).stdout.split()))

    # kraken-filter re-walks the unfiltered call of each read.
    shutil.copy(kraken_filter, work / "kraken-filter")
    (work / "krakenlib.pm").write_text("package krakenlib;\nsub find_db { return $_[0]; }\n1;\n")
    walk_mismatch = boundary = 0
    for case, got, ref in zip(cases, results, reference):
        (work / "db/taxonomy/nodes.dmp").write_text("".join(
            f"{i}\t|\t{case['parent'][i] or 1}\t|\tno rank\t|\n" for i in range(1, len(case["parent"]))))
        hits = " ".join(f"{x}:1" for x in case["labels"])
        out = subprocess.run(["perl", "-I.", "kraken-filter", "--db", "db", "--threshold", repr(case["threshold"])],
                             input=f"C\tr\t{got['unfiltered']}\t100\t{hits}\n", cwd=work, text=True,
                             capture_output=True, check=True).stdout.split("\t")
        if got["unfiltered"] and int(out[2]) != got["call"]:
            q = got["q"]
            need = case["threshold"] * q
            boundary += abs(need - round(need)) <= 1e-5 * q
            walk_mismatch += 1

    bad = sum(got["call"] != ref for got, ref in zip(results, reference))
    moved = sum(got["call"] != got["unfiltered"] for got in results)
    unclassified = sum(got["unfiltered"] != 0 and got["call"] == 0 for got in results)
    print(f"cases {len(cases)}, labels moved by the threshold {moved} (of which unclassified {unclassified})")
    print(f"ResolveTree mismatches {bad}; kraken-filter mismatches {walk_mismatch} (at a threshold boundary {boundary})")


if __name__ == "__main__":
    main()
