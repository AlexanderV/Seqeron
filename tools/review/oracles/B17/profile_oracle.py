"""Oracle for the clade counts of MetagenomicsAnalyzer.GenerateTaxonomicProfile (A1-13, A1-14).

    python3 profile_oracle.py /path/to/KrakenTools [work_dir]

KrakenTools make_kreport.py and kreport2mpa.py (https://raw.githubusercontent.com/jenniferlu717/KrakenTools/master/,
not redistributed here) are run unmodified on random taxonomies with same-rank homonym names and random read
assignments. Compared: per-taxid clade read counts (kreport) and the lineage rows (mpa) at the seven standard ranks.
"""
import json
import random
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

from scipy.stats import entropy

RANKS = [("superkingdom", "D", "k"), ("phylum", "P", "p"), ("class", "C", "c"), ("order", "O", "o"),
         ("family", "F", "f"), ("genus", "G", "g"), ("species", "S", "s")]
CODE = {r: c for r, c, _ in RANKS}


def random_taxonomy(rng):
    nodes = {1: ("root", "no rank", 1, -1)}  # id: name, rank, parent, index into RANKS

    def add(parent, level):
        for _ in range(rng.randint(1, 3 if level < 3 else 2)):
            tid = len(nodes) + 1
            par = parent
            if rng.random() < 0.15:  # intermediate, non-standard rank
                nodes[tid] = (f"clade{tid}", "no rank", par, -1)
                par, tid = tid, tid + 1
            rank = level
            if 1 <= level < 6 and rng.random() < 0.15:
                rank = level + 1  # a rank missing from this lineage
            # few names per rank: homonyms under different parents are common (siblings stay distinct)
            used = {v[0] for v in nodes.values() if v[2] == par}
            name = rng.choice([n for n in (f"{RANKS[rank][2].upper()}name {i}" for i in range(12)) if n not in used])
            nodes[tid] = (name, RANKS[rank][0], par, rank)
            if rank < 6:
                add(tid, rank + 1)

    add(1, 0)
    return nodes


def main():
    tools = Path(sys.argv[1]).resolve()
    work = Path(sys.argv[2] if len(sys.argv) > 2 else tempfile.mkdtemp()).resolve()
    work.mkdir(parents=True, exist_ok=True)
    rng = random.Random(1713)
    cases, expected = [], []
    while len(cases) < 150:
        nodes = random_taxonomy(rng)
        # reads are assigned to a taxon below the root (ranked or intermediate)
        reads = [rng.choice(list(nodes)[1:]) for _ in range(rng.randint(1, 120))]
        depth, order, children = {1: 0}, [], {}
        for tid in list(nodes)[1:]:
            children.setdefault(nodes[tid][2], []).append(tid)
            depth[tid] = depth[nodes[tid][2]] + 1
        stack = [1]
        while stack:  # parents before children
            t = stack.pop()
            order.append(t)
            stack += children.get(t, [])
        (work / "tax.txt").write_text("".join(
            f"{t}\t|\t{nodes[t][2]}\t|\t{'R' if t == 1 else CODE.get(nodes[t][1], '-')}\t|\t{depth[t]}\t|\t{nodes[t][0]}\n"
            for t in order))
        (work / "reads.kraken").write_text("".join(f"C\tr{i}\t{t}\t10\t{t}:1\n" for i, t in enumerate(reads)))
        for cmd in ([tools / "make_kreport.py", "-i", "reads.kraken", "-t", "tax.txt", "-o", "report.txt"],
                    [tools / "kreport2mpa.py", "-r", "report.txt", "-o", "report.mpa", "--keep-spaces"]):
            subprocess.run([sys.executable, "-I", *map(str, cmd)], cwd=work, check=True, stdout=subprocess.DEVNULL)

        by_id = {}
        for line in (work / "report.txt").read_text().splitlines():
            f = line.split("\t")
            if f[3] in CODE.values():
                by_id[int(f[4])] = int(f[1])
        mpa = Counter()
        for line in (work / "report.mpa").read_text().splitlines():
            path, n = line.rsplit("\t", 1)
            parts = ["k" + p[1:] if p.startswith("d__") else p for p in path.split("|")]
            mpa["|".join(parts)] += int(n)  # same-lineage rows cannot occur (sibling names are distinct)
        species = [n for t, n in by_id.items() if nodes[t][1] == "species"]
        def under_domain(t):
            while t != 1 and nodes[t][1] != "superkingdom":
                t = nodes[t][2]
            return t != 1

        classified = sum(map(under_domain, reads))  # reads above every domain have no kingdom
        cases.append({"nodes": [[t, v[0], v[1], v[2]] for t, v in nodes.items()], "reads": reads})
        expected.append((classified, by_id, dict(mpa), float(entropy(species)) if species else 0.0, nodes))

    (work / "cases.json").write_text(json.dumps(cases))
    shutil.copy(Path(__file__).with_name("profile_driver.cs"), work / "profile_driver.cs")
    driver = (work / "profile_driver.cs").read_text().replace(
        "../../../../src", str(Path(__file__).resolve().parents[4] / "src"))
    (work / "profile_driver.cs").write_text(driver)
    subprocess.run(["dotnet", "run", "-c", "Release", "profile_driver.cs", "--", "cases.json", "results.json"],
                   cwd=work, check=True)
    results = json.loads((work / "results.json").read_text())

    bad_id = bad_name = 0
    clades = homonym_cases = 0
    max_h = 0.0
    for (total, by_id, mpa, h, nodes), got in zip(expected, results):
        clades += len(by_id)
        names = Counter((nodes[t][1], nodes[t][0]) for t in by_id)
        homonym_cases += any(v > 1 for v in names.values())
        bad_id += got["classified"] != total or {c["t"]: c["n"] for c in got["byId"]} != by_id \
            or len(got["byId"]) != len(by_id)
        # Intermediate "no rank" nodes are not part of either lineage string.
        lineages = [Counter(), Counter()]
        for total_by_lineage, rows in zip(lineages, (got["byName"], got["byId"])):
            for c in rows:
                total_by_lineage[c["l"]] += c["n"]
        bad_name += any(dict(x) != mpa for x in lineages)
        max_h = max(max_h, abs(got["shannon"] - h))
    print(f"cases {len(cases)} (with same-rank homonyms: {homonym_cases}), clades {clades}")
    print(f"per-taxid clade-count mismatches {bad_id}; lineage-row mismatches {bad_name}; max |Shannon diff| {max_h:.2e}")


if __name__ == "__main__":
    main()
