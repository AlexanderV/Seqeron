"""Oracle for the Bracken port: BuildBrackenKmerDistribution, ParseBrackenKmerDistribution, EstimateBrackenAbundance.

    python3 bracken_oracle.py /path/to/Bracken/src [work_dir]

Needs the files of https://raw.githubusercontent.com/jenniferlu717/Bracken/master/src/ (not redistributed here):
kmer2read_distr.cpp, kmer2read_headers.h, ctime.cpp, ctime.h, taxonomy.cpp, taxonomy.h, kraken_processing.cpp,
kraken_processing.h, generate_kmer_distribution.py, est_abundance.py. They are compiled / run unmodified. Needs g++ and
dotnet. The per-k-mer LCA lists (Kraken's database.kraken) are built here independently of the C# database.
"""
import json
import random
import subprocess
import sys
import tempfile
from itertools import groupby
from pathlib import Path

RANKS = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]
CODE = dict(zip(RANKS, "DPCOFGS"))


def canonical(kmer):
    return min(kmer, kmer[::-1].translate(str.maketrans("ACGT", "TGCA")))


def random_case(rng):
    nodes = {1: ("root", "no rank", 1)}

    def add(parent, level):
        for _ in range(rng.randint(1, 2) if level else rng.randint(1, 3)):
            tid = len(nodes) + 1
            par, rank = parent, level
            if rng.random() < 0.1:  # intermediate node without a standard rank
                nodes[tid] = (f"x{tid}", "no rank", par)
                par, tid = tid, tid + 1
            if 1 <= level < 6 and rng.random() < 0.08:
                rank = level + 1  # lineage lacking a rank
            nodes[tid] = (f"t{tid}", RANKS[rank], par)
            if rank < 6:
                add(tid, rank + 1)
            elif rng.random() < 0.4:
                for _ in range(rng.randint(1, 3)):
                    nodes[len(nodes) + 1] = (f"strain{len(nodes) + 1}", "no rank", tid)

    add(1, 0)
    parents = {v[2] for v in nodes.values()}
    genomes = [t for t in nodes if t != 1 and (t not in parents or rng.random() < 0.08)]
    k = rng.randint(8, 12)

    def dna(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    # shared segments at every ancestor give k-mers with LCAs at all levels
    segment = {t: dna(rng.randint(0, 50)) for t in nodes}
    refs = []
    for g in genomes:
        for _ in range(rng.choice([1, 1, 1, 2])):
            parts, t = [], g
            while True:
                if rng.random() < 0.8:
                    parts.append(segment[t])
                if t == 1:
                    break
                t = nodes[t][2]
            parts += [dna(rng.randint(0, 60)), rng.choice(["", "", "N", "NNN"]), dna(rng.randint(0, 40))]
            rng.shuffle(parts)
            refs.append((g, "".join(parts)))
    read_length = k + rng.choice([0, 1, rng.randint(2, 40)])
    return nodes, refs, k, read_length


def path(nodes, t):
    out = [t]
    while t != 1:
        t = nodes[t][2]
        out.append(t)
    return out


def lca(nodes, a, b):
    seen = set(path(nodes, a))
    return next(x for x in path(nodes, b) if x in seen)


def kraken_report(nodes, reads, unclassified):
    """Report lines in kraken order: depth first, children by clade reads descending, then taxid."""
    clade = {1: 0}
    for t, n in reads.items():
        for x in path(nodes, t):
            clade[x] = clade.get(x, 0) + n
    total = clade[1] + unclassified
    lines = [f"{100 * unclassified / total:.2f}\t{unclassified}\t{unclassified}\tU\t0\tunclassified"] if unclassified else []
    stack = [(1, 0, "R")]
    while stack:
        t, depth, code = stack.pop()
        lines.append(f"{100 * clade[t] / total:.2f}\t{clade[t]}\t{reads.get(t, 0)}\t{code}\t{t}\t{'  ' * depth}{nodes[t][0]}")
        kids = sorted((c for c in clade if c != 1 and nodes[c][2] == t), key=lambda c: (-clade[c], c))
        for c in reversed(kids):
            sub = CODE.get(nodes[c][1]) or (code + "1" if len(code) == 1 else code[:-1] + str(int(code[-1]) + 1))
            stack.append((c, depth + 1, sub))
    return "\n".join(lines) + "\n"


def main():
    src = Path(sys.argv[1]).resolve()
    work = Path(sys.argv[2] if len(sys.argv) > 2 else tempfile.mkdtemp()).resolve()
    work.mkdir(parents=True, exist_ok=True)
    subprocess.run(["g++", "-O2", "-fopenmp", "-std=c++11", "-o", str(work / "kmer2read_distr"),
                    *(str(src / f) for f in ("kmer2read_distr.cpp", "ctime.cpp", "taxonomy.cpp",
                                             "kraken_processing.cpp"))], check=True, stderr=subprocess.DEVNULL)
    rng = random.Random(1715)

    def run(*cmd, **kw):
        return subprocess.run([str(c) for c in cmd], cwd=work, stdout=subprocess.DEVNULL,
                              stderr=subprocess.DEVNULL, **kw)

    cases, expected = [], []
    for case in range(150):
        nodes, refs, k, read_length = random_case(rng)
        database = {}
        for t, seq in refs:
            for i in range(len(seq) - k + 1):
                w = seq[i:i + k]
                if "N" not in w:
                    key = canonical(w)
                    database[key] = lca(nodes, database[key], t) if key in database else t
        (work / "nodes.dmp").write_text("".join(
            f"{t}\t|\t{v[2]}\t|\t{v[1]}\t|\t\n" for t, v in nodes.items()))
        (work / "seqid2taxid.map").write_text("".join(f"s{i}\t{t}\n" for i, (t, _) in enumerate(refs)))
        lines = []
        for i, (t, seq) in enumerate(refs):
            taxa = ["A" if "N" in seq[p:p + k] else str(database[canonical(seq[p:p + k])])
                    for p in range(len(seq) - k + 1)]
            if taxa:
                runs = " ".join(f"{x}:{len(list(g))}" for x, g in groupby(taxa))
                lines.append(f"C\ts{i}\t{t}\t{len(seq)}\t{runs}\n")
        (work / "database.kraken").write_text("".join(lines))
        run(work / "kmer2read_distr", "--seqid2taxid", "seqid2taxid.map", "--taxonomy", ".", "--kraken",
            "database.kraken", "--output", "counts.txt", "-k", k, "-l", read_length, check=True)
        distrib = work / f"distrib{case}.txt"
        run(sys.executable, "-I", src / "generate_kmer_distribution.py", "-i", "counts.txt", "-o", distrib, check=True)
        reference = []
        for line in distrib.read_text().splitlines()[1:]:
            mapped, rest = line.split("\t")
            for record in rest.split():
                g, m, total = map(int, record.split(":"))
                reference.append([int(mapped), g, m, total])

        runs_in, runs_out = [], []
        mapped_ids = sorted({r[0] for r in reference if r[0]} | {1})
        for r in range(8):
            reads = {}
            for t in rng.sample(list(nodes), rng.randint(1, min(len(nodes), 30))):
                reads[t] = rng.choice([1, 2, rng.randint(1, 30), rng.randint(1, 5000)])
            for t in rng.sample(mapped_ids, rng.randint(0, min(len(mapped_ids), 5))):
                reads[t] = rng.randint(1, 500)
            level = rng.choice(["S", "S", "G", "F", "P", "D", "O", "S1", "G1", "auto"])
            threshold = rng.choice([0, 1, 10, 10, 50])
            used = distrib
            if r >= 4:  # a distribution with arbitrary fractions over the same taxa
                used = work / f"random{case}_{r}.txt"
                by_mapped = {}
                for t in rng.sample(list(nodes), rng.randint(1, len(nodes))):
                    genomes = rng.sample(list(nodes), rng.randint(1, min(len(nodes), 12)))
                    by_mapped[t] = " ".join(f"{g}:{rng.randint(1, 100)}:{rng.randint(100, 200)}" for g in genomes)
                used.write_text("header\n" + "".join(f"{t}\t{v} \n" for t, v in by_mapped.items()))
            unclassified = rng.choice([0, rng.randint(1, 100)])
            (work / "in.kreport").write_text(kraken_report(nodes, reads, unclassified))
            for f in ("out.tsv", "out.kreport"):
                (work / f).unlink(missing_ok=True)
            if level == "auto":
                threshold = 10  # upstream -e compares reads with the -t string and crashes when -t is passed
            options = ["-e"] if level == "auto" else ["-l", level, "-t", threshold]
            done = run(sys.executable, "-I", src / "est_abundance.py", "-i", "in.kreport", "-k", used, "-o", "out.tsv",
                       "--out-report", "out.kreport", *options)
            runs_out.append(None if done.returncode else
                            ((work / "out.tsv").read_text().splitlines()[1:],
                             (work / "out.kreport").read_text().splitlines()))
            runs_in.append({"distribution": str(used), "reads": list(reads.items()), "threshold": threshold,
                            "level": None if level == "auto" else level})
        cases.append({"nodes": [[t, *v] for t, v in nodes.items()], "refs": refs, "k": k,
                      "readLength": read_length, "runs": runs_in})
        expected.append((reference, runs_out))

    (work / "cases.json").write_text(json.dumps(cases))
    driver = Path(__file__).with_name("bracken_driver.cs").read_text().replace(
        "../../../../src", str(Path(__file__).resolve().parents[4] / "src"))
    (work / "bracken_driver.cs").write_text(driver)
    subprocess.run(["dotnet", "run", "-c", "Release", "bracken_driver.cs", "--", "cases.json", "results.json"],
                   cwd=work, check=True)
    results = json.loads((work / "results.json").read_text())

    records = bad_distribution = tables = rows = lines_total = bad_table = bad_report = failures = bad_failure = 0
    moved = 0
    for (reference, runs_out), got in zip(expected, results):
        records += len(reference)
        bad_distribution += sorted(map(tuple, reference)) != sorted(map(tuple, got["distribution"]))
        for ref, mine in zip(runs_out, got["runs"]):
            if ref is None or "failed" in mine:
                failures += ref is None
                bad_failure += (ref is None) != ("failed" in mine)
                continue
            table, report = ref
            tables += 1
            rows += len(table)
            lines_total += len(report)
            moved += sum(int(x.split("\t")[4]) > 0 for x in table)
            bad_table += sorted(table) != sorted(mine["table"])
            bad_report += report != mine["report"]
    print(f"databases {len(cases)}, distribution records {records}, databases with mismatches {bad_distribution}")
    print(f"estimations {tables}, rows {rows} ({moved} with added reads), report lines {lines_total}: "
          f"table mismatches {bad_table}, report mismatches {bad_report}")
    print(f"reference failures {failures}, disagreements on failing {bad_failure}")


if __name__ == "__main__":
    main()
