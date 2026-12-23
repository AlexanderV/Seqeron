"""Oracle for the Kraken 2 minimizer / spaced-seed mode of MetagenomicsAnalyzer (B17 WP18a).

    python3 kraken_minimizer_oracle.py mmscanner_dir [work_dir] [seed] [runs]

mmscanner_dir holds mmscanner.cc, mmscanner.h and kraken2_headers.h of kraken2 v2.1.3
(https://raw.githubusercontent.com/DerrickWood/kraken2/v2.1.3/src/...; compiled unmodified, not redistributed here).
Needs the kraken2 2.1.3 package (apt-get install kraken2: /usr/lib/kraken2/build_db, kraken2, kraken2-inspect),
g++ and dotnet. Compared: (1) minimizer and ambiguity flag of every k-mer (MinimizerScanner); (2) minimizers per
taxon of the built database (kraken2-inspect); (3) call, C and Q of every read / pair (kraken2 output).
"""
import json
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HARNESS = r"""
#include "mmscanner.h"
#include <iostream>
int main() {
  long k, l; uint64_t mask, toggle; std::string seq;
  while (std::cin >> k >> l >> mask >> toggle >> seq) {
    if (mask) {  // utilities.cc ExpandSpacedSeedMask
      uint64_t m = 0;
      for (int i = 31; i >= 0; i--) { m <<= 2; if ((mask >> i) & 1) m |= 3; }
      mask = m;
    }
    kraken2::MinimizerScanner s(k, l, mask, true, toggle);
    s.LoadSequence(seq);
    uint64_t *p; bool first = true;
    while ((p = s.NextMinimizer())) {
      std::cout << (first ? "" : " ") << *p << (s.is_ambiguous() ? "A" : "");
      first = false;
    }
    std::cout << "\n";
  }
}
"""
DEFAULT_TOGGLE = 0xe37e28c4271b5a2d


def rnd(n):
    return "".join(random.choice("ACGT") for _ in range(n))


def noisy(seq, p_sub=0.0, p_n=0.0, p_low=0.0):
    out = []
    for c in seq:
        if random.random() < p_sub:
            c = random.choice("ACGT")
        if random.random() < p_n:
            c = "N"
        if random.random() < p_low:
            c = c.lower()
        out.append(c)
    return "".join(out)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))


def params():
    if random.random() < 0.25:
        k, l, spaces = 35, 31, 7
    else:
        l = random.choice([1, 2, 4, 5, 8, 11, 15, 21, 31]) if random.random() < 0.5 else random.randint(3, 31)
        k = l if random.random() < 0.15 else l + random.randint(0, 12)
        spaces = random.randint(0, l // 4)
    template = "1" * (l - 2 * spaces) + "01" * spaces
    return k, l, template


def scan_cases(n):
    cases = []
    for _ in range(n):
        k, l, template = params()
        if random.random() < 0.2:
            template = "".join(random.choice("01") for _ in range(l))
        seq = noisy(rnd(random.randint(1, 4 * k + 10)), p_n=random.choice([0, 0.005, 0.03, 0.15]), p_low=0.1)
        if random.random() < 0.1:
            seq = (rnd(3) * len(seq))[:len(seq)]
        cases.append(dict(k=k, l=l, template=template, seq=seq,
                          toggle=random.choice([DEFAULT_TOGGLE, DEFAULT_TOGGLE, 0, random.getrandbits(63)])))
    return cases


def run_case():
    k, l, template = params()
    l = max(l, 12)
    k = max(k, l)
    spaces = template.count("0") if len(template) == l else min(7, l // 4)
    template = "1" * (l - 2 * spaces) + "01" * spaces if spaces <= l // 4 else "1" * l
    size = random.randint(5, 14)
    parent = {1: 1}
    for node in range(2, size + 1):
        parent[node] = random.randint(1, node - 1)
    leaves = [n for n in parent if n != 1]
    pool = [rnd(random.randint(60, 250)) for _ in range(6)]
    refs = []
    for _ in range(random.randint(3, 8)):
        seq = "".join(noisy(random.choice(pool), p_sub=random.choice([0, 0, 0.02])) if random.random() < 0.6
                      else rnd(random.randint(30, 200)) for _ in range(random.randint(1, 4)))
        refs.append([random.choice(leaves), noisy(seq, p_n=random.choice([0, 0.004]), p_low=0.05)])
    paired = random.random() < 0.3

    def read():
        ref = random.choice(refs)[1]
        n = random.randint(max(1, k - 3), k + 120)
        start = random.randint(0, max(0, len(ref) - n))
        s = ref[start:start + n]
        if random.random() < 0.4:
            s += random.choice(refs)[1][:random.randint(0, 80)]
        if random.random() < 0.15:
            s += rnd(random.randint(1, 60))
        s = noisy(s, p_sub=random.choice([0, 0.01, 0.05]), p_n=random.choice([0, 0, 0.01, 0.05]))
        return revcomp(s) if random.random() < 0.5 else s

    reads = [[read(), read()] if paired else [read()] for _ in range(60)]
    case = dict(k=k, l=l, template=template, paired=paired, taxonomy=[[n, p] for n, p in parent.items()],
                references=refs, reads=reads, confidence=random.choice([0, 0, 0.05, 0.3, 0.5, 0.8, 1.0]),
                groups=random.choice([0, 1, 2, 2, 3, 6]))
    if random.random() < 0.2:
        case["subsample"] = random.choice([0.25, 0.5, 0.75])
    return case


def kraken(case, d):
    """Builds the database with build_db and classifies with kraken2; fills case['minHash']."""
    tax = d / "tax"
    tax.mkdir(parents=True)
    (tax / "nodes.dmp").write_text("".join(
        f"{n}\t|\t{p}\t|\tno rank\t|\t-\t|\n" for n, p in case["taxonomy"]))
    (tax / "names.dmp").write_text("".join(
        f"{n}\t|\tt{n}\t|\t\t|\tscientific name\t|\n" for n, p in case["taxonomy"]))
    (d / "map").write_text("".join(f"s{i}\t{t}\n" for i, (t, _) in enumerate(case["references"])))
    library = "".join(f">s{i}\n{s}\n" for i, (_, s) in enumerate(case["references"]))
    capacity = 4_000_000
    cmd = ["/usr/lib/kraken2/build_db", "-k", str(case["k"]), "-l", str(case["l"]), "-S", case["template"],
           "-H", str(d / "hash.k2d"), "-t", str(d / "taxo.k2d"), "-o", str(d / "opts.k2d"), "-n", str(tax),
           "-m", str(d / "map"), "-c", str(capacity), "-p", "1", "-B", "1000000", "-b", "1000000"]
    if "subsample" in case:
        cmd[cmd.index("-c") + 1] = str(int(capacity / case["subsample"]))
        cmd += ["-M", str(capacity)]
        frac = capacity * 1.0 / int(capacity / case["subsample"])
        case["minHash"] = min(2**64 - 1, int((1 - frac) * float(2**64 - 1)))
    subprocess.run(cmd, input=library, text=True, check=True, capture_output=True)

    files = []
    for mate in range(2 if case["paired"] else 1):
        f = d / f"reads{mate}.fa"
        # kraken2 2.1.3 seqreader.cc LoadBatch (--paired) appends the last line of each file a second time,
        # so a sentinel record is added and its output line dropped.
        f.write_text("".join(f">r{i}\n{r[mate]}\n" for i, r in enumerate(case["reads"])) + ">sentinel\nN\n")
        files.append(str(f))
    cmd = ["kraken2", "--db", str(d), "--confidence", str(case["confidence"]),
           "--minimum-hit-groups", str(case["groups"])] + (["--paired"] if case["paired"] else []) + files
    out = subprocess.run(cmd, text=True, check=True, capture_output=True).stdout
    parent = dict(case["taxonomy"])

    def in_clade(node, clade):
        while True:
            if node == clade:
                return True
            if node == 1:
                return False
            node = parent[node]

    calls = []
    for line in out.splitlines()[:-1]:
        fields = line.split("\t")
        call = int(fields[2])
        c = q = 0
        for item in fields[4].split():
            if item == "|:|" or item == "0:0":
                continue
            taxon, count = item.split(":")
            q += int(count)
            if call and taxon not in ("A", "0") and in_clade(int(taxon), call):
                c += int(count)
        calls.append([call, c, q])
    inspect = subprocess.run(["kraken2-inspect", "--db", str(d)], text=True, check=True, capture_output=True).stdout
    counts = {}
    for line in inspect.splitlines():
        if not line.startswith("#"):
            fields = line.split("\t")
            if int(fields[2]):
                counts[fields[4].strip()] = int(fields[2])
    return calls, counts


def main():
    source = Path(sys.argv[1]).resolve()
    work = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(tempfile.mkdtemp())
    random.seed(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    n_runs = int(sys.argv[4]) if len(sys.argv) > 4 else 300
    shutil.rmtree(work / "db", ignore_errors=True)
    work.mkdir(parents=True, exist_ok=True)
    (work / "harness.cc").write_text(HARNESS)
    subprocess.run(["g++", "-O2", "-std=c++11", "-I", str(source), str(work / "harness.cc"),
                    str(source / "mmscanner.cc"), "-o", str(work / "scanner")], check=True)

    scans = scan_cases(20000)
    stdin = "".join(f"{c['k']} {c['l']} {int(c['template'], 2)} {c['toggle']} {c['seq']}\n" for c in scans)
    expected_scans = subprocess.run([str(work / "scanner")], input=stdin, text=True, check=True,
                                    capture_output=True).stdout.split("\n")[:-1]
    runs = [run_case() for _ in range(n_runs)]
    expected = [kraken(case, work / "db" / str(i)) for i, case in enumerate(runs)]

    (work / "cases.json").write_text(json.dumps(dict(scans=scans, runs=runs)))
    driver = work / "kraken_minimizer_driver.cs"
    repo = Path(__file__).resolve().parents[4]
    driver.write_text((Path(__file__).with_name("kraken_minimizer_driver.cs")).read_text()
                      .replace("../../../../", f"{repo}/"))
    subprocess.run(["dotnet", "run", "-c", "Release", driver.name, "--", "cases.json", "results.json"],
                   cwd=work, check=True)
    got = json.loads((work / "results.json").read_text())

    bad_scans = [i for i, (a, b) in enumerate(zip(expected_scans, got["scans"])) if a != b]
    bad_reads = bad_counts = reads = classified = kmers = 0
    for (calls, counts), mine in zip(expected, got["runs"]):
        reads += len(calls)
        classified += sum(1 for c in calls if c[0])
        kmers += sum(counts.values())
        bad_reads += sum(1 for a, b in zip(calls, mine["calls"]) if a != b) + abs(len(calls) - len(mine["calls"]))
        bad_counts += counts != mine["counts"]
    for n, ((calls, _), mine) in enumerate(zip(expected, got["runs"])):
        for j, (a, b) in enumerate(zip(calls, mine["calls"])):
            if a != b and "-v" in sys.argv:
                c = runs[n]
                print(n, j, "kraken", a, "got", b, {x: c[x] for x in ("k", "l", "paired", "confidence", "groups")})
    total = sum(len(s.split()) for s in expected_scans)
    print(f"scanner: {len(scans)} sequences, {total} k-mers, {len(bad_scans)} differ")
    print(f"databases: {len(runs)} ({kmers} minimizers), {bad_counts} differ in minimizers per taxon")
    print(f"reads/pairs: {reads} ({classified} classified), {bad_reads} differ in call/C/Q")
    if bad_scans:
        print("first differing scan:", scans[bad_scans[0]], expected_scans[bad_scans[0]], got["scans"][bad_scans[0]],
              sep="\n")
    sys.exit(1 if bad_scans or bad_reads or bad_counts else 0)


if __name__ == "__main__":
    main()
