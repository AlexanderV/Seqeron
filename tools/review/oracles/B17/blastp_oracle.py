"""Oracle for Seqeron.Genomics.Alignment.BlastProteinSearch: real NCBI BLAST+ blastp against a makeblastdb database.

    python3 blastp_oracle.py [n_cases] [seed] [work_dir]

Every HSP (subject, raw score, bit score, E-value, coordinates, identities, positives, gaps, length) is compared for
-comp_based_stats 0/1/2/3, -seg no/yes and -evalue 10/1e-3. Cases hold random, composition-biased, low-complexity,
repeated-domain (several HSPs per pair) and X-containing proteins.
"""
import json
import random
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

AA = "ARNDCQEGHILKMFPSTWYV"
BACKGROUND = [78, 51, 45, 54, 19, 43, 63, 74, 22, 51, 90, 57, 22, 39, 52, 71, 58, 13, 32, 64]
HERE = Path(__file__).resolve().parent


def rand(rng, n, bias=None):
    return "".join(rng.choices(AA, weights=bias or BACKGROUND, k=n))


def protein(rng):
    kind = rng.random()
    if kind < 0.55:
        return rand(rng, rng.randint(30, 250))
    if kind < 0.75:  # biased composition
        favoured = rng.sample(AA, 4)
        bias = [200 if a in favoured else w for a, w in zip(AA, BACKGROUND)]
        return rand(rng, rng.randint(40, 250), bias)
    if kind < 0.9:  # low-complexity runs
        parts = []
        for _ in range(rng.randint(2, 5)):
            parts.append(rand(rng, rng.randint(15, 60)))
            unit = rand(rng, rng.randint(1, 3))
            parts.append((unit * 30)[: rng.randint(8, 30)])
        return "".join(parts)
    domain = rand(rng, rng.randint(30, 80))  # repeated domain
    return "".join(rand(rng, rng.randint(0, 40)) + mutate(rng, domain, 0.15) for _ in range(rng.randint(2, 4)))


def mutate(rng, s, rate):
    out = []
    i = 0
    while i < len(s):
        r = rng.random()
        if r < rate * 0.8:
            out.append(rng.choices(AA, weights=BACKGROUND)[0])
        elif r < rate * 0.9:
            i += rng.randint(1, 4)  # deletion
            continue
        elif r < rate:
            out.append(s[i] + rand(rng, rng.randint(1, 4)))
        else:
            out.append(s[i])
        i += 1
    return "".join(out)


def make_case(rng):
    db = [protein(rng) for _ in range(rng.randint(3, 20))]
    for _ in range(rng.randint(0, 3)):  # relatives
        db.append(mutate(rng, rng.choice(db), rng.uniform(0.02, 0.5)) or "MKV")
    queries = []
    for _ in range(3):
        source = rng.choice(db)
        r = rng.random()
        if r < 0.1:
            q = source
        elif r < 0.7:
            q = mutate(rng, source, rng.uniform(0.0, 0.6))
        elif r < 0.85:
            q = mutate(rng, source[: len(source) // 2], 0.2) + rand(rng, rng.randint(10, 60)) + mutate(rng, rng.choice(db), 0.3)
        else:
            q = protein(rng)
        if rng.random() < 0.1 and len(q) > 20:
            p = rng.randrange(len(q) - 10)
            q = q[:p] + "X" * rng.randint(1, 8) + q[p + 8:]
        queries.append(q or "MKVLA")
    return {"db": db, "queries": queries, "cbs": rng.choice([0, 1, 2, 2, 2, 3]), "seg": rng.random() < 0.35,
            "evalue": rng.choice([10, 10, 10, 1e-3, 1000])}


def blastp(case, work):
    (work / "db.fa").write_text("".join(f">s{i}\n{s}\n" for i, s in enumerate(case["db"])))
    subprocess.run(["makeblastdb", "-in", "db.fa", "-dbtype", "prot", "-out", "db"], cwd=work, check=True, capture_output=True)
    results = []
    for q in case["queries"]:
        (work / "q.fa").write_text(f">q\n{q}\n")
        run = subprocess.run(
            ["blastp", "-query", "q.fa", "-db", "db", "-outfmt", "5", "-comp_based_stats", str(case["cbs"]),
             "-seg", "yes" if case["seg"] else "no", "-evalue", str(case["evalue"])], cwd=work, check=True, capture_output=True, text=True)
        hits = []
        for hit in ET.fromstring(run.stdout).iter("Hit"):
            sid = int(hit.findtext("Hit_def").split()[0].lstrip("s")) if hit.findtext("Hit_def") != "No definition line" else -1
            for h in hit.iter("Hsp"):
                v = lambda k: h.findtext("Hsp_" + k)
                hits.append([sid, int(v("score")), float(v("bit-score")), float(v("evalue")), int(v("query-from")) - 1,
                             int(v("query-to")) - 1, int(v("hit-from")) - 1, int(v("hit-to")) - 1, int(v("identity")),
                             int(v("positive")), int(v("gaps")), int(v("align-len"))])
        results.append(hits)
    return results


def close(a, b):
    return abs(a - b) <= 2e-5 * max(abs(a), abs(b)) or (a < 1e-179 and b < 1e-179)


def same(x, y):
    return len(x) == len(y) and all(
        a[0] == b[0] and a[1] == b[1] and close(a[2], b[2]) and close(a[3], b[3]) and a[4:] == b[4:] for a, b in zip(x, y))


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    work = Path(sys.argv[3] if len(sys.argv) > 3 else tempfile.mkdtemp()).resolve()
    work.mkdir(parents=True, exist_ok=True)
    cases = [make_case(rng) for _ in range(n)]
    expected = [blastp(c, work) for c in cases]
    (work / "cases.json").write_text(json.dumps(cases))
    (work / "expected.json").write_text(json.dumps(expected))
    (work / "driver.cs").write_text((HERE / "blastp_driver.cs").read_text().replace("../../../../", str(HERE.parents[3]) + "/"))
    subprocess.run(["dotnet", "run", "-c", "Release", "driver.cs", "--", "cases.json", "results.json"], cwd=work, check=True)
    actual = json.loads((work / "results.json").read_text())
    total = hsps = bad = 0
    stats = {}
    for i, (c, e, a) in enumerate(zip(cases, expected, actual)):
        for j, (x, y) in enumerate(zip(e, a)):
            total += 1
            hsps += len(x)
            key = (c["cbs"], c["seg"])
            stats.setdefault(key, [0, 0])
            stats[key][0] += 1
            if not same(x, y):
                bad += 1
                stats[key][1] += 1
                if bad <= 5:
                    print(f"case {i} query {j} cbs {c['cbs']} seg {c['seg']} evalue {c['evalue']}\n blastp  {x}\n seqeron {y}")
    print(f"queries {total}, blastp HSPs {hsps}, mismatching queries {bad}")
    print("per (cbs, seg): (queries, mismatching)", dict(sorted(stats.items())))


if __name__ == "__main__":
    main()
