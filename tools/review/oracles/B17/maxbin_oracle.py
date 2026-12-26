#!/usr/bin/env python3
"""Differential oracle: BinContigsMaxBin against MaxBin 2.2.7 (run_MaxBin.pl + src/MaxBin, bioconda maxbin2-2.2.7).

The reference wrapper calls FragGeneScan and hmmsearch by name; here both are stubs on PATH (hmmsearch writes a generated
--domtblout table), so that the wrapper's seeding, recursion, filtering and ordering and the core EM are exercised on the
same marker hits as the port.

usage: maxbin_oracle.py <MaxBin-2.2.7 dir> <empty work dir> [cases] [first seed]
       maxbin_oracle.py <MaxBin-2.2.7 dir> <empty work dir> hmmsearch      (FindMaxBinMarkerHits against HMMER 3.4)
       maxbin_oracle.py <MaxBin-2.2.7 dir> <empty work dir> fixture        (values locked by the C# unit tests)
"""
import json
import os
import random
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def markov_sequence(rng, table, length):
    state = rng.choice("ACGT") + rng.choice("ACGT")
    out = []
    for _ in range(length):
        base = rng.choices("ACGT", table[state])[0]
        out.append(base)
        state = state[1] + base
    return "".join(out)


def make_case(seed, marker_names):
    rng = random.Random(seed)
    samples = rng.choice([1, 1, 2, 3, 5, 20])
    skew = rng.choice([0.3, 0.7, 1.5])
    genomes, contigs, used = [], [], set()
    for g in range(rng.randint(2, 5)):
        if genomes and rng.random() < 0.25:      # a close relative of an earlier genome
            base = rng.choice(genomes)
            table = {k: [w * rng.uniform(0.9, 1.1) for w in v] for k, v in base[0].items()}
            level = [x * rng.uniform(0.7, 1.4) for x in base[1]]
        else:
            table = {a + b: [rng.gammavariate(1 / skew, 1) for _ in range(4)] for a in "ACGT" for b in "ACGT"}
            level = [rng.choice([rng.uniform(0.00001, 1), rng.uniform(1, 30), rng.uniform(20, 300)]) for _ in range(samples)]
        total, goal, own = 0, rng.randint(80000, 400000), []
        while total < goal:
            length = rng.randint(1100, 25000)
            while length in used:
                length += 1
            used.add(length)
            total += length
            name = f"g{g}c{len(own)}"
            own.append(name)
            seq = markov_sequence(rng, table, length)
            if rng.random() < 0.1:
                cut = rng.randint(0, length - 200)
                seq = seq[:cut] + "N" * rng.randint(1, 150) + seq[cut + 150:]
            noise = rng.choice([0.05, 0.3])
            contigs.append({"id": name, "seq": seq,
                            "abund": [round(x * rng.uniform(1 - noise, 1 + noise), 6) for x in level]})
        genomes.append((table, level, own))
    if rng.random() < 0.5:
        for i in range(rng.randint(1, 4)):
            seq = markov_sequence(rng, genomes[0][0], rng.randint(200, 999))
            contigs.append({"id": f"short{i}", "seq": seq, "abund": [1.0] * samples})
    rng.shuffle(contigs)

    presence = rng.choice([0.04, 0.3, 0.75, 0.95, 0.95])
    markers = rng.sample(marker_names, rng.choice([3, 12, 40, len(marker_names)]))
    lengths = rng.sample(range(60, 900), len(markers))      # distinct: ties would follow Perl hash order
    rows = []
    for marker, qlen in zip(markers, lengths):
        targets = []
        for _, _, own in genomes:
            if rng.random() < presence:
                targets.append(rng.choice(own))
                if rng.random() < 0.08:
                    targets.append(rng.choice(own))
        if rng.random() < 0.05:
            targets.append("short0")
        rng.shuffle(targets)
        for target in targets:
            cover = rng.choice([1.0, 1.0, 0.9, 0.45, 0.35, 0.1])
            hmm_from = rng.randint(1, max(1, qlen - int(cover * qlen)))
            hmm_to = min(qlen, hmm_from + int(cover * qlen))
            start = rng.randint(1, 500)
            gene = f"{target}_{start}_{start + 3 * qlen}_{rng.choice('+-')}"
            rows.append(f"{gene} - {qlen + 10} {marker} {marker}.1 {qlen} 1e-30 100.0 0.0 1 1 1e-30 1e-30 100.0 0.0 "
                        f"{hmm_from} {hmm_to} 1 {qlen} 1 {qlen} 0.99 -")
    return {"contigs": contigs, "domtblout": "# target name ...\n" + "\n".join(rows) + "\n", "samples": samples,
            "min_length": 1000, "iterations": rng.choice([50, 50, 50, 3]),
            "threshold": rng.choice([0.5, 0.5, 0.5, 0.9])}


def fasta_ids(path):
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return [line[1:].strip() for line in f if line.startswith(">")]


def run_reference(maxbin, work, case):
    os.makedirs(work)
    with open(os.path.join(work, "contigs.fa"), "w") as f:
        for c in case["contigs"]:
            f.write(f">{c['id']}\n{c['seq']}\n")
    args = []
    for s in range(case["samples"]):
        with open(os.path.join(work, f"abund{s}"), "w") as f:
            for c in case["contigs"]:
                f.write(f"{c['id']}\t{c['abund'][s]!r}\n")
        args += [f"-abund{s + 1}" if s else "-abund", f"abund{s}"]
    with open(os.path.join(work, "hits.domtblout"), "w") as f:
        f.write(case["domtblout"])
    stubs = os.path.join(work, "stubs")
    os.makedirs(stubs)
    scripts = {   # run_MaxBin.pl first runs each program without arguments and looks for its name in the output
        "run_FragGeneScan.pl": '#!/bin/sh\necho FragGeneScan\nfor a in "$@"; do case "$a" in -out=*) printf ">x\\nM\\n" > "${a#-out=}.faa";; esac; done\n',
        "hmmsearch": '#!/bin/sh\necho hmmsearch\nwhile [ $# -gt 0 ]; do if [ "$1" = --domtblout ]; then cp "$STUB_HITS" "$2"; fi; shift; done\n',
        "bowtie2": '#!/bin/sh\necho bowtie2 >&2\n',
    }
    for name, text in scripts.items():
        with open(os.path.join(stubs, name), "w") as f:
            f.write(text)
        os.chmod(os.path.join(stubs, name), 0o755)
    env = dict(os.environ, PATH=stubs + os.pathsep + os.environ["PATH"], STUB_HITS=os.path.join(work, "hits.domtblout"))
    cmd = ["perl", os.path.join(maxbin, "run_MaxBin.pl"), "-contig", "contigs.fa", *args, "-out", "out",
           "-min_contig_length", str(case["min_length"]), "-max_iteration", str(case["iterations"])]
    if case["threshold"] != 0.5:
        cmd += ["-prob_threshold", str(case["threshold"])]
    log = subprocess.run(cmd, cwd=work, env=env, capture_output=True, text=True, timeout=1800).stdout
    summary = os.path.join(work, "out.summary")
    if not os.path.exists(os.path.join(work, "out.noclass")) or not os.path.exists(summary):
        return {"error": log[-400:]}
    bins, single = [], case["samples"] == 1
    abundance = {}
    if not single:
        with open(os.path.join(work, "out.abundance")) as f:
            for line in f.read().splitlines()[1:]:
                parts = line.split("\t")
                abundance[parts[0]] = parts[1:]
    with open(summary) as f:
        for line in f.read().splitlines()[1:]:
            parts = line.split("\t")
            values = [parts[1]] if single else abundance[parts[0]]
            completeness, size, gc = parts[-3:]
            bins.append({"ids": fasta_ids(os.path.join(work, parts[0])), "abundance": values,
                         "completeness": completeness, "size": int(size), "gc": gc})
    return {"bins": bins, "unbinned": fasta_ids(os.path.join(work, "out.noclass")),
            "tooshort": fasta_ids(os.path.join(work, "out.tooshort"))}


def rounding_sensitive(maxbin, directory, case, reference):
    """True when the reference's own bins change under a 1e-14 relative perturbation of the abundances (collapsed seeds:
    every probability is 0.5 up to the last bits of its 80-bit floats)."""
    rng = random.Random(1)
    for trial in range(5):
        changed = dict(case, contigs=[dict(c, abund=[a * (1 + rng.uniform(-1e-14, 1e-14)) for a in c["abund"]])
                                      for c in case["contigs"]])
        other = run_reference(maxbin, f"{directory}_perturbed{trial}", changed)
        shutil.rmtree(f"{directory}_perturbed{trial}")
        if [b["ids"] for b in other.get("bins", [])] != [b["ids"] for b in reference["bins"]]:
            return True
    return False


def hmmsearch_check(maxbin, work):
    """The 107 marker profiles of marker.hmm against proteins emitted from them (hmmemit), whole, truncated and concatenated."""
    os.makedirs(work, exist_ok=True)
    hmm = os.path.join(maxbin, "marker.hmm")
    emitted = subprocess.run(["hmmemit", "-N", "2", "--seed", "7", hmm], capture_output=True, text=True, check=True).stdout
    proteins = [block.split("\n", 1)[1].replace("\n", "") for block in emitted.split(">")[1:]]
    rng = random.Random(3)
    rng.shuffle(proteins)
    genes = []
    for i, protein in enumerate(proteins):
        kind = i % 4
        if kind == 1:
            protein = protein[: max(30, len(protein) // 2)]
        elif kind == 2:
            protein = protein + "GGSGGS" * 5 + proteins[i - 1]
        genes.append((f"c{i}_1_{3 * len(protein)}_+", protein))
    with open(os.path.join(work, "genes.faa"), "w") as f:
        for name, protein in genes:
            f.write(f">{name}\n{protein}\n")
    table = os.path.join(work, "hits.domtblout")
    subprocess.run(["hmmsearch", "--cut_tc", "--domtblout", table, hmm, os.path.join(work, "genes.faa")],
                   check=True, stdout=subprocess.DEVNULL)
    with open(table) as f:
        rows = [line.split() for line in f if not line.startswith("#")]
    reference = [f"{r[0]} {r[3]} {r[5]} {r[15]} {r[16]}" for r in rows]
    with open(os.path.join(work, "cases.json"), "w") as f:
        json.dump([{"hmm": hmm, "genes": genes}], f)
    subprocess.run(["dotnet", "run", "-c", "Release", os.path.join(HERE, "maxbin_driver.cs"), "--",
                    os.path.join(work, "cases.json"), os.path.join(work, "results.json")], check=True, cwd=work)
    with open(os.path.join(work, "results.json")) as f:
        mine = json.load(f)[0]["hits"]
    print({"genes": len(genes), "reference_domains": len(reference), "port_domains": len(mine),
           "only_reference": sorted(set(reference) - set(mine))[:5], "only_port": sorted(set(mine) - set(reference))[:5],
           "same_order": reference == mine})


def fixture_case():
    """The data of MetagenomicsAnalyzer_MaxBin_Tests: Park-Miller sequences (state 1, x * 48271 % 2147483647)."""
    state = 1

    def sequence(weights, length):
        nonlocal state
        out = []
        for _ in range(length):
            state = state * 48271 % 2147483647
            draw, base = state % 100, 0
            while draw >= weights[base]:
                draw -= weights[base]
                base += 1
            out.append("ACGT"[base])
        return "".join(out)

    contigs = []
    genomes = [("a", (40, 10, 10, 40), 6, (40.0, 5.0)), ("b", (10, 40, 40, 10), 6, (8.0, 30.0)),
               ("c", (35, 15, 35, 15), 6, (42.0, 6.0)), ("d", (15, 35, 15, 35), 2, (100.0, 100.0))]
    for name, weights, count, level in genomes:
        for i in range(count):
            contigs.append({"id": f"{name}{i}", "seq": sequence(weights, 20000 + 137 * i),
                            "abund": [level[0] + i * 0.25, level[1] + i * 0.125]})
    contigs.append({"id": "short", "seq": sequence((25, 25, 25, 25), 800), "abund": [1.0, 1.0]})
    markers = [("PF00162.14", 101, ["a0", "b0"]), ("PF00164.20", 110, ["a1", "b1"]), ("PF00177.16", 120, ["b2", "a2"]),
               ("PF00181.18", 130, ["a3", "c0"]), ("PF00189.15", 140, ["a4", "c1"]), ("PF00203.16", 150, ["c2", "a5"])]
    return {"contigs": contigs, "markers": markers, "samples": 2, "min_length": 1000, "iterations": 50, "threshold": 0.5}


def fixture(maxbin, work):
    case = fixture_case()
    with open(os.path.join(maxbin, "marker.hmm")) as f:
        names = [line.split()[1] for line in f if line.startswith("NAME")]
    # marker names must exist in marker.hmm (completeness column); take six of them in file order
    rows = []
    for (_, qlen, targets), marker in zip(case["markers"], names[:6]):
        for target in targets:
            rows.append(f"{target}_1_{3 * qlen}_+ - {qlen} {marker} - {qlen} 1e-30 100.0 0.0 1 1 1e-30 1e-30 100.0 0.0 "
                        f"1 {qlen} 1 {qlen} 1 {qlen} 0.99 -")
    case["domtblout"] = "\n".join(rows) + "\n"
    os.makedirs(work, exist_ok=True)
    result = run_reference(maxbin, os.path.join(work, "fixture"), case)
    print("markers", names[:6])
    print(json.dumps(result))
    with open(os.path.join(work, "fixture", "out.log")) as f:
        print(sum(line.startswith("Command: ") for line in f), "core runs")


def main():
    maxbin, work = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    if len(sys.argv) > 3 and sys.argv[3] == "fixture":
        fixture(maxbin, work)
        return
    if len(sys.argv) > 3 and sys.argv[3] == "hmmsearch":
        hmmsearch_check(maxbin, work)
        return
    count = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    first = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    with open(os.path.join(maxbin, "marker.hmm")) as f:
        names = [line.split()[1] for line in f if line.startswith("NAME")]
    os.makedirs(work, exist_ok=True)
    cases = [make_case(first + i, names) for i in range(count)]
    with open(os.path.join(work, "cases.json"), "w") as f:
        json.dump(cases, f)
    subprocess.run(["dotnet", "run", "-c", "Release", os.path.join(HERE, "maxbin_driver.cs"), "--",
                    os.path.join(work, "cases.json"), os.path.join(work, "results.json")], check=True, cwd=work)
    with open(os.path.join(work, "results.json")) as f:
        ours = json.load(f)

    stats = {"compared": 0, "both_error": 0, "mismatch": 0, "rounding_sensitive": 0, "bins": 0, "contigs": 0, "multi_round": 0, "dropped_by_reference": 0}
    for i, (case, mine) in enumerate(zip(cases, ours)):
        directory = os.path.join(work, f"case{first + i}")
        if os.path.exists(directory):
            shutil.rmtree(directory)
        ref = run_reference(maxbin, directory, case)
        if "error" in ref or "error" in mine:
            if "error" in ref and "error" in mine:
                stats["both_error"] += 1
            else:
                stats["mismatch"] += 1
                print("MISMATCH (error)", first + i, ref.get("error"), mine.get("error"))
            continue
        stats["compared"] += 1
        stats["bins"] += len(ref["bins"])
        stats["contigs"] += len(case["contigs"])
        with open(os.path.join(directory, "out.log")) as f:
            stats["multi_round"] += f.read().count("Command: ") > 1
        in_reference = set(ref["unbinned"]) | set(ref["tooshort"]) | {x for b in ref["bins"] for x in b["ids"]}
        dropped = [x for x in mine["unbinned"] if x not in in_reference]
        stats["dropped_by_reference"] += len(dropped)
        problems = []
        if [b["ids"] for b in ref["bins"]] != [b["ids"] for b in mine["bins"]]:
            problems.append("bins")
        else:
            for r, m in zip(ref["bins"], mine["bins"]):
                values = [float(f"{v:.4f}") for v in m["abundance"]]
                if r["abundance"] != [f"{v:.2f}" for v in values]:
                    problems.append(f"abundance {r['abundance']} {values}")
                if r["completeness"] != f"{m['completeness'] * 100:.1f}%":
                    problems.append(f"completeness {r['completeness']} {m['completeness']}")
                if r["size"] != m["size"] or r["gc"] != f"{m['gc']:.1f}":
                    problems.append("size/gc")
        if ref["unbinned"] != [x for x in mine["unbinned"] if x in in_reference]:
            problems.append("unbinned")
        if sorted(ref["tooshort"]) != sorted(mine["tooshort"]):
            problems.append("tooshort")
        if problems and rounding_sensitive(maxbin, directory, case, ref):
            stats["rounding_sensitive"] += 1
            print("ROUNDING-SENSITIVE", first + i, problems[:4])
        elif problems:
            stats["mismatch"] += 1
            print("MISMATCH", first + i, problems[:4])
        else:
            shutil.rmtree(directory)
    print(stats)


if __name__ == "__main__":
    main()
