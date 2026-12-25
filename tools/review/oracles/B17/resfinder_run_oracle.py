#!/usr/bin/env python3
"""End-to-end check of RunResFinder / RunResFinderOnReads against ResFinder 4.7.3 (B17 WP26).

    python3 -I resfinder_run_oracle.py resfinder_python resfinder_db pointfinder_db disinfinder_db work_dir
        [seed] [cases] [--reads] [-v]

resfinder_python: interpreter of a virtualenv with ``resfinder==4.7.3`` (cgecore 2.0.1, cgelib 0.7.5, tabulate 0.10.0),
run unmodified as ``python -I -m resfinder``; BLAST+ 2.12.0 and KMA 1.4.14 on PATH; needs dotnet. The three databases
are checkouts of bitbucket.org/genomicepidemiology/{resfinder_db,pointfinder_db,disinfinder_db}.

Every case builds a ResFinder database from real genes of 2-4 classes (plus, often, a near copy of one class's gene in
another class), runs the reference and the C# port on the same contigs (or reads) with acquired genes, point mutations
(E. coli), disinfectant genes, a species and --output_aln chosen at random, and compares the JSON result (without the
run metadata; random key suffixes and database versions normalised), pheno_table.txt, the species panel table (row
order is a Python set's) and the five text files of each finder.
"""
import itertools
import json
import os
import random
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
NAMES = ["ResFinder_results_tab.txt", "ResFinder_results_table.txt", "ResFinder_results.txt",
         "ResFinder_Resistance_gene_seq.fsa", "ResFinder_Hit_in_genome_seq.fsa"]
SPECIES = [None, None, "ecoli", "Escherichia coli", "e. coli", "Campylobacter jejuni", "salmonella", "Klebsiella",
           "Staphylococcus aureus", "other", "Vibrio cholerae", "Acinetobacter baumannii"]


def fasta(path):
    out = []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            out.append([line[1:].strip(), ""])
        elif line.strip():
            out[-1][1] += line.strip()
    return out


def rc(s):
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def rnd(n):
    return "".join(random.choice("ACGT") for _ in range(n))


def mutate(s, subs, indels):
    s = list(s)
    for _ in range(subs):
        p = random.randrange(len(s))
        s[p] = random.choice("ACGT".replace(s[p].upper(), ""))
    for _ in range(indels):
        p = random.randrange(20, max(21, len(s) - 20))
        if random.random() < 0.5:
            del s[p:p + random.randint(1, 3)]
        else:
            s[p:p] = list(rnd(random.randint(1, 3)))
    return "".join(s)


class Sources:
    def __init__(self, res, point, dis):
        self.res, self.point, self.dis = Path(res), Path(point), Path(dis)
        self.config = [l for l in (self.res / "config").read_text().splitlines() if l.strip() and l[0] != "#"]
        self.genes = {l.split("\t")[0].strip(): fasta(self.res / f"{l.split(chr(9))[0].strip()}.fsa") for l in self.config}
        lines = (self.res / "phenotypes.txt").read_text().split("\n")
        self.header, self.rows = lines[0], {}
        for line in lines[1:]:
            if line.strip():
                self.rows.setdefault(line.split("\t")[0], []).append(line)
        self.genes = {k: [g for g in v if g[0] in self.rows] for k, v in self.genes.items()}
        self.disinfectants = fasta(self.dis / "disinfectants.fsa")
        ecoli = self.point / "escherichia_coli"
        self.point_genes = [fasta(ecoli / f"{g}.fsa")[0][1] for g in ("gyrA", "parC", "parE", "pmrB", "folP")]
        self.gyrA, self.parC = self.point_genes[0], self.point_genes[1]


def point_gene(src):
    pick = random.random()
    if pick < 0.6:
        gene, codons = random.choice([(src.gyrA, [(83, "TTG"), (87, "AAC"), (87, "GGC"), (81, "TGC")]),
                                      (src.parC, [(80, "ATT"), (84, "GTA"), (56, "CGT"), (78, "GAT")])])
        s = list(gene)
        for codon, new in random.sample(codons, random.randint(1, 2)):
            s[(codon - 1) * 3:codon * 3] = list(new)
        s = "".join(s)
    else:
        s = random.choice(src.point_genes)
    return mutate(s, random.choice([0, 0, 1, 3]), random.choice([0, 0, 0, 1]))


def build_case(src, work, number, reads):
    resdir = work / "resdb"
    resdir.mkdir(parents=True)
    classes = random.sample(list(src.genes), random.randint(2, 4))
    if random.random() < 0.5 and "beta-lactam" not in classes:
        classes[0] = "beta-lactam"
    chosen = {c: [] for c in classes}
    for c in classes:
        for _ in range(random.randint(1, 3)):
            gene = random.choice(src.genes[c])
            family = [g for g in src.genes[c] if g[0].split("_")[0] == gene[0].split("_")[0]]
            for g in [gene] + random.sample(family, min(len(family), random.choice([0, 0, 1, 3]))):
                if g not in chosen[c]:
                    chosen[c].append(g)
    extra = []
    if random.random() < 0.5:      # two classes holding almost the same gene
        a, b = random.sample(classes, 2)
        gene = random.choice(chosen[a])
        twin = [f"twin{number}_1_TW{number}", mutate(gene[1], random.randint(0, 8), 0)]
        if len(twin[1]) == len(gene[1]):
            chosen[b].append(twin)
            columns = random.choice(src.rows[random.choice(chosen[b][:-1])[0]]).split("\t")
            columns[0] = twin[0]
            extra.append("\t".join(columns))
    config = [l for l in src.config if l.split("\t")[0].strip() in chosen]
    (resdir / "config").write_text("# test config\n" + "\n".join(config) + "\n")
    rows = [r for c in classes for g in chosen[c] if g[0] in src.rows for r in src.rows[g[0]]] + extra
    # other rows keep the antibiotic list of the run realistic
    rows += [r for v in random.sample(list(src.rows.values()), 25) for r in v]
    (resdir / "phenotypes.txt").write_text(src.header + "\n" + "\n".join(dict.fromkeys(rows)) + "\n")
    for c in classes:
        (resdir / f"{c}.fsa").write_text("".join(f">{n}\n{s}\n" for n, s in chosen[c]))
    for name in ("antibiotic_classes.txt", "phenotype_panels.txt"):
        shutil.copy(src.res / name, resdir / name)
    (resdir / "notes.txt").write_text("")

    acquired = random.random() < 0.93
    species = random.choice(SPECIES)
    point = species in ("ecoli", "Escherichia coli", "e. coli") and random.random() < 0.8 or (not acquired)
    if point and species not in ("ecoli", "Escherichia coli", "e. coli"):
        species = "ecoli"
    disinfectant = random.random() < 0.2
    pool = [g for c in classes for g in chosen[c]] + (random.sample(src.disinfectants, 2) if disinfectant else [])

    pieces = []
    for _ in range(random.choice([0, 1, 2, 3, 4, 6])):
        name, s = random.choice(pool)
        s = mutate(s, random.choice([0, 0, 0, 1, 2, 8, 30, 80]), random.choice([0, 0, 0, 0, 1, 2]))
        kind = random.random()
        if kind < 0.15:
            a = random.randrange(len(s) // 2)
            pieces.append(s[a:a + int(len(s) * random.uniform(0.25, 0.9))])
        elif kind < 0.30:
            a = random.randint(len(s) // 3, 2 * len(s) // 3)
            pieces += [s[:a + random.randint(0, 20)], s[a - random.randint(0, 20):]]
        elif kind < 0.36:
            a = len(s) // 2
            pieces.append(s[:a] + rnd(500) + s[a:])
        else:
            pieces.append(s)
    if point:
        pieces += [point_gene(src) for _ in range(random.randint(1, 3))]
    contigs = []
    while pieces:
        take = random.choice([1, 1, 1, 2])
        parts, pieces = pieces[:take], pieces[take:]
        body = rnd(random.choice([0, 0, 1, 2, 30, 100])).join(parts)
        c = rnd(random.choice([0, 0, 1, 5, 40, 120])) + body + rnd(random.choice([0, 0, 1, 5, 40, 120]))
        contigs.append([f"contig{len(contigs)}", rc(c) if random.random() < 0.3 else c])
    if not contigs:
        contigs = [["contig0", rnd(300)]]

    case = {"resdb": str(resdir), "disdb": str(src.dis) if disinfectant else None,
            "pointdb": str(src.point / "escherichia_coli") if point else None, "acquired": acquired,
            "identity": random.choice([0.8, 0.9, 0.9, 0.98]), "coverage": random.choice([0.6, 0.6, 0.3, 0.9]),
            "pointIdentity": random.choice([0.8, 0.9]), "pointCoverage": random.choice([0.6, 0.3]),
            "unknown": random.random() < 0.4, "species": species, "aln": random.random() < 0.5, "contigs": contigs,
            "sample": "contigs.fa"}
    if reads:
        read_list = []
        length = random.choice([100, 150])
        for _, s in contigs:
            padded = rnd(length // 2) + s + rnd(length // 2)
            depth = random.choice([3, 10, 25])
            for _ in range(min(1500, int(depth * len(padded) / length) + 1)):
                start = random.randrange(0, max(1, len(padded) - length))
                r = "".join(random.choice("ACGT") if random.random() < 0.003 else ch for ch in padded[start:start + length])
                if random.random() < 0.5:
                    r = rc(r)
                read_list.append([r, "I" * len(r)])
        case["reads"] = read_list
        case["sample"] = "r1.fq"
        del case["contigs"]
    return case


def run_reference(python, src, c, work):
    cmd = [python, "-I", "-W", "ignore", "-m", "resfinder", "-o", str(work / "out"), "-db_res", c["resdb"], "-l",
           str(c["coverage"]), "-t", str(c["identity"]), "-j", str(work / "out.json")]
    if "reads" in c:
        (work / "r1.fq").write_text("".join(f"@r{i}\n{s}\n+\n{q}\n" for i, (s, q) in enumerate(c["reads"])))
        cmd += ["-ifq", str(work / "r1.fq"), "-k", "kma"]
        for line in Path(c["resdb"], "config").read_text().splitlines()[1:]:
            name = line.split("\t")[0]
            subprocess.run(["kma", "index", "-i", f"{c['resdb']}/{name}.fsa", "-o", f"{c['resdb']}/{name}"],
                           check=True, capture_output=True)
    else:
        (work / "contigs.fa").write_text("".join(f">{i}\n{s}\n" for i, s in c["contigs"]))
        cmd += ["-ifa", str(work / "contigs.fa"), "-b", "blastn"]
    if c["acquired"]:
        cmd.append("-acq")
    if c["species"]:
        cmd += ["-s", c["species"]]
    if c["pointdb"]:
        cmd += ["-c", "-db_point", str(src.point), "-l_p", str(c["pointCoverage"]), "-t_p", str(c["pointIdentity"])]
        if c["unknown"]:
            cmd.append("-u")
    if c["disdb"]:
        cmd += ["-d", "-db_disinf", c["disdb"]]
        if "reads" in c:
            cmd += ["-db_disinf_kma", str(src.dis_index)]
    if c["aln"]:
        cmd.append("--output_aln")
    r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, "PYTHONWARNINGS": "ignore"})
    out = work / "out"
    if r.returncode != 0 or not (work / "out.json").exists():
        return {"ok": False, "err": (r.stderr or r.stdout)[-600:]}

    def files(prefix):
        names = [n.replace("ResFinder", prefix) for n in NAMES]
        return [(out / n).read_text() for n in names] if (out / names[0]).exists() else None

    panels = list(out.glob("pheno_table_*.txt"))
    return {"ok": True, "json": (work / "out.json").read_text(), "pheno": (out / "pheno_table.txt").read_text(),
            "panel": panels[0].read_text() if panels else None, "res": files("ResFinder"), "dis": files("DisinFinder")}


def phenotype_orders(case):
    """Every ordering of a gene's phenotype strings -> the order of first appearance (the C# order)."""
    replace = {}
    tables = [Path(case["resdb"], "phenotypes.txt")]
    if case["disdb"]:
        tables.append(Path(case["disdb"], "phenotypes.txt"))
    for table in tables:
        groups = {}
        for line in table.read_text().split("\n")[1:]:
            f = line.split("\t")
            if len(f) > 2:
                groups.setdefault(f[0].split("_")[0], {})[f[2]] = None
        for values in groups.values():
            values = [v for v in values if v]
            if 1 < len(values) <= 6:
                first = ", ".join(values).strip()
                for p in itertools.permutations(values):
                    replace[", ".join(p).strip()] = first
    return sorted(replace.items(), key=lambda kv: -len(kv[0]))


def reorder(text, orders):
    """Replace permutations by the first-appearance order, without cascading."""
    if not orders or text is None:
        return text
    table = dict(orders)
    pattern = re.compile("|".join(re.escape(k) for k, _ in orders))
    return pattern.sub(lambda m: table[m.group(0)], text)


def short(key, parts):
    return ";;".join(key.split(";;")[:parts])


def normalise(text):
    j = json.loads(text)
    for name in ("run_date", "software_version", "software_commit", "software_executions", "key"):
        j.pop(name, None)
    database = lambda v: v.split("-")[0]
    j["databases"] = sorted(database(k) for k in j["databases"])
    for region in j["seq_regions"].values():
        region["key"] = short(region["key"], 3)
        region["ref_database"] = [database(v) for v in region["ref_database"]]
    for v in j["seq_variations"].values():
        v["key"] = short(v["key"], 5)
        v["ref_database"] = database(v["ref_database"])
        v["seq_regions"] = [short(k, 3) for k in v["seq_regions"]]
    for p in j["phenotypes"].values():
        p["ref_database"] = [database(v) for v in p["ref_database"]]
        p["seq_regions"] = sorted(short(k, 3) for k in p["seq_regions"])
        p["seq_variations"] = sorted(short(k, 5) for k in p["seq_variations"])
    for name in ("seq_regions", "seq_variations"):
        j[name] = sorted(j[name].values(), key=lambda v: json.dumps(v, sort_keys=True, default=float))
    return j


def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(map(same, a, b))
    if isinstance(a, bool) or isinstance(b, bool):
        return a is b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return abs(a - b) < 1e-9
    return a == b


def first_difference(a, b, path=""):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b or not same(a[k], b[k]):
                return first_difference(a.get(k), b.get(k), f"{path}.{k}")
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            if not same(x, y):
                return first_difference(x, y, f"{path}[{i}]")
    if isinstance(a, str) and isinstance(b, str):
        i = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
        return f"{path} at {i}: ref {a[max(0, i - 80):i + 120]!r}\n   c# {b[max(0, i - 80):i + 120]!r}"
    return f"{path}: ref {str(a)[:300]}\n   c# {str(b)[:300]}"


def compare(c, ref, got):
    if not ref["ok"] or not got["ok"]:
        if ref["ok"] == got["ok"]:
            return []
        return [f"ok ref={ref['ok']} c#={got['ok']}: {ref.get('err', '')} {got.get('err', '')}"]
    orders = phenotype_orders(c)
    out = []
    a, b = normalise(ref["json"]), normalise(got["json"])
    if not same(a, b):
        out.append("json " + first_difference(a, b))
    # ResFinder's random key suffixes (C#: ;;2, ;;3).
    pheno = [re.sub(r";;(?:[a-z]{4}|[0-9])(?=;;|\t|\n|$)", ";;#", x) for x in (ref["pheno"], got["pheno"])]
    if pheno[0] != pheno[1]:
        out.append("pheno " + first_difference(*pheno))
    panel = [sorted(re.sub(r";;(?:[a-z]{4}|[0-9])(?=;;|\t|\n|$)", ";;#", x).split("\n")) if x is not None else None
             for x in (ref["panel"], got["panel"])]
    if panel[0] != panel[1]:
        out.append("panel " + first_difference(ref["panel"], got["panel"]))
    for finder in ("res", "dis"):
        x, y = ref[finder], got[finder]
        if (x is None) != (y is None):
            out.append(f"{finder} files ref={x is not None} c#={y is not None}")
        elif x is not None:
            for name, s, t in zip(NAMES, x, y):
                s, t = reorder(s, orders), reorder(t, orders)
                # Column widths of the text table follow the phenotype text, not its order.
                if s != t:
                    out.append(f"{finder} {name} " + first_difference(s, t))
    return out


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("-")]
    reads = "--reads" in sys.argv
    python = args[0]
    src = Sources(args[1], args[2], args[3])
    work = Path(args[4]).resolve()
    seed = int(args[5]) if len(args) > 5 else 1
    count = int(args[6]) if len(args) > 6 else 100
    random.seed(seed)
    shutil.rmtree(work / "cases", ignore_errors=True)
    cases = [build_case(src, work / "cases" / str(i), i, reads) for i in range(count)]
    if reads:
        point = work / "cases" / "pointdb"
        shutil.copytree(src.point, point, ignore=shutil.ignore_patterns(".git"))
        ecoli = point / "escherichia_coli"
        subprocess.run(["kma", "index", "-i", *sorted(str(p) for p in ecoli.glob("*.fsa")), "-o",
                        str(ecoli / "escherichia_coli")], check=True, capture_output=True)
        src.point = point
        src.dis_index = work / "cases" / "disindex"
        src.dis_index.mkdir()
        subprocess.run(["kma", "index", "-i", str(src.dis / "disinfectants.fsa"), "-o",
                        str(src.dis_index / "disinfectants")], check=True, capture_output=True)
        for c in cases:
            if c["pointdb"]:
                c["pointdb"] = str(ecoli)
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        refs = list(pool.map(lambda i: run_reference(python, src, cases[i], work / "cases" / str(i)), range(count)))
    (work / "cases.json").write_text(json.dumps(cases))
    run = work / "run"
    run.mkdir(exist_ok=True)
    driver = HERE / "resfinder_run_driver.cs"
    shutil.copy(driver, run / driver.name)
    text = (run / driver.name).read_text().replace("../../../../", str(HERE.parents[3]) + "/")
    (run / driver.name).write_text(text)
    subprocess.run(["dotnet", "run", "-c", "Release", driver.name, "--", str(work / "cases.json"),
                    str(work / "results.json")], cwd=run, check=True)
    results = json.loads((work / "results.json").read_text())
    bad = []
    for i, (c, ref, got) in enumerate(zip(cases, refs, results, strict=True)):
        differences = compare(c, ref, got)
        if differences:
            bad.append((i, differences))
    ok = [r for r in refs if r["ok"]]
    totals = [normalise(r["json"]) for r in ok]
    print(f"cases {count}, identical {count - len(bad)}, differing {len(bad)}; reference runs ok {len(ok)}, "
          f"seq_regions {sum(len(t['seq_regions']) for t in totals)}, "
          f"seq_variations {sum(len(t['seq_variations']) for t in totals)}, "
          f"resistant phenotypes {sum(p['amr_resistant'] for t in totals for p in t['phenotypes'].values())}, "
          f"panel tables {sum(r['panel'] is not None for r in ok)}")
    for i, differences in bad[:6 if "-v" not in sys.argv else len(bad)]:
        print(f"case {i}")
        for d in differences[:5]:
            print("  " + d[:900])


if __name__ == "__main__":
    main()
