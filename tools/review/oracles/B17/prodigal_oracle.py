"""Oracle for the Prodigal port (GenomeAnnotator) as RGI runs it (B17 WP21): prodigal 2.6.3 (`apt-get install
prodigal`), `-n -p single -m` (train on all records, non-Shine-Dalgarno trainer, N masking) and `-p meta -m`.

    python3 prodigal_oracle.py [work_dir] [seed] [single_cases] [meta_cases] [-v]

The metagenomic cases need pyrodigal (pip): its copy of Prodigal's pre-trained models (GPL-3.0) is written to the
work directory in the library's model format and passed to the port; nothing of it is kept in the repository.
Compared per record: gene begin, end, strand, partial flags, translation (order included).
"""
import json
import random
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
GENOMES = ["ecoli_U00096.2_1-150000", "salmonella_AL513382.1_1-150000", "bfragilis_CP069563.1_1-150000"]


def genomes():
    out = []
    for name in GENOMES:
        text = (REPO / "tests/Seqeron/Seqeron.Genomics.Tests/TestData/Prodigal" / f"{name}.txt").read_text()
        out.append("".join(l for l in text.split() if not l.startswith(">")).upper())
    return out


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


def piece(genome, length):
    a = random.randrange(0, len(genome) - length)
    s = genome[a:a + length]
    return revcomp(s) if random.random() < 0.5 else s


def damage(s):
    s = list(s)
    for _ in range(random.choice([0, 0, 1, 2, 5])):
        n = random.choice([1, 3, 20, 49, 50, 51, 60, 300])
        p = random.choice([0, len(s) - n, random.randrange(len(s)), random.randrange(len(s))])
        p = max(0, min(p, len(s) - 1))
        for i in range(p, min(len(s), p + n)):
            s[i] = "N"
    if random.random() < 0.2:
        for _ in range(5):
            s[random.randrange(len(s))] = random.choice("RYKMSWn")
    return "".join(s)


def single_case(g):
    genome = random.choice(g)
    records = []
    if random.random() < 0.5:  # several contigs of one genome, RGI's single mode needs every one >= 20000
        for _ in range(random.randint(2, 4)):
            records.append(damage(piece(genome, random.randint(20000, 34000))))
    else:
        records.append(damage(piece(genome, random.randint(20000, 120000))))
    return dict(records=records, meta=False, mask=random.random() < 0.9, nonsd=random.random() < 0.8)


def meta_case(g):
    records = []
    for _ in range(random.randint(3, 8)):
        length = random.choice([random.randint(30, 200), random.randint(200, 3000), random.randint(3000, 30000)])
        records.append(damage(piece(random.choice(g), length)))
    return dict(records=records, meta=True, mask=random.random() < 0.9, nonsd=False)


def run_prodigal(case, d):
    fasta = d / "in.fa"
    fasta.write_text("".join(f">r{i} x\n" + "".join(s[j:j + 70] + "\n" for j in range(0, len(s), 70))
                             for i, s in enumerate(case["records"])))
    cmd = ["prodigal", "-q", "-i", str(fasta), "-a", str(d / "p.faa"), "-o", str(d / "o.draft")]
    if case["mask"]:
        cmd.append("-m")
    cmd += ["-p", "meta"] if case["meta"] else (["-n"] if case["nonsd"] else []) + ["-p", "single"]
    subprocess.run(cmd, check=True, capture_output=True)
    # The Debian build of Prodigal 2.6.3 truncates the "ID=..;partial=.." text of the FASTA headers; the GenBank
    # output still marks partial genes with "<" / ">", and the CDS lines are in the order of the proteins.
    partials = []
    for line in (d / "o.draft").read_text().splitlines():
        if line.startswith("     CDS "):
            partials.append(("1" if "<" in line else "0") + ("1" if ">" in line else "0"))
    genes = [[] for _ in case["records"]]
    current = None
    count = 0
    for line in (d / "p.faa").read_text().splitlines():
        if line.startswith(">"):
            name, start, end, strand, _ = line[1:].split(" # ")
            current = [int(start), int(end), int(strand), partials[count], ""]
            count += 1
            genes[int(name.split("_")[0][1:])].append(current)
        else:
            current[4] += line
    assert count == len(partials)
    return genes


def write_models(path):
    import pyrodigal
    lines = []
    for index, bin_ in enumerate(pyrodigal.METAGENOMIC_BINS):
        t = bin_.training_info

        def row(key, values):
            lines.append(key + "\t" + "\t".join(repr(float(v)) for v in values))

        def flat(x):
            return memoryview(x).cast("B").cast("d").tolist()

        lines.append(f"@model\tmeta{index}\t{bin_.description}")
        lines += [f"table\t{t.translation_table}", f"gc\t{float(t.gc)!r}", f"uses_sd\t{int(t.uses_sd)}",
                  f"no_mot\t{float(t.missing_motif_weight)!r}"]
        row("bias", flat(t.bias))
        row("type_wt", flat(t.type_weights))
        row("rbs_wt", flat(t.rbs_weights))
        row("ups_comp", flat(t.upstream_compositions))
        row("gene_dc", flat(t.coding_statistics))
        lines += ["rbs_in_genes", "rbs_background", "type_in_genes"]
        motifs = flat(t.motif_weights)
        lines.append("mot_wt\t0\t%d\t" % len(motifs) + "\t".join(f"{i}:{v!r}" for i, v in enumerate(motifs)))
    path.write_text("\n".join(lines) + "\n")


def run_driver(cases, work, models=None):
    (work / "cases.json").write_text(json.dumps(cases))
    driver = work / "prodigal_driver.cs"
    driver.write_text(Path(__file__).with_name("prodigal_driver.cs").read_text().replace("../../../../", f"{REPO}/"))
    cmd = ["dotnet", "run", "-c", "Release", driver.name, "--", "cases.json", "results.json"]
    if models:
        cmd.append(str(models))
    subprocess.run(cmd, cwd=work, check=True)
    return json.loads((work / "results.json").read_text())


def main():
    args = [a for a in sys.argv[1:] if a != "-v"]
    work = Path(args[0]).resolve() if args else Path(tempfile.mkdtemp())
    work.mkdir(parents=True, exist_ok=True)
    random.seed(int(args[1]) if len(args) > 1 else 1)
    single = int(args[2]) if len(args) > 2 else 20
    meta = int(args[3]) if len(args) > 3 else 40
    g = genomes()
    total_bad = 0
    for label, cases, models in (("single", [single_case(g) for _ in range(single)], None),
                                 ("meta", [meta_case(g) for _ in range(meta)], work / "models.txt")):
        if not cases:
            continue
        if models:
            write_models(models)
        expected = [run_prodigal(c, work) for c in cases]
        got = run_driver(cases, work, models)
        bad = genes = records = 0
        for i, (want, mine) in enumerate(zip(expected, got)):
            genes += sum(len(r) for r in want)
            records += len(want)
            if want != mine:
                bad += 1
                if "-v" in sys.argv and bad <= 4:
                    for r, (a, b) in enumerate(zip(want, mine)):
                        if a != b:
                            print(label, "case", i, "record", r, len(cases[i]["records"][r]), cases[i]["mask"], cases[i]["nonsd"],
                                  "\n only prodigal", [x[:4] for x in a if x not in b][:4], "\n only c#", [x[:4] for x in b if x not in a][:4])
        print(f"{label}: cases {len(cases)}, records {records}, genes {genes}, differing cases {bad}")
        total_bad += bad
    sys.exit(1 if total_bad else 0)


if __name__ == "__main__":
    main()
