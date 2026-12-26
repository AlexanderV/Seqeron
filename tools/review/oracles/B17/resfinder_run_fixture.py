"""Writes the test data of MetagenomicsAnalyzer_ResFinderRun_Tests: a small database, contigs and ResFinder 4.7.3's
answers for them (contig and read input), as a C# partial class.

    python3 -I resfinder_run_fixture.py resfinder_python work_dir out.cs

resfinder_python: interpreter with resfinder==4.7.3 (see resfinder_run_oracle.py); BLAST+ 2.12.0 and KMA 1.4.14.
The point-mutation database is that of pointfinder_fixture.py (geneA, rnaB, geneC promoter).
"""
import importlib.util
import json
import random
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("point", HERE / "pointfinder_fixture.py")
point = importlib.util.module_from_spec(spec)
spec.loader.exec_module(point)

python, work, out = sys.argv[1], Path(sys.argv[2]).resolve(), Path(sys.argv[3])
shutil.rmtree(work, ignore_errors=True)
rng = random.Random(26)


def dna(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def substitute(s, positions):
    return "".join(("A" if c != "A" else "C") if i in positions else c for i, c in enumerate(s))


# Two classes with genes 98 % identical (A2-1), a beta-lactamase found at 85 % coverage with one substitution, and a
# gene without a phenotype-table antibiotic.
GENE_A = dna(200)
GENE_Q = substitute(GENE_A, {30, 80, 130, 180})
GENE_B = dna(240)
GENES = {"aminoglycoside": f">aac(9)-T_1_FIXA01\n{GENE_A}\n", "quinolone": f">qnrT_1_FIXQ01\n{GENE_Q}\n",
         "beta-lactam": f">blaT_1_FIXB01\n{GENE_B}\n"}
CONFIG = "# db\nbeta-lactam\tBeta-lactam\tx\naminoglycoside\tAminoglycoside\tx\nquinolone\tQuinolone\tx\n"
CLASSES = ("Aminoglycoside\tUnknown Aminoglycoside\tGentamicin\tTobramycin\n"
           "Beta-lactam\tUnknown Beta-lactam\tAmpicillin\tCefotaxime\n"
           "Quinolone\tUnknown Quinolone\tCiprofloxacin\tNalidixic acid\n"
           "Macrolide\tUnknown Macrolide\tErythromycin\n")
PHENOTYPES = ("Gene_accession no.\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\tRequired_gene\n"
              "aac(9)-T_1_FIXA01\tAminoglycoside\tGentamicin, Tobramycin\t1001\tEnzymatic modification\tnote A\t\n"
              "qnrT_1_FIXQ01\tQuinolone\tCiprofloxacin\t2002, 2003\tTarget protection\t\t\n"
              "blaT_1_FIXB01\tBeta-lactam\tAmpicillin, Unknown Beta-lactam\t3003\tEnzymatic inactivation\tnote B\t\n")
PANELS = ("# panels\n:Panel:escherichia coli\nampicillin\nciprofloxacin\ngentamicin\nnalidixic acid\ncolistin\n")
CONTIGS = [("c1", dna(40) + GENE_A + dna(40)),
           ("c2", dna(30) + substitute(GENE_B, {50})[:204]),
           ("c3", dna(20) + point.mutate_codon(point.GENE_A, 12, point.CODON["L"]) + dna(20))]
# 100 bp reads every 4 bp, every second one reverse complemented.
READS = [s if i % 2 == 0 else point.rc(s)
         for _, c in CONTIGS for i, s in enumerate(c[p:p + 100] for p in range(0, len(c) - 99, 4))]

res = work / "resdb"
res.mkdir(parents=True)
for name, text in (("config", CONFIG), ("antibiotic_classes.txt", CLASSES), ("phenotypes.txt", PHENOTYPES),
                   ("phenotype_panels.txt", PANELS), ("notes.txt", "")):
    (res / name).write_text(text)
for name, text in GENES.items():
    (res / f"{name}.fsa").write_text(text)
    subprocess.run(["kma", "index", "-i", str(res / f"{name}.fsa"), "-o", str(res / name)], check=True,
                   capture_output=True)
db = point.write_db(work / "point") / "fixture"
pointdb = work / "pointdb"
shutil.copytree(db, pointdb / "escherichia_coli")
subprocess.run(["kma", "index", "-i", *sorted(str(p) for p in (pointdb / "escherichia_coli").glob("*.fsa")), "-o",
                str(pointdb / "escherichia_coli" / "escherichia_coli")], check=True, capture_output=True)


def run(name, extra):
    o = work / name
    o.mkdir()
    cmd = [python, "-I", "-W", "ignore", "-m", "resfinder", "-o", str(o / "out"), "-j", str(o / "out.json"), "-acq",
           "-c", "-s", "ecoli", "-db_res", str(res), "-db_point", str(pointdb), "-t", "0.9", "-l", "0.6", "-t_p", "0.8",
           "-l_p", "0.6"]
    subprocess.run(cmd + extra, check=True, capture_output=True)
    j = json.loads((o / "out.json").read_text())
    base = lambda k: k.split("-")[0]
    regions = [f'{";;".join(r["key"].split(";;")[:3])}|{",".join(map(base, r["ref_database"]))}|{r["identity"]:.6f}|'
               f'{r["coverage"]:.6f}|{r["grade"]}|{r.get("query_id", "-")}:{r.get("query_start_pos", 0)}-'
               f'{r.get("query_end_pos", 0)}|{r["ref_start_pos"]}-{r["ref_end_pos"]}|{r.get("depth", 0):.6f}|'
               f'{",".join(r["phenotypes"])}|{",".join(r["pmids"])}|{",".join(r["notes"])}'
               for r in j["seq_regions"].values()]
    phenotypes = [f'{p["key"]}|{p["amr_resistant"]}|{p["amr_species_relevant"]}|{p["grade"]}|'
                  f'{",".join(sorted(";;".join(k.split(";;")[:3]) for k in p["seq_regions"]))}|'
                  f'{",".join(sorted(p["seq_variations"]))}'.replace("True", "true").replace("False", "false")
                  for p in j["phenotypes"].values()]
    panel = next((o / "out").glob("pheno_table_*.txt")).read_text()
    read = lambda n: (o / "out" / n).read_text()
    return {"Summary": j["result_summary"], "Regions": "\n".join(regions), "Phenotypes": "\n".join(phenotypes),
            "PhenotypeTable": read("pheno_table.txt"), "PanelTable": panel,
            "ResultsTab": read("ResFinder_results_tab.txt"), "ResultsTable": read("ResFinder_results_table.txt"),
            "Results": read("ResFinder_results.txt"), "GeneSequences": read("ResFinder_Resistance_gene_seq.fsa"),
            "HitSequences": read("ResFinder_Hit_in_genome_seq.fsa")}


(work / "contigs.fa").write_text("".join(f">{n}\n{s}\n" for n, s in CONTIGS))
(work / "r1.fq").write_text("".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(READS)))
expected = {"Contig": run("contigs", ["-ifa", str(work / "contigs.fa"), "-b", "blastn"]),
            "Read": run("reads", ["-ifq", str(work / "r1.fq"), "-k", "kma"])}


def literal(s):
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"').replace("\n", "\\n").replace("\t", "\\t") + '"'


lines = ["// Generated by tools/review/oracles/B17/resfinder_run_fixture.py: inputs and the answers of ResFinder 4.7.3",
         "// (cgecore 2.0.1, BLAST+ 2.12.0, KMA 1.4.14) for them. Do not edit.",
         "namespace Seqeron.Genomics.Tests.Unit.Metagenomics;", "",
         "public partial class MetagenomicsAnalyzer_ResFinderRun_Tests", "{"]
for name, value in (("Config", CONFIG), ("Classes", CLASSES), ("PhenotypesTxt", PHENOTYPES), ("Panels", PANELS),
                    ("Aminoglycoside", GENES["aminoglycoside"]), ("Quinolone", GENES["quinolone"]),
                    ("BetaLactam", GENES["beta-lactam"]), ("PointGenes", point.GENES), ("PointRnaGenes", point.RNA_GENES),
                    ("PointPhenotypes", point.table(point.ROWS)), ("PointGeneA", point.FASTA["geneA"]),
                    ("PointRnaB", point.FASTA["rnaB"]), ("PointGeneC", point.FASTA["geneC-promoter-size-40bp"])):
    lines.append(f"    private const string {name} = {literal(value)};")
for n, s in CONTIGS:
    lines.append(f"    private const string Contig_{n} = {literal(s)};")
for kind, values in expected.items():
    for name, value in values.items():
        lines.append(f"    private const string {kind}{name} = {literal(value)};")
out.write_text("\n".join(lines + ["}", ""]))
print(expected["Contig"]["Regions"])
print(expected["Contig"]["PhenotypeTable"][-600:])
print(expected["Read"]["Regions"])
