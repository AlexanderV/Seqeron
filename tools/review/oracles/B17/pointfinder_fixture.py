"""Builds the fixture of PointFinder_Tests / FindPointMutationsTests and prints ResFinder 4.7.3's answers for it.

    python3 -I pointfinder_fixture.py resfinder_python resfinder_db work_dir

resfinder_python: interpreter with resfinder==4.7.3 (see pointfinder_oracle.py); resfinder_db: checkout of
resfinder_db (antibiotic_classes.txt). Writes work_dir/db/fixture/{genes.txt,RNA_genes.txt,phenotypes.txt,*.fsa} and
prints, per scenario and per mode (default / -u), ResFinder's PointFinder_results.txt, PointFinder_table.txt and the
variations / resistant antibiotics of its JSON. The test classes embed this database and these contigs.
"""
import json
import os
import random
import subprocess
import sys
from pathlib import Path

random.seed(20260101)
CODON = {"M": "ATG", "K": "AAA", "L": "CTG", "S": "TCG", "G": "GGT", "D": "GAC", "N": "AAC", "A": "GCG", "T": "ACC",
         "V": "GTG", "I": "ATC", "E": "GAA", "R": "CGT", "W": "TGG", "Y": "TAC", "F": "TTC", "P": "CCG", "Q": "CAG",
         "H": "CAC", "C": "TGC", "*": "TAA"}


def protein_to_dna(protein):
    return "".join(CODON[a] for a in protein)


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


# geneA: 70 codons, no internal stop, without repeats that blastn could align differently.
# 10 conserved N-terminal codons: blastn does not align a mismatch within the first few bases of a hit.
PROTEIN = "MKTVLQAIRN" + "MSDKTLVEIRGHQNPWACYFVLSTDGNKEMRLAQITYHWCPFSVNDGKRELQTIYAHMKWVSLEPDNGR"[:60]
GENE_A = protein_to_dna(PROTEIN)
RNA_B = "".join(random.choice("ACGT") for _ in range(240))
RNA_B = RNA_B[:99] + "A" + RNA_B[100:]          # the listed r.100A>G
PROMOTER = "".join(random.choice("ACGT") for _ in range(40))
PROMOTER = PROMOTER[:28] + "C" + PROMOTER[29:]   # the listed n.-12C>T
GENE_C_CODING = protein_to_dna("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV")
GENE_C = PROMOTER + GENE_C_CODING
# Header lines as in pointfinder_db: <gene>_<variant>_<accession>.
FASTA = {
    "geneA": f">geneA_1_FIX001.1\n{GENE_A}\n",
    "rnaB": f">rnaB_1_FIX002.1\n{RNA_B}\n",
    "geneC-promoter-size-40bp": f">geneC-promoter_1_FIX003.1\n{GENE_C}\n",
}
GENES = "geneA\nrnaB\ngeneC-promoter-size-40bp\n"
RNA_GENES = "rnaB\n"
HEADER = ("#Gene_accession\tTypeGene\tMutation ID\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tClass\tPhenotype\tPMID\t"
          "Mechanism of resistance\tNotes\tRequired mutation\t% abundance mutation required\n")
ROWS = [
    # codon numbers refer to PROTEIN (12 S, 13 D, 14 K, 15 T, 16 L, 17 V, 18 E, 19 I, 20 R, 21 G, 22 H)
    ["geneA_1_FIX001.1", "AA", "SER-12", "12", "TCG", "S", "L,W", "Quinolone", "Nalidixic acid,Ciprofloxacin", "111,222", "Target modification", "", "", ""],
    ["geneA_1_FIX001.1", "AA", "ASP-13", "13", "GAC", "D", "G", "Quinolone", "Nalidixic acid", "333", "Target modification", "", "", ""],
    ["geneA_1_FIX001.1", "AA", "THR-15", "15", "ACC", "T", "I", "Beta-lactam", "Ampicillin", "444", "Target modification", "", "geneA_1_FIX001.1_D13G", ""],
    ["geneA_1_FIX001.1", "AA", "GLU-18", "18", "GAA", "E", "K", "Macrolide", "Erythromycin", "555", "Target modification", "", "", ""],
    ["rnaB_1_FIX002.1", "NUC", "A-100", "100", "A", "A", "G", "Macrolide", "Erythromycin", "666", "Target modification", "", "", ""],
    ["geneC-promoter-size-40bp_1_FIX003.1", "NUC", "C--12", "-12", "C", "C", "T", "Beta-lactam", "Ampicillin,Cefotaxime", "777", "Enzymatic degradation", "", "", ""],
    ["geneC-promoter-size-40bp_1_FIX003.1", "AA", "LYS-2", "2", "AAA", "K", "R", "Beta-lactam", "Ampicillin", "888", "Target modification", "", "", ""],
    ["#Stop codons", "AA"] + [""] * 12,
    ["geneA_1_FIX001.1", "AA", "ASN-1", "1", "N", "N", "*", "Quinolone", "Rifampicin", "-", "Target modification", "", "", ""],
    ["# Indels"] + [""] * 13,
    ["geneA_1_FIX001.1", "AA", "", "19", "-", "ins", "IA", "Quinolone", "Nalidixic acid", "999", "Target modification", "", "", ""],
    ["geneA_1_FIX001.1", "NUC", "", "23", "-", "del", "CAC", "Quinolone", "Nalidixic acid", "123", "Target modification", "", "", ""],
]


def table(rows):
    return HEADER + "".join("\t".join(r) + "\n" for r in rows)


LEGACY_HEADER = "#Gene_ID\tGene_name\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tResistance\tPMID\tMechanism\tNotes\tRequired_mut\n"


def legacy_table(rows):
    """resistens-overview.txt: the same rows without accession / type / mutation id columns."""
    out = LEGACY_HEADER
    for r in rows:
        if r[0].startswith("#"):
            out += r[0] + "\n"
            continue
        gene = r[0].split("_")[0]
        out += "\t".join([gene, gene, r[3], r[4], r[5], r[6], r[8], r[9], r[10], r[11], r[12]]) + "\n"
    return out


def write_db(root, legacy=False):
    d = Path(root) / "db" / ("fixture_legacy" if legacy else "fixture")
    d.mkdir(parents=True, exist_ok=True)
    (d / "genes.txt").write_text(GENES)
    (d / "RNA_genes.txt").write_text(RNA_GENES)
    if legacy:
        (d / "resistens-overview.txt").write_text(legacy_table(ROWS))
    else:
        (d / "phenotypes.txt").write_text(table(ROWS))
    for g, f in FASTA.items():
        (d / f"{g}.fsa").write_text(f)
    return d.parent


def mutate_codon(seq, codon, new):
    at = (codon - 1) * 3
    return seq[:at] + new + seq[at + 3:]


def scenarios():
    pad = "".join(random.choice("ACGT") for _ in range(60))
    pad2 = "".join(random.choice("ACGT") for _ in range(60))
    a = GENE_A
    return {
        "substitutions": [("c1", pad + mutate_codon(mutate_codon(a, 12, CODON["L"]), 17, CODON["W"]) + pad2)],
        "required_present": [("c1", pad + mutate_codon(mutate_codon(a, 13, CODON["G"]), 15, CODON["I"]) + pad2)],
        "required_missing": [("c1", pad + mutate_codon(a, 15, CODON["I"]) + pad2)],
        "inframe_deletion": [("c1", pad + a[:63] + a[66:] + pad2)],
        "frameshift": [("c1", pad + a[:80] + a[81:] + pad2)],
        "insertion": [("c1", pad + a[:57] + "GCC" + a[57:] + pad2)],
        "premature_stop": [("c1", pad + mutate_codon(a, 30, CODON["*"]) + pad2)],
        "rna": [("c1", pad + RNA_B[:99] + "G" + RNA_B[100:150] + RNA_B[151:] + pad2)],
        "promoter": [("c1", pad + GENE_C[:28] + "T" + GENE_C[29:42] + "AGG" + GENE_C[45:] + pad2)],
        "reverse_strand": [("c1", rc(pad + mutate_codon(a, 12, CODON["L"]) + pad2))],
        "split_hit": [("c1", pad + mutate_codon(a, 12, CODON["L"])[:120]), ("c2", mutate_codon(a, 12, CODON["L"])[100:] + pad2)],
        "low_coverage": [("c1", pad + a[:60] + pad2)],
        "wild_type": [("c1", pad + a + pad2)],
    }


def run(python, res_db, db, work, name, contigs, unknown, extra=(), species="fixture"):
    w = Path(work) / "runs" / f"{name}_{int(unknown)}"
    w.mkdir(parents=True, exist_ok=True)
    (w / "c.fa").write_text("".join(f">{i}\n{s}\n" for i, s in contigs))
    cmd = [python, "-I", "-W", "ignore", "-m", "resfinder", "-ifa", str(w / "c.fa"), "-o", str(w / "out"), "-c", "-s",
           species, "-db_point", str(db), "-db_res", str(res_db), "-b", "blastn", "-j", str(w / "out.json"), "-l_p", "0.6", "-t_p", "0.8", *extra]
    if unknown:
        cmd.append("-u")
    r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, "PYTHONWARNINGS": "ignore"})
    out = w / "out"
    j = json.loads((w / "out.json").read_text()) if (w / "out.json").exists() else {}
    return {
        "results": (out / "PointFinder_results.txt").read_text(), "table": (out / "PointFinder_table.txt").read_text(),
        "variants": sorted([v["ref_id"], v["seq_var"], v["ref_start_pos"], v["ref_end_pos"]] for v in j.get("seq_variations", {}).values()),
        "regions": sorted([g["ref_id"], g["query_id"], g["query_start_pos"], g["query_end_pos"], g["ref_start_pos"], g["ref_end_pos"],
                           round(g["identity"], 4), round(g["coverage"], 4)] for g in j.get("seq_regions", {}).values()),
        "resistant": sorted(p["key"] for p in j.get("phenotypes", {}).values() if p.get("amr_resistant")),
        "exit": r.returncode,
    }


LEGACY_SCENARIOS = ("substitutions", "required_present", "premature_stop", "inframe_deletion")


def main():
    python, res_db, work = sys.argv[1], Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve()
    db = write_db(work)
    write_db(work, legacy=True)
    out = {}
    for name, contigs in scenarios().items():
        for unknown in (False, True):
            out[f"{name}/{'unknown' if unknown else 'default'}"] = run(python, res_db, db, work, name, contigs, unknown)
    for unknown in (False, True):   # -g: ResFinder 4.7.3 writes the two text files, then stops (KeyError 'excluded')
        out[f"genes_geneA/{'unknown' if unknown else 'default'}"] = run(
            python, res_db, db, work, "G" + "substitutions", scenarios()["substitutions"], unknown, extra=("-g", "geneA"))
    for name in LEGACY_SCENARIOS:
        for unknown in (False, True):
            out[f"legacy {name}/{'unknown' if unknown else 'default'}"] = run(
                python, res_db, db, work, "L" + name, scenarios()[name], unknown, species="fixture_legacy")
    print(json.dumps({"db": {"genes": GENES, "rna": RNA_GENES, "phenotypes": table(ROWS), "legacy": legacy_table(ROWS), "fasta": FASTA},
                      "contigs": {k: v for k, v in scenarios().items()}, "expected": out}, indent=1))


if __name__ == "__main__":
    main()
