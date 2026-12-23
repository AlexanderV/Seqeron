"""Oracle for the sample lists of ONCO-ACTION-001 (audit A10).

Runs process_clinical_data of the unmodified oncokb-annotator (commit 77521cd2, github.com/oncokb/oncokb-annotator)
on small tables written here. No network access is needed.
Usage: python3 -I action_annotator_sample_oracle.py <clone> <empty work directory>
"""
import csv
import logging
import sys
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import AnnotatorCore  # noqa: E402

logging.disable(logging.CRITICAL)
work = Path(sys.argv[2])

LEVELS = ["LEVEL_1", "LEVEL_R1", "LEVEL_3B", "HIGHEST_DX_LEVEL", "HIGHEST_PX_LEVEL"]
MUTATIONS = (
    ["SAMPLE_ID", "HUGO_SYMBOL", "HGVSP_SHORT", "ONCOGENIC", "PATHOGENIC (Germline)"] + LEVELS,
    [
        ["S1", "BRAF", "V600E", "Oncogenic", "", "DrugA,DrugB", "", "", "LEVEL_Dx2", ""],
        ["S1", "KRAS", "G12C", "Likely Oncogenic", "", "", "DrugC", "", "", "LEVEL_Px1"],
        ["S1", "EGFR", "T790M", "Resistance", "", "", "DrugD", "", "", ""],
        ["S1", "TP53", "R175H", "Predicted Oncogenic", "", "", "", "", "", ""],
        ["S1", "BRAF", "V600E", "Oncogenic", "", "DrugA", "", "", "LEVEL_Dx2", ""],
        ["S1", "BRCA1", "E23fs", "", "Pathogenic", "", "", "", "", ""],
        ["S1", "BRCA2", "K3326*", "Likely Neutral", "Likely Benign", "", "", "", "", ""],
        ["S1", "ATM", "V2424G", "Inconclusive", "Likely Pathogenic", "", "", "", "", ""],
        ["S1", "MYC", "Amplification", "Unknown", "", "", "", "", "", ""],
        ["S2", "PTEN", "R130*", "likely oncogenic", "likely pathogenic", "", "", "", "", ""],
    ])
STRUCTURAL = (
    ["SAMPLE_ID", "SITE1_GENE", "SITE2_GENE", "ONCOGENIC"] + LEVELS,
    [
        ["S1", "EML4", "ALK", "Oncogenic", "DrugE", "", "", "", ""],
        ["S1", "EGFR", "EGFR", "Likely Oncogenic", "", "", "DrugF", "", ""],
        ["S1", "egfr", "EGFR", "Likely Oncogenic", "", "", "DrugF", "", ""],
        ["S2", "", "ROS1", "Unknown", "", "", "", "", ""],
        ["S2", "", "", "Oncogenic", "", "", "", "", ""],
    ])
NAMED = (["SAMPLE_ID", "FUSION", "ONCOGENIC"] + LEVELS, [["S2", "KIF5B-RET", "Oncogenic", "DrugG", "", "", "", ""]])

files = []
for name, (header, rows) in (("mut", MUTATIONS), ("sv", STRUCTURAL), ("named", NAMED)):
    files.append(str(work / f"{name}.txt"))
    Path(files[-1]).write_text("\n".join("\t".join(r) for r in [header] + rows) + "\n")
(work / "clinical.txt").write_text("SAMPLE_ID\nS1\nS2\nS3\n")
AnnotatorCore.process_clinical_data(files, str(work / "clinical.txt"), str(work / "out.txt"))
with open(work / "out.txt") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        for key, value in row.items():
            if value:
                print(f"{row['SAMPLE_ID']} {key} = {value}")
