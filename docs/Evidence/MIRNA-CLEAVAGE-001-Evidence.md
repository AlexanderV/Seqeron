# Evidence Artifact: MIRNA-CLEAVAGE-001

**Test Unit ID:** MIRNA-CLEAVAGE-001
**Algorithm:** Drosha/Dicer cleavage-site prediction (`MiRnaAnalyzer.PredictDroshaDicerCleavage`)
**Date Collected:** 2026-12-22 (miRBase oracle, B13 F54); earlier sources are listed in the TestSpec §1.

---

## Online Sources

### miRBase 23.1 (hairpin.fa, mature.fa, hsa.gff3, README, LICENSE)

**URL:** https://mirbase.org/download/ (files `README`, `LICENSE`, `hairpin.fa`, `mature.fa`, `hsa.gff3`; fetched with `Seqeron-review/1.0`)
**Accessed:** 2026-12-22
**Authority rank:** 1 (curated registry; the oracle for mature 5p/3p annotation)

**Licence (exact statements):**
- `README` §4 "LICENSE": "miRBase is in the public domain. It is not copyrighted.  You may freely modify, redistribute, or use it for any purpose.  See https://mirbase.org/download/LICENSE for details."
- https://mirbase.org/download/LICENSE: "miRBase is in the public domain. It is not copyrighted.  You may freely modify, redistribute, or use it for any purpose." (plus a no-warranty disclaimer; citation requested: Kozomara, Birgaoanu, Griffiths-Jones, NAR 2019 47:D155).
- The wording is "public domain / not copyrighted" (functionally CC0-like), NOT a literal "CC0" label; the download and help pages themselves state no licence.

**Key Extracted Points:**
1. `hsa.gff3` ("miRBase v23.1", GRCh38): hairpins are type `miRNA_primary_transcript` ("a predicted stem-loop portion that includes the precursor miRNA", NOT the full primary transcript); mature products type `miRNA` with `Derives_from` = hairpin MI id; coordinates 1-based inclusive on the genome.
2. Hairpin-relative mature coordinates were derived from the gff3 (plus strand: start − hairpin start; minus strand: hairpin end − end) and verified by finding the `mature.fa` sequence verbatim at that position of `hairpin.fa` (4 of 1 111 candidate hairpins failed and were dropped).
3. Selection (`docs/Validation/review-2026-09/B13-source-search/gen_mirbase_cleavage_fixture.py select`): 1 857 human hairpins; 705 lack a -5p or a -3p product; 31 outside 55-120 nt; 6 gff3/hairpin length mismatches; 4 mature not found in hairpin; 1 111 eligible, every 3rd by MI accession = 371 rows (fixture `Unit/Annotation/MiRBaseCleavageFixture.cs`, 62 KB).

### UCSC Genome Browser, hg38 sequence (flanks)

**URL:** https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=..;start=..;end=.. ; terms https://genome.ucsc.edu/conditions.html
**Accessed:** 2026-12-22
**Terms:** "The sequence and annotation data displayed in the Genome Browser are freely available for any use ..."; program-driven use limited to one hit per 15 s (the generator paces at 15 s, hence a 93-hairpin subset: every 4th selected row). GRCh38 is a public reference assembly; 93 x 60 nt of flank (about 5.6 kb of genome) is embedded. All 93 genome windows equal the miRBase hairpin (0 mismatches), minus-strand loci reverse-complemented.

## Documented Corner Cases / Limits

1. miRBase 5p/3p ends are the dominant small-RNA read ends of the curated entry, not a Dicer rule: of the 371 selected rows only 162 (44 %) have a 22-nt 5p product (298 are 21-23 nt; range 16-26), so an exact 5p end is bounded by that fraction for a fixed 22-nt ruler.
2. A miRBase hairpin has no real ssRNA flank (median 10 nt before the 5p start, 9 after the 3p end), so Mode A (hairpin only) uses the 5'-most paired base as the basal junction and many 3' ends fall outside the hairpin (98 of 371 return null: the Drosha 3' end, partner + 2, lies beyond the last nucleotide).
3. Mode B (flanked) places the junction so that the Drosha cut hits the pair of the annotated 5p start; the 5p start is then GIVEN and not an independent prediction.

## Assumptions

1. The miRBase annotation is the oracle for product positions, with its isoform/read-end ambiguity (documented in B13 F27).
2. Folds are the canonical MFE (`RnaSecondaryStructure.CalculateMfeStructure`); the numbers are regression locks and move if the fold engine changes.

## Recommendations for Test Coverage

1. MC1 invariants of the fold (overhang arithmetic) on every predictable row of both modes.
2. MC2/MC3 agreement distributions locked (Mode A / Mode B).
3. MC4 annotated 5p length distribution (bound for exact 5p ends).

## Test Datasets

### Dataset 1: miRBase 23.1 human hairpins with -5p and -3p (371 rows; 93 with +-30 nt hg38 flanks)

**Source:** miRBase 23.1 + UCSC hg38
**Generator:** `docs/Validation/review-2026-09/B13-source-search/gen_mirbase_cleavage_fixture.py`

## Validation Notes

No implementation defect was found: no systematic offset (median 0 in Mode B), spread consistent with the miRBase length spread. See Pre_miRNA_Detection.md §2.2.2 for the measured agreement.
