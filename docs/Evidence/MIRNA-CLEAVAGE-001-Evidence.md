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

### Literature and tool-code sources of the cleavage rules (B13 F27-F30, F41)

Full defect/fix/oracle text: `docs/Validation/review-2026-09/B13.md` (F27-F30, F41, F54); TestSpec `tests/TestSpecs/MIRNA-CLEAVAGE-001.md` §1 (sources 1-7); `docs/Validation/review-2026-09/B13-source-search/apical-uGU-basal-junction.md` (research on the apical UGU/GUG and basal-junction detection rules: first and second search found no rule because the supplements were unreachable; the third pass with the owner-supplied supplements, F62, defines both).

- **Han et al. 2006, Cell 125:887** (11-bp ruler, F28): Drosha cleaves approximately 11 bp from the basal stem-ssRNA junction; counted in base pairs along the unbranched helix chain (interior loops / bulges crossed, multiloop ends it), not in nucleotides.
- **Auyeung et al. 2013, Cell 152:844** (PDF opened; F27, F28, F29): Microprocessor sites inferred from RNAfold of hairpin +-20 nt, 3' product extended to a 2-nt overhang; "an 11 bp basal stem was preferred"; positions numbered from the Drosha sites (negative upstream of the 5p cut, positive downstream of the 3p cut); basal U at -14 / G at -13; CNNC beginning 17-18 nt downstream (16-18 window, `DroshaCut3'` + {16,17,18}, F29). Apical UGU/GUG: the main text only says "in this region of the loop"; the window is in Supplemental Figure S7F (P22-P24, see "Apical UGU/GUG window and basal junction" below, F62).
- **CNNC motif** (Auyeung 2013, F29): scanned downstream of the 3p Drosha cut (not from the 5p cut, which lies inside the 5p product); on the 5 oracle pri-miRNAs set for mir-16-1 and mir-30a, the paper's own CNNC examples.
- **Zeng, Yi & Cullen 2005, EMBO J 24:138** (PMC544904, opened; F41): "From the junction of the loop and the adjacent stem, Drosha then cleaves approximately two helical RNA turns" (about 22 bp, allowing for distortions). Apical ruler = opt-in `DroshaCountingRule.ApicalJunction`; offsets vs miRBase 5p start on the 5 RNAfold-folded pri-miRNAs (mir-21, let-7a-1, mir-16-1, mir-155, mir-30a): +3, +6, +1, +3, +3 nt (basal ruler 0/+1/0/+2/+2 is the better predictor on these 5).
- **Park et al. 2011, Nature 475:201** (abstract / search snippet only; F30): Dicer measures about 22 nt from the 5' end (5' counting, default) and also anchors the 3' end (3' counting, `DicerCountingRule.ThreePrimeCounting`); 3'-counting offsets vs miRBase (5p end | 3p start): mir-21 -1|0, let-7a 0|-1, mir-16-1 -1|+1, mir-30a +2|0, mir-155 0|0. Gu et al. 2012 loop counting (PMC3499986) is a precision condition, not a placement rule.
- **miRDeep2 `find_star`** (Friedlaender 2008; raw.githubusercontent.com/rajewsky-lab/mirdeep2/master/src/miRDeep2_core_algorithm.pl L795-837; F27): star_beg = bp(mature_end-2-off)-off, star_end = bp(mature_beg+off)+off+2, i.e. the opposite-arm product with a 2-nt 3' overhang. Oracle: miRBase hairpin + hg38 flank, ViennaRNA 2.8 RNA.fold, independent Python re-implementation; C# = Python on all 5 (RNAfold structure) and 4/5 with the canonical fold.

### Apical UGU/GUG window and basal junction (B13 F62; supplements supplied by the owner 2026-12-25)

Files opened (names as in the publisher downloads; SHA-256 in docs/THIRD_PARTY_DATA.md section 6): Auyeung 2013 `NIHMS459086-supplement-02.xlsx` (Table S2, 13 species, pre-miRNA sequences) and `-supplement-03.pdf` (23 pages; Fig. S7 legend text and the figure rendered at 400 dpi); Fang & Bartel 2015 `NIHMS718904-supplement-3/-4/-5.xlsx` (Table S2 cleavage scores of 4096 variants at positions 7-9; Table S3 representative pri-miRNAs with 30-nt flanks; Table S4 pairing/bulge counts across the 35-bp stem), `-supplement-2.docx` and the Corrected Supplemental Information PDF (12 pages, "Analyses of natural pri-miRNAs"); Roden 2017 `Supplemental_Material.pdf` (65 pages, methods + the three MATLAB scripts) and `Supplemental_Table_S1..S7.xls` (S1 = HairpIndex output for 1881 human miRBase v21 hairpins with 30-nt flanks; S2 = the same for mouse; S3/S4 = lists of validated or conserved human / mouse miRNAs; S5 SNP summary, S6/S7 construct sequences; S2-S7 not used).

**1. Apical UGU/GUG.** Auyeung Fig. S7F ("Human UGU/GUG window"): "pri-miRNA sequences were aligned on the predicted Drosha cleavage site and occurrences of loop UGU or GUG trinucleotides tabulated" for P20..P31 (P = nucleotide count from the 5' end of the pre-miRNA, P1 = first nucleotide after the 5p cut); the bar marking the human window spans exactly the P22, P23 and P24 columns (13 species; asterisk = empirical p < 1e-4; supplement methods: 100,000 cohorts with upstream, downstream and pre-miRNA sequences independently shuffled preserving dinucleotide frequencies). Reproduction from Table S2 (our own count, the definition = trinucleotide START at P): fraction of the 204 human pre-miRNAs with UGU/GUG starting at P20..P31 = 10.8 / 10.3 / 13.7 / 15.2 / 10.3 / 7.4 / 6.4 / 3.4 / 2.5 / 5.9 / 3.9 / 3.4 %, matching the heat map (darkest at P22-P24, 5-15 % scale); D. rerio peaks at P23 (21.0 %, darkest cell of the figure), D. melanogaster P22-P24 = 14.2 / 15.9 / 16.8 %, C. elegans has no cell above 6.3 %. Window enrichment (UGU/GUG starting in P22-P24, pre-miRNA only, 2000 dinucleotide shuffles; the flanks are not in Table S2): human 60/204 = 29.4 % vs 26.5 +- 4.8 % expected (0/2000 shuffles >= observed), D. rerio 29/81 = 35.8 % (0/2000), D. melanogaster 39/113 = 34.5 % (0/2000), C. elegans 8/95 = 8.4 % (1502/2000, not enriched): the asterisk pattern of the figure (human, zebrafish, fly significant; C. elegans not) is reproduced. => `FindApicalUguGugMotifs`: UGU or GUG STARTING at P22, P23 or P24. mir-30a (the paper's example, UGUG at P24-P27, Fig. S7D) starts at P24 and is inside.

**2. Reconciliation of the three coordinate systems** (the earlier F60 conflict): (a) Auyeung: motif start at P22-P24 from the 5p cut; (b) Fang & Bartel designed library (35-bp stem, position 1 = G of the basal UG at -13, bulged nucleotides not counted): P = stem position - 13, so the first U of the apical UGU at stem position 35 is P22, the left edge of Auyeung's window (equal for a bulge-free lower stem); (c) Roden's HairpIndex code: the motif starts at `tll` = the 5' base of the apical pair (the last paired base before the loop, "loopIndexes" first value of Table S1: hsa-mir-30a loop [59,75], UGUG [59,62] in the 30-nt-flanked sequence, which is P24 of the Auyeung pre-miRNA); reviews' "about 22 nt from the cut" = P22. They are three operational definitions of one feature (position-from-cut window vs structure-anchored), not contradictory; Roden's structure-anchored start equals P22 for a 35-bp stem (apical pair = pair 35 from the basal G) and moves with the stem length otherwise.

**3. Basal junction.** Fang & Bartel define the 35-bp stem from the Drosha cut ("counting mismatches and wobbles, but not bulged nucleotides, as pairs") and Tables S3/S4 contain sequences and pairing-type counts, not junction coordinates. The only algorithm that locates the ssRNA-dsRNA junction of a folded RNA is Roden's HairpIndex: the stem is walked down from the apical pair until an extended unpaired region (>= 12 nt combined; a bulge beyond 30 nt from the loop of > 5 nt), a stable side branch, a base-pair-free junction between stems or the sequence end; unstable pairs are first forced open (an isolated pair with >= 3 flanking unpaired bases, an isolated 2-pair stack with a G:U, short side branches of <= 2 pairs); stem length = shorter arm, >= 15 retained; basal UG = U unpaired immediately 5' of the stem base + the paired G; CNNC 3..12 nt 3' of the stem base. Constants fixed by the authors against 211 manually curated human miRNAs. Implemented literally as `AnalyzeHairpIndex`.

**4. Agreement with the authors' Table S1** (1799 of the 1881 hairpins could be rebuilt: miRBase 23.1 gff3 coordinates + UCSC hg38 30-nt flanks; the other 82 are not in the current miRBase; folds with ViennaRNA 2.8 MFE since the authors used RNAfold 2.1.9; nothing tuned to the oracle): number of hairpins per sequence equal in 1799/1799; of 1784 hairpins, apical loop indices equal 1776 (99.6 %), stem lengths 1783 (99.9 %), apical UGUG, apical UGU, basal UG (position) and CNNC distance lists 1784/1784 (100 %). With the library's own canonical Turner 2004 MFE fold instead (different structures in some hairpins: only the ranking of equal-energy structures and the NNDB-only terms differ): hairpin count equal in 1777/1799 (98.8 %), of 1770 hairpins loop indices 1665 (94.1 %), stem lengths 1553 (87.7 %), UGUG 1769, UGU 1763 (99.6 %), basal UG 1738 (98.2 %), CNNC 1676 (94.7 %). The 8 loop-index disagreements with ViennaRNA structures are not explained (possible causes: miRBase v21 vs 23.1 coordinates, RNAfold 2.1.9 vs 2.8). The C# port equals the independent Python port line by line on all 1799 sequences (0 differences).

**5. Honest limits.** (i) HairpIndex is a hairpin annotator, not a Drosha locator: using its stem base (`BasalJunction5`) as `basalJunction` of the 11-bp ruler gives the miRBase 5p start exactly in 5.4 % of 1711 hairpins (+-1 nt 15.7 %, +-2 nt 26.1 %); the miRBase 5p start lies 13 nt (mode, 10 % of hairpins; +-1 nt 22 %) 3' of the stem base, which is Fang & Bartel's "G of the basal UG at -13 = stem position 1" only on average. The default cleavage prediction is therefore unchanged; the junction stays a caller input for `PredictDroshaDicerCleavage` and HairpIndex's junction is offered as `AnalyzeHairpIndex(...).BasalJunction5/3`. (ii) The window P22-P24 is read from a figure bar (three columns; the legend gives no numbers); it is consistent with the Table S2 counts above. (iii) The Fig. S7F statistic counts occurrences of "loop" UGU/GUG; the supplement operationally aligns sequences on the cut and counts positions, so the library definition is positional and consults no fold. (iv) Two statements of the published MATLAB are kept literally although they look unintended: the non-G:U test of the cactus rule is true for every real pair (so stems of <= 2 pairs are dissolved regardless of G:U) and the right-hand branches of the "bubbles in a series" step look up right-arm indices in the left-arm column (a no-op); both are kept so that the port stays literal, and the port reproduces Table S1 (item 4) with them.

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
