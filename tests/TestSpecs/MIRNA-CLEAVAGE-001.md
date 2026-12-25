# Test Specification: MIRNA-CLEAVAGE-001

**Test Unit ID:** MIRNA-CLEAVAGE-001
**Area:** MiRNA
**Algorithm:** Drosha/Dicer Cleavage-Site Prediction
**Status:** ☑ Validated — B13 re-review (2026-11-25): Stage A PASS-WITH-NOTES / Stage B FAIL→FIXED (F27–F30)
**Last Updated:** 2026-11-25

> The measuring rules are now applied to the folded stem: 11 base pairs from the basal junction (Han 2006),
> 22 nt from the 5' (default) or 3' end (Park 2011), and the opposite-arm product from the 2-nt 3'-overhang
> partner rule (miRDeep2 `find_star`). The former linear "star" (5p shifted by 2 nt on the same arm) and the
> nucleotide (not base-pair) Drosha count are gone. See `docs/Validation/reports/MIRNA-CLEAVAGE-001.md`.

---

## 1. Evidence Summary

| # | Source | Confirms |
|---|--------|----------|
| 1 | Han et al. (2006), *Cell* 125:887 | Drosha cleaves ~11 bp from the basal stem–ssRNA junction. |
| 2 | Auyeung et al. (2013), *Cell* 152:844 (PDF opened) | "an 11 bp basal stem was preferred"; positions numbered from the Drosha sites (− upstream of the 5p cut, + downstream of the 3p cut); basal U at −14 / G at −13; CNNC enriched at +16..+18; cleavage sites inferred from RNAfold (hairpin ± 20 nt) with a 2-nt 3' overhang. Apical UGU/GUG only as loop enrichment (no positional rule). |
| 3 | Park et al. (2011), *Nature* 475:201 (abstract / search snippet only, not opened) | 5' counting (~22 nt from the 5' end); Dicer also anchors the 3' end (3' counting). |
| 4 | Lee et al. (2003) / Han 2006 | RNase III leaves a 2-nt 3' overhang. |
| 5 | miRDeep2 `find_star` (rajewsky-lab/mirdeep2 `src/miRDeep2_core_algorithm.pl`, opened) | Star from mature: start = bp(end − 2 − off) − off, end = bp(start + off) + off + 2. |
| 6 | Gu et al. (2012), *Cell* 151:900 (PMC3499986) | Loop counting = precision condition (cut 2 nt from a loop/bulge), not a placement rule. |
| 7 | Zeng, Yi & Cullen (2005), *EMBO J* 24:138 (PMC544904, opened) | "From the junction of the loop and the adjacent stem, Drosha then cleaves approximately two helical RNA turns" (~22 bp along the stem, "allowance for distortions"): the opt-in `DroshaCountingRule.ApicalJunction` ruler (test DD2b). |
| 10 | Auyeung et al. (2013) supplements, owner-supplied 2026-12-25 (`NIHMS459086-supplement-02.xlsx` Table S2, `-supplement-03.pdf` Fig. S7F) | Human UGU/GUG window = P22, P23, P24 (P1 = first nt after the 5p cut); per-position fractions of Table S2 reproduce the heat map; window enrichment human / zebrafish / fly significant, C. elegans not (F62, Evidence "Apical UGU/GUG window"). |
| 11 | Roden et al. (2017), Genome Res 27:374, Supplemental Material (HairpIndex MATLAB code) + Supplemental Table S1 (owner-supplied) | The only published algorithm that locates the stem base (ssRNA-dsRNA junction) of a folded RNA and the apical UGUG/UGU (start at the 5' base of the apical pair), basal UG, CNNC (3..12 nt 3' of the stem base); implemented as `AnalyzeHairpIndex` (literal port), 1776/1784 apical loops and 1784/1784 motif calls equal to Table S1 with ViennaRNA 2.8 folds (F62). |
| 9 | miRBase 23.1 (hairpin.fa, mature.fa, hsa.gff3; public domain per README §4 / `download/LICENSE`) + UCSC hg38 flanks (93 x ±30 nt) | Oracle for the 5p/3p product positions on 371 human hairpins (F54): `docs/Evidence/MIRNA-CLEAVAGE-001-Evidence.md`. |
| 8 | miRBase hairpins MI0000077, MI0000060, MI0000070, MI0000088, MI0000681 + UCSC hg38 flanks + ViennaRNA 2.8 RNA.fold | Real pri-miRNA oracle (see §4). |

## 2. Canonical Method(s)

`MiRnaAnalyzer.PredictDroshaDicerCleavage(string sequence, int basalJunction)` (canonical MFE fold, 5' counting) and
`PredictDroshaDicerCleavage(string sequence, int basalJunction, string? dotBracket, DicerCountingRule dicerRule = FivePrimeCounting)` → `DroshaDicerCleavage?`

- **Source:** `src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.cs`
- **F62 tests:** `Unit/Annotation/MiRnaAnalyzer_HairpIndex_Tests.cs` (H1-H9 hand-derived hairpins, 30 Roden Table S1 rows `MiRnaHairpIndexReferenceData`, U1-U4 Auyeung window incl. 11 Table S2 rows and the cleavage-result flag), heavy `Properties/B13HeavyHairpIndex.cs` (4: definitional invariants on 2500 random structures, DNA/lowercase invariance, stem-length floor, window definition + shift), MCP `PredictDroshaDicerCleavageTests` (apical flags) + `MiRnaToolDelegationTests`.
- **Tests:** `Unit/Annotation/MiRnaAnalyzer_PreMiRna_Tests.cs` (DD1–DD14, DD2b), `MiRnaAnalyzer_StructureCleavageKernels_Tests.cs`, `MiRnaAnalyzer_ContextScoreAssembly_Tests.cs` (CNNC bound), heavy tier `Fuzzing/MiRnaCleavageFuzzTests.cs`, `Properties/MiRnaProperties.cs`, `Metamorphic/MiRnaMetamorphicTests.cs`, `Algebraic/MiRnaAlgebraicTests.cs`, `Combinatorial/MiRnaCombinatorialTests.cs`.

## 3. Contract / Invariants

- Input normalised (upper, T→U); structure = caller dot-bracket (must be balanced and same length, else `ArgumentException`) or `RnaSecondaryStructure.CalculateMfeStructure`.
- `basalJunction` must be the 5' base of a pair; the unbranched stem from it is walked pair by pair (interior loops and bulges crossed, a multiloop ends it).
- `DroshaCountingRule.ApicalJunction` (opt-in 5-argument overload): `DroshaCut5'` = 5' base of the 22nd pair counted from the apical junction pair (innermost pair of the unbranched stem); needs ≥ 22 pairs. The apical UGU/GUG flag (`ApicalUguGugStarts` / `HasApicalUguGugMotif`) = UGU or GUG STARTING at P22..P24 from the 5p cut (Auyeung 2013 Fig. S7F, F62; `FindApicalUguGugMotifs`).
- `DroshaCut5' = 5' base of pair 12` (11 bp below it); `DroshaCut3' = partner(DroshaCut5') + 2`.
- 5' counting: 5p = [DroshaCut5', +21]; 3p = [find_star start, DroshaCut3']. 3' counting: 3p = [DroshaCut3' − 21, DroshaCut3']; 5p end = partner(3p start + off) + off + 2.
- `MatureEnd < StarStart` (opposite arms). `HasBasalUgMotif`: U at DroshaCut5' − 14, G at − 13. `ApicalUguGugStarts`: 0-based starts of UGU/GUG at DroshaCut5' + 21..23 (P22..P24). `HasCnncMotif`: C..C starting at DroshaCut3' + 16..18.
- `null`: null/empty, junction ∉ [0,len), junction not a 5' pair base, < 12 stem pairs, a product off the sequence or not on opposite arms. No LimitationPolicy guard (nothing approximate is returned).

## 4. Cross-check / Differential Oracle

Python re-implementation on RNAfold 2.8 structures of the miRBase hairpin ± 30 nt hg38 flank (mir-30a ± 20 nt), junction = pair 11 bp below the annotated 5p start. Predicted − annotated (hairpin 1-based), 5' counting, 5p start/end | 3p start/end:

| Hairpin | 5p | 3p | 3' counting 5p end / 3p start | UG | CNNC |
|---|---|---|---|---|---|
| hsa-mir-21 | 0 / −2 | +1 / −1 | −1 / 0 | – | – |
| hsa-let-7a-1 | +1 / 0 | −1 / 0 | 0 / −1 | – | – |
| hsa-mir-16-1 | 0 / 0 | 0 / +1 | −1 / +1 | ✓ | ✓ |
| hsa-mir-30a | 0 / 0 | +2 / 0 | +2 / 0 | ✓ | ✓ |
| hsa-mir-155 | 0 / −2 | +2 / 0 | 0 / 0 | – | – |

Canonical MFE structure equals RNAfold for 4/5. For hsa-mir-16-1 the canonical MFE is -42.23 kcal/mol vs RNAfold -41.60 and the structures differ; the difference is the NNDB special-C 1-nt bulge term (and state degeneracy) that ViennaRNA omits: the canonical structure re-evaluates to -40.80 in ViennaRNA, and the ViennaRNA structure re-evaluates to -41.61 in the canonical model. This is an energy-model difference, not a B12 defect. The cuts on the canonical fold equal DD1 (5p [43,64], 3p [85,107]) and are locked as a regression pin (`PredictDroshaDicerCleavage_CanonicalFold_Mir161_RegressionPin`), not as RNAfold equality.

### 4.1 miRBase 23.1 bulk oracle (F54, `MiRnaAnalyzer_MiRBaseCleavage_Tests`, fixture `MiRBaseCleavageFixture`)

Oracle: miRBase mature 5p/3p coordinates on the hairpin (public domain), 371 human hairpins with both arms, 55-120 nt (every 3rd of 1 111); 93 of them with UCSC hg38 ±30 nt flanks. Offsets = predicted − miRBase (nt), 5' counting, canonical MFE fold; locked as regression numbers, the implementation was not tuned.

| ID | Row | Check |
|----|-----|-------|
| MC0 | Fixture shape | 371 / 93 rows, 55-120 nt, 5p before 3p, RNA alphabet |
| MC1 | Overhang arithmetic (modes A, B) | `DroshaCut3'` = partner(`DroshaCut5'`) + 2; 5p = 22 nt from the cut; `StarEnd` = `DroshaCut3'`; partner(`MatureStart`) = `StarEnd` − 2; 3p start = partner(5p end − 2) when paired; 3' counting gives a 22-nt 3p, same Drosha cuts |
| MC2 | Mode A (hairpin only, junction = 5'-most paired base) | 269/371 predicted (102 null: 98 products beyond the hairpin end, 4 stem < 12 pairs). exact / ±1 / ±2 (n=269): 5p start 15/55/96 (mean +0.93, median +1); 5p end 18/48/95 (+0.87, +1); 3p start 21/62/99 (−0.92, −1); 3p end 23/68/105 (−0.80, −1) |
| MC3 | Mode B (flanked, junction 11 bp below the annotated 5p start's pair) | 62/93 predicted (31 without such a junction). exact / ±1 / ±2 (n=62): 5p start (given) 46/58/59; 5p end 24/46/54 (mean +0.56, median 0); 3p start 22/49/56 (−0.48, 0); 3p end 25/46/55 (−0.32, 0) |
| MC4 | miRBase 5p length distribution | 162/371 are 22 nt, 298 are 21-23 nt, range 16-26 (bound for exact 5p ends) |

## 5. Validation Checklist

- [x] Stage A: sources opened (Auyeung PDF, miRDeep2 code, miRBase pages, PMC3499986); constants confirmed.
- [x] F54: miRBase 23.1 bulk oracle (MC0-MC4, licence recorded in the Evidence file); no defect found.
- [x] Stage B: fold-based implementation; oracle numbers locked in DD1–DD3; hand-derived synthetic geometry DD4–DD13.
