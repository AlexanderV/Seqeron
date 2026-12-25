---
type: concept
title: "Pre-miRNA precursor hairpin detection"
tags: [mirna, algorithm]
mcp_tools:
  - find_pre_mirna_hairpins
  - find_pre_mirna_hairpins_by_mfe
  - assess_hairpin_by_mfe
  - predict_drosha_dicer_cleavage
sources:
  - docs/Evidence/MIRNA-PRECURSOR-001-Evidence.md
  - docs/Evidence/MIRNA-CLEAVAGE-001-Evidence.md
  - docs/algorithms/MiRNA/Pre_miRNA_Detection.md
  - docs/Evidence/RNA-STEMLOOP-001-Evidence.md
  - tests/TestSpecs/MIRNA-PRECURSOR-001.md
  - tests/TestSpecs/MIRNA-CLEAVAGE-001.md
source_commit: c65d60a31784ada628f1542fb6e7fda2130a6ee1
created: 2026-07-09
updated: 2026-12-25
graph:
  relationships:
    - predicate: relates_to
      object: concept:test-unit-registry
      source: mirna-precursor-001-evidence
      evidence: "Test Unit ID: MIRNA-PRECURSOR-001 ... Algorithm: Pre-miRNA Hairpin Detection ... Algorithm Group: MiRNA"
      confidence: high
      status: current
    - predicate: depends_on
      object: concept:rna-base-pairing
      source: mirna-precursor-001-evidence
      evidence: "uninterrupted pairing between mirrored positions from the two ends inward under the pairing set {A-U, U-A, G-C, C-G, G-U, U-G} ... allowing Watson-Crick and G:U wobble pairs"
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:pre-mirna-classifiers
      source: pre-mirna-hairpin-detection
      evidence: "B13 F23-F26, F42, F47: opt-in classifiers over the hairpin scan"
      confidence: high
      status: current
---

# Pre-miRNA precursor hairpin detection

Finding **stem-loop precursor hairpins** in RNA — the ~60-120 nt pre-miRNA intermediates from which
Dicer excises a ~22 nt mature miRNA:miRNA* duplex (Bartel 2004; Ambros 2003). This is the **second
ingested unit of the MiRNA family** (test unit **MIRNA-PRECURSOR-001**, `MiRnaAnalyzer`); the record
is [[mirna-precursor-001-evidence]], [[test-unit-registry]] tracks the unit, and
[[algorithm-validation-evidence]] describes the artifact pattern. It **builds on the shared RNA
base-pairing primitive** [[rna-base-pairing]] — a candidate stem is scored as consecutive
{A-U, G-C} + **G-U wobble** pairs between mirrored positions. This unit is the precursor-hairpin
sibling of the miRNA-target duplex; the **general** RNA secondary-structure stem-loop enumerator is
its neighbour [[rna-stem-loop-enumeration]] (RNA-STEMLOOP-001), not this page.

Status after the B13 review (`docs/Validation/review-2026-09/B13.md`, F8-F10, F27-F30, F40, F41, F46,
F48, F51): the **default is now a real MFE fold per window**; the consecutive-pairing screen is an
opt-in. Classifiers have their own page, [[pre-mirna-classifiers]].

## 1. Default detector - `FindPreMiRnaHairpins`

`FindPreMiRnaHairpins(seq, min, max, matureLength, useConsecutiveScreen = false, minMfei = 0.85)`
(signature backward compatible). By default it runs the MFE scan of section 2 over every window of the
caller's length range (default 55-120 nt) and maps each accepted window to a `PreMiRna`:

- **Structure and FreeEnergy** are the canonical Turner 2004 MFE fold (windows equal ViennaRNA
  `RNA.fold`: identical dot-bracket on 554/554 windows of 5 miRBase pri-miRNAs, max energy difference
  0.53 kcal/mol). All real pri-miRNAs tested (hsa-mir-21, let-7a-1, mir-16-1, mir-155, mir-30a) are
  detected; the consecutive screen detects none of them (F40).
- **Mature / star arms** follow the miRDeep2 `find_star` rule (Friedlaender 2008; Dicer 2-nt 3'
  overhang): the mature strand starts at the 5' base of the outermost pair, the star is the opposite-arm
  partner shifted by the overhang, not a blunt partner.
- **Cost:** one banded Zuker fill for all windows through B12 `RnaSecondaryStructure.CalculateWindowMfe`,
  traceback only for windows passing the MFEI test: 150-nt input (3000 windows) 12.3 s serial / 5.7 s
  PLINQ before, 0.8 s now, with record-identical output on 70 475 accepted windows (F51).
- `minHairpinLength < 1` or `matureLength < 1` throws eagerly; the caller's window is the only length
  gate (no hidden 55-nt floor, F10). `CalculateMfeIndex` validates length, finite dG and GC% (F48).

**Opt-in consecutive screen (`useConsecutiveScreen: true`).** Counts uninterrupted pairs (A-U, G-C, G-U)
from both ends inward; operational constants (stem >= 18 bp = conservative subset of the Ambros 2003
>= 16 bp criterion, loop 3-25 nt) are labelled operational, not Krol 2004 thresholds (F46). Its energy
and dot-bracket come from the canonical stem-loop (`FindStemLoops` + `CalculateStemEnergy` +
`CalculateHairpinLoopEnergy`, within 0.24 kcal/mol of Vienna `eval_structure`; F8) and the stem is no
longer truncated at an unsourced cap (F9). It still rejects bulged natural precursors (hsa-mir-21: 16
consecutive end-pairs, let-7a-1: 5) and is kept for long inputs and explicit screening semantics. Notation
is parsed by [[rna-dot-bracket-notation]]; the energy model is [[rna-free-energy-turner-model]].

## 2. MFE-structure assessment - `AssessHairpinByMfe` / `FindPreMiRnaHairpinsByMfe`

Hairpin features are read from the actual MFE dot-bracket ([[rna-minimum-free-energy-folding]]), so
internal bulges and loops are tolerated. Acceptance:

- a **single dominant hairpin** (one apical loop, no multibranch);
- **stem base pairs >= 16** (Ambros 2003) and **terminal loop 3-25 nt** (Bartel 2004);
- **MFEI >= 0.85** (Zhang 2006): `AMFE = 100*|dG|/n`, `MFEI = AMFE / (G+C)%`.

| Candidate | Len | dG | Stem bp | Loop | MFEI | Verdict |
|-----------|-----|-----|---------|------|------|---------|
| `ValidHairpin57` | 57 | -48.48 | 27 | 3 | 1.9392 | ACCEPT |
| `hsa-mir-21` (MI0000077) | 72 | -35.13 | 32 | 3 | 1.0037 | ACCEPT |
| `hsa-let-7a-1` (MI0000060) | 80 | -34.31 | 32 | 4 | 1.0091 | ACCEPT |
| `5S-rRNA-like` | 120 | -47.04 | - | - | - | REJECT (multibranch) |
| `NoComplementarity` | 70 | 0.00 | 0 | - | 0 | REJECT |

The multibranch case shows acceptance rests on structure, not on a strong dG alone.

## 3. Drosha/Dicer cleavage - `PredictDroshaDicerCleavage` (MIRNA-CLEAVAGE-001)

Fold-based, with the published measuring rules only; the stem is required (no fold, no prediction):

- **Drosha basal ruler:** cut ~**11 bp** from the basal junction (Han 2006), counted in base pairs along
  the unbranched stem, not nucleotides (F28). The basal junction stays an input parameter.
- **Apical ruler (opt-in `DroshaCountingRule.ApicalJunction`):** ~**22 bp** from the loop-side junction
  (Zeng 2005, F41). On 5 RNAfold-folded miRBase pri-miRNAs the basal rule lands 0..+2 nt from the
  annotated 5p start, the apical rule +1..+6, so basal is the better predictor.
- **Dicer:** 22 nt from the Drosha 5' end (Park 2011 5' counting; 3' counting option, F30); the 3p product
  comes from the fold plus `find_star`, not a shifted 5p span (F27); each cut leaves a 2-nt 3' overhang
  (Lee 2003).
- **CNNC** motif is scanned 16-18 nt 3' of the 3p cut (Auyeung 2013, F29), reported as `HasCnncMotif`.
- **Apical UGU/GUG** (F62, 2026-12-25, from the owner-supplied supplements): a UGU or GUG trinucleotide **starting at P22-P24**
  (P1 = first nt after the 5p cut; Auyeung 2013 Fig. S7F "Human UGU/GUG window"), reported as `ApicalUguGugStarts` /
  `HasApicalUguGugMotif` (`FindApicalUguGugMotifs`). Reproduced from Auyeung Table S2: human 60/204 pre-miRNAs vs 26.5 +- 4.8 expected
  (0/2000 shuffles), zebrafish and fly significant, C. elegans not. The earlier coordinate "conflict" (mir-30a UGUG at P24-27 / stem
  position 35 / ~22 nt) is three definitions of the same window edge (P24 start, Fang & Bartel position 35 = P22, "about 22").
- **Basal junction detection** (F62): the only published algorithm is the HairpIndex MATLAB pipeline of Roden 2017 (Supplemental
  Material); `AnalyzeHairpIndex` is a literal port (stem walked down from the apical pair until an extended unpaired region /
  stable side branch / stem junction; unstable pairs opened first; apical UGUG/UGU start at the apical pair, basal UG, CNNC 3..12 nt
  after the stem base). Versus the authors' Table S1 (1799 hairpins, ViennaRNA 2.8 folds): hairpin count 1799/1799, apical loop
  1776/1784, motif calls 1784/1784 each; with the library's own fold 98.8 % / 94.1 % / 94.7-99.6 %. It is a hairpin annotator, not a
  Drosha locator (stem base + 11-bp ruler hits the miRBase 5p start exactly in 5.4 %), so the default cleavage junction is still
  a caller input.

Cross-check: miRBase hsa-miR-21-5p reproduced exactly (`UAGCUUAUCAGACUGAUGUUGA`).

**Bulk oracle (F54, 2026-12-22; no defect):** 371 human miRBase 23.1 hairpins with one -5p and one -3p (public-domain licence; 93 with hg38 +-30 nt flanks), canonical MFE fold, 5' counting; predicted minus annotated, exact / within 1 / within 2 nt (documented in `docs/Evidence/MIRNA-CLEAVAGE-001-Evidence.md`).

| Mode | Product end | exact / +-1 / +-2 | median |
|---|---|---|---|
| Hairpin-only (269/371 predicted; junction = 5'-most paired base) | 5p start | 15 / 55 / 96 | +1 |
| | 5p end | 18 / 48 / 95 | +1 |
| | 3p start | 21 / 62 / 99 | -1 |
| | 3p end | 23 / 68 / 105 | -1 |
| Flanked (62/93 predicted; junction 11 bp below the annotated 5p start) | 5p end | 24 / 46 / 54 | 0 |
| | 3p start | 22 / 49 / 56 | 0 |
| | 3p end | 25 / 46 / 55 | 0 |

With the junction placed correctly there is no systematic offset (median 0); the hairpin-only +-1 shift is the gap between "5'-most paired base" and the true basal junction plus read-defined annotation, so the implementation was not tuned. miRBase 5p length: 162/371 = 22 nt, 298 = 21-23.

## 4. Classifiers

`ClassifyPreMiRna` (in-repo ridge-logistic), Triplet-SVM (Xue 2005), MiPred (Jiang 2007) and randfold
(Bonnet 2004) are described, with their verification numbers, in [[pre-mirna-classifiers]]. The ridge
fit (Newton/IRLS, evidence section added 2026-12-21) uses the shared `StatisticsHelper.FitLogisticRegressionIrls` ridge option (F53).

## Scope and limitations

A [[scientific-rigor|research-grade]] hairpin-detection reference. The apical UGU/GUG motif and
basal-junction detection, blocked until 2026-12-25, are implemented from the owner-supplied supplements (F62, see section 3;
`THIRD_PARTY_DATA.md` entry 6). The microPred classifier (Batuwita & Palade 2009, authors' own model, provenance in `docs/THIRD_PARTY_DATA.md`) is available opt-in (see [[pre-mirna-classifiers]]). **Out of scope:** miRDeep2 read stacking (needs
sequencing reads) and pseudoknotted precursors. Mutually consistent sources: Bartel 2004/2009, Ambros
2003, Zhang 2006, Han 2006, Zeng 2005, Park 2011, Auyeung 2013, Friedlaender 2008.
