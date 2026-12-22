---
type: source
title: "Evidence: MIRNA-PRECURSOR-001 (pre-miRNA precursor hairpin detection)"
tags: [validation, mirna]
doc_path: docs/Evidence/MIRNA-PRECURSOR-001-Evidence.md
sources:
  - docs/Evidence/MIRNA-PRECURSOR-001-Evidence.md
source_commit: bd9a19fa914c05642b48bda590abe7d209ee2860
ingested: 2026-07-09
created: 2026-07-09
updated: 2026-12-22
---

# Evidence: MIRNA-PRECURSOR-001

The validation-evidence artifact for test unit **MIRNA-PRECURSOR-001** — **Pre-miRNA Hairpin
Detection** (`MiRnaAnalyzer.FindPreMiRnaHairpins` and its opt-in MFE-fold / cleavage-ruler / trained-
classifier extensions). This is the **second ingested unit of the MiRNA family** and one instance of
the templated per-algorithm [[algorithm-validation-evidence|evidence artifact]] pattern; the
synthesizing concept is [[pre-mirna-hairpin-detection]]. [[test-unit-registry]] tracks the unit.

The unit builds on the shared [[rna-base-pairing]] primitive (the stem is scored as consecutive
{A-U, G-C} + G-U wobble pairs).

> Review update (B13 F8-F10, F40, F46, F48, F51): the default detector is the per-window MFE fold (554/554 windows equal ViennaRNA `RNA.fold`), the consecutive screen is opt-in (`useConsecutiveScreen`), hairpin energy is the canonical Turner 2004 stem-loop, and the scan runs on B12 `CalculateWindowMfe` (0.8 s for a 150-nt input). The trained classifier is now one of four, see [[pre-mirna-classifiers]]; the "uninterrupted-stem strictness" deviation below is mitigated by the new default. Synthesis in [[pre-mirna-hairpin-detection]]. The evidence file gained a dated F51/F53 section (2026-12-21): window-scan identity (515 inputs / 70 475 accepted windows, 0 differences) and timing, and the ridge fitter moved to `StatisticsHelper.FitLogisticRegressionIrls` (scikit-learn newton-cg oracle, 24 cases).

## What this file records

- **Online sources (rank 1 unless noted):** Bartel 2004 (*Cell* review — ~70 nt stem-loop, ~33 bp
  imperfect stem, 4-15 nt loop, Drosha cuts ~11 nt from base), Ambros 2003 (*RNA* uniform-annotation
  criteria — mature ~22 nt in one hairpin arm; MFE-path stem ≥16 complementary bases), Bartel 2009,
  Krol 2004 (stem 22-33 bp critical, G:U wobbles/bulges common, ≥18-22 bp effective stem),
  Wikipedia MicroRNA (rank 4 — biogenesis, 5p/3p arms, 2-nt overhang, strand selection), miRBase
  (rank 5 — 55-120 nt precursor range, hsa-mir-21 72 nt / hsa-let-7a-1 80 nt sequences).
  MFE-path & later sections add Bonnet 2004 (pre-miRNAs fold lower than shuffled), Zhang 2006
  (AMFE = 100·|MFE|/len, MFEI = AMFE/(G+C)%, pre-miRNA MFEI > 0.85), Meyers 2008 (single-arm duplex,
  minimal bulges), Han 2006 (Drosha ~11 bp from basal junction), Park 2011 (Dicer ~22 nt 5'-counting
  rule), Lee 2003 (RNase III 2-nt 3' overhang), Auyeung 2013 (CNNC 16-18 nt from Drosha cut),
  Altschul-Erickson 1985 (dinucleotide-preserving shuffle), and Turner 2004 (NNDB parameters).

- **Documented corner cases:** sequences < ~55 nt cannot form a valid precursor; no
  self-complementarity → no stem; loop < 3 nt or > ~25 nt; stem < 18 bp; DNA input needs T→U;
  G:U wobbles count as valid stem pairs; long sequences may yield overlapping candidates.

- **Datasets / oracles:**
  - **Dataset 1** — Watson-Crick hairpin (57 nt, 25+7+25); screen effective stem 23 bp under the old `n/2 − 5` cap (removed, F9: the stem is 27 bp, loop 3); MFE fold ΔG° −48.48, 27 stem bp, loop 3, MFEI 1.9392 → ACCEPT.
  - **Dataset 2** — same hairpin with 4 G:U wobble pairs (Krol 2004) — wobbles counted in the stem.
  - **Dataset 3** — hsa-mir-21 (72 nt): the opt-in consecutive screen **NOT detected** (only 16 consecutive end-pairs);
    the default MFE fold **ACCEPT** (ΔG° −35.13, 32 bp, MFEI 1.0037).
  - **Dataset 4** — hsa-let-7a-1 (80 nt): the screen **NOT detected** (5 consecutive pairs); the default MFE fold
    **ACCEPT** (ΔG° −34.31, MFEI 1.0091).
  - **Dataset 5** — short-stem hairpin (55 nt, stem 15 bp): screen **rejected** (15 < 18; the n < 55 early exit was removed, F10); the default MFE mode rejects it on the MFE structure.
  - **Structure-over-ΔG guard** — a 120-nt multibranch `5S-rRNA-like` fold (ΔG° −47.04, stronger than
    Dataset 1) is **REJECTED** because it is not a single dominant hairpin.
  - **Cleavage cross-check** — hsa-miR-21-5p: basal junction + 11 bp Drosha cut + 22-nt Dicer span
    reproduces `UAGCUUAUCAGACUGAUGUUGA` (22 nt) exactly against miRBase.
  - **Classifier spot-check** — hsa-mir-21 P(natural) ≈ 0.99999, hsa-let-7a-1 ≈ 0.99989, a
    di-shuffled hsa-mir-21 ≈ 0.00052 (2026-06 values; after B13 F24: 0.9999 / 0.9998 / 0.0012, held-out accuracy 0.90, AUC 0.984375).

- **Test-coverage recommendations:** MUST — valid hairpin detection, short-sequence/null-empty
  returns empty, stem ≥18 bp, loop 3-25 nt, T→U conversion, mature/star arm extraction, dot-bracket
  correctness, free-energy relative ordering, real miRBase NOT-detected by the opt-in screen (detected by the default MFE fold since F40).
  SHOULD — multiple hairpins, G:U wobble accepted, `maxHairpinLength` respected. COULD — O(n²)
  performance.

## Deviations and assumptions

Two recorded items (B13 update: since F40 the **default** is the MFE fold, so item 2 applies to the opt-in consecutive screen only; item 1 applies to the screen, while the default reads mature from the outermost pair and the star by the `find_star` 2-nt-overhang rule):

1. **ASM-03 / Deviation 1** — mature strand is extracted from the fixed 5' arm and star from the
   mirrored 3' arm; precursors whose dominant mature product comes from the opposite arm are
   represented asymmetrically.
2. **ASM-01 / Deviation 2** — the opt-in screen (`useConsecutiveScreen: true`) requires **uninterrupted end-to-end stem pairing**, which
   is stricter than natural pre-miRNA folding, so real miRBase precursors with internal bulges/
   mismatches are rejected by it (documented via hsa-mir-21 / hsa-let-7a-1, tests M18/M19). The
   **default** (`FindPreMiRnaHairpins` -> `FindPreMiRnaHairpinsByMfe`, F40) removes this by folding with the
   RNA-STRUCT-001 Zuker–Stiegler engine and reading the hairpin from the real MFE structure.

**No source contradictions.** The MFE-fold default, the opt-in consecutive screen and the cleavage/classifier
paths are consistent with all cited literature; the trained classifier uses only public-domain
miRBase positives and di-shuffled negatives (no GPL miRDeep2 code/weights). The only residual gap is
the read-stacking (small-RNA-seq) miRDeep2 signal, which is data-blocked (needs the caller's reads).
