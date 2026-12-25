# Pre-miRNA Hairpin Detection

| Field | Value |
|-------|-------|
| Algorithm Group | MiRNA |
| Test Unit ID | MIRNA-PRECURSOR-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Production (default MFE fold, F40) + opt-in consecutive-pairing screen + opt-in trained classifier |
| Last Reviewed | 2026-11-25 (B13 review: F8–F10, F40) |

## 1. Overview

Pre-miRNA detection scans RNA sequence windows for stem-loop candidates that satisfy precursor-miRNA length, stem, loop and stability criteria [1][2][4][7]. The repository implements this in `MiRnaAnalyzer.FindPreMiRnaHairpins`. **Default (since B13 F40): the MFE-fold detector** (`FindPreMiRnaHairpinsByMfe` + `ToPreMiRna`): every window of the caller's length bounds is read from the canonical Zuker-Stiegler / Turner 2004 minimum-free-energy fold (`RnaSecondaryStructure`; all 554 accepted windows of five real miRBase pri-miRNAs have the identical dot-bracket as ViennaRNA 2.8 `RNA.fold`) and accepted when the actual MFE structure is a single hairpin with **>= 16 base pairs** (Ambros 2003 [2]), a terminal loop of **3-25 nt** (Bartel 2004 [1]) and **MFEI >= 0.85** (Zhang 2006 [7]); bulges and internal loops are tolerated, so natural precursors such as hsa-mir-21 and hsa-let-7a-1 are detected. `MatureSequence` is the 5p product from the outermost pair of the MFE stem and `StarSequence` the opposite-arm product by the miRDeep2 `find_star` 2-nt 3' overhang rule [17]; `FreeEnergy` / `Structure` are the MFE of the window. The consecutive-pairing screen that was the default before F40 (uninterrupted complementary pairing from both ends inward, blunt star, stem >= 18 bp) is kept as the opt-in `useConsecutiveScreen: true`; it is intentionally stricter than real pre-miRNA structure (no bulges, internal loops or arm switching) and misses natural miRBase precursors [1][4][5]. Sections 2.2 and 3-4 describe the screen unless they say "MFE mode" or "default"; section 2.2.1 is the default.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Pre-miRNAs are stem-loop RNA intermediates in miRNA biogenesis, typically on the order of roughly 60-120 nt, from which Dicer processes a mature miRNA duplex of about 22 nt [1][2]. A valid precursor must fold into a hairpin with a stem and terminal loop, and the mature miRNA resides on one arm of that structure [1][2]. Thermodynamic stability of RNA hairpins is commonly modeled with nearest-neighbor parameters, including base-stacking energies, loop penalties, and terminal mismatch terms [3].

### 2.2 Core Model

**Default (MFE mode)** — see section 2.2.1: a window is accepted when its MFE structure is one hairpin with >= 16 pairs, terminal loop 3-25 nt and MFEI >= 0.85. **Opt-in screen model (`useConsecutiveScreen: true`)** — for a candidate RNA subsequence $S$ of length $n$, the screen accepts a precursor candidate only when it can be decomposed into:

$$
S = \text{5' stem} + \text{loop} + \text{3' stem}
$$

with uninterrupted pairing between mirrored positions from the two ends inward (extended as far as the bases pair, but never closing a loop shorter than the 3-nt NNDB minimum) under the pairing set:

$$
\{A\!-\!U,\; U\!-\!A,\; G\!-\!C,\; C\!-\!G,\; G\!-\!U,\; U\!-\!G\}
$$

The acceptance criteria of the opt-in screen (`useConsecutiveScreen: true`) are **operational screen parameters, not a published criterion** (Krol et al. 2004 states no 18-bp threshold; the 18 bp is a conservative subset of the Ambros 2003 ≥ 16 bp criterion that the default MFE mode applies; the 3-nt lower loop bound is the NNDB minimum, the 25-nt upper bound is the MFE-mode loop limit):

- stem length $\ge 18$ bp,
- loop length $= n - 2 \times \text{stem length}$ with $3 \le \text{loop length} \le 25$,
- candidate length constrained by the caller, defaulting to 55-120 nt.

The free energy is that of the reported structure under the full Turner 2004 model [3], computed by the
canonical stem-loop evaluator (`RnaSecondaryStructure.FindStemLoops` with the loop fixed →
`CalculateStemEnergy` + `CalculateHairpinLoopEnergy`):

$$
\Delta G = \sum \Delta G_{\text{stack}} + 0.45 \times n_{\text{AU/GU helix ends}} + \Delta G_{\text{hairpin}}
$$

where $\Delta G_{\text{hairpin}}$ is the NNDB hairpin-loop term: the experimental total for special
tri/tetra/hexaloops, otherwise initiation(n) + terminal mismatch + UU/GA and GG first-mismatch bonuses +
special GU closure + all-C penalty (triloops: initiation + all-C penalty only). The AU/GU end penalty is
applied to both helix ends, including the pair closing the loop (NNDB 2004 hairpin example 5.3). For a
perfect hairpin this structure is the MFE structure and the energy equals
`RnaSecondaryStructure.CalculateMinimumFreeEnergy`.

#### 2.2.1 MFE-structure-based detection (the default since F40)

`FindPreMiRnaHairpins` (default, `useConsecutiveScreen = false`) is `FindPreMiRnaHairpinsByMfe` with each accepted
window mapped onto the `PreMiRna` record (below); `AssessHairpinByMfe` / `FindPreMiRnaHairpinsByMfe` replace the consecutive-pairing scan with the
**real** minimum-free-energy secondary structure produced by the validated Zuker–Stiegler folder
(`RnaSecondaryStructure.CalculateMfeStructure`, RNA-STRUCT-001, Turner 2004 NN model) [3][6]. The
candidate is folded once; its hairpin features are read from the ACTUAL MFE dot-bracket:

- the structure must be a **single dominant hairpin** — exactly one terminal (apical) loop, a nested
  stem that may contain small internal loops/bulges, and **no multibranch** (no `(` after a `)`) —
  consistent with the fold-back single-arm duplex of the annotation criteria [2][8];
- **stem base pairs $\ge 16$** (number of pairs in the MFE structure) — Ambros et al. (2003) [2];
- **terminal loop $\in [3, 25]$ nt** — Bartel (2004) [1];
- **MFEI $\ge 0.85$** — Zhang et al. (2006) [7], where

$$
\text{AMFE} = \frac{100 \cdot |\Delta G^\circ|}{n}, \qquad
\text{MFEI} = \frac{\text{AMFE}}{(G\!+\!C)\%}.
$$

Because genuine pre-miRNAs fold to a markedly more stable structure than random sequences [6], this
path detects natural miRBase precursors (e.g. hsa-mir-21, hsa-let-7a-1) that the opt-in consecutive-pairing
screen (`useConsecutiveScreen: true`) rejects. $\Delta G^\circ$ is taken from the engine's `CalculateMinimumFreeEnergy`
verbatim; MFEI uses $|\Delta G^\circ|$ so the published "MFEI > 0.85" threshold applies to the
folder's negative $\Delta G^\circ$.

**Mapping onto `PreMiRna` (default mode).** `Structure` / `FreeEnergy` are the canonical MFE dot-bracket and
$\Delta G^\circ$ of the window. A window carries no basal-junction knowledge, so the Drosha ruler of
`PredictDroshaDicerCleavage` cannot be applied; the window is read as the Drosha product (the pre-miRNA):
the **mature** (5p) product starts at the 5′ base of the outermost pair of the MFE stem and is
`matureLength` (22) nt long (Dicer 5′ counting, Park et al. 2011), capped at the 5′ arm; the **star** is the
opposite-arm product of the Dicer 2-nt-3′-overhang rule — the same miRDeep2 `find_star` code as
`PredictDroshaDicerCleavage` (Friedländer et al. 2008): start = partner(mature end − 2 − off) − off, end =
partner(mature start) + 2, clipped to the window. These are arm-dominant stem ends, not an annotated
guide/passenger call; for processing-accurate coordinates of a known pri-miRNA use `PredictDroshaDicerCleavage`
with the junction. Oracle (ViennaRNA 2.8 `RNA.fold`, 5 miRBase pri-miRNA hairpins, all 554 accepted windows):
identical dot-bracket in every window, |ΔG° − Vienna| ≤ 0.53 kcal/mol (best windows: mir-21 −35.17/−34.70,
let-7a-1 −34.31/−34.20, mir-16-1 −37.05/−37.00, mir-155 −29.76/−29.50, mir-30a −37.37/−37.20).
**Cost:** the energies of all windows are read out of one banded Zuker fill (`RnaSecondaryStructure.CalculateWindowMfe`,
O(n · W³)); windows are screened on MFEI and only the passing ones are traced back (in parallel, deterministic order:
start ascending, length ascending). The result is identical to folding every window independently (515 inputs, 70 475
accepted windows compared, 0 differences; 554 accepted windows of the five real pri-miRNAs locked vs `RNA.fold`).
Measured (4 cores): 150-nt input, 3 000 windows of 55–120 nt, ≈ 0.8 s vs ≈ 5.7 s (one fold per window, PLINQ) and ≈ 12 s
(serial). `useConsecutiveScreen: true` remains the documented operational screen (consecutive pairing, no bulges).

#### 2.2.2 Opt-in Drosha/Dicer cleavage-site prediction (default unchanged)

`PredictDroshaDicerCleavage(sequence, basalJunction[, dotBracket, dicerRule])` predicts the excision
coordinates of a pri-miRNA hairpin by applying the PUBLISHED measuring rules to its folded stem (the
caller's structure, e.g. RNAfold output, or the canonical MFE fold) — it does **not** use a trained
classifier:

- **Drosha (basal-junction ruler):** Drosha cleaves $\sim 11$ bp ($\approx$ one helical turn) from the
  basal ssRNA–dsRNA junction [9] ("an 11 bp basal stem was preferred" for all four pri-miRNAs selected in [12]). The count is in **base pairs** of the unbranched
  stem starting at the junction pair (bulged nucleotides are skipped): the 5' end of the pre-miRNA is the
  5' base of the 12th pair, its 3' end is that base's partner $+2$ (2-nt 3' overhang [9][11]).
- **Dicer:** 5' counting (default) — the 5p product is $22$ nt from the Drosha 5' end [10]; 3' counting —
  the 3p product is $22$ nt from the Drosha 3' end [10]. The opposite product end follows the 2-nt
  3'-overhang pairing rule of miRDeep2 `find_star` [17] (start = partner(end − 2), compensated for bulged
  anchors; end = partner(start) + 2) — the same rule Auyeung et al. used to infer Microprocessor sites
  from RNAfold structures [12].
- **Motifs (confidence flags, not required) [12]:** positions are numbered from the Drosha sites
  (negative = upstream of the 5p cut, positive = downstream of the 3p cut). `HasBasalUgMotif` = U at −14
  and G at −13; `HasCnncMotif` = a C-N-N-C starting at +16..+18; `HasApicalUguGugMotif` / `ApicalUguGugStarts` = a
  UGU or GUG trinucleotide STARTING at P22, P23 or P24 (P1 = the first nucleotide after the 5p cut; Fig. S7F "Human
  UGU/GUG window", read from the owner-supplied supplement in F62; `FindApicalUguGugMotifs`). The window is purely
  positional; the mir-30a UGUG (P24–P27) starts at P24 and is inside; Fang & Bartel's designed apical UGU (stem position
  35 = P22) is the left edge. The structure-anchored definition of Roden et al. 2017 (UGU/UGUG starting at the 5' base
  of the apical pair, stem base, basal UG and CNNC 3..12 nt after the stem base of a folded RNA) is implemented
  separately as `AnalyzeHairpIndex` (literal port of the authors' MATLAB code; Evidence file, F62).
- Gu et al. 2012 "loop counting" is a precision condition (Dicer cuts accurately when the cut is 2 nt from
  a loop/bulge), not a rule that places a cut; it is not a counting option.

Cross-check (miRBase hairpins + hg38 flanks from UCSC, RNAfold 2.8 structure, junction = the pair 11 bp
below the annotated 5p start; offsets predicted − annotated, 5p start/end | 3p start/end, 5' counting):
hsa-mir-21 0/−2 | +1/−1; hsa-let-7a-1 +1/0 | −1/0; hsa-mir-16-1 0/0 | 0/+1; hsa-mir-30a 0/0 | +2/0;
hsa-mir-155 0/−2 | +2/0. miRBase ends are read-defined (several 5p entries are 23–24-nt isoforms). The
11-bp ruler itself: the lower stem of the folded pri-miRNA (from the annotated 5p start down to the first
long single-stranded segment) is 8–13 bp, i.e. ~11 bp as published. The basal UG and CNNC flags are set
for mir-16-1 and mir-30a, the two of these five that Auyeung et al. name as CNNC examples.

**Bulk miRBase agreement (B13 F54; miRBase 23.1, public domain; 371 human hairpins with -5p and -3p, 55-120 nt;
`MiRnaAnalyzer_MiRBaseCleavage_Tests`, Evidence `MIRNA-CLEAVAGE-001-Evidence.md`).** Predicted − miRBase, canonical
MFE fold, 5' counting; exact / within ±1 / within ±2 nt.
*Hairpin only* (junction = 5'-most paired base; 269 of 371 predicted, 98 have a Drosha 3' end beyond the hairpin,
4 a stem < 12 pairs): 5p start 15/55/96 (n = 269, median +1), 5p end 18/48/95 (+1), 3p start 21/62/99 (−1), 3p end 23/68/105 (−1).
*Flanked* (93 hairpins with hg38 ±30 nt; junction 11 bp below the annotated 5p start's pair, so the 5p start is given;
62 predicted): 5p end 24/46/54 (median 0), 3p start 22/49/56 (0), 3p end 25/46/55 (0). Only 44 % of the miRBase 5p
products are 22 nt (298/371 are 21-23, range 16-26), which bounds the exact 5p end of a fixed 22-nt ruler. The numbers
are measurements of the published rules against read-defined annotations, not a quality target; no systematic bias.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | (Screen mode only, `useConsecutiveScreen: true`.) Candidate stems are approximated by uninterrupted end-to-end pairing with no internal bulges or mismatches. The default mode does not make this assumption (MFE fold, F40). | Natural pre-miRNAs with internal loops or asymmetric bulges (e.g. hsa-mir-21, hsa-let-7a-1) are missed by the screen. |
| ASM-02 | (Screen mode.) The reported energy is the full Turner 2004 energy of the reported (consecutive-stem) structure, not the MFE of the window; the default mode reports the MFE. | For windows whose MFE fold differs (bulges, internal loops), the energy is that of the consecutive stem; use the opt-in MFE path for the optimal fold. |
| ASM-03 | The mature product is extracted from the 5' arm (default mode: from the outermost pair, 22 nt, star by the 2-nt-overhang find_star rule; screen mode: first/last `matureLength` nt of the window, blunt). | Valid precursors whose dominant mature product comes from the opposite arm are represented asymmetrically. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every reported precursor has a balanced dot-bracket structure string of the same length as `Sequence` (both modes). | Screen: canonical rendering of the stem-loop (first `stemLength` positions `(`, loop `.`, last `stemLength` `)`). MFE mode (default): the canonical MFE dot-bracket of the window, one hairpin, internal loops/bulges allowed. |
| INV-02 | (Screen mode) Every reported precursor has stem length `>= 18`. **MFE mode (default): `>= 16` base pairs in the MFE structure** (= TestSpec INV-12). | Screen: shorter uninterrupted stems are rejected before record creation. MFE: Ambros et al. (2003) [2]. |
| INV-03 | Every reported precursor has loop length between `3` and `25` nt (both modes; MFE mode: terminal (apical) loop). | Screen: `AnalyzeHairpin` rejects loops outside that range. MFE: Bartel (2004) [1]; also `Mfei >= minMfei` (0.85, Zhang 2006 [7]). |
| INV-04 | `Start` and `End` are zero-based inclusive coordinates in the scanned input sequence. | `FindPreMiRnaHairpins` constructs `End = Start + length - 1`. |
| INV-05 | (Screen mode) `MatureSequence.Length = StarSequence.Length = min(matureLength, stemLength)`. **MFE mode (default): `0 < MatureSequence.Length <= matureLength` (capped at the 5' arm); the star is the `find_star` 2-nt-overhang product on the opposite arm and need not equal the mature length.** | Screen: both arms use the same bounded length. MFE: Dicer 5' counting + miRDeep2 `find_star` [10][17]. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `sequence` | `string` | required | RNA or DNA sequence to scan for precursor candidates. | `null`, empty, or shorter-than-`minHairpinLength` input yields no results; `T` is normalized to `U`. |
| `minHairpinLength` | `int` | `55` | Minimum candidate window length considered during scanning (the only length floor). | Must be ≥ 1 (else `ArgumentOutOfRangeException`, thrown eagerly); values larger than the input length produce no results. |
| `maxHairpinLength` | `int` | `120` | Maximum candidate window length considered during scanning. | Values below `minHairpinLength` make the scan empty. |
| `matureLength` | `int` | `22` | Length of the mature (5p) product (screen mode: also of the star); capped at the 5' arm. | Must be ≥ 1 (else `ArgumentOutOfRangeException`, thrown eagerly). |
| `useConsecutiveScreen` | `bool` | `false` | `false` = MFE-fold detection (default, F40); `true` = opt-in consecutive-pairing screen. | |
| `minMfei` | `double` | `0.85` | MFEI threshold of the default mode (Zhang 2006); ignored by the screen. | |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Start` | `int` | Zero-based inclusive start coordinate of the candidate in the original input sequence. |
| `End` | `int` | Zero-based inclusive end coordinate of the candidate in the original input sequence. |
| `Sequence` | `string` | Uppercase RNA subsequence that satisfied the precursor tests. |
| `MatureSequence` | `string` | Mature (5p) strand from the 5' arm: default mode = `matureLength` nt from the outermost pair of the MFE stem; screen mode = first `matureLength` nt of the window. |
| `StarSequence` | `string` | Star strand on the 3' arm: default mode = miRDeep2 `find_star` product (2-nt 3' overhang); screen mode = the mirrored blunt partner. |
| `Structure` | `string` | Dot-bracket: default mode = the canonical MFE structure of the window (internal loops / bulges possible); screen mode = contiguous stem parentheses and loop dots. |
| `FreeEnergy` | `double` | Turner 2004 ΔG° (kcal/mol) of `Structure`: default mode = the MFE of the window (`CalculateMinimumFreeEnergy`); screen mode = the canonical stem-loop evaluator. |

### 3.3 Preconditions and Validation

`FindPreMiRnaHairpins` is non-throwing for `null`, empty, or too-short input: those cases simply yield no candidates. `minHairpinLength < 1` or `matureLength < 1` throws `ArgumentOutOfRangeException` at call time (eager validation). Input is normalized to uppercase RNA by replacing `T` with `U`. Default mode: a window is rejected unless its MFE structure is a single hairpin with >= 16 pairs, a 3-25-nt terminal loop and MFEI >= `minMfei`. Screen mode (`useConsecutiveScreen: true`): windows are rejected if uninterrupted complementary pairing from the ends inward yields a stem shorter than 18 bp, or if the resulting loop exceeds 25 nt (the stem never closes a loop below 3 nt). The window length is bounded only by the caller's `minHairpinLength`/`maxHairpinLength` (the former hard-coded 55-nt floor was removed). Coordinates are zero-based and inclusive. `FindPreMiRnaHairpinsByMfe` validates `minHairpinLength ≥ 1` the same way.

## 4. Algorithm

### 4.1 High-Level Steps

**Default (MFE mode):** normalise the input; read the MFE (and, for windows passing MFEI, the MFE structure) of every window of length `minHairpinLength`..`maxHairpinLength` from one banded Zuker fill (`CalculateWindowMfe`); accept a window when the MFE structure is a single hairpin with >= 16 pairs, loop 3-25 nt and MFEI >= 0.85; map mature (5p from the outermost pair, `matureLength` nt) and star (`find_star`) and emit a `PreMiRna` (section 2.2.1).

**Opt-in screen (`useConsecutiveScreen: true`):**

1. Normalize the input to uppercase RNA.
2. Slide a start position across the sequence and enumerate every candidate window whose length is between `minHairpinLength` and `maxHairpinLength`.
3. For each candidate window, count uninterrupted complementary base pairs from the two ends inward (Watson-Crick and G:U wobble, `RnaSecondaryStructure.CanPair`), stopping at the first non-pair or when one more pair would leave a loop shorter than 3 nt.
4. Reject the candidate unless the resulting uninterrupted stem is at least 18 bp and the remaining loop is at most 25 nt.
5. Extract the mature strand from the 5' arm and the star strand from the mirrored 3' arm.
6. Obtain the dot-bracket and the Turner 2004 energy from the canonical stem-loop (`RnaSecondaryStructure.FindStemLoops` with the loop fixed).
7. Emit a `PreMiRna` record with genomic coordinates relative to the scanned input sequence.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

Hairpin stability is delegated to the canonical Turner 2004 evaluator in `RnaSecondaryStructure`
(RNA-STRUCT-001): stacking (incl. the GGUC/CUGG special stack), 0.45 kcal/mol AU/GU penalty per helix end,
and the full hairpin-loop term (special loops, terminal mismatch, first-mismatch bonuses, special GU
closure, all-C penalty). Reference cross-check (B13 F8): ViennaRNA 2.8 `eval_structure` agrees to
≤ 0.24 kcal/mol on the test fixtures — the residual is ViennaRNA's 0.1-kcal-rounded parameter set
(stacks, TerminalAU = 0.50) — and the hairpin-loop terms are identical (e.g. UUCG tetraloop closed by
C-G: 3.70 in both).

The pairing test accepts both Watson-Crick and G:U wobble pairs, but the uninterrupted stem count stops at the first non-pairing mirrored position.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Default MFE scan | `O(n·W³)` fill + traceback of passing windows | `O(W²)` | One banded Zuker fill (`CalculateWindowMfe`, W = max window); 150-nt input / 3 000 windows ≈ 0.8 s (section 2.2.1). |
| Screen scan (`useConsecutiveScreen: true`) | `O(nH^2)` | `O(H)` | `n` is input length and `H` is the maximum scanned hairpin length, because up to `O(nH)` windows are enumerated and each candidate can cost `O(H)` to analyze. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MiRnaAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.cs)

- `MiRnaAnalyzer.FindPreMiRnaHairpins(string, int, int, int, bool useConsecutiveScreen = false, double minMfei = 0.85)`: Public precursor scan over all candidate windows (default MFE fold via `FindPreMiRnaHairpinsByMfe` + `ToPreMiRna`; `useConsecutiveScreen: true` = consecutive-pairing screen).
- `MiRnaAnalyzer.AnalyzeHairpin(string, int)`: Private validator of the screen mode that checks stem continuity, loop size, arm extraction, and structure generation.
- `MiRnaAnalyzer.FindPreMiRnaHairpinsByMfe(string, int, int, double, int)`: Opt-in precursor scan that folds each candidate window with the RNA-STRUCT-001 MFE engine.
- `MiRnaAnalyzer.AssessHairpinByMfe(string, double, int)`: Opt-in single-candidate assessment from the real MFE structure (single hairpin + stem≥16 + loop 3–25 + MFEI≥0.85).
- `MiRnaAnalyzer.CalculateMfeIndex(double, int, double)`: MFEI = AMFE/(G+C)%, AMFE = 100·|ΔG°|/length (Zhang 2006). Inputs are validated: `length` > 0, finite ΔG°, GC% in (0, 100] (the index is undefined for GC% = 0), otherwise `ArgumentOutOfRangeException`; the folder-derived features (`AssessHairpinByMfe`, `ExtractPreMiRnaFeatures`) report 0 for a sequence without G/C via a private path. MCP tools (Annotation server): `assess_hairpin_by_mfe`, `find_pre_mirna_hairpins_by_mfe`, `calculate_mfe_index`, `dinucleotide_shuffle`, `score_pre_mirna_features`, `compute_triplet_features`, `triplet_svm_decision_value`.
- `MiRnaAnalyzer.PredictDroshaDicerCleavage(string, int[, string?, DicerCountingRule])`: Opt-in cleavage-site prediction on the folded stem — Drosha cut (11 bp from the basal junction), Dicer cut (22 nt, 5' or 3' counting), 5p + 3p products on opposite arms with 2-nt 3' overhangs, basal UG and CNNC flags (Han 2006 / Park 2011 / miRDeep2 find_star / Auyeung 2013).
- `MiRnaAnalyzer.ExtractPreMiRnaFeatures(string, int)`: Opt-in extraction of the published structure/sequence features (MFE, AMFE, MFEI, GC, %paired = 2·dP, dP = |bp|/L [16], stem bp, loop, length) from the real MFE structure (RNA-STRUCT-001).
- `MiRnaAnalyzer.ClassifyPreMiRna(string, double, int)`: Opt-in **trained** logistic-regression natural-vs-background classifier (an **in-repo model, not a published classifier**); returns the features, P(natural), and the boolean call.
- `MiRnaAnalyzer.ClassifyPreMiRnaTripletSvm(string, string?, int, int)`: Opt-in **published** classifier — Triplet-SVM (Xue et al. 2005, listed in ref. 13) with the authors' own trained libsvm RBF model (163 human pre-miRNAs vs 168 pseudo hairpins, 141 support vectors, γ = 16, ρ = 2.74269); ports the package's stem-loop retrieval (≥ 22 paired bases per arm) and 32 triplet-element coding, evaluated with the bundled support vectors (`MiRnaAnalyzer.TripletSvmModel.cs`, source URL + SHA-256 in its header). Reproduces the package's own 40-example run (37 positive/3 negative) and the Perl + libsvm output on Seqeron MFE folds; the only difference from the package is the folder (this library's MFE instead of RNAfold 1.x).
- `MiRnaAnalyzer.ClassifyPreMiRnaMiPred(string, Random?, int, int)`: Opt-in **published** classifier — MiPred (Jiang et al. 2007 [18]) with the authors' own 1000-tree randomForest (163 human pre-miRNAs vs 168 pseudo hairpins, 34 features, OOB error 3.32 %). Port of `microRNAcheck_parallel.pl`: fold (canonical MFE), hairpin pre-judgement (`AssessMiPredHairpin`: MFE ≤ −15, ≥ 18 pairs, no multiloop, 51–137 nt), 34 features (`ComputeMiPredFeatures`: 32 triplet-element frequencies over the LENGTH, MFE, p-value of 999 dinucleotide shuffles via `CalculateRandfoldPValue`), forest vote (`MiPredVotes`, P-probability > 0.5 ⇒ real). Model data `MiRnaAnalyzer.MiPredModel.cs` (≈ 0.5 MB, source URL + SHA-256 in the header). Differences from the package: this library's fold (RNAfold 1.x there) and its seeded shuffle (randfold's triplet-swap with Perl `rand` there) — the p-value feature is statistical.
- `MiRnaAnalyzer.CalculateMicroPredFiedlerValue(string)`, `CalculateMicroPredEnthalpy`/`CalculateMicroPredEntropy`/`CalculateMicroPredEntropyPerLength` and `ComputeMicroPredStructureFeatures`: the structure features **dF, dS, dS/L** of microPred (Batuwita & Palade 2009 [19]); the classifier built on them is the next bullet. dF = second smallest eigenvalue of the Laplacian of the RNA tree graph (loops = vertices, helices = edges; 1-nt bulges and 1×1 mismatches absorbed, lone pairs removed; `StatisticsHelper.SymmetricEigenvalues`), a clean-room rule fitted to the 1973 per-hairpin package outputs shipped with SMIRP/HuntMi (all 1973 reproduced; the package binary `RNAspectral.exe` was never executed or disassembled). dS = 1000·(ΔH − ΔG)/310.15 (package `melt.pl`) with ΔG and ΔH of the structure in the library's Turner 2004 model (ΔH read off the exact temperature derivative of the enthalpy-rescaled energies); the package used UNAfold 3.6 / Turner 1999, so dS agrees only statistically (Pearson 0.93, median relative difference 10 % on the 1973 shipped structures). No UNAfold code or table was used (RPI academic licence).
- `MiRnaAnalyzer.ClassifyPreMiRnaMicroPred(string, string?, Random?, int, int, bool)`, `ComputeMicroPredFeatures`, `CalculateMicroPredShuffleZScore`, `ScaleMicroPredFeatures`, `MicroPredDecisionValue`: Opt-in **published** classifier — **microPred** by Rukshan Batuwita and Vasile Palade (University of Oxford; Bioinformatics 25(8):989-995, 2009 [19]) with **the authors' own** trained libsvm C-SVC RBF model (γ = 0.0019531, 908 support vectors, ρ = −4796.81, 691 human pre-miRNAs vs 8494 pseudo hairpins and 754 other ncRNAs) and their `svm-scale -r` range file. Seqeron claims no authorship of the model or of the range data: the numbers are reproduced unchanged in `MiRnaAnalyzer.MicroPredModel.cs`; origin, retrieval date, checksums, authorship, licence status (none stated; offered for download by the authors) and the removal path are recorded in `docs/THIRD_PARTY_DATA.md`. What Seqeron added is the code: the 21 SVM features are computed from the definitions of the authors' package scripts (`filter_all`, `mfe14`, `mfe23`, `bpcount1/2`, `RNAfoldfilter`, `melt.pl`, and the miPred scripts of Loong & Mishra 2007 `genRNAStats.pl`, `genRNARandomStats.pl`) on the library's canonical helpers — in the SVM order %(C+G), MFEI1, MFEI2, dG, dQ, dF, zD, NEFE, Diff, dS, dS/L, Avg_BP_Stems, (A-U)/L, (G-C)/L, (G-U)/L, %(A-U)/stems, %(G-C)/stems, %(G-U)/stems, MFEI3, MFEI4, Diversity: dG = E/L; MFEI1 = dG/%GC; MFEI2, MFEI3 = (E/L)/stems, (E/L)/loops with stems, loops = edges, vertices of the tree graph of dF; MFEI4 = E/bp; dQ = Q/L with Q = −Σ p·log₂p over the base-pair probabilities; NEFE = ensemble free energy/L; Diff = (E − EFE)/L; Diversity = ½ mean base-pair distance = Σ p(1−p); zD = z-score of Σ p(1−p) against 1000 dinucleotide shuffles. Each value is rounded where the package prints it (the SVM was trained on such text values). **Differences from the package, all measured (F59):** the package used RNAfold 1.6.4 / UNAfold 3.6 (Turner **1999**), this library the Turner **2004** model — structures agree for 754/1983 hairpins only (the SMIRP/HuntMi sets), ΔG, dS and the ensemble features shift (median relative difference NEFE 3.6 %, dQ and Diversity ≈ 19-25 %), so the **decision values are close to, not identical with, the package's**; on the authors' own training sets (691 pre-miRNAs vs 8494 pseudo hairpins + 754 ncRNAs) the authors' feature table through the bundled model gives Se 93.2 % / Sp 97.7 %, this library's features Se 82.1 % / Sp 80.3 % (replacing only dQ, NEFE, Diff, Diversity by the authors' values restores Se 89.6 % / Sp 97.1 %: the loss is the Turner-1999-vs-2004 ensemble, request 3c); zD is statistical (seeded `Random`, uShuffle-exact shuffles, shuffles folded in parallel, population sd) — over 20 pre-miRNAs the library's zD correlates 0.86 with the authors' table (mean difference +0.09, seed-to-seed sd 0.035). **Package defects, documented:** `format1.java` writes 20 of the 21 selected features, so the *shipped* pipeline predicts with Diversity = 0 (default here: all 21 as in the paper; `zeroDiversityLikePackage` reproduces the shipped behaviour), and the SMIRP/HuntMi copies of the pipeline emit a degenerate zD (0.0316-0.086) instead of a z-score, unlike the authors' training table (zD mean −1.48 for the 691 pre-miRNAs, −0.04 for the pseudo hairpins) — the model expects genuine z-scores. No pre-judgement is applied (the package has none); `null` is returned when a feature is undefined (no base pair, no helix in the tree graph, no G/C).
- `MiRnaAnalyzer.ScorePreMiRnaFeatures(PreMiRnaFeatures)`: Opt-in evaluation of the bundled trained model on a feature vector.
- `MiRnaAnalyzer.DinucleotideShuffle(string, Random)`: Altschul-Erickson (1985) dinucleotide-preserving shuffle (uniform over all sequences with the same doublet counts and ends), last-exit arborescence drawn by Wilson's walk as in uShuffle (Jiang et al. 2008) [15]; draw-for-draw identical to `ushuffle.c` — the background-set generator (Bonnet 2004 / randfold `-d` convention).
- `MiRnaAnalyzer.CalculateRandfoldPValue(string, int, Random, int)`: Opt-in randfold test (Bonnet 2004 [6]; `randfold.c` counting): P = (1 + #{shuffle ΔG° ≤ ΔG°})/(N + 1) over N dinucleotide shuffles.

### 5.2 Current Behavior

By default (F40) every window is folded with the canonical MFE engine and accepted by the Ambros/Bartel/Zhang criteria (§2.2.1). In `useConsecutiveScreen: true` mode the implementation searches candidates exhaustively rather than folding. Stem detection is based on uninterrupted end-to-end pairing, so the counter stops at the first mirrored mismatch and does not resume across bulges or internal loops; it is not truncated otherwise (the former unsourced `min(n/2 − 5, 35)` cap, which forced every reported loop to ≥ 10 nt and rejected perfect stems > 35 bp, was removed in B13 F9). `MatureSequence` is always taken from the 5' arm beginning at the candidate start, and `StarSequence` is the mirrored 3' arm segment it base-pairs with (a blunt duplex label, not Dicer's 2-nt 3'-overhang product — see `PredictDroshaDicerCleavage` for processing coordinates). Structure and energy come from the canonical `RnaSecondaryStructure` stem-loop (B13 F8; previously an inline stacking + initiation + mismatch sum without special loops or first-mismatch bonuses).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- RNA hairpin validation using Watson-Crick and G:U wobble pairing [1][4].
- Precursor-style constraints on hairpin length, stem length, and loop size [1][2][4].
- Full Turner 2004 energy of the reported stem-loop via the canonical `RnaSecondaryStructure` evaluator [3].
- **Opt-in:** real MFE-structure-based hairpin assessment that folds the candidate with the
  validated Zuker–Stiegler engine (RNA-STRUCT-001) [3][6] and applies the Ambros (2003) ≥16-bp
  stem [2], Bartel (2004) 3–25-nt loop [1], and Zhang (2006) MFEI ≥ 0.85 [7] criteria to the actual
  MFE structure — tolerant of internal bulges/loops and detecting natural miRBase precursors.
- **Opt-in:** Drosha/Dicer cleavage-site prediction (`PredictDroshaDicerCleavage`) applying the published
  measuring rules to the folded stem — Drosha 11 bp (pairs) from the basal junction [9][12], Dicer ~22 nt
  5'- or 3'-counting [10], the RNase III 2-nt 3' overhang on the opposite arm [9][11][17], and the
  Auyeung (2013) basal UG and CNNC confidence motifs [12].
- **Opt-in:** a **trained** structure/sequence-feature natural-vs-background classifier
  (`ClassifyPreMiRna`). Logistic regression [13] over published features — MFE [6], AMFE/MFEI [7],
  GC%, and %paired (= 2·dP, base-pairing propensity [16]) — ridge-penalised maximum likelihood (λ = 1e-3)
  solved by Newton–Raphson/IRLS [13] (= scikit-learn `LogisticRegression(C = 1/(λ·45))`), with bundled
  coefficients that the internal `TrainPreMiRnaClassifier` re-derives from the repository (a unit test
  checks it). Positives: 13 public-domain miRBase precursors [5]; negatives: 4 Altschul-Erickson
  dinucleotide shuffles [14][15] per positive (Random(20060101)) — the standard pre-miRNA-classifier
  background convention [6][8]. Held-out (last 20 of 65): accuracy 0.90, AUC 0.984375. Default
  threshold 0.5 = minimum-error cutoff under the training prior (1 : 4).
  70/30 split. **No GPL miRDeep2 code or weights are used** (its published method was consulted only).

**Intentionally simplified (opt-in `useConsecutiveScreen: true` screen only; the default is the MFE fold, F40, with the star from the 2-nt-overhang rule of `find_star`):**

- The screen requires uninterrupted end-pairing from the candidate ends inward; **consequence:** precursors with internal bulges, asymmetric loops, or local mismatches are missed (the default MFE mode tolerates them).
- The screen extracts mature and star symmetrically from fixed arm positions (blunt labels); **consequence:** arm switching, offset mature products and isomiR heterogeneity are not represented in screen mode.
- The screen is exhaustive over fixed windows without secondary-structure optimisation, and its 18-bp / 3–25-nt thresholds are operational screen parameters, not a published criterion; **consequence:** overlapping windows can give related candidates.

**Not implemented:**

- The **read-stacking** (small-RNA-seq pileup) signal of miRDeep2 — the probabilistic score component
  that requires an alignment of the caller's sequencing reads to the candidate locus (read-end
  consistency with Drosha/Dicer processing). This needs the caller's reads and cannot be derived from
  sequence/structure alone; **users should rely on:** miRDeep2 with their own small-RNA-seq reads for
  that read-supported signal. (The structure/sequence-feature classifier is now bundled via
  `ClassifyPreMiRna`; bulge-tolerant folding via the opt-in MFE-fold path; cleavage coordinates via
  `PredictDroshaDicerCleavage`.) Pseudoknotted precursors remain out of scope (energy-model floor,
  RNA-STRUCT-001).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Mature-strand extraction is fixed to the 5' arm. | Assumption | Precursors whose dominant mature product derives from the opposite arm are represented asymmetrically. | accepted | See ASM-03. |
| 2 | Uninterrupted stem pairing (screen mode only) is stricter than natural pre-miRNA structure. | Deviation | Real miRBase precursors with bulges are rejected by the screen; the default MFE mode detects them. | resolved by default (F40) | See ASM-01. |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| `null` input | Returns no candidates. | The public method exits early for null or empty input. |
| DNA input | `T` is normalized to `U` before scanning. | The method treats DNA input as RNA-like sequence content. |
| Input shorter than `minHairpinLength` | Returns no candidates. | No candidate window can be formed. |
| Candidate with < 16 MFE base pairs (default) / uninterrupted stem `< 18` (screen) | Rejected. | Ambros (2003) criterion in the default mode; operational screen parameter otherwise. |
| Candidate with terminal loop `< 3` or `> 25` | Rejected. | Bartel (2004) bounds (both modes). |
| MFEI below `minMfei` (default mode) / MFE structure with a multibranch loop | Rejected. | Zhang (2006); single-hairpin requirement. |
| Perfect synthetic hairpin with uninterrupted complementarity | Accepted in both modes if the other constraints are satisfied. | Strongest-case topology. |
| Natural precursor with internal loops / bulges (hsa-mir-21, hsa-let-7a-1) | Accepted by default, rejected by the screen. | The MFE fold tolerates them. |

### 6.2 Limitations

The opt-in screen mode of `FindPreMiRnaHairpins` (`useConsecutiveScreen: true`; the default before F40) is deliberately stricter than natural pre-miRNA folding: it
does not tolerate internal bulges, asymmetric loops, pseudoknots, or arm ambiguity, and therefore
can miss bona fide miRBase precursors that do not exhibit uninterrupted end-to-end pairing. The
**default** MFE mode (`FindPreMiRnaHairpinsByMfe` / `AssessHairpinByMfe`) removes that bulge-intolerance by
folding each candidate with the validated Zuker–Stiegler MFE engine and reading the hairpin from the
real MFE structure (detecting e.g. hsa-mir-21 and hsa-let-7a-1). The opt-in
`PredictDroshaDicerCleavage` adds Drosha/Dicer cleavage-site (mature/star excision-coordinate)
prediction from the published measuring rules (Han 2006 / Park 2011). The opt-in `ClassifyPreMiRna`
adds a **trained** structure/sequence-feature natural-vs-background classifier (logistic regression
over MFE/AMFE/MFEI/GC/%paired, trained from public-domain miRBase positives vs di-shuffled negatives;
held-out accuracy 0.90, AUC 0.984375; F24). **Residual scope:** only the **read-stacking** (small-RNA-seq pileup) signal of
miRDeep2 — which requires the caller's sequencing reads — remains out of scope; no GPL miRDeep2 code
is used.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
using Seqeron.Genomics.Annotation;

string sequence =
	"GCAUAGCUAGCUAGCUAGCUAGCUA" +
	"GAAAUUU" +
	"UAGCUAGCUAGCUAGCUAGCUAUGC";

var candidates = MiRnaAnalyzer.FindPreMiRnaHairpins(sequence).ToList();

// candidates[0].Structure = the MFE dot-bracket of the window (default MFE mode; useConsecutiveScreen: true gives the contiguous-stem rendering)
// candidates[0].MatureSequence.Length <= 22

// Opt-in: assess a candidate from its REAL MFE structure (RNA-STRUCT-001 folder).
var mfe = MiRnaAnalyzer.AssessHairpinByMfe(sequence);
// mfe.FreeEnergy == RnaSecondaryStructure.CalculateMinimumFreeEnergy(sequence) == -48.48
// mfe.StemBasePairs == 27, mfe.TerminalLoopSize == 3, mfe.Mfei ≈ 1.9392 (≥ 0.85)

// hsa-mir-21 (MI0000077): the opt-in consecutive screen returns no candidates, but the MFE fold (the default) detects it:
var detected = MiRnaAnalyzer.AssessHairpinByMfe(
    "UGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACA");
// detected.FreeEnergy == -35.13, detected.StemBasePairs == 32, detected.Mfei ≈ 1.0037

// Opt-in: predict Drosha/Dicer cleavage coordinates from the published measuring rules.
// pri-miR-21 = miRBase MI0000077 with 30 nt of hg38 flank each side; RNAfold 2.8 structure; junction 23.
var cut = MiRnaAnalyzer.PredictDroshaDicerCleavage(
    "CAUCGUGACAUCUCCAUGGCUGUACCACCUUGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACAUUUUGGUAUCUUUCAUCUGACCAUCCAUAU", 23,
    "..(((((.......)))))..((((((...((((((((((((((((.(((((.(((((.((((.((...))))))))))).)))))))))))))))))))))...)))))).....................")!.Value;
// cut.DroshaCut5Prime == 37 (5' base of the 12th stem pair, Han 2006); cut.DroshaCut3Prime == 96 (partner 94 + 2)
// cut.MatureSequence == "UAGCUUAUCAGACUGAUGUUGA" (22 nt, Park 2011; miRBase hsa-miR-21-5p)
// cut.StarStart..StarEnd == 76..96 (3' arm; miRBase hsa-miR-21-3p = 75..97)

// Opt-in: trained structure/sequence-feature natural-vs-background classifier.
var call = MiRnaAnalyzer.ClassifyPreMiRna(
    "UGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACA")!.Value;
// call.IsNatural == true, call.NaturalProbability ≈ 0.99999 (real hsa-mir-21 precursor)

// A dinucleotide-shuffled (composition-matched) version scores as background:
var bg = MiRnaAnalyzer.ClassifyPreMiRna(
    MiRnaAnalyzer.DinucleotideShuffle(
        "UGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACA",
        new Random(999)))!.Value;
// bg.IsNatural == false, bg.NaturalProbability ≈ 0.0005
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [MiRnaAnalyzer_PreMiRna_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/MiRnaAnalyzer_PreMiRna_Tests.cs)
- Test spec: [MIRNA-PRECURSOR-001.md](../../../tests/TestSpecs/MIRNA-PRECURSOR-001.md)
- Evidence: [MIRNA-PRECURSOR-001-Evidence.md](../../../docs/Evidence/MIRNA-PRECURSOR-001-Evidence.md)
- Related property tests: [MiRnaProperties.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Properties/MiRnaProperties.cs)
- Related snapshots: [MiRnaSnapshotTests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Snapshots/MiRnaSnapshotTests.cs)

## 8. References

1. Bartel DP. 2004. MicroRNAs: genomics, biogenesis, mechanism, and function. Cell. 116(2):281-297.
2. Ambros V, Bartel B, Bartel DP, Burge CB, Carrington JC, Chen X, Dreyfuss G, Eddy SR, Griffiths-Jones S, Marshall M, et al. 2003. A uniform system for microRNA annotation. RNA. 9(3):277-279.
3. Turner DH, Mathews DH. 2010. NNDB: the nearest neighbor parameter database for predicting stability of nucleic acid secondary structure. Nucleic Acids Research. 38(Database issue):D280-D282.
4. Bartel DP. 2009. MicroRNAs: target recognition and regulatory functions. Cell. 136(2):215-233.
5. Kozomara A, Birgaoanu M, Griffiths-Jones S. 2019. miRBase: from microRNA sequences to function. Nucleic Acids Research. 47(D1):D155-D162.
6. Bonnet E, Wuyts J, Rouzé P, Van de Peer Y. 2004. Evidence that microRNA precursors, unlike other non-coding RNAs, have lower folding free energies than random sequences. Bioinformatics. 20(17):2911-2917. doi:10.1093/bioinformatics/bth374.
7. Zhang BH, Pan XP, Cox SB, Cobb GP, Anderson TA. 2006. Evidence that miRNAs are different from other RNAs. Cellular and Molecular Life Sciences. 63(2):246-254. (AMFE = 100·MFE/length; MFEI = AMFE/(G+C)%; pre-miRNA MFEI > 0.85.)
8. Meyers BC, Axtell MJ, Bartel B, Bartel DP, Baulcombe D, Bowman JL, et al. 2008. Criteria for annotation of plant MicroRNAs. The Plant Cell. 20(12):3186-3190. doi:10.1105/tpc.108.064311.
9. Han J, Lee Y, Yeom KH, Nam JW, Heo I, Rhee JK, Sohn SY, Cho Y, Zhang BT, Kim VN. 2006. Molecular basis for the recognition of primary microRNAs by the Drosha-DGCR8 complex. Cell. 125(5):887-901. doi:10.1016/j.cell.2006.03.043. ("The cleavage site is determined mainly by the distance (approximately 11 bp) from the stem-ssRNA junction.")
10. Park JE, Heo I, Tian Y, Simanshu DK, Chang H, Jee D, Patel DJ, Kim VN. 2011. Dicer recognizes the 5' end of RNA for efficient and accurate processing. Nature. 475(7355):201-205. doi:10.1038/nature10198. ("the cleavage site determined mainly by the distance (∼22 nucleotides) from the 5' end (5' counting rule).")
11. Lee Y, Ahn C, Han J, Choi H, Kim J, Yim J, Lee J, Provost P, Rådmark O, Kim S, Kim VN. 2003. The nuclear RNase III Drosha initiates microRNA processing. Nature. 425(6956):415-419. doi:10.1038/nature01957. (RNase III staggered cleavage leaves a 2-nt 3' overhang.)
12. Auyeung VC, Ulitsky I, McGeary SE, Bartel DP. 2013. Beyond secondary structure: primary-sequence determinants license pri-miRNA hairpins for processing. Cell. 152(4):844-858. doi:10.1016/j.cell.2013.01.031. (Basal UG, apical UGU(G), and CNNC motifs; CNNC positioned 16-18 nt from the Drosha cut.)
13. Hastie T, Tibshirani R, Friedman J. 2009. The Elements of Statistical Learning, 2nd ed., §4.4.1 (logistic regression; sigmoid link; log-likelihood maximised by Newton–Raphson / IRLS, eqs. 4.21–4.28). doi:10.1007/978-0-387-84858-7. Also: Batuwita R, Palade V. 2009. microPred: effective classification of pre-miRNAs for human miRNA gene prediction. Bioinformatics. 25(8):989-995. doi:10.1093/bioinformatics/btp107 (MFE/MFEI + base-pair-composition / %paired structural feature family) and Xue C, Li F, He T, Liu GP, Li Y, Zhang X. 2005. Classification of real and pseudo microRNA precursors using local structure-sequence features and support vector machine. BMC Bioinformatics. 6:310. doi:10.1186/1471-2105-6-310.
14. Altschul SF, Erickson BW. 1985. Significance of nucleotide sequence alignments: a method for random sequence permutation that preserves dinucleotide and codon usage. Molecular Biology and Evolution. 2(6):526-538. (Eulerian-walk dinucleotide-preserving shuffle; implemented as the background-set generator. See also Jiang M, et al. 2008. uShuffle. BMC Bioinformatics. 9:192. doi:10.1186/1471-2105-9-192.)
15. Jiang M, Anderson J, Gillespie J, Mayne M. 2008. uShuffle: a useful tool for shuffling biological sequences while preserving the k-let counts. BMC Bioinformatics. 9:192. (source `ushuffle.c` 1.1.2, `shuffle2`: Wilson random arborescence.)
16. Ng KLS, Mishra SK. 2007. De novo SVM classification of precursor microRNAs from genomic pseudo hairpins using global and intrinsic folding measures. Bioinformatics. 23(11):1321-1330. (dP = |bp|/L, Schultes et al. 1999.)
17. Friedländer MR, Chen W, Adamidi C, Maaskola J, Einspanier R, Knespel S, Rajewsky N. 2008. Discovering microRNAs from deep sequencing data using miRDeep. Nat Biotechnol. 26(4):407-415. doi:10.1038/nbt1394. (`find_star` in rajewsky-lab/mirdeep2 `src/miRDeep2_core_algorithm.pl`: star from mature via base-pair partners with a 2-nt 3' overhang.)
18. Jiang P, Wu H, Wang W, Ma W, Sun X, Lu Z. 2007. MiPred: classification of real and pseudo microRNA precursors using random forest prediction model with combined features. Nucleic Acids Research. 35(Web Server issue):W339-W344. doi:10.1093/nar/gkm368. (Features: triplet structure-sequence composition + MFE + randomisation p-value; random forest; model and script from the package `progs/MiPred`.)
19. Batuwita R, Palade V. 2009. microPred: effective classification of pre-miRNAs for human miRNA gene prediction. Bioinformatics 25(8):989-995. doi:10.1093/bioinformatics/btp107. (dF: Fiedler M. 1973, Czechoslovak Math. J. 23:298, algebraic connectivity; Gan HH, Pasquali S, Schlick T. 2003, RNA tree graphs, concept only; dS: enthalpies Lu Z, Turner DH, Mathews DH. 2006, NAR 34:4912 / NNDB Turner 2004.)
