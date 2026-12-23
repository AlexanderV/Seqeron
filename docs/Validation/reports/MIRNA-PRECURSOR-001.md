# Validation Report: MIRNA-PRECURSOR-001 — Pre-miRNA Hairpin Detection

- **Validated:** 2026-06-24   **Area:** MiRNA
- **Re-reviewed:** 2026-11-25 (campaign 2026-09, batch B13) — Stage A PASS-WITH-NOTES, Stage B FAIL→FIXED (F8–F10, see below and `docs/Validation/review-2026-09/B13.md`).

> **2026-11-25 B13 review (F40).** `FindPreMiRnaHairpins` is now MFE-fold based by default: every window is folded with the canonical MFE engine and accepted by the Ambros ≥ 16 bp / Bartel loop 3–25 / Zhang MFEI ≥ 0.85 criteria of `AssessHairpinByMfe` (the `FindPreMiRnaHairpinsByMfe` scan, now parallelised over window starts with ordered output), then mapped onto the unchanged `PreMiRna` record: Structure/FreeEnergy = MFE fold, mature = 22 nt from the 5′ base of the outermost pair, star = Dicer 2-nt-3′-overhang partner (miRDeep2 `find_star`, same code as `PredictDroshaDicerCleavage`; no basal-junction knowledge ⇒ no Drosha ruler). The previous consecutive-pairing screen is the opt-in `useConsecutiveScreen: true` (signature backward compatible: `…, matureLength = 22, bool useConsecutiveScreen = false, double minMfei = 0.85`). ViennaRNA 2.8 `RNA.fold` on the 5 miRBase pri-miRNA hairpins of `RealPriMiRnas`: hsa-mir-21 and let-7a-1 (and mir-16-1, mir-155, mir-30a) are detected by default — all 554 accepted windows have the Vienna dot-bracket, |ΔG° − Vienna| ≤ 0.53 (mir-21 [1,71] −35.17/−34.70; let-7a-1 [0,79] −34.31/−34.20). Cost: ≈ 20 ms per window (superseded by F51, 2026-12-21: the scan is one banded fill through `RnaSecondaryStructure.CalculateWindowMfe` (B12 F39), 150-nt input 5.7 s -> 0.8 s, identical records on 70 475 windows; the screen stays as the documented operational option). Tests: the screen-semantics tests of Unit/Properties/Metamorphic/Fuzz/Combinatorial now pass `useConsecutiveScreen: true`; new F40 tests lock the default (Vienna structure/energy, find_star star, screen option). Earlier text below that calls the heuristic "the default" describes the screen mode.

> **2026-12-21 B13 review (F51, F53).** (F51) The default scan folds all 55-120-nt windows with one banded Zuker fill (`RnaSecondaryStructure.CalculateWindowMfe`, B12 F39) and screens by MFEI before tracing; `AssessHairpinByMfe` and the scan share `AssessFoldedHairpin`; records identical to the per-window fold on 70 475 accepted windows (515 inputs), 150-nt input 5.7 s (PLINQ) -> 0.8 s. `DuplexLoopEnergy` (MIRNA-PAIR-001) delegates to `RnaSecondaryStructure.CalculateLoopEnergy`. (F53) The ridge logistic fit of the pre-miRNA classifier is `StatisticsHelper.FitLogisticRegressionIrls(.., ridgeLambda)` (sklearn newton-cg oracle, 24 cases).

> **2026-11-25 B13 review.** (F8) The heuristic's `FreeEnergy` was an inline Turner sum (stacks + initiation +
> terminal mismatch + AU/GU on outer/closing pair) without the NNDB special hairpin loops, UU/GA and GG
> first-mismatch bonuses, special GU closure, all-C penalty and GGUC special stack, duplicating
> `RnaSecondaryStructure`. It is now the canonical stem-loop energy (`FindStemLoops` with the loop fixed →
> `CalculateStemEnergy` + `CalculateHairpinLoopEnergy`), and the dot-bracket comes from the canonical
> renderer. GA-first-mismatch hairpin (57 nt): −44.80 (NNDB; ViennaRNA 2.8 −44.70) vs −43.90 before; UUCG-tetraloop hairpin −37.66 (Vienna −37.60). (F9) The stem
> was truncated at an unsourced `min(n/2 − 5, 35)`, so every reported loop was ≥ 10 nt (ValidHairpin57
> reported 23 bp/11 nt, −43.50, although bases 23–24 pair with 32–33; the real consecutive stem is 27 bp/3 nt,
> −48.48 = engine MFE, Vienna −48.40) and perfect stems > 35 bp were rejected as a > 25-nt "loop". The stem
> now extends while the mirrored bases pair, down to the NNDB 3-nt minimum loop. (F10) A hard-coded
> `n < 55` rejection silently overrode `minHairpinLength`; `matureLength ≤ 0` / negative lengths crashed
> lazily. The caller's window is now the only length gate, with eager `ArgumentOutOfRangeException`
> validation (also `FindPreMiRnaHairpinsByMfe`). MFEI's GC% now uses the canonical
> `CalculateGcFractionFast` (non-nucleotide symbols excluded). Sources opened: NNDB Turner 2004 hairpin page +
> parameter files; ViennaRNA 2.8 `eval_structure`/`fold` (33-window cross-check, max |Δ| 0.24 kcal/mol from
> Vienna's 0.1-kcal tables).
- **Updated:** 2026-06-24 — added opt-in MFE-structure-based detection (reuses the RNA-STRUCT-001 Zuker–Stiegler folder); Status reset to ☐ for re-validation.
- **Updated:** 2026-06-25 — added opt-in **trained** structure/sequence-feature natural-vs-background classifier (`ClassifyPreMiRna`); miRBase positives vs di-shuffled negatives; held-out AUC = 1.0 (then; 0.984375 since B13 F24); no GPL miRDeep2 code. Status stays ☐.
- **Canonical method(s):** `MiRnaAnalyzer.FindPreMiRnaHairpins(sequence, minHairpinLength=55, maxHairpinLength=120, matureLength=22)` (default: canonical MFE fold, F40; consecutive screen opt-in via `useConsecutiveScreen`); internal helper `AnalyzeHairpin`; energy via `CalculateHairpinEnergy`. **New opt-in:** `FindPreMiRnaHairpinsByMfe`, `AssessHairpinByMfe`, `CalculateMfeIndex` — fold the candidate with `RnaSecondaryStructure.CalculateMfeStructure` (RNA-STRUCT-001) and derive hairpin features (single terminal loop, paired-stem count, ΔG°, AMFE, MFEI) from the real MFE structure.
- **Source file:** `src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.cs`
- **Test file:** `tests/Seqeron/Seqeron.Genomics.Tests/MiRnaAnalyzer_PreMiRna_Tests.cs` (+ mutation-killer tests) — 38 consecutive-screen tests + 10 MFE-fold tests (MF1–MF10) under the `~PreMiRna` filter
- **Current verdict (B13 review): Stage A PASS-WITH-NOTES, Stage B FAIL→FIXED** (F8–F10, F40, F46, F48, F51, F53).
- **2026-06-25 verdicts (SUPERSEDED, history):** Stage A ✅ PASS (hairpin criteria + AMFE/MFEI + 0.85 threshold confirmed against miRBase + Zhang 2006); Stage B ✅ PASS (MFE-fold surface + heuristic confirmed; +5 tests added to cover the MFE structural-gate rejection branches); State ✅ CLEAN.

> **SUPERSEDED (2026-12-22, B13).** Everything below the B13 notes above (the 2026-06-24 / 06-25 re-validation blocks, "Stage A — Description", "Stage B — Implementation", "Verdict & follow-ups") is the pre-B13 record and describes the **consecutive-pairing screen as the default**: `FindPreMiRnaHairpins` "heuristic default", `AnalyzeHairpin` with `maxStem = min(n/2−5, 35)` and the hidden `n<55` guard (removed, F9/F10), the inline `CalculateHairpinEnergy` / `StackingEnergies` (replaced by the canonical stem-loop energy, F8), "star == mature length", "the default heuristic is unchanged", "loop-too-small is unreachable", "No code defect" and "State: ✅ CLEAN / Code changed: none". Current behaviour: the default is the MFE fold (F40; Ambros ≥ 16 bp, Bartel loop 3–25, Zhang MFEI ≥ 0.85, star by miRDeep2 `find_star`), the screen is the opt-in `useConsecutiveScreen: true` (M18/M19 "real miRBase precursors are not detected" hold for the screen only), and the held-out classifier metric is accuracy 0.90 / AUC 0.984375 (F24, not 1.0). See `docs/algorithms/MiRNA/Pre_miRNA_Detection.md`.

> **2026-06-25 re-validation (fresh context, this session).** Re-validated MIRNA-PRECURSOR-001's
> OWN canonical surface — `FindPreMiRnaHairpins` (heuristic default), `FindPreMiRnaHairpinsByMfe`,
> `AssessHairpinByMfe`, `CalculateMfeIndex` — after the E8 MFE caller addition reset it to ⬜.
> The trained classifier (`ClassifyPreMiRna`/`ExtractPreMiRnaFeatures`/`ScorePreMiRnaFeatures`) is now
> the separate already-CLEAN unit **MIRNA-CLASSIFY-001**, and Drosha/Dicer (`PredictDroshaDicerCleavage`)
> is **MIRNA-CLEAVAGE-001** — both **out of scope here**; the miRDeep2 read-stacking signal remains a
> documented out-of-scope boundary. **Sources retrieved this session:** miRBase precursor pages
> `mirbase.org/hairpin/MI0000077` (hsa-mir-21, 72 nt) and `…/MI0000060` (hsa-let-7a-1, 80 nt) — both
> test constants match miRBase **verbatim** (char-for-char, confirmed); Zhang et al. (2006) AMFE/MFEI
> definitions and the MFEI ≥ 0.85 discriminator (AMFE = (MFE/length)·100; MFEI = AMFE/(G+C)%).
> **Independent cross-check (hand-computed from the engine's ΔG° + Zhang formula, NOT code echoes):**
> hsa-mir-21 ΔG°=−35.13, GC%=48.6111, AMFE=48.791667, **MFEI=1.003714**; hsa-let-7a-1 ΔG°=−34.31,
> GC%=42.5, AMFE=42.887500, **MFEI=1.009118**; ValidHairpin57 ΔG°=−48.48, GC%=43.8596, AMFE=85.052632,
> **MFEI=1.939200** — all match the tests, which in turn assert `a.FreeEnergy == engine.CalculateMinimumFreeEnergy`
> (so the ΔG° is the real RNA-STRUCT-001 fold). Both real precursors are detected; non-complementary
> (ΔG°=0) and multibranch (5S-like) folds are rejected. **Defect found & fixed:** the MFE-fold test
> set (MF1–MF10) covered acceptance + ΔG°=0/multibranch rejection but did NOT exercise the three
> structural acceptance gates in isolation (stem<16, loop>25, the MFEI ≥ cutoff boundary), nor the
> length window of `FindPreMiRnaHairpinsByMfe`, nor non-ACGU normalisation. Added **MF11–MF15**:
> stem-14-bp clean hairpin (MFEI 1.59 ≫ 0.85) rejected on the stem gate while stem-16 accepted;
> 26-nt-loop hairpin (MFEI 1.732) rejected on the loop gate; tight MFEI boundary at the candidate's
> own MFEI (1.0091176…); DNA/non-ACGU normalisation; and min/max length-window enforcement — each
> proving rejection is structural, not energy-only. Full `dotnet test Seqeron.sln` = **0 failed**
> (Genomics 18804 passed), 0 warnings on the changed test file.

> **2026-06-24 limitation fix.** The previously documented limitation — "pre-miRNA hairpin detected by
> a consecutive-complementary-pairing heuristic, not a full MFE-structure-folding caller" — is removed
> by adding an opt-in MFE path. `AssessHairpinByMfe` folds the candidate with the already-validated
> Zuker–Stiegler engine (RNA-STRUCT-001, Turner 2004) and reads the hairpin from the **actual** MFE
> dot-bracket: a single dominant hairpin (one terminal loop, nested stem, no multibranch) with stem
> base pairs ≥ 16 (Ambros 2003), terminal loop 3–25 nt (Bartel 2004), and MFEI ≥ 0.85 (Zhang 2006,
> MFEI = AMFE/(G+C)%, AMFE = 100·|ΔG°|/length). ΔG° is the engine's `CalculateMinimumFreeEnergy`
> verbatim. The MFE path **detects the real miRBase precursors the heuristic rejected** — hsa-mir-21
> (ΔG°=−35.13, 32 bp, MFEI 1.0037) and hsa-let-7a-1 (ΔG°=−34.31, 32 bp, MFEI 1.0091) — while
> rejecting non-complementary (ΔG°=0) and multibranch (5S-like ΔG°=−47.04) structures. The default
> heuristic was unchanged at that date (**SUPERSEDED: the MFE path became the default in B13 F40**).

> **2026-06-24 limitation fix (cleavage-site prediction).** Added the opt-in
> `PredictDroshaDicerCleavage(sequence, basalJunction)` implementing the PUBLISHED measuring ("ruler")
> rules: Drosha cleaves **~11 bp** from the basal ssRNA–dsRNA junction (Han et al. 2006, Cell 125:887,
> "approximately 11 bp from the stem-ssRNA junction"); Dicer cleaves **~22 nt** from the
> Drosha-generated 5' end — the 5' counting rule (Park et al. 2011, Nature 475:201, "∼22 nucleotides
> from the 5' end"), fixing the mature length at 22 nt; each RNase III cut leaves a **2-nt 3' overhang**
> (Lee 2003 / Han 2006); an optional CNNC confidence flag is reported when a C-N-N-C sits 16–18 nt 3'
> of the Drosha cut (Auyeung et al. 2013). The method reports the Drosha cut, the mature (5p) and star
> (3p) coordinates, and the 2-nt overhangs. **Cross-checked** against miRBase hsa-miR-21-5p
> (MIMAT0000076): with an 11-nt lower stem prepended so the +11 ruler lands at the annotated 5p start,
> the predicted mature equals `UAGCUUAUCAGACUGAUGUUGA` exactly (DD4). Defaults and existing methods are
> unchanged. New tests DD1–DD10 in `MiRnaAnalyzer_PreMiRna_Tests.cs`. **Residual at that time (superseded by F42 Triplet-SVM / ClassifyPreMiRna; MiPred open, WP-R2-1):**
> a competitive **trained** natural-vs-background precursor classifier (miRDeep2-style fitted
> probabilistic model) — requires a trained model and labelled data. Status remains ☐ (registry
> unchanged; not previously ☑).

> **2026-06-25 limitation fix (trained natural-vs-background classifier).** Added the opt-in
> `ClassifyPreMiRna(sequence, threshold=0.5, minLoopSize=3)` — a **trained** logistic-regression
> classifier that distinguishes genuine pre-miRNA hairpins from background. Built ONLY from
> public-domain data + the published method; **NO GPL miRDeep2 code/weights were ported, copied, or
> linked** (miRDeep2's published method was consulted as an offline reference only).
> **Provenance:** miRBase is **public domain** (re3data r3d100010566; LICENSE verbatim: *"miRBase is in
> the public domain. It is not copyrighted. You may freely modify, redistribute, or use it for any
> purpose."*). **Positives:** 13 real human pre-miRNA precursors retrieved verbatim from
> `mirbase.org/hairpin/<MI>` (hsa-mir-21, hsa-let-7a-1, let-7b, mir-106a, mir-31, let-7f-2, mir-16-1,
> mir-24-1, mir-93, mir-96, mir-98, mir-147a, mir-199a-2). **Negatives:** 4 dinucleotide-preserving
> shuffles per positive (Altschul & Erickson 1985 Eulerian walk — the standard pre-miRNA-classifier
> background convention of Bonnet et al. 2004; verified to preserve exact dinucleotide counts +
> first/last base + length) → 52 negatives, 65 examples. **Features (model inputs):** MFE (Bonnet
> 2004), AMFE/MFEI (Zhang 2006), GC%, %paired (base-pairing propensity; microPred Batuwita & Palade
> 2009), all computed from the real RNA-STRUCT-001 MFE structure. **Model:** logistic regression fit
> by Newton/IRLS on the ridge-penalised log-likelihood (Hastie/Tibshirani/Friedman §4.4.1; since F53 (2026-12-21) the shared `StatisticsHelper.FitLogisticRegressionIrls(x, y, ridgeLambda)` replaces the private fitter, same algorithm, bundled constants unchanged), features
> standardised by train-set mean/std, L2 λ=1e-3; **fixed RNG seed 20060101** and a **fixed
> deterministic 70/30 split** (45 train / 20 held-out) make the fit + metric reproducible. Coefficients
> are bundled constants in `MiRnaAnalyzer.cs`. **Held-out metric (2026-06-25; SUPERSEDED by B13 F24: accuracy 0.90, AUC 0.984375):** accuracy = **1.0000**, AUC =
> **1.0000** on the 20 held-out examples (≳0.90 expected per Bonnet 2004 — exceeded). **Feature pin:**
> hsa-mir-21 MFE=−35.13, AMFE=48.79166666666667, MFEI=1.0037142857142858, GC=0.486, %paired=0.889
> (CL1). **Discrimination:** hsa-mir-21 P(nat)=0.99999 / hsa-let-7a-1 P(nat)=0.99989 (natural) vs
> di-shuffled hsa-mir-21 P(nat)=0.00052 (background) (CL3/CL4/CL5). New tests **CL1–CL12** in
> `MiRnaAnalyzer_PreMiRna_Tests.cs`. **Existing methods + defaults unchanged.** **Honest residual:**
> only the **read-stacking** (small-RNA-seq pileup) signal of miRDeep2 — needs the caller's sequencing
> reads — remains out of scope. Status remains ☐ (registry unchanged; not previously ☑).
>
> Note: the checklist block (`ALGORITHMS_CHECKLIST_V2.md` §MIRNA-PRECURSOR-001) lists the canonical
> method as `FindPreMiRnas` / `ValidateHairpin`, neither of which exists. The actual public API is
> `FindPreMiRnaHairpins`, which is what the TestSpec, Evidence doc, and tests use. Checklist naming is
> stale; the TestSpec/Evidence/tests are internally consistent. (Non-blocking.)

This is a re-validation in a fresh context. Findings match the prior archived report (`git show
cb113ce:…`); all numeric cross-checks were independently re-derived rather than copied.

---

## Stage A — Description

### Sources opened & what they confirm

- **Wikipedia: MicroRNA** (fetched 2026-06-24). Confirms: pre-miRNA hairpins are "about 70 nucleotides
  each"; mature miRNA 21–23 nt; miRNAs derive from RNA that folds back into a **stem-loop (hairpin)**;
  **5p/3p** arm nomenclature for the two mature products from opposite arms; the passenger (star)
  strand occupies the **opposite arm** and is selected against by thermodynamic stability. All match
  TestSpec §1.2.
- **Ambros et al. (2003), RNA 9:277-279** (the "uniform system" paper, via search + PMC). Confirms the
  annotation criterion that the putative miRNA is embedded in **one arm of a fold-back hairpin** with
  **~16+ complementary bases** to the opposite arm. This directly supports the spec's "mature on one
  arm" + a meaningful stem-complementarity requirement.
- **Bartel (2004)/(2009), Krol (2004)** — cited for: pre-miRNA ~60–70 nt (DB range up to ~120);
  effective stem ~18–22 bp with allowed mismatches; loop ~3–15 nt (up to ~25); ~22 nt mature from one
  arm; G:U wobbles are valid RNA stem pairs. Consistent with the spec thresholds (stem ≥18 bp, loop
  3–25, mature ~22 nt, wobble counted).
- **Turner/Xia 1998 + NNDB (Turner 2004)** — nearest-neighbor free-energy source. The hard-coded
  `StackingEnergies` (GC/CG = −3.42, GG/CC = −3.26, CG/GC = −2.36, AU/UA = −1.10, UA/AU = −1.33,
  AA/UU = −0.93, etc.) are the standard published Xia/Turner Watson-Crick stacking parameters.

### Feature / threshold check (spec/code vs published)

| Feature | Spec / code | Published | Match |
|---|---|---|---|
| Hairpin length | [55, 120] nt window; `AnalyzeHairpin` rejects n<55 | ~60–70 typical, 55–120 in miRBase | ✓ |
| Min stem | ≥ 18 consecutive bp | ~18–22 effective (Krol); ≥16 complementary (Ambros) | ✓ |
| Loop size | 3–25 nt | ~3–15, up to ~25 (Bartel) | ✓ |
| Mature | ~22 nt, 5' arm | ~22 nt, one arm (Bartel 2009) | ✓ |
| Star | opposite arm, == mature length | passenger from opposite arm | ✓ |
| G:U wobble | counted as a pair (`CanPair`) | valid in RNA stems (Krol) | ✓ |
| Dot-bracket | `(` 5'-stem, `.` loop, `)` 3'-stem | standard notation | ✓ |
| MFE | Turner 2004 NN model | NNDB | ✓ |

### Independent cross-check (numbers)

`ValidHairpin57` = `GCAUAGCUAGCUAGCUAGCUAGCUA`+`GAAAUUU`+`UAGCUAGCUAGCUAGCUAGCUAUGC` (57 nt).
Re-implemented `AnalyzeHairpin` + `CalculateHairpinEnergy` in Python this session:
- maxStem = 57/2 − 5 = 23; consecutive end-pairs = 23 → stem = **23** (≥18 ✓); loop = 57 − 46 = **11** (3–25 ✓).
- Stacking sum over 22 pairs = **−49.10**; + loop-init(11) = +6.60 → −42.50; + terminal mismatch
  `CUAG` = −1.00 → **−43.50**; both outer (G-C) and closing (C-G) pairs are WC, so no AU/GU penalty.
  **Total = −43.50 kcal/mol** — exactly matches tests M10/M11.
- **hsa-mir-21** (MI0000077, 72 nt) re-run through the full scan: **0 detections** (16 consecutive
  end-pairs at the full window < 18; no sub-window satisfies both stem≥18 and loop 3–25). Matches M18.

### Findings / divergences (Stage A)

1. **PASS-WITH-NOTES — INV-9 / M11 framing.** INV-9 reads "longer stem → more negative FreeEnergy",
   but M11 compares stem-23/loop-11 vs stem-20/loop-15 (stem *and* loop differ). The ordering still
   holds and is asserted with exact values; only the "all else equal" implication is loose. Cosmetic.
2. **Checklist method-name staleness** (see header note). Non-blocking.
3. (Historical, 2026-06-24; superseded by F40/F51.) The consecutive-pairing screen is a heuristic, not a
   folding-based classifier; M18/M19 lock that real miRBase pre-miRNAs (hsa-mir-21, hsa-let-7a-1) are *not* detected by the screen.
   The default (`FindPreMiRnaHairpins`) is the MFE-fold scan on `RnaSecondaryStructure.CalculateWindowMfe` (F51), which detects them.

Stage A: biology, thresholds, and the MFE model are correct and sourced. **PASS-WITH-NOTES.**

---

## Stage B — Implementation

### Code path reviewed
- `FindPreMiRnaHairpins` (MiRnaAnalyzer.cs:629) — null/empty/short guard, `ToUpperInvariant()` + T→U,
  O(n²) window scan over [min, min(max, remaining)].
- `AnalyzeHairpin` (:664) — n<55 guard; consecutive end-pair stem (maxStem = min(n/2−5, 35)); stem≥18;
  loop ∈ [3,25]; mature = first min(matureLength, stemLength); star = last `matureEnd`; dot-bracket
  build; energy.
- `CalculateHairpinEnergy` (:575) — stacking + loop-init (+extrapolation for >30) + terminal mismatch
  (loops ≥4) + terminal AU/GU penalty (0.45).
- `CanPair` (:323) — Watson-Crick + G:U wobble, case-insensitive, DNA T→U normalized. Shared with
  target-prediction code; behaves consistently.

### Formula realised correctly?
Yes. The Python re-implementation of the structural logic and the full NN energy model reproduced the
canonical worked example to the cent (−43.50). The stacking-key construction
`seq[i]seq[i+1]/seq[n-1-i]seq[n-2-i]` correctly indexes the antiparallel partner stack; all 22 keys for
the example are present (no silent misses). Every accept/reject decision in the test data reproduced.

### Cross-verification table recomputed vs code

| Case | Expected | Recomputed (this session) | Test |
|---|---|---|---|
| ValidHairpin57 energy | −43.50 | −43.50 | M10 ✓ |
| ValidHairpin57 detections (min=55) | 2 (i=0 len57, i=1 len55) | 2 | M5 ✓ |
| mature (22) | `GCAUAGCUAGCUAGCUAGCUAG` | matches | M6 ✓ |
| star (22) | `CUAGCUAGCUAGCUAGCUAUGC` | matches | M7 ✓ |
| structure | 23×`(`+11×`.`+23×`)` | matches | M8 ✓ |
| stem<18 / loop>25 / no-comp | reject | reject | M12/M13/S4 ✓ |
| hsa-mir-21 / hsa-let-7a-1 | not detected | 0 windows (mir-21: 16 end-pairs) | M18/M19 ✓ |

### Variant/delegate consistency
Single public entry point; no `*Fast`/delegate variants. Energy tables and `CanPair` shared with
target-prediction and consistent.

### Test quality audit
Tests assert **exact** values (energies, sequences, structure string, positions, counts) — not
"no-throw" tautologies. Edge cases covered: null, empty, short, no-complementarity, stem<18, loop>25,
T→U, wobble, case-insensitive, max/min length, custom matureLength, real-miRBase non-detection;
INV-1..10 in M17. The loop-too-**small** arm (<3) is structurally unreachable because maxStem = n/2−5
forces loop ≥ 10, so only loop-too-large is testable — correctly documented. `~PreMiRna` filter =
**38 passed / 0 failed**.

### Findings / defects (Stage B)
No code defect. The implementation faithfully realises the validated (heuristic) description; the only
items are the two documentation imprecisions in Stage A and the stale checklist method name — none
affect behaviour or any test.

---

## Verdict & follow-ups (2026-06-25 re-validation)

- **Stage A (2026-06-25): ✅ PASS** — miRBase precursors hsa-mir-21 (72 nt) / hsa-let-7a-1 (80 nt) match the test
  constants verbatim; the Zhang (2006) definitions AMFE = (MFE/length)·100 and MFEI = AMFE/(G+C)%
  with the MFEI ≥ 0.85 discriminator are confirmed against external sources; the hairpin criteria
  (long base-paired stem ≥16 bp Ambros 2003, terminal loop 3–25 nt Bartel 2004, length ~55–120 nt)
  are sourced. The earlier INV-9 "all else equal" wording (heuristic) is a cosmetic note only.
- **Stage B (2026-06-25): ✅ PASS (SUPERSEDED: FAIL→FIXED)** — `CalculateMfeIndex` realises the Zhang formula exactly (incl. length≤0 and
  GC%≤0 guards); `AssessHairpinByMfe`/`FindPreMiRnaHairpinsByMfe` read ΔG°/structure from the
  validated RNA-STRUCT-001 folder (`a.FreeEnergy == CalculateMinimumFreeEnergy`, asserted) and gate
  on single-hairpin topology + stem ≥16 + loop 3–25 + MFEI ≥ cutoff. All cross-check numbers
  reproduced by hand from the engine ΔG° + Zhang formula.
- **Defect found & fixed (Stage-B test quality):** the MFE-fold gates stem<16 / loop>25 / MFEI-cutoff
  boundary, the length window, and non-ACGU normalisation were not directly tested. **Fixed in this
  session** by adding MF11–MF15 (each rejection proven structural, MFEI ≫ 0.85 where applicable);
  no production-code change was required (logic was already correct, only under-tested).
- **State (2026-06-25): ✅ CLEAN — SUPERSEDED (B13: Stage B FAIL→FIXED, F8–F10, F40)** — no production defect; the one test-coverage gap is fully closed.
- **Tests:** `~PreMiRna` filter = **81 passed / 0 failed** (was 76 → +5 MFE-gate tests). Full
  `dotnet test Seqeron.sln` = 0 failed (Genomics 18804 passed), 0 warnings on the changed file.
- **Out of scope (separate CLEAN units / documented boundary):** trained classifier →
  MIRNA-CLASSIFY-001; Drosha/Dicer cleavage → MIRNA-CLEAVAGE-001; miRDeep2 read-stacking signal.
- **Code changed (2026-06-25):** none (production); tests only. (B13 changed production code: F8–F10, F40, F46, F48, F51, F53.)
- **Optional follow-ups (non-blocking):** fix the stale checklist method names
  (`FindPreMiRnas`/`ValidateHairpin` → `FindPreMiRnaHairpins`).
