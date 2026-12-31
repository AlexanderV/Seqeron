# Test Specification: EPIGEN-CHROM-001

**Test Unit ID:** EPIGEN-CHROM-001
**Area:** Epigenetics
**Algorithm:** Chromatin State Prediction from histone modification marks
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-10-16 (B15 review: ChromHMM model/decoding/binarization, MACS3 peak calling, imprinting screens)

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Ernst & Kellis (2012). ChromHMM. Nature Methods 9(3):215–216 | 1 | https://doi.org/10.1038/nmeth.1906 | 2026-06-13 |
| 2 | ChromHMM software/manual (present/absent binarization) | 3 | http://compbio.mit.edu/ChromHMM/ | 2026-06-13 |
| 3 | Roadmap Epigenomics chromatin state learning (15/18-state) | 2 | https://egg2.wustl.edu/roadmap/web_portal/chr_state_learning.html | 2026-06-13 |
| 4 | Liang et al. (2004). PNAS 101(19):7357–7362 (H3K4me3 → active promoter) | 1 | https://doi.org/10.1073/pnas.0401866101 | 2026-06-13 |
| 5 | Rada-Iglesias (2018). Nat Genet 50(1):4–5 (H3K4me1 → enhancer) | 1 | https://doi.org/10.1038/s41588-017-0018-3 | 2026-06-13 |
| 6 | Creyghton et al. (2010). PNAS 107(50):21931–21936 (H3K27ac → active enhancer) | 1 | https://doi.org/10.1073/pnas.1016071107 | 2026-06-13 |
| 7 | Ferrari et al. (2014). Mol Cell 53(1):49–62 (H3K27me3 → Polycomb) | 1 | https://doi.org/10.1016/j.molcel.2013.10.030 | 2026-06-13 |
| 8 | Nicetto et al. (2019). Science 363(6424):294–297 (H3K9me3 → heterochromatin) | 1 | https://doi.org/10.1126/science.aau0583 | 2026-06-13 |

### 1.2 Key Evidence Points

1. ChromHMM models marks as **present/absent** (binary); state is a function of the *set* of present marks — Source 1, 2.
2. Canonical mark → state signatures (Roadmap): H3K4me3→TssA (active promoter); H3K4me1→Enh (enhancer); H3K4me1+H3K27ac→active enhancer; H3K36me3→Tx (transcribed); H3K27me3→ReprPC (Polycomb repressed); H3K9me3→Het (heterochromatin); H3K4me3+H3K27me3→TssBiv (bivalent promoter); H3K4me1+H3K27me3→EnhBiv (bivalent enhancer); none→Quies (low) — Source 3.
3. Per-mark function confirmed by primaries — Sources 4–8.

### 1.3 Documented Corner Cases

- No mark present → Quiescent/Low (Roadmap Quies). — Source 3.
- H3K4me3 + H3K27me3 co-occurrence → bivalent/poised TSS (TssBiv), not active or repressed alone. — Source 3.
- Promoter signature (H3K4me3) takes precedence over enhancer signature (H3K4me1) at the same locus. — Source 3 (TSS ranks above Enh).

### 1.4 Known Failure Modes / Pitfalls

1. Treating signal magnitude as ordinal beyond the presence call: ChromHMM binarizes, so once a mark is present its exact magnitude must not change the state. — Source 1, 2.
2. Misclassifying bivalent (H3K4me3+H3K27me3) as purely active or purely repressed. — Source 3.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `PredictChromatinState(h3k4me3, h3k4me1, h3k27ac, h3k36me3, h3k27me3, h3k9me3, presenceThreshold, method)` | EpigeneticsAnalyzer | Canonical | Binary marks → ChromatinState; `method` = `Roadmap18` (default, published 18-state ChromHMM model argmax, stationary prior), `Roadmap15` (the unsourced `SignatureTable` was retired in R2-A7.3) |
| `AnnotateHistoneModifications(modifications, presenceThreshold, method)` | EpigeneticsAnalyzer | Delegate | Per-region single mark → state: the mark vector is decoded by the chosen `ChromatinStateMethod` (marks outside the model → LowSignal) |
| `FindAccessibleRegions(signal, threshold, minWidth, maxGap[, binWidth])` | EpigeneticsAnalyzer | Canonical | MACS3 `bdgpeakcall` narrow-peak calling over a score track (verified against `macs3 bdgpeakcall` 3.1.0) |
| `ChromHmmModel` (`Parse`, `Roadmap15CoreMarks`, `Roadmap18CoreK27ac`, `Posterior`, `DecodeStates`, `LocusPosterior`, `StationaryDistribution`) | EpigeneticsAnalyzer | Canonical | The published ChromHMM HMM with the Roadmap 15/18-state models embedded; verified against `ChromHMM.jar` v1.28 `MakeSegmentation` |
| `SegmentChromatinStates`, `PredictRoadmapChromatinState`, `CollapseRoadmap18Mnemonic` | EpigeneticsAnalyzer | Canonical | ChromHMM segmentation (max-posterior) / single-locus Roadmap 18-state call |
| `BinarizeReadCounts` | EpigeneticsAnalyzer | Canonical | ChromHMM Poisson-background binarization (`BinarizeSignal`), verified against `ChromHMM.jar` |
| `PredictImprintedGenesByCriterion` (Court2014 / Akbari2022Delta), `PredictImprintedGenesFromAlleleCounts` | EpigeneticsAnalyzer | Canonical | Published allelic-DMR criteria (score = \|Δ\|, HasDMR = criterion passed) / Fisher + BH test (Akbari 2022); `PredictImprintedGenes(genes)` is the Akbari 2022 Δ call (R2-A7.2); the old 0.4 / relative-score / `HasDMR = |Δ| > 0.5` formulas are only the `[Obsolete]` `PredictImprintedGenesLegacy` |
| `FindAccessibleRegions(..., genes)` | EpigeneticsAnalyzer | Delegate | `PeakType` = `narrowPeak`; `NearbyGenes` = overlapping feature ids (`AnnotateDMRs` overlap rule) |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | State is a function of the present/absent mark set: two inputs with identical above/below-threshold patterns yield the same state | Yes | Source 1, 2 (binary model) |
| INV-2 | No mark present ⇒ `LowSignal` | Yes | Source 3 (Quies) |
| INV-3 | H3K4me3 present and H3K27me3 present ⇒ `BivalentPromoter` (overrides plain active/repressed) | Yes | Source 3 (TssBiv) |
| INV-4 | Return value is always a defined `ChromatinState` enum member (total function) | Yes | Implementation contract |
| INV-5 | `FindAccessibleRegions` returns regions with `End >= Start` and `AccessibilityScore >= threshold` | Yes | Peak-calling contract |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | ActivePromoter | H3K4me3 present (+H3K27ac) | `ActivePromoter` | Source 3 TssA; Source 4 |
| M2 | ActivePromoter H3K4me3 only | H3K4me3 present alone | `ActivePromoter` | Source 3 TssA; Source 4 |
| M3 | ActiveEnhancer | H3K4me1 + H3K27ac present | `ActiveEnhancer` | Source 3; Source 5,6 |
| M4 | WeakEnhancer | H3K4me1 present, H3K27ac absent | `WeakEnhancer` | Source 3 Enh; Source 5,6 |
| M5 | Transcribed | H3K36me3 present | `Transcribed` | Source 3 Tx |
| M6 | Repressed | H3K27me3 present alone | `Repressed` | Source 3 ReprPC; Source 7 |
| M7 | Heterochromatin | H3K9me3 present alone | `Heterochromatin` | Source 3 Het; Source 8 |
| M8 | BivalentPromoter | H3K4me3 + H3K27me3 present | `BivalentPromoter` | Source 3 TssBiv |
| M9 | BivalentEnhancer | H3K4me1 + H3K27me3 present | `BivalentEnhancer` | Source 3 EnhBiv |
| M10 | LowSignal | No mark present | `LowSignal` | Source 3 Quies (INV-2) |
| M11 | Binary invariance | Same present/absent pattern, magnitudes 0.6 vs 0.99 | identical state | Source 1,2 (INV-1) |
| M12 | Promoter precedence | H3K4me3 + H3K4me1 both present | `ActivePromoter` | Source 3 (TSS > Enh) |
| M13 | AnnotateHistoneModifications | One region per mark | each region labeled with its mark's state | Source 3 |
| M14 | FindAccessibleRegions merge | contiguous above-threshold positions | single region End>=Start, score>=threshold | INV-5 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Threshold boundary | mark exactly at threshold counts as present (>=) | present | `>=` semantics |
| S2 | Negative/zero signal | all marks 0 or negative | `LowSignal` | absent |
| S3 | FindAccessibleRegions empty | empty signal | empty result | no regions |
| S4 | AnnotateHistoneModifications empty | empty input | empty result | delegation |
| S5 | FindAccessibleRegions sub-minWidth | region narrower than minWidth | excluded | width filter |

### 4.2b Reference-oracle tests added by the B15 review

| ID | Test Case | Expected Outcome | Oracle |
|----|-----------|------------------|--------|
| R1 | Roadmap 15/18-state model files parsed | shapes, mnemonics, published emission/transition values, stationary distribution (fixed point; numpy eigenvector) | verbatim `model_15_coreMarks.txt` / `model_18_core_K27ac.txt` |
| R2 | `DecodeStates` / `Posterior` / `SegmentChromatinStates` on 2 × 500 simulated bins (3 % missing) | state per bin and segments identical to `*_statebyline.txt` / `*_segments.bed`; posteriors within the 4-decimal print precision | `ChromHMM.jar` v1.28 `MakeSegmentation -printposterior -printstatebyline` |
| R3 | `BinarizeReadCounts` – 34 mark columns (no control, control w/u, `-p`, `-strictthresh`, `-f`, `-g`, missing = -1, all-zero mark, λ ≈ 1e-4) | identical 0/1/2 calls | `ChromHMM.jar` v1.28 `BinarizeSignal` |
| R4 | `PredictRoadmapChromatinState` for 10 signatures | model argmax mnemonic + collapsed class | independent numpy evaluation of the emission table |
| R5 | K9me3-only posterior (the retired signature table agreed with Roadmap18 on 39/64 patterns; test removed with the table, R2-A7.3) | ZNF/Rpts 0.4412 vs Het 0.4156 | numpy |
| R6 | `FindAccessibleRegions` – 900-sample track, 10 (cutoff, min length, max gap) sets | peaks (start, end, summit) identical | `macs3 bdgpeakcall` 3.1.0 |
| R7 | MACS boundaries (gap = maxGap, length = minWidth, cutoff inclusive), tied-maximum summit, `binWidth` = 1-bp expansion, eager validation | exact | MACS3 `BedGraph.call_peaks` source |
| R8 | `PredictImprintedGenesFromAlleleCounts` – six tables | Fisher p, BH q, origin, selection | `scipy.stats.fisher_exact` + BH |
| R9 | `PredictImprintedGenes` (Akbari Δ > 0.20; score = \|Δ\|, HasDMR true) input-domain contract; (`PredictImprintedGenesLegacy` deleted, R3-A8.1; Akbari strict boundary |Δ| = 0.20 not reported, mutation-locked) | fractions in [0,1] | contract |
| R10 | `AnnotateHistoneModifications`: single-mark label = collapsed 18-state call (5 marks), K9me3 near tie, NaN signal absent, null mark/input, ASCII case fold | exact | numpy evaluation of the model; contract |

Files: `EpigeneticsAnalyzer_ChromHmm_Tests.cs` (32), `EpigeneticsAnalyzer_AccessibleRegions_Tests.cs` (15), `EpigeneticsAnalyzer_Imprinting_Tests.cs` (6), `EpigeneticsAnalyzer_HistoneAnnotation_Tests.cs` (11); oracles in `TestData/Epigenetics/chromhmm_*_oracle.tsv`, `macs3_bdgpeakcall_oracle.tsv`.

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Custom threshold | high presenceThreshold suppresses a marginal mark | downgraded state | parameterization |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing test file for `PredictChromatinState`, `AnnotateHistoneModifications`, or `FindAccessibleRegions`. `EpigeneticsAnalyzer_Bisulfite_Tests.cs` and `EpigeneticsAnalyzer_CpGDetection_Tests.cs` cover other methods only.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M14 | ❌ Missing | New unit, no prior tests |
| S1–S5 | ❌ Missing | New unit |
| C1 | ❌ Missing | New unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/EpigeneticsAnalyzer_ChromatinState_Tests.cs` — all cases for the three methods.
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| EpigeneticsAnalyzer_ChromatinState_Tests.cs | Canonical (this unit) | 20 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented | ✅ Done |
| 6 | M6 | ❌ Missing | Implemented | ✅ Done |
| 7 | M7 | ❌ Missing | Implemented | ✅ Done |
| 8 | M8 | ❌ Missing | Implemented | ✅ Done |
| 9 | M9 | ❌ Missing | Implemented | ✅ Done |
| 10 | M10 | ❌ Missing | Implemented | ✅ Done |
| 11 | M11 | ❌ Missing | Implemented (property/invariance) | ✅ Done |
| 12 | M12 | ❌ Missing | Implemented | ✅ Done |
| 13 | M13 | ❌ Missing | Implemented | ✅ Done |
| 14 | M14 | ❌ Missing | Implemented | ✅ Done |
| 15 | S1 | ❌ Missing | Implemented | ✅ Done |
| 16 | S2 | ❌ Missing | Implemented | ✅ Done |
| 17 | S3 | ❌ Missing | Implemented | ✅ Done |
| 18 | S4 | ❌ Missing | Implemented | ✅ Done |
| 19 | S5 | ❌ Missing | Implemented | ✅ Done |
| 20 | C1 | ❌ Missing | Implemented | ✅ Done |

**Total items:** 20
**✅ Done:** 20 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ | PredictChromatinState_ActivePromoter |
| M2 | ✅ | PredictChromatinState_H3K4me3Only_ActivePromoter |
| M3 | ✅ | PredictChromatinState_ActiveEnhancer |
| M4 | ✅ | PredictChromatinState_WeakEnhancer |
| M5 | ✅ | PredictChromatinState_Transcribed |
| M6 | ✅ | PredictChromatinState_Repressed |
| M7 | ✅ | PredictChromatinState_Heterochromatin |
| M8 | ✅ | PredictChromatinState_BivalentPromoter |
| M9 | ✅ | PredictChromatinState_BivalentEnhancer |
| M10 | ✅ | PredictChromatinState_NoMarks_LowSignal |
| M11 | ✅ | PredictChromatinState_BinaryInvariance |
| M12 | ✅ | PredictChromatinState_PromoterPrecedence |
| M13 | ✅ | AnnotateHistoneModifications_PerMark |
| M14 | ✅ | FindAccessibleRegions_Merge |
| S1 | ✅ | PredictChromatinState_ThresholdBoundary |
| S2 | ✅ | PredictChromatinState_NegativeSignal_LowSignal |
| S3 | ✅ | FindAccessibleRegions_Empty |
| S4 | ✅ | AnnotateHistoneModifications_Empty |
| S5 | ✅ | FindAccessibleRegions_SubMinWidth |
| C1 | ✅ | PredictChromatinState_HighThreshold |

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | ~~Presence-call threshold value (default 0.5)~~ **Resolved (R3-A7.2):** `presenceThreshold` is a required parameter (ChromHMM `-g signalthresh` semantics, no sourced default); tests pass 0.5 explicitly; state logic given the present/absent pattern is source-backed | PredictChromatinState parameter |
| 2 | Promoter (H3K4me3) precedence over enhancer (H3K4me1) at one locus | M12 |

---

## 7. Open Questions / Decisions

1. ~~The ChromHMM emission/transition probabilities are learned per dataset and are not obtainable.~~ **Resolved (B15 review):** the Roadmap Epigenomics 15- and 18-state joint models are published (`egg2.wustl.edu/.../model_15_coreMarks.txt`, `model_18_core_K27ac.txt`) and are embedded; `ChromHmmModel` implements the real ChromHMM decoding and `BinarizeReadCounts` its Poisson binarization (both oracle-checked against `ChromHMM.jar`). `PredictChromatinState` remains the nine-class *signature table* (Assumption 1, 2), which agrees with the 18-state model on 39/64 patterns (R5).
2. ~~ChromHMM `LearnModel` not implemented.~~ **Resolved (audit A9/A10):** see section 9.

---

## 8. Audit A14 + A15 additions (B15, 2026-12-23)

Tests: `EpigeneticsAnalyzer_PolicyValues_Tests` (Unit/Annotation). Oracles: independent numpy decode of the embedded Roadmap model files
(stationary prior = leading left eigenvector of the transition matrix, Bernoulli emissions) over **all 64** six-mark patterns
(`Roadmap18_AllSixtyFourPatterns_…`) and **all 32** five-mark patterns (`Roadmap15_AllThirtyTwoPatterns_…`, H3K27ac must not matter),
single-locus posteriors (15-state Het 0.742221, Quies 0.7264289318774744), and per-method single-mark
labels (`AnnotateHistoneModifications_SingleMark_ByMethod`). Court 2014 (≥ 3 probes, |Δ| > 0.3, normal β conditions) and Akbari 2022 Δ > 0.20
criteria are locked with exactly representable fractions; `PeakType = narrowPeak`; `NearbyGenes` overlap boundaries (A,B,C overlap; D, E do not).
Existing tests that locked the legacy table (K9me3 → Heterochromatin, H3K9ac → ActivePromoter, `Strong` peak label) were re-pointed to
the sourced values (R2-A7.3: the `SignatureTable` decoder was deleted) (K9me3 alone → ZnfRepeats under the default; H3K9ac → LowSignal under Roadmap models).

---

## 9. Audit A9 + A10 additions (ChromHMM learning and utilities)

Tests: `EpigeneticsAnalyzer_ChromHmmLearn_Tests` (Unit/Annotation) and `ChromHmmToolsTests` (MCP Annotation). Oracle:
`ChromHMM.jar` v1.28 run on the files in `TestData/Epigenetics/ChromHmmLearn` (jar output committed verbatim).

| Area | Cases |
|------|-------|
| `LearnChromHmmModel` | ten option sets (information, `-p`, random `-s 7`, load, `-pseudo`/transition order, `-nopseudolast`, `-many`, `-scalebeta`, `-n` sampling, `-z`): parameters, iterations, log-likelihood, mark order; `Write`/`Parse` round trip; unsupported state count; invalid input |
| `OverlapEnrichment` | default, `-multicount`, `-center` (with p-values), `-center -multicount`, `-signal`, `-binres` |
| `NeighborhoodEnrichment` | default, `-nostrand`, `-signal` |
| `CompareModels`, `ReorderStates`, `ReorderSegments` | jar tables; marks matched by name; invalid input |
| Browser BED | dense, expanded, labelled, `-n 18` colours; Roadmap colormaps |

## 10. Audit A26 (B15): float32 parity and `callpeak` from reads

- `FindAccessibleRegions` rounds scores and threshold to float32 before comparing, as MACS3; oracle
  `TestData/Epigenetics/macs3_bdgpeakcall_float32_oracle.tsv` (10 cases with values one ulp around the cutoff).
- `CallPeaks`: oracle `TestData/Epigenetics/macs3_callpeak_oracle.tsv.gz` (macs3 3.1.0 `callpeak -B`, 21 parameter sets; peaks, d, tag totals,
  alternative d, treatment/lambda tracks of 3 cases). Plus Poisson tail (scipy), duplicate default, invalid input.
- Tests: `EpigeneticsAnalyzer_PeakCalling_Tests`, `EpigeneticsAnalyzer_AccessibleRegions_Tests`; MCP `SequencingReadToolsTests`.

## 10b. Audit R2-A3 (B15): remaining `callpeak` modes, parsers, `bdgcmp`, `refinepeak`

| Method | Class | Oracle / locked value |
|--------|-------|-----------------------|
| `CallPeaks` `CallSummits` | Canonical | `macs3_callpeak_modes_oracle.tsv.gz` `cs_*` (10 runs): narrowPeak lines incl. sub-peak names/summits; tag totals |
| `CallPeaks` `Broad`, `BroadCutoff` | Canonical | `br_*` (7 runs): broadPeak and gappedPeak files field by field (thick range, blocks) |
| `CallPeaks` `CutoffAnalysis` | Canonical | `ca_*` (4 runs): cutoff_analysis table (p, q, npeaks, length, avelen to 0.0051); narrow peaks unchanged |
| `CallPeaks` `DownSample`, `Seed` | Canonical | `ds_*` (6 runs, single/paired, control larger/smaller, `ds_pe_control_padded`): peaks and kept tags; same seed reproducible |
| `NumPyRandom.Shuffle` | Canonical | numpy `RandomState(7/0/123).shuffle`, `MT19937(SeedSequence(5))` |
| `ParseBedReads`/`ParseBedpeFragments`/`ParseSamReads`, `CallPeaks(ParsedReads, ...)` | Canonical | `macs3_callpeak_parsers_oracle.tsv.gz` (6 runs): peaks and tag size; strands, header, CIGAR, `.fa` suffix, errors |
| `ParseBedGraph`, `CompareBedGraphs` (8 methods) | Canonical | `macs3_bdgcmp_oracle.jsonl.gz` (7 pairs, 40 outputs); hand-computed FE/logFE/subtract/max/logLR/ppois |
| `RefinePeakSummits`, `ParsePeakRegions` | Canonical | `macs3_refinepeak_oracle.jsonl.gz` (4 sets); errors |

- Tests: `EpigeneticsAnalyzer_PeakCallingModes_Tests` (16), `EpigeneticsAnalyzer_BedGraphTools_Tests` (5), `NumPyRandom_Tests.Shuffle_*`; MCP `SequencingReadToolsTests` (call_peaks modes, `parse_alignment_reads`, `compare_bedgraphs`, `refine_peak_summits`).
- Documented deviations: empty lines ignored by the parsers; BED end <= start is a `FormatException`; MACS3 3.1.0 SAM reverse-read `TypeError` is not reproduced.

## 10b2. Audit R3-A1 (B15): `callpeak --ratio` and `--SPMR`

| Method | Class | Oracle / locked value |
|--------|-------|-----------------------|
| `CallPeaks` `ScalingRatio` (`--ratio`) | Canonical | `macs3_callpeak_scaling_oracle.tsv.gz` (generator `macs3_callpeak_scaling_simulate.py`) `ratio_*` and `spmr_*ratio*` (19 runs): narrowPeak (start, end, summit, score, fold enrichment, p, q), `treat_pileup.bdg`, `control_lambda.bdg`, d, tag totals; treatment larger / control larger, `--scale-to large`, `--nolambda`, `-p`, `--slocal/--llocal`, `--down-sample --seed`, no control (no effect), paired-end, ratio 1.0 (= unset), `1.00000001` (float32 `1/ratio == 1`) |
| `CallPeaks` `Spmr` (`--SPMR`) | Canonical | `spmr_*` (16 runs): the two tracks divided by the depth of the library both were scaled to (control when the treatment was scaled to it, else the treatment; float32 divisor); peaks unchanged |
| `CompareBedGraphs(..., scalingFactor: depth)` on the SPMR tracks | Canonical | `macs3 bdgcmp -m ppois -S depth` on the same bedGraphs (12 round trips), row by row |

- Tests: `EpigeneticsAnalyzer_PeakCallingScaling_Tests` (10: oracle matrix, `ratio == 1` equals unset, inverse-ratio treatment scale, no control has no effect, invalid ratio (0, negative, NaN, infinity), SPMR changes tracks only, control-depth and treatment-depth divisors, float32 scale-factor test, `-S` round trip, no effect without `IncludeTrack`); MCP `SequencingReadToolsTests` (`call_peaks` `ratio` / `spmr` delegation).
- Documented deviation of MACS3 itself: `macs3 callpeak --help` (3.1.0) lists `--ratio` as obsolete / no effect; `PeakDetect.py` applies it and the output changes, so the code and the output are the reference.
- Alignment text: `ParseElandReads`, `ParseElandMultiReads`, `ParseElandExportReads`, `ParseBowtieReads`, `ParseSamFragments` (the `-f BAMPE` rule on SAM text) are locked by `EpigeneticsAnalyzer_PeakCallingFormats_Tests` against `macs3 callpeak -f FORMAT` 3.1.0 (8 cases: peaks, tag size, treatment/control totals and the `filterdup` 5' ends; ELANDMULTI through the BED parser, see Evidence) plus unit tests of the documented lines, flags and errors.
- Binary BAM input is provided (R6-A1, F212-F214): `ParseBamReads` / `ParseBamFragments` (`callpeak -f BAM` / `BAMPE`, `hmmratac -f BAMPE`), `BinarizeBam` over BAM bytes, `CallVariantsInPeaks` over BAM bytes, all over `Seqeron.Genomics.IO.BamReader` (equal to `samtools view -h` on 57 BAM files); oracle `macs3` 3.1.0 on seven BAM files from `samtools view -b` plus the BEDPE hmmratac dataset as BAMPE, the ChromHMM jar scenarios and the 78 `callvar` cases run from BAM.

## 10b3. Audit R5-A5 (B15): the text files of `macs3 callpeak`

| Method | Class | Oracle / locked value |
|--------|-------|-----------------------|
| `PeakCallingResult.OutputFiles`, `FormatPeaksXls` (+ `Header` / `Table`), `FormatNarrowPeak`, `FormatSummitsBed`, `FormatBroadPeak`, `FormatGappedPeak`, `FormatTreatmentPileup`, `FormatControlLambda`, `FormatCutoffAnalysis` | Canonical | `macs3_callpeak_files_oracle.jsonl.gz` (generator `macs3_callpeak_files_simulate.py`): every file macs3 3.1.0 writes for the 80 runs of the callpeak / modes / scaling oracles (reads from those files), 7 `--trackline` runs and 3 Haswell runs; 307 files, 3 811 515 bytes, byte-equal; `-p` / `-q`, broad, `--call-summits`, `--cutoff-analysis`, `--down-sample`, `--ratio`, `--SPMR`, `--keep-dup all|auto`, `--shift`, `--nolambda`, paired-end, no control |
| `FormatModelScript`, `PeakModelProfile`, `PeakCallingOptions.ModelDotKernel` | Canonical | `x_model.r` of 3 model runs (AVX-512 host) and of the same 3 runs under `OPENBLAS_CORETYPE=Haswell`, byte-equal including `ycorr` to the last digit |
| `PerlNumberFormat.General` (`%.Ng`), `PythonNumberFormat.Repr` (float / str / list), `BytesRepr` | Canonical | CPython 3.13 over 5 617 doubles (ties at the 7th digit, 1e-5 / 1e16 switches, subnormals, DBL_MAX, random bit patterns, float32 widened), 0 differences |

- Tests: `EpigeneticsAnalyzer_PeakCallingFiles_Tests` (4: 90-run byte equality, oracle covers every file kind and header variant, narrowPeak / summits row layout and track lines, mode / argument errors); `PerlNumberFormat_R5A5_Tests` (4 + table cases: printf `%g` table incl. ties, `repr` table, quotes and bytes, 5 617-double oracle); MCP `SequencingReadToolsTests` (+1: `call_peaks` `outputFiles` delegates to `OutputFiles`, default name `NA`, `modelDotKernel` error).
- Test-project fix: `Unit\Infrastructure\**` was excluded from `Seqeron.Genomics.Tests.csproj` (B32 commit `0aecf2b1a`), so `PerlNumberFormat_R4A12_Tests` / `_R5A9_Tests` did not run; the `PerlNumberFormat_*.cs` files are re-included (the other Infrastructure files stay excluded, request to B32 / the lead).
- Deviations kept visible: MACS3 ignores `--shift` for paired-end input (it sets it to 0), `CallPeaks` throws `ArgumentException`; `-f` formats other than BED / BEDPE only change the `# format =` header text (`PeakCallingRunInfo.InputFormat`); FRAG (`--max-count`) and binary BAM stay out (B15 R3-B3).

## 10c. Audit R2-A3.6 (B15): `macs3 hmmratac` (HMMRATAC)

| Method | Class | Oracle / locked value |
|--------|-------|-----------------------|
| `CallHmmRatac` (BEDPE) defaults, `SkipFragmentEm`, `PileupShort`, `RemoveDuplicates`, `Blacklist`, `BinSize` + `OpenRegionMinLength`, `DecodingSteps`, `Poisson`, `RandomSeed`, `TrainingRegions`, `Model` | Canonical | `macs3_hmmratac_oracle.tsv.gz` cases a1-a11 (macs3 3.1.0 + hmmlearn 0.3.3 + scikit-learn 1.10): narrowPeak, states.bed, open/nuc/bg bedGraphs (`%.5f`), training regions, cutoff analysis table, model JSON (rel. 1e-8); a1, a3 also the four digested bedGraphs |
| `CallHmmRatac` (FRAG) defaults, `Barcodes` + `MaxCount` + `Blacklist`, `PileupShort` + `SkipFragmentEm` | Canonical | cases f1-f3, including tiny chromosomes whose 10 % sample size is a tie (round half to even); `ParseFragFragments` |
| `HmmRatacCutoffAnalysis` | Canonical | cases a12 (`--cutoff-analysis-max 20 --cutoff-analysis-steps 50`) and f4 |
| `FormatHmmRatacNarrowPeak` | Canonical | `MACS_peak_N`, `int(10 x score)`, `summit - start`; hand-derived |
| `HmmRatacModel.ToJson` / `FromJson` | Canonical | round trip; model run equals trained run; unknown `hmm_type` and missing fields are `FormatException` |
| `KMeansClustering`, `GaussianHmm`, `PoissonHmm`, `PythonRandom`, `NumPyRandom` (`Shuffle` of a Generator, `Dirichlet`, `Gamma`) | Canonical | scikit-learn / hmmlearn / CPython / numpy values on one 60 x 2 data set (`BaumWelchHmm_Tests`); the oracle cases above run them end to end |
| Invalid options | Edge | null, `PrescanCutoff` <= 1, lower > upper, four means, `BinSize` 0, `MinFragmentProbability` 1, no training region, `RemoveDuplicates` with FRAG (MACS3 has no `filter_dup` on `PETrackII`) |

- Tests: `EpigeneticsAnalyzer_HmmRatac_Tests` (23), `BaumWelchHmm_Tests` (6), `NumPyRandom_Tests.Shuffle_*` (assertion for Generator updated); MCP `SequencingReadToolsTests` (`call_hmmratac` delegation, cutoff-only, FRAG, errors).
- Quirks of MACS3 locked by the oracle: `exclude` never tests the last fragment of a chromosome; `--pileup-short` divides the short signal in place before the HMM reads it; decoding chunks walk chromosomes in reverse order; the last accessible region is not written; probabilities pass through `%f` before the argmax; `merge_overlap` takes the later region's end, not the maximum.
- Binary BAM input is provided (R6-A1, F212-F214): `ParseBamReads` / `ParseBamFragments` (`callpeak -f BAM` / `BAMPE`, `hmmratac -f BAMPE`), `BinarizeBam` over BAM bytes, `CallVariantsInPeaks` over BAM bytes, all over `Seqeron.Genomics.IO.BamReader` (equal to `samtools view -h` on 57 BAM files); oracle `macs3` 3.1.0 on seven BAM files from `samtools view -b` plus the BEDPE hmmratac dataset as BAMPE, the ChromHMM jar scenarios and the 78 `callvar` cases run from BAM.

## 10d. Audit R3-A3 (B15): `macs3 filterdup | randsample | predictd | pileup | bdgopt | cmbreps | bdgdiff`

| Method | Class | Oracle / locked value |
|--------|-------|-----------------------|
| `FilterDuplicateReads`, `FormatReadsAsBed` | Canonical | `macs3_commands_oracle.jsonl.gz` `filterdup_*` (20 runs, single-end and BEDPE: `--keep-dup` 0/1/2/3/all/auto, `-g`, `-s`): the `-o` BED text byte for byte, tag size; `auto -p` cases lock `max = scipy binom.ppf(1 - p)` and equality with MACS3's own output at the default p |
| `RandomSampleReads` | Canonical | `randsample_*` (11 seeded runs, `-p` and `-n`, single-end and paired-end): output text byte for byte (chromosome order as discussed in Evidence) |
| `PredictFragmentSize` | Canonical | `predictd_*` (10 runs): d (144-148), alternative sizes, `--d-min`, the not-enough-pairs failure, paired-end mean fragment length |
| `PileupReads` | Canonical | `pileup_*` (8 runs, `--extsize`, `-B`, single-end and paired-end): bedGraph text |
| `OperateBedGraph` | Canonical | `bdgopt_*` (27 runs: multiply/add/max/min with several parameters, no row merging) and `p2q_*` (3 runs against MACS3 3.0.2; the 3.1.0 output is stored beside it and differs) |
| `CombineBedGraphReplicates` | Canonical | `cmbreps_*` (11 runs: fisher/max/mean, 2-4 replicates, shifted chromosome sets) |
| `CallDifferentialPeaks`, `FormatDifferentialPeaks` | Canonical | `bdgdiff_*` (12 runs: cutoffs, min length, max gap, depth ratios): the three output files without the track line, scores to `%.6g` |

- Tests: `EpigeneticsAnalyzer_MacsCommands_Tests` (19: the oracle matrix per command, hand-worked examples (keep-dup of a 5-tag set, a pileup of one read, p2q of two segments = `2 - log10(20)`, Fisher of two `-log10 p = 1` tracks = `-log10(0.01 (1 + 2 ln 10))`) and the argument errors); MCP `MacsCommandToolsTests` (14: keep-dup modes and BED text, paired-end fragments, seeded reproducibility and `-n == -p`, predictd paired-end and not-enough-pairs, pileup 5' extension and `-B`, bdgopt arithmetic without merging and p2q, cmbreps hand values, bdgdiff delegation, argument errors) plus the stdio contract and registration tests of the seven tools.
- Documented MACS3 3.1.0 deviations: `p2q` rank update commented out (not copied); `filterdup` ignores `-p` in the auto rule (the API honours it); `randsample` walks single-end chromosomes in hash-randomised `set` order (ordinal order is the oracle's, selected with `PYTHONHASHSEED`).
- Binary BAM input is provided (R6-A1, F212-F214): `ParseBamReads` / `ParseBamFragments` (`callpeak -f BAM` / `BAMPE`, `hmmratac -f BAMPE`), `BinarizeBam` over BAM bytes, `CallVariantsInPeaks` over BAM bytes, all over `Seqeron.Genomics.IO.BamReader` (equal to `samtools view -h` on 57 BAM files); oracle `macs3` 3.1.0 on seven BAM files from `samtools view -b` plus the BEDPE hmmratac dataset as BAMPE, the ChromHMM jar scenarios and the 78 `callvar` cases run from BAM.

## 11. Audit R2-A1 (B15): AIMER allele-specific methylated regions

Source: Luo et al. 2024 Comput Struct Biotechnol J 23:566–576 (Methods 2.3–2.5, Supplementary Fig. S1); AIMER 0.1.1 `examples/` (shipped
`test.AIMER.bin.bed`, `test.AIMER.extended.bed`, MIT). Tests: `EpigeneticsAnalyzer_AlleleSpecificMethylation_Tests` (Unit/Annotation),
`AimerToolsTests` (MCP Annotation).

| ID | Test case | Expected | Oracle |
|----|-----------|----------|--------|
| AM1 | `FitAimerBinMixture` – four seeded simulated bins (imprinted, minor-group, poor start, single component) | m1, m2, α1 (1e-9), log-likelihood (1e-6), iteration count | independent numpy transcription of the paper's E/M formulas |
| AM2 | Σ Q = α1·n; max-iteration stop; input validation | exact | paper formulas |
| AM3 | `CallAimerBin` – columns, coverage (> 10) and CpG (≥ 5) filters, CpG-less reads dropped | exact | paper / README |
| AM4 | `CallAimerReadCpGs` – both CpG cytosines through the Bismark-conformant caller, bin restriction | exact | hand-derived |
| AM5 | `ExtendAimerBins` on the shipped 239-bin file | chr1, chr5, chr7, chr9, chr11, chr16 regions identical to the shipped `extended.bed` (start, end, length, score, max CpG, ratio at 2 dp) | AIMER 0.1.1 shipped output |
| AM6 | gap rule (≤ 700), bins between valid bins included, thresholds strict (0.85 / 0.3 / 0.9 / 10 / 0.4), longest per chromosome | exact | paper Methods 2.4 |
| AM7 | `AimerLogisticModel` sigmoid; `ScoreAimerRegions` ordering, TSS window (3000 inclusive of TSS ± 3000 overlap), known-DMR overlap, tissue annotation and exclusion | exact | construction (README semantics) |
| AM8 | MCP `aimer_get_bin`, `aimer_bin_extension`, `aimer_get_amr` delegate and validate | exact | library |

Not locked (open, DOABLE owner-run H2; see the Evidence and the algorithm doc): the get_amr coefficients (caller-supplied), the window/read assignment of
`get_bin`, the shipped chr6/chr8/chr13 regions of `extended.bed` (boundary-bin rule of the reference package not stated in the paper).

## 12. Audit R2-A4 (B15): ChromHMM BinarizeBed/Bam, MergeBinary, ConvertGeneTable, StatePruning, EvalSubset

Source: ChromHMM v1.28 (`Preprocessing.java`, `ConvertGeneTable.java`, `StateAnalysis.java`, `NestedEliminateInitialize.java`); oracle the unmodified jar on
`TestData/Epigenetics/ChromHmmPrep` (`jar_oracle.txt`, `jar_commands.txt`). Tests: `EpigeneticsAnalyzer_ChromHmmPrep_Tests` (Unit/Annotation, 86 cases), `ChromHmmPreprocessingToolsTests` (MCP Annotation).

| ID | Test case | Expected | Oracle |
|----|-----------|----------|--------|
| CP1 | `BinarizeReads` 23 BED scenarios (control none/single/matched/partial, `-b -n -s -e -p -f -g -strictthresh -w -u -center -peaks -addchr -stacked -colfields -splitcols -splitrows`, peak row splits) | binary, signal and control files byte-equal | jar |
| CP2 | 12 SAM scenarios (single, paired, mixed, control, center, peaks, offsets) | byte-equal | jar `BinarizeBam` |
| CP3 | hand-computed Poisson call, Java integer division of negative coordinates, last partial bin, CIGAR reference length | exact | Poisson tail (scipy), Java semantics |
| CP4 | `MergeBinary` binary / signal / row split; hand-computed column order and missing set | byte-equal / exact | jar |
| CP5 | `ConvertGeneTable` 6 variants; hand-computed strands, clipping, duplicates | byte-equal / exact | jar |
| CP6 | `StatePruning` Euclidean, correlation, single model; probability sums; hand-computed removal | byte-equal / exact | jar |
| CP7 | `EvalSubset` 4 masks x states / segments / posterior; hand-computed independent bins | byte-equal / exact | jar |
| CP7b (R3-A4) | `EvalSubset` `-many` / `-scalebeta` / `-lowmem`: 5 states x 300 marks (products underflow), 4 masks x 3 input modes x 8 flag combinations (96 runs); the three numerical paths differ, `-lowmem` never changes a number; the 6-state corpus is unchanged by every switch; `MakeSegmentation` `-many` / `-scalebeta` states and segments on the same data; null options, invalid observation | byte-equal / exact | jar v1.28 built from its Java source |
| CP8 | `JavaDoubleString`, confusion rounding (`NumberFormat`) | exact | java |
| CP9 | invalid input (strand, missing file, option combinations, mask, models) | exceptions | construction |
| CP10 | MCP `binarize_chromatin_reads`, `merge_chromatin_binary`, `convert_gene_table`, `prune_chromatin_states`, `eval_chromatin_subset` | delegation, 1-based state numbers, errors | library |

BAM input of `BinarizeBam`: `BinarizeBam_FromBinaryBamFiles_IsByteEqualToTheJar` (12 jar scenarios, SAM inputs written as BAM by `BamWriter`). File layer (R4-A9): `EpigeneticsAnalyzer_ChromHmmFiles_Tests` (8 tests) against `ChromHmmPrep/jar_layout_oracle.txt` (ChromHMM v1.28 compiled from the public Java source, `tools/review/oracles/B15/chromhmm_layout_oracle.py`): `BinarizeBed` from `.gz` reads with `-gzip` output (binary / `-t` / `-o`, also `-splitrows -j 7`), `MergeBinary -gzip` over a directory of `.gz` files with decoys (also `-splitrows -j 9`), `LearnModel` over a directory of `.gz` files with decoys (model equal to the jar's), the `.gz`-by-name rule, the loader's checks, missing / empty directories; MCP `binarize_chromatin_reads` / `merge_chromatin_binary` `gzip` and `.gz` base64 inputs, `load_chromatin_binary_files`. (`EvalSubset -many/-scalebeta/-lowmem` and `MakeSegmentation -many/-scalebeta` are provided since R3-A4.)

## Audit R3-A7 (B15): unsourced defaults

| # | Case | Expected | Oracle |
|---|------|----------|--------|
| D1 | `FindAccessibleRegions(track)` with no options on a 12,382-sample track = `macs3 bdgpeakcall` with no options (`-c 5 -l 200 -g 30`); the former 0.5/100/50 give a different result | 20 peaks, start-end-summit equal; constants 5 / 200 / 30 | macs3 3.1.0, `macs3_bdgpeakcall_defaults_oracle.tsv` (`..._simulate.py`) |
| D2 | `PredictChromatinState` / `AnnotateHistoneModifications` / `PredictRoadmap(15)ChromatinState` take a required `presenceThreshold` (compile-time; MCP `presenceThreshold` required) | existing Roadmap-model oracle (numpy decode of the model files) unchanged with the explicit 0.5 | model files |
| D3 | The nine-class collapse of the Roadmap mnemonics is an API-level summary, not a result of the model | documented in the enum/collapse remarks (the release publishes only mnemonic, description and colour) | `labelmap_/colormap_*.tab`, Kundaje-lab visualizer copy of the 18-state table |

## 10e. Audit R3-A3.5 (B15): `macs3 callvar --fermi off`, `samtools calmd` MD tags

| Method | Class | Oracle / locked value |
|--------|-------|-----------------------|
| `CallVariantsInPeaks`, `ParseCallVariantPeaks` | Canonical | `macs3_callvar_oracle.jsonl.gz` (74 runs of macs3 3.1.0, generator `macs3_callvar_simulate.py`): 10 dataset profiles with default options (odd read lengths, no control, allele bias, duplicates, noisy qualities, soft/hard clips, reads across the peak ends, N operations), 39 option runs (`-Q`, `-D`, `-g/-G`, `--top2alleles-mratio`, `--altallele-count`, `--max-ar`), 3 fractional GQ cut-offs, 19 edge cases (FLAG/MAPQ filters, MD/SEQ/QUAL defects, extra peaks, no control), control header without the chromosome, 3 chromosomes: VCF data rows byte for byte; a macs3 crash (N operations shortening the reference) = `FormatException` |
| `FormatVariantsAsVcf`, `ReadSamReferences` | Canonical | header of macs3 3.1.0 (`##source=MACS_V3.1.0`, `##Program_Args`, `##contig`) and rows; `%.2f` half to even (0.625 -> 0.62) |
| `AddMdTags` | Canonical | `samtools calmd` on 3 simulated libraries with lower-case, N and IUPAC reference letters and I/D/S/N operations: MD:Z per read; recomputation inside `CallVariantsInPeaks` gives the same rows as input with MD |

- Tests: `EpigeneticsAnalyzer_CallVariants_Tests` (18, oracle by group + header + rounding + MD + argument errors); MCP `CallVariantsInPeaksToolTests` (5: macs3 row of a 30-read library from references, options incl. truncated `-g`, missing-MD skip, the documented example row, argument errors) plus the stdio contract and registration tests for `call_variants_in_peaks`.
- Documented MACS3 3.1.0 deviations: reads of the peak's chromosome only (macs3's BAM scan mixes neighbouring chromosomes); an N-operation read that shortens the peak reference throws instead of IndexError. Reproduced as written: the `fix_indels` `str(bytes)` anchor and the always-true `top1isreference`.
- Binary BAM input: `EpigeneticsAnalyzer_CallVariants_Tests.BinaryBamInput_MatchesMacs3_OnEveryOkCase` (the oracle SAM of every ok case written as BAM by `BamWriter`, passed as bytes; same VCF rows as macs3 callvar on the BAM). (`--fermi auto|on` is provided, section 10f.)

## 10f. Audit R3-A3.9 (B15): `macs3 callvar --fermi auto|on` and the fermi-lite assembler

| Method | Class | Oracle / locked value |
|--------|-------|-----------------------|
| `CallVariantsInPeaks` (`Fermi`, `FermiMinimumOverlap`) | Canonical | `macs3_callvar_fermi_oracle.jsonl.gz` (130 runs of macs3 3.1.0, generator `macs3_callvar_fermi_simulate.py`): 20 dataset profiles x `--fermi auto|on`, option sweeps (`--fermi-overlap` 3/20/25/31/33/40, `-Q`, `-D`, `--altallele-count`, `--max-ar`, `--top2alleles-mratio`, `-g/-G`) on 3 datasets, reads that cannot be aligned to the peak reference; 124 VCF data row sets byte for byte (10 empty), 6 macs3 TypeErrors (no unitig collection with `on`) -> `InvalidOperationException` |
| `FermiLiteAssembler.Assemble` | Canonical | `fermi_lite_oracle.jsonl.gz` (generator `fermi_lite_simulate.py`): unitig sequence, read count and coverage string of the original fermi-lite C code (`example.c`, `-O`) on 28 read sets (error-correction k 0/-1/11, overlaps 17-33, duplicates, reverse palindromes, lower case, N, reads shorter than the overlap) |
| `FermiLiteAssembler.Assemble` (aggressive options) | Canonical | `fermi_lite_aggressive_oracle.jsonl.gz` (generator `fermi_lite_aggressive_simulate.py` + `fermi_lite_aggressive_driver.c`, fermi-lite compiled unchanged from the macs3 3.1.0 sdist): 40 diploid read sets x 14 option runs (flags 0x80/0xC0/0xA0/0xE0/0x00/0x40/0x20/0x60, bubble limits `max_bvtx`/`max_bdist`/`max_bdiff`, `trim_len` 5/15/30 with `trim_depth` 6/40) = 560 assemblies, unitig sequence, read count and coverage equal; 182 of the flag runs differ from the 0x80 baseline, so every pass is exercised |

- Tests: `EpigeneticsAnalyzer_CallVariantsFermi_Tests` (9); the existing `EpigeneticsAnalyzer_CallVariants_Tests` oracle (74 `--fermi off` runs) runs with `Fermi = Off`; MCP `CallVariantsInPeaksToolTests` (+1: `--fermi off|auto|on` and the error on the same library).
- Reproduced quirks of macs3: `fermiMinOverlap/2` is a Python float handed to a Cython int, truncated (the 6 odd-overlap runs do not distinguish truncation from rounding); reference position of the unitig alignment `start + left_padding_ref + left_padding_unitig` (the `!= b'-'` comparison of an int is always true); unitig kept as its reverse complement unless `score_f > score_r`; `verify_alns` threshold 150 per 100 columns; read-to-unitig mapping by substring.
- Aggressive passes (R4-A10, F160): `FermiLiteOptions.AggressiveTipTrimming` (`MAG_F_AGGRESSIVE` 0x20), `OpenBubblePopping` (`MAG_F_POPOPEN` 0x40, `mag_g_pop_open`), `SimplifyBubbles` (no `MAG_F_NO_SIMPL`, `mag_g_simplify_bubble`; limits `MaxBubbleVertices`/`MaxBubbleDistance`) and `TrimLength`/`TrimDepth` (`mag_g_trim_open`) are ported; all off by default, which is what MACS3 passes (0x80 only). Locked by `fermi_lite_aggressive_oracle.jsonl.gz`.
- Sort order (B10 p5): fermi-lite graph and index stages sort with `BwaKsort`; `BwaKsort_SharedIntroSort_Tests` (5) pins the comparator-call sequence and tie order of `htslib/ksort.h` (`ksort_shared_htslib_oracle.c`).

## Audit R4-A4 (B15): NaN / infinite thresholds

Contract: a threshold, cut-off or rate that is NaN or infinite raises `ArgumentOutOfRangeException` (`ArgumentException` for option records) at the call, never an empty / all-region result (a NaN made every comparison false). `ArgumentGuard.ThrowIfNotFinite` is the shared check. Oracle: the exception contract with the parameter name asserted per case. Tests: `EpigeneticsAnalyzer_NonFiniteThreshold_Tests`: one sweep (about 75 cases x NaN, +infinity, -infinity) over every double threshold / cut-off / rate / intercept of the public epigenetics API found by signature grep (`FindAccessibleRegions`, chromatin-state `presenceThreshold`, `BinarizeReadCounts`, CpG-island criteria, `CallPeaks` / HMMRATAC / `callvar` / AIMER / ChromHMM options, bedGraph tools, DMR, imprinting, imputation, clocks); each case asserts the parameter name. Newly guarded: infinity everywhere above, NaN for `RefinePeakSummits.cutoff`, `CompareBedGraphs.pseudocount`, `OperateBedGraph.parameter`, `CallDifferentialPeaks.cutoff`, `FoldEnrichmentCutoff`, HMMRATAC cut-offs, CpG-island thresholds, `FitAimerBinMixture.tolerance`, the AIMER extension options, `callvar` options; `FindCpGIslands` validates at the call (it is lazy). MCP `FindAccessibleRegions_NonFiniteThreshold_Throws`.
