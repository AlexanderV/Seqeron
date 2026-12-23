# Test Specification: PROTMOTIF-SP-001

**Test Unit ID:** PROTMOTIF-SP-001
**Area:** ProteinMotif
**Algorithm:** Signal Peptide Cleavage-Site Prediction (von Heijne 1986 weight matrix)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | von Heijne G. (1986) A new method for predicting signal sequence cleavage sites. Nucleic Acids Res. 14(11):4683–4690 | 1 | https://doi.org/10.1093/nar/14.11.4683 | 2026-06-14 |
| 2 | EMBOSS 6.6.0 `sigcleave` application doc (embeds eukaryotic matrix, formula, worked example) | 3 | https://emboss.sourceforge.net/apps/release/6.6/emboss/apps/sigcleave.html | 2026-06-14 |
| 3 | EMBOSS 6.6.0 `emboss/sigcleave.c` source (scoring loop + matrix transform) | 3 | https://raw.githubusercontent.com/lauringlab/CodonShuffle/master/lib/EMBOSS-6.6.0/emboss/sigcleave.c | 2026-06-14 |
| 4 | EMBOSS 6.6.0 `data/Esig.euk`, `data/Esig.pro` (count matrices, verbatim) | 3 | https://raw.githubusercontent.com/lauringlab/CodonShuffle/master/lib/EMBOSS-6.6.0/emboss/data/Esig.euk | 2026-06-14 |
| 5 | UniProt P17644 (ACH2_DROME) FASTA | 5 | https://rest.uniprot.org/uniprotkb/P17644.fasta | 2026-06-14 |
| 6 | EMBOSS 6.6.0 `sigcleave` binary (Ubuntu package `emboss` 6.6.0+dfsg-12ubuntu2), run by `tools/review/oracles/B14/signal_peptide_sigcleave_oracle.py` | 3 | — | 2026-12-23 |
| 7 | H. Nielsen (1999), PhD thesis, section 4.2.1: the 1986 procedure (first 40 positions, `1/N` at −3/−1) | 2 | https://services.healthtech.dtu.dk/services/SignalP-5.0/PhDthesis.pdf | 2026-12-23 |
| 8 | PSORT Users' Manual: GvH thresholds 7.5 (prokaryotes), 3.5 (eukaryotes) | 3 | https://psort.hgc.jp/helpwww2.html | 2026-12-23 |
| 9 | BioPerl `Bio::Tools::Sigcleave` | 3 | https://raw.githubusercontent.com/bioperl/bioperl-live/master/lib/Bio/Tools/Sigcleave.pm | 2026-12-23 |

### 1.2 Key Evidence Points

1. Score at a candidate site = sum of log-odds weights `ln(count/expect)` over positions −13..+2 (15 columns), natural log — Source 3 (`sigcleave_readSig`, scoring loop).
2. Zero counts are replaced by `1.0e-10` at columns −3 and −1 (a strong penalty) and by `1.0` elsewhere, before the log — Source 3.
3. The single prediction is the argmax of the weight over all positions (`sigcleave`) or over the first 40 positions (von Heijne 1986, Source 7); mature protein starts at that index — Source 3 (`maxweight`/`maxsite`).
4. Cleavage is between positions −1 and +1; +1 is the first residue of the mature protein — Source 2, 4.
5. Acceptance threshold `-minweight` default 3.5 — Source 2. The ≈95% sensitivity/specificity hold for the first 40 positions only (measured, see Evidence).
6. Worked example ACH2_DROME: maximum score 13.739, mature-protein start residue 42 (`LLVLLLLCETVQA` = positions −13..−1) — Source 2; reproduced exactly with the implemented matrix.

### 1.3 Documented Corner Cases

- No intrinsic cutoff: a best site is always reported for in-window sequences; `-minweight` only flags likelihood (Source 2).
- Accuracy ≈75–80% for the cleavage site — heuristic, not exact (Source 2).
- Eukaryotic matrix is the default; prokaryotic matrix is selected by an option (Source 2).

### 1.4 Known Failure Modes / Pitfalls

1. Using log base 10 instead of natural log changes every score — Source 3 uses C `log()` (natural). Verified by reproducing 13.739.
2. Forgetting the −3/−1 zero-count penalty (1.0e-10) inflates scores at sites with absent conserved residues — Source 3.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `PredictSignalPeptide(string, bool, double)` | ProteinMotifFinder | Canonical | von Heijne weight-matrix score + argmax site |
| `PredictSignalPeptide(string, SignalPeptideScanOptions)` | ProteinMotifFinder | Canonical | search range, zero-count rule, threshold |
| `FindSignalPeptideCleavageSites(string, SignalPeptideScanOptions?)` | ProteinMotifFinder | Canonical | all sites at or above the threshold (`sigcleave` report) |
| `BuildWeightMatrix(int[][], double[], double)` | ProteinMotifFinder | Internal | log-odds transform; tested via the public method's exact scores |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Returned `Score` equals the maximum over all candidate sites in the search range of `Σ ln(count/expect)` for positions −13..+2 | Yes | Source 3 |
| INV-2 | `CleavagePosition` (1-based mature start) ∈ [14, len] (positions −13..−1 exist); cleavage is between `CleavagePosition−1` and `CleavagePosition` | Yes | Source 2,3 |
| INV-3 | `IsLikelySignalPeptide` ⇔ `Score ≥ minWeight` (default 3.5) | Yes | Source 2 |
| INV-4 | Result is independent of input letter case | Yes | Implementation upper-cases input |
| INV-5 | Inputs shorter than one full 15-residue window return `null` | Yes | Window requirement (ASSUMPTION-1) |
| INV-6 | `SignalSequence` = residues 1..`CleavagePosition−1`; `WindowSequence` length 15, or 14 when the site is the last residue | Yes | Source 3 window definition |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | ACH2_DROME cleavage position | Full UniProt P17644 sequence | `CleavagePosition == 42` | Source 2 worked example |
| M2 | ACH2_DROME score | Same input | `Score == 13.7390400704164` (±1e-3) | Source 2 + re-derivation |
| M3 | ACH2_DROME signal sequence | Same input | `SignalSequence` = first 41 residues; `WindowSequence == "LLVLLLLCETVQA"` ends at −1=A | Source 2 |
| M4 | Argmax over alternatives | Score of the runner-up site (mature start 39) is strictly lower | site-39 score `12.135…` < 13.739 | Source 2 ordering |
| M5 | IsLikely true | ACH2_DROME | `IsLikelySignalPeptide == true` (13.739 ≥ 3.5) | Source 2 threshold |
| M6 | Null input | `null` sequence | returns `null` | window/precondition |
| M7 | Empty input | `""` | returns `null` | window/precondition |
| M8 | Short input | 14-residue sequence | returns `null` | INV-5 |
| M9 | Minimum-length input | exactly 15 residues | returns non-null (mature starts 14 and 15 scored) | INV-5 |
| M10 | Log-odds formula | Hand-built 15-residue window; expected = Σ of specific matrix cells | `Score` equals the hand-summed log-odds (±1e-9) | Source 3,4 |
| M11 | Hit list = published report | `FindSignalPeptideCleavageSites(ACH2_DROME)` | nine hits: 42/13.739, 39/12.135, 41/10.465, 541/7.360, 343/6.981, 37/5.057, 44/4.026, 540/3.751, 321/3.632 | Source 2, 6 |
| M12 | First 40 positions | ACH2_DROME, `VonHeijne1986` | site 39, 12.135281025149874 | Source 6, 7 |
| M13 | Cytosolic protein C0HMD7 | whole chain vs `VonHeijne1986` | 69 / 6.0806 accepted vs 30 / −0.6855 rejected | Source 6, 7 |
| M14 | Zero-count rule | RNAS7_HUMAN (Q9H1E1, signal 1–28) | 1987 rule: 29 / 6.0788; 1986 rule: 23 / 6.3496 | Source 6, 7 |
| M15 | Prokaryotic matrix value | OMPA_ECOLI (P0A910, signal 1–21) | 22 / 17.006909194440748 (`sigcleave -prokaryote`: 17.007) | Source 6, 8 |
| M16 | Single +2 cells of both matrices | last residue vs `X` | `ln(count/expect)`, including zero → 1 | Source 4 |
| M17 | Window cut at the N-terminus | `AQPDEKR…`, `LLLAADEKR…` | no accepted site; `CleavagePosition ≥ 14` | Source 3 (column definition) |
| M18 | Search range limits | 13, 14, 41, 42, 0, null | null / 14 / 39 / 42 / throws / throws | API contract |
| M19 | `TruncatedWindows` = complete `sigcleave` report | 990 reports of the binary for sequences of 1–45 residues, both matrices | same sites, best site, scores | Source 6 |
| M20 | `TruncatedWindows` list rules | best site truncated / complete / residue 1; off by default | 4, 5, 6 / 15 only / 1, 2; empty | Source 3, 6 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Case-insensitivity | lower vs upper ACH2_DROME | identical `CleavagePosition` and `Score` | INV-4 |
| S2 | minWeight raised above score | ACH2_DROME with `minWeight = 14.0` | `IsLikelySignalPeptide == false`, `Score` unchanged | INV-3 |
| S3 | Prokaryotic matrix selected | `prokaryote: true` on a sequence | scores against `Esig.pro`; result may differ from eukaryotic | Source 2,4 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Non-standard residue | Window containing `X` | no exception; `X` contributes 0 | Source 9 (`sigcleave` rejects X) |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- `ProteinMotifFinder_DomainPrediction_Tests.cs` previously contained signal-peptide tests (M7–M15, S5, S6, C2) built on the prior **fabricated** tripartite scoring (constants 0.95, 0.825; NRegion="MKRLL"; score range [0,1]). These encode invented values and were removed.
- `Properties/ProteinMotifProperties.cs` had `PredictSignalPeptide_CleavagePosition_WithinBounds` asserting `Score ∈ [0,1]` (no longer valid) — removed (replaced by C-bound coverage in the new file).
- `Snapshots/ProteinMotifSnapshotTests.cs` had a `PredictSignalPeptide_Snapshot` referencing the removed `Probability` field — updated to the new record and re-verified.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M10 | ❌ Missing | new canonical file |
| S1–S3 | ❌ Missing | new canonical file |
| C1 | ❌ Missing | new canonical file |
| (old) DomainPrediction signal tests | 🔁 Duplicate / ⚠ Weak | fabricated values — removed |
| (old) Properties score-range test | ⚠ Weak | invalid [0,1] bound — removed |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/ProteinMotifFinder_PredictSignalPeptide_Tests.cs` — all SP-001 cases.
- **Remove:** signal-peptide tests from `ProteinMotifFinder_DomainPrediction_Tests.cs` (DOMAIN-001 keeps only domain tests); the score-range property test from `ProteinMotifProperties.cs`. Update the snapshot test/verified file.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `ProteinMotifFinder_PredictSignalPeptide_Tests.cs` | Canonical SP-001 | 29 |
| `ProteinMotifFinder_DomainPrediction_Tests.cs` | DOMAIN-001 (domains only) | unchanged domain tests |
| `ProteinMotifSnapshotTests.cs` | Snapshot (updated fields) | 1 (signal-peptide snapshot) |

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
| 11 | S1 | ❌ Missing | Implemented | ✅ Done |
| 12 | S2 | ❌ Missing | Implemented | ✅ Done |
| 13 | S3 | ❌ Missing | Implemented | ✅ Done |
| 14 | C1 | ❌ Missing | Implemented | ✅ Done |
| 15 | old signal tests | 🔁/⚠ | Removed from DOMAIN-001 / Properties / snapshot updated | ✅ Done |

**Total items:** 15
**✅ Done:** 15 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ | Exact value |
| M2 | ✅ | Exact value (±1e-3) |
| M3 | ✅ | Exact strings |
| M4 | ✅ | Strict inequality vs known runner-up |
| M5 | ✅ | Boolean |
| M6 | ✅ | null |
| M7 | ✅ | null |
| M8 | ✅ | null |
| M9 | ✅ | non-null |
| M10 | ✅ | Hand-summed log-odds |
| S1 | ✅ | Case invariance |
| S2 | ✅ | Threshold boolean |
| S3 | ✅ | Prokaryotic distinct |
| C1 | ✅ | No-throw, X contributes 0 |

| M11–M20 | ✅ | Added 2026-12-23, values from the `sigcleave` binary and the oracle script |

Total in-scope cases: 24. ✅ count: 24.

---

## 6. Assumption Register

**Total assumptions:** 1

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Minimum input length = one full 15-residue window; shorter inputs return `null` | INV-5, M8, M9 |

---

## 7. Open Questions / Decisions

1. **Decision:** The record was redesigned to the honest weight-matrix model (`CleavagePosition`, `Score`, `SignalSequence`, `WindowSequence`, `IsLikelySignalPeptide`), replacing the prior fabricated n/h/c tripartite fields. The MCP `SignalPeptideResult` and tool signature were updated accordingly (in-scope conformance correction).
2. **Decision:** Prior block resolved — the von Heijne (1986) matrix and the deterministic argmax selection model were retrieved in text from the EMBOSS reference implementation (data files + source) and the worked example reproduced exactly (13.739).
3. **Decision (2026-12-23):** sites with fewer than 13 upstream residues are not scored. Previously their truncated windows skipped the −3/−1 penalties, so e.g. `AQPDEKR…` was accepted as a one-residue signal peptide. `sigcleave` shifts such windows to column −13 instead, which does not measure a cleavage site either. `SignalPeptideScanOptions.TruncatedWindows` (off by default) scores them as `sigcleave` does.
4. **Decision (2026-12-23):** the default stays the whole-chain scan of the reference program; the original first-40 procedure is `SignalPeptideScanOptions.VonHeijne1986`.
