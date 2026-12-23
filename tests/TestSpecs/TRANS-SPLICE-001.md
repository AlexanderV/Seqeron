# Test Specification: TRANS-SPLICE-001

**Test Unit ID:** TRANS-SPLICE-001
**Area:** Transcriptome
**Algorithm:** Alternative Splicing — Event Classification and Percent-Spliced-In (PSI)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Wang et al. (2008), Nature 456(7221):470–476 | 1 | https://doi.org/10.1038/nature07509 | 2026-06-13 |
| 2 | BMC Bioinformatics 13(Suppl 6):S11 (PSI definition) | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC3330053/ | 2026-06-13 |
| 3 | Shen et al. (2014) rMATS, PNAS 111(51):E5593 | 1 / 3 | https://pmc.ncbi.nlm.nih.gov/articles/PMC4280593/ | 2026-06-13 |
| 4 | rMATS project docs (event types) | 3 | https://rmats.sourceforge.io/ | 2026-06-13 |
| 5 | Trincado et al. (2018) SUPPA2 | 3 | https://pubmed.ncbi.nlm.nih.gov/29571299/ | 2026-06-13 |

### 1.2 Key Evidence Points

1. PSI = inclusion / (inclusion + exclusion); μ̃ = γᵢ/(γᵢ+γₑ) — Source 2.
2. rMATS length-normalized PSI: ψ̂ = (I/lᵢ)/(I/lᵢ + S/lₛ) — Source 3.
3. Five canonical AS event classes: skipped exon (SE), intron retention (RI), alternative 5′ splice site (A5SS), alternative 3′ splice site (A3SS), mutually exclusive exons (MXE) — Sources 1, 4.
4. Inclusion reads = exon body / junctions to adjacent exons; exclusion reads = junction between the two adjacent constitutive exons skipping the exon — Sources 2, 5.
5. An AS event is defined relative to two isoforms of one gene that differ in exon structure — Source 1.

### 1.3 Documented Corner Cases

- 0/0 (no supporting reads) → PSI undefined (Source 2, pseudo-count rationale).
- S=0 → PSI=1; I=0 → PSI=0 (direct from Ψ=I/(I+S)).
- lᵢ ≠ lₛ → normalized and unnormalized PSI differ (Source 3).
- Fewer than two isoforms for a gene → no event possible (Source 1).

### 1.4 Known Failure Modes / Pitfalls

1. Dividing by zero when an event has no supporting reads — Source 2.
2. Ignoring effective-length normalization biases PSI toward the longer isoform — Source 3.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `CalculatePSI(inclusionReads, exclusionReads, inclusionEffectiveLength?, exclusionEffectiveLength?)` | TranscriptomeAnalyzer | Canonical | Ψ=I/(I+S); rMATS length-normalized when both lengths > 0 |
| `FindAlternativeSplicingEvents(isoforms)` | TranscriptomeAnalyzer | Canonical | SUPPA strict events, 7 classes, transcripts and Ψ |
| `DetectAlternativeSplicing(isoforms)` | TranscriptomeAnalyzer | Delegate | short record of the same events |
| `CalculateEventPSI(event, expression)` | TranscriptomeAnalyzer | Canonical | SUPPA psiPerEvent |
| `TestDifferentialSplicing(events, minimumDeltaPsi, window)` | TranscriptomeAnalyzer | Canonical | SUPPA2 diffSplice, empirical |
| `FindAlternativeSplicingEvents(isoforms, Variable, tolerance)` | TranscriptomeAnalyzer | Canonical | SUPPA variable boundaries |
| `TestDifferentialSplicingByRank` | TranscriptomeAnalyzer | Canonical | SUPPA2 diffSplice, classical |
| `TestDifferentialSplicingByLikelihoodRatio` | TranscriptomeAnalyzer | Canonical | model of Shen et al. 2014 |
| `TestIsoformSwitching` | TranscriptomeAnalyzer | Canonical | SUPPA2 transcript usage |
| `StatisticsHelper.MannWhitneyUTest`, `.WilcoxonSignedRankTest` | StatisticsHelper | Canonical | scipy |
| `FindSkippedExonEvents` (2 overloads) | TranscriptomeAnalyzer | Delegate | `CalculatePSI` per exon |
| `DetectDifferentialSplicing`, `FindDominantIsoforms`, `DetectIsoformSwitching` | TranscriptomeAnalyzer | Canonical | effect-size filters |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | 0 ≤ PSI ≤ 1 for non-negative I,S with I+S>0 | Yes | Source 2 (part/whole ratio) |
| INV-2 | I+S=0 ⇒ PSI is NaN (undefined) | Yes | Source 2 |
| INV-3 | S=0,I>0 ⇒ PSI=1 ; I=0,S>0 ⇒ PSI=0 | Yes | Source 2 |
| INV-4 | length-normalized PSI uses ψ̂=(I/lᵢ)/(I/lᵢ+S/lₛ) when lᵢ,lₛ>0 | Yes | Source 3 |
| INV-5 | a detected event references two isoforms of the same gene differing in structure | Yes | Source 1 |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | PSI read-count ratio | I=80,S=20 | 0.80 | Source 2; Source 5 |
| M2 | PSI length-normalized | I=80,S=20,lᵢ=200,lₛ=100 | 0.6666666667 | Source 3 |
| M3 | PSI full inclusion | I=50,S=0 | 1.0 | Source 2 (INV-3) |
| M4 | PSI full exclusion | I=0,S=40 | 0.0 | Source 2 (INV-3) |
| M5 | PSI undefined | I=0,S=0 | NaN | Source 2 (INV-2) |
| M6 | Classify SkippedExon | A=(1,100),(200,300),(400,500); B=(1,100),(400,500) | one event, SkippedExon | Source 1 |
| M7 | Classify RetainedIntron | A=(1,100),(200,300); B=(1,300) | one event, RetainedIntron | Source 1 |
| M8 | Classify AlternativeFivePrimeSS | A=(1,100),(200,300),(400,500); B=(1,100),(200,350),(400,500) | one event, AlternativeFivePrimeSS (shared START 200, different END 300/350 ⇒ alternative donor ⇒ A5SS) | Source 1; Source 4 (rMATS) |
| M9 | Classify AlternativeThreePrimeSS | A=(1,100),(200,300); B=(1,100),(150,300) | one event, AlternativeThreePrimeSS (shared END 300, different START 200/150 ⇒ alternative acceptor ⇒ A3SS) | Source 1; Source 4 (rMATS) |
| M10 | Classify MutuallyExclusiveExons | A=(1,100),(200,300),(500,600); B=(1,100),(350,400),(500,600) | one event, MutuallyExclusiveExons | Source 1 |

**Added 2026-12-23** (`TranscriptomeAnalyzer_SplicingEvents_Tests.cs`; expected values from the SUPPA code, see Evidence):

| ID | Test Case | Expected Outcome | Evidence |
|----|-----------|------------------|----------|
| M11 | 7-isoform locus, + strand | the 11 SUPPA events with transcripts and Ψ | SUPPA `event.py` |
| M12 | same locus, − strand | A5/A3 and AF/AL swapped | SUPPA `event.py` |
| M13 | two differences in one pair | both events | SUPPA `event.py` |
| M14 | same event in several pairs | reported once | SUPPA `event.py` |
| M15 | other transcript end or start in a terminal exon; two exons skipped | no event | SUPPA; rMATS columns |
| M16 | MXE with different flanks, equal sum | no event | definition; SUPPA defect |
| M17 | isoforms on other strand or sequence | not compared | SUPPA gene model |
| M18 | per-sample Ψ of an event | 0.75; NaN for zero or missing expression | SUPPA `psiCalculator.py` |
| M19 | 12 events, 3 + 3 replicates | ΔΨ, p, adjusted p of SUPPA2 | SUPPA `diff_tools.py` |
| M20 | event without expression or Ψ | NaN, others unchanged | SUPPA `diff_tools.py` |
| M21 | effective lengths per exon | 80/2 vs 40/1 → 0.5 | rMATS formula |
| M22 | invalid counts, Ψ, expression, thresholds, strand, exon | throw | contract |
| M23 | equal or undefined Ψ at threshold 0 | not reported | contract |
| M24 | isoform fractions of three isoforms | largest fall a, largest rise c, score 1.1 | definition of the isoform fraction |
| M25 | 7-isoform locus, variable boundaries, tolerance 20 | the 15 SUPPA events | SUPPA `var_event.py` |
| M26 | three neighbouring SE events, tolerance 5 and 10 | direct neighbours merged only | SUPPA `var_event.py`, documented difference |
| M27 | rank test: unpaired, paired, median, missing values | ΔΨ, p, adjusted p of SUPPA2 | SUPPA `diff_tools.py`, scipy |
| M28 | Mann-Whitney and Wilcoxon: exact, ties, zeros, large samples | scipy p-values | scipy 1.18.1 |
| M29 | isoform switches of 7 genes, 3 + 3 replicates | SUPPA2 transcript usage p-values | SUPPA `diff_tools.py` |
| M30 | likelihood-ratio test, unpaired and paired | means, deviations, statistic, p | `splice_lrt_oracle.py` (scipy), lme4 |
| M31 | one replicate against one | binomial likelihood ratio | closed form |
| M32 | likelihood-ratio test: threshold, swapped conditions or forms, empty and extreme counts | p rises to 1; same p; finite | model |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | PSI bounds invariant | varied I,S>0 | 0 ≤ PSI ≤ 1 | INV-1 |
| S2 | fewer than two isoforms | single isoform for a gene | no event | INV-5 (Source 1) |
| S3 | identical isoforms | A==B exons | no event | no structural difference |
| S4 | null/empty isoforms input | null or empty enumerable | empty result | contract |
| S5 | negative reads | I<0 or S<0 | ArgumentOutOfRangeException | contract (counts non-negative) |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | partial length params | only one effective length > 0 | falls back to unnormalized ratio | ASSUMPTION 1 |

---

## 5. Audit of Existing Tests

Sections 5.1 to 5.6 record the first version of 2026-06; M11–M32 were added on 2026-12-23 and are covered too.

### 5.1 Discovery Summary

- No existing tests for `CalculatePSI` or `DetectAlternativeSplicing` (neither method existed before this unit). Sibling file `TranscriptomeAnalyzer_ExpressionQuantification_Tests.cs` confirms conventions. `FindSkippedExonEvents`, `DetectDifferentialSplicing`, `FindDominantIsoforms` and `DetectIsoformSwitching` joined the unit on 2026-12-23.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ✅ Covered | implemented |
| M2 | ✅ Covered | implemented |
| M3 | ✅ Covered | implemented |
| M4 | ✅ Covered | implemented |
| M5 | ✅ Covered | implemented |
| M6 | ✅ Covered | implemented |
| M7 | ✅ Covered | implemented |
| M8 | ✅ Covered | implemented |
| M9 | ✅ Covered | implemented |
| M10 | ✅ Covered | implemented |
| S1 | ✅ Covered | implemented |
| S2 | ✅ Covered | implemented |
| S3 | ✅ Covered | implemented |
| S4 | ✅ Covered | implemented |
| S5 | ✅ Covered | implemented |
| C1 | ✅ Covered | implemented |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/TranscriptomeAnalyzer_AlternativeSplicing_Tests.cs`.
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| TranscriptomeAnalyzer_AlternativeSplicing_Tests.cs | canonical TRANS-SPLICE-001 fixture | 16 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | implemented | ✅ Done |
| 2 | M2 | ❌ Missing | implemented | ✅ Done |
| 3 | M3 | ❌ Missing | implemented | ✅ Done |
| 4 | M4 | ❌ Missing | implemented | ✅ Done |
| 5 | M5 | ❌ Missing | implemented | ✅ Done |
| 6 | M6 | ❌ Missing | implemented | ✅ Done |
| 7 | M7 | ❌ Missing | implemented | ✅ Done |
| 8 | M8 | ❌ Missing | implemented | ✅ Done |
| 9 | M9 | ❌ Missing | implemented | ✅ Done |
| 10 | M10 | ❌ Missing | implemented | ✅ Done |
| 11 | S1 | ❌ Missing | implemented | ✅ Done |
| 12 | S2 | ❌ Missing | implemented | ✅ Done |
| 13 | S3 | ❌ Missing | implemented | ✅ Done |
| 14 | S4 | ❌ Missing | implemented | ✅ Done |
| 15 | S5 | ❌ Missing | implemented | ✅ Done |
| 16 | C1 | ❌ Missing | implemented | ✅ Done |

**Total items:** 16
**✅ Done:** 16 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ | exact value 0.80 |
| M2 | ✅ | exact value 0.6666666667 (rMATS) |
| M3 | ✅ | 1.0 |
| M4 | ✅ | 0.0 |
| M5 | ✅ | NaN |
| M6 | ✅ | SkippedExon |
| M7 | ✅ | RetainedIntron |
| M8 | ✅ | AlternativeFivePrimeSS (shared start, different end = alternative donor) |
| M9 | ✅ | AlternativeThreePrimeSS (shared end, different start = alternative acceptor) |
| M10 | ✅ | MutuallyExclusiveExons |
| S1 | ✅ | bounds invariant |
| S2 | ✅ | no event for single isoform |
| S3 | ✅ | no event for identical isoforms |
| S4 | ✅ | null/empty → empty |
| S5 | ✅ | ArgumentOutOfRangeException |
| C1 | ✅ | partial length → unnormalized |

**Total in-scope cases:** 16 | **✅:** 16

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Length normalization is opt-in (both effective lengths > 0 switch to rMATS form); both forms source-backed | M2, C1 |
| 2 | Exon coordinates lie on the forward axis; strand is given by the isoform (default +) | M6–M17 |

---

## 7. Open Questions / Decisions

1. None. Both PSI forms and the five-class taxonomy are fully source-backed; the default (unnormalized) form matches the most widely cited definition.
2. 2026-12-23: M8 formerly used a terminal exon with two ends, which is an alternative polyadenylation site, not an A5SS; a flanking exon was added.
