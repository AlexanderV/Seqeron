# Test Specification: ONCO-HLA-001

**Test Unit ID:** ONCO-HLA-001
**Area:** Oncology
**Algorithm:** HLA allele nomenclature parsing/validation + allele-specific HLA LOH (LOHHLA) classification
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | WHO Nomenclature Committee — Naming Alleles (IPD-IMGT/HLA) | 2 | https://hla.alleles.org/pages/nomenclature/naming_alleles/ | 2026-06-15 |
| 2 | Marsh SGE et al. (2010), Nomenclature for factors of the HLA system, Tissue Antigens 75(4):291–455 | 1 | https://onlinelibrary.wiley.com/doi/abs/10.1111/j.1399-0039.2010.01466.x | 2026-06-15 |
| 3 | McGranahan N et al. (2017), Allele-Specific HLA Loss…, Cell 171(6):1259–1271 (LOHHLA) | 1 | https://pmc.ncbi.nlm.nih.gov/articles/PMC5720478/ | 2026-06-15 |
| 4 | mskcc/lohhla — LOHHLAscript.R (reference impl) | 3 | https://raw.githubusercontent.com/mskcc/lohhla/master/LOHHLAscript.R | 2026-06-15 |

### 1.2 Key Evidence Points

1. HLA allele name = `HLA-<Gene>*F1:F2[:F3[:F4]][suffix]`; gene separated by `*`, fields by colons — Source 1, 2.
2. F1 = type/allele group; F2 = specific HLA protein/subtype; F3 = synonymous coding substitutions; F4 = non-coding differences — Source 1.
3. Minimum is two fields ("all alleles receive at least a four digit name … the first two sets of digits"); maximum four — Source 1, 2.
4. Optional trailing expression suffix ∈ {N, L, S, C, A, Q} — Source 1.
5. HLA LOH: an HLA allele with copy number **< 0.5** is "subject to loss, … indicative of LOH" — Source 3 (verbatim).
6. To avoid over-calling LOH, allelic imbalance must be significant: paired Student's t-test **p < 0.01** — Source 3 (verbatim), confirmed by paired `t.test(..., paired=TRUE)` in Source 4.

### 1.3 Documented Corner Cases

- Single-field name (`HLA-A*02`) is incomplete → invalid (two-field minimum) — Source 1, 2.
- Five+ fields → invalid (four-field maximum) — Source 1, 2.
- Trailing letter outside {N,L,S,C,A,Q} → invalid — Source 1.
- Raw allele CN < 0.5 but imbalance p ≥ 0.01 → NOT LOH (over-calling guard) — Source 3.
- Both alleles CN ≥ 0.5 → heterozygous retained, no LOH — Source 3.

### 1.4 Known Failure Modes / Pitfalls

1. Over-calling LOH from copy-number noise without the imbalance significance guard — Source 3.
2. Treating `HLA-A*02` (one field) as a complete allele — Source 1.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `ParseHlaAllele(string)` | OncologyAnalyzer | Canonical | Parse + validate WHO HLA nomenclature into gene/fields/suffix. |
| `TryParseHlaAllele(string, out HlaAllele)` | OncologyAnalyzer | Delegate | Non-throwing wrapper over `ParseHlaAllele`. |
| `ParseHlaAlleleGroup(string)` / `TryParseHlaAlleleGroup` | OncologyAnalyzer | Canonical | P and G group codes. |
| `FindHlaMismatchSites(AlignmentResult)` | OncologyAnalyzer | Canonical | LOHHLA step 3: differing positions of the two alleles. |
| `CountHlaUniqueReads(reads, positions)` | OncologyAnalyzer | Canonical | LOHHLA step 3: each read counted once. |
| `EstimateHlaAlleleLoss(...)` | OncologyAnalyzer | Canonical | LOHHLA steps 3–5 from coverage. |
| `DetectHlaLoh(HlaAlleleCopyNumber)` | OncologyAnalyzer | Canonical | LOHHLA classification from per-allele CN + imbalance p. |
| `StudentTQuantile(p, df)` | StatisticsHelper | Helper | R `qt`; used for the 95 % intervals. |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | A parsed allele has 2 ≤ field count ≤ 4 (1–4 for MICA, MICB, HFE) | Yes | Source 1, 2 |
| INV-2 | Parsed gene + reconstructed `HLA-...` name round-trips the normalized input | Yes | Source 1 |
| INV-3 | HLA LOH is called ⇔ (exactly one allele CN < 0.5) ∧ (imbalance p < 0.01) | Yes | Source 3 |
| INV-4 | When LOH is called, the lost allele is the one with CN < 0.5 | Yes | Source 3 |
| INV-5 | Copy-number boundary is strict: CN = 0.5 is retained, p = 0.01 is not significant | Yes | Source 3 (verbatim `< 0.5`, `p < 0.01`) |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Parse two-field | `HLA-A*02:01` | Gene A, F1=02, F2=01, no F3/F4/suffix | Source 1, 2 |
| M2 | Parse three-field | `HLA-B*07:02:01` | Gene B, F1=07, F2=02, F3=01 | Source 1 |
| M3 | Parse four-field | `HLA-C*07:02:01:03` | Gene C, fields 07/02/01/03 | Source 1 |
| M4 | Parse with suffix | `HLA-A*24:02:01:02L` | fields 24/02/01/02, suffix L (Low) | Source 1 |
| M5 | Prefix left out | one name of each of the 41 `HLA-` genes, e.g. `A*01:01:01:02N` | equals the prefixed name; `Name` has `HLA-` | IPD-IMGT/HLA 3.66.0 `Allelelist.txt` |
| M5b | No prefix, not a database gene, or malformed | `CYP2D6*04:01`, `ZZ*01:01`, `DRB*01:01`, `Cw*07:02`, `A*02`, `A*2:01`, `A*02:01X` | throws FormatException | Source 1, 2; release gene list |
| M6 | Reject single field | `HLA-A*02` | throws FormatException (two-field min) | Source 1, 2 |
| M7 | Reject five fields | `HLA-A*02:01:01:01:01` | throws FormatException (four-field max) | Source 1, 2 |
| M8 | Reject bad suffix | `HLA-A*02:01X` | throws FormatException (X∉{N,L,S,C,A,Q}) | Source 1 |
| M9 | LOH — lose allele 2 | CN(1.8, 0.30), p=0.001 | LOH=true, lost=Allele2 | Source 3 |
| M10 | LOH — lose allele 1 | CN(0.10, 1.50), p=0.0005 | LOH=true, lost=Allele1 | Source 3 |
| M11 | No LOH — both retained | CN(1.10, 0.90), p=0.30 | LOH=false | Source 3 |
| M12 | No LOH — imbalance guard | CN(1.60, 0.40), p=0.05 | LOH=false (p ≥ 0.01) | Source 3 |
| M13 | Boundary CN = 0.5 | CN(1.50, 0.50), p=0.001 | LOH=false (0.5 not < 0.5) | Source 3 |
| M14 | Boundary p = 0.01 | CN(1.70, 0.40), p=0.01 | LOH=false (0.01 not < 0.01) | Source 3 |
| M15 | Padding of fields | `A*2:01`, `A*02:1`, `A*002:01`, `A*02:00`, `A*0201` / `DPB1*104:01` | FormatException / valid | Source 2, IPD-IMGT/HLA 3.66.0 |
| M16 | Gene symbol | `1`, `A B`, `HLA-A`, `Ω`, `Cw` | FormatException | Source 1 (April 2010 update) |
| M17 | MICA, MICB, HFE, TAP names | `MICA*005`, `TAP1*01:01`, `hla-mica*008:01` | valid, `Name` without prefix | IPD-IMGT/HLA 3.66.0 |
| M18 | Value equality | two parses of one name | equal, same hash | record semantics |
| M19 | Group codes | `A*01:01P`, `A*01:01:01G` and malformed | parsed / FormatException | P Groups, G Groups pages |
| M19b | Group codes without prefix | `A*01:01P`, `DRB1*01:01P`, `A*01:01:01G`, `DPB1*01:01:01G` | equals the prefixed code | `hla_nom_p.txt`, `hla_nom_g.txt` 3.66.0 |
| M20 | Coverage estimate, 6 synthetic loci | copy numbers + CI, p values, logR, LOH | relative error ≤ 1e-11 | Source 4 run in R (`hla_lohhla_oracle.R`) |
| M21 | Per-bin median option | `HlaBinSummary.SiteMedian` | same oracle | Source 3, step 5 |
| M22 | Mismatch sites | affine local alignments, gapped and trimmed | (7,7) (20,20) (21,20) (36,34); (12,9) | Source 4 + Biostrings |
| M23 | Unique reads | 9 reads, 4 positions | 2, 2, 1, 0 | bedtools |
| M24 | t quantile | 10 (p, df) pairs | R `qt` | R 4.3.3 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | TryParse valid | `HLA-A*02:01` | returns true, populated allele | Delegate smoke |
| S2 | TryParse invalid | `bad` | returns false, default allele | Delegate smoke |
| S3 | Null/empty parse | null / "" / "   " | throws ArgumentException-family | Validation |
| S4 | Negative raw CN | CN(2.43, −0.218), p=2.6e-39 | LOH, lost Allele2 | LOHHLA output; replaces the former "throws" expectation, which rejected the clearest losses |
| S4b | Non-finite CN | NaN, ±∞ | throws ArgumentException | Validation |
| S6 | Not assessable loci, warnings, options, depths | homozygous, uncovered, invalid | reason / warning / ArgumentException | Source 4 |
| S7 | No purity/ploidy; short constant locus; swapped alleles | | imbalance only; CN without p; swapped result | Source 4, formulas |
| S5 | p out of [0,1] | CN(1,0.3), p=1.5 | throws ArgumentException | Validation |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Both alleles < 0.5 | CN(0.20, 0.30), p=0.001 | LOH=false, `Both` | ASSUMPTION row |
| C1b | Both alleles < 0.5, no significant imbalance | CN(0.20, 0.20), p = 0.01, 0.05, 1 | LOH=false, `Both`, imbalance flag false | ASSUMPTION row |
| C2 | Lowercase gene normalized | `hla-a*02:01` | Gene A (uppercased) | Normalization |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing tests for HLA nomenclature parsing or HLA allele-specific LOH. The only LOH tests in the suite (`OncologyAnalyzer_DetectLOH_Tests.cs`) cover genome-wide HRD-LOH (ONCO-LOH-001), a different algorithm (segment-based scarHRD), not allele-specific HLA LOH. No `HlaTyper` class exists; the checklist's `TypeHLA(bamFile)` caller is out of scope (no retrievable, well-defined behavior without a trained HLA genotyping model / reference DB).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M14 | ❌ Missing | New unit; no prior tests. |
| S1–S5 | ❌ Missing | New unit. |
| C1–C2 | ❌ Missing | New unit. |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/OncologyAnalyzer_HlaAnalysis_Tests.cs` — all parsing + LOH tests for this unit.
- **Remove:** none (no pre-existing HLA tests).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `OncologyAnalyzer_HlaAnalysis_Tests.cs` | Nomenclature and LOH rule | see file |
| `OncologyAnalyzer_HlaAlleleLoss_Tests.cs` | LOHHLA steps 3–5 from coverage | see file |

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
| 11 | M11 | ❌ Missing | Implemented | ✅ Done |
| 12 | M12 | ❌ Missing | Implemented | ✅ Done |
| 13 | M13 | ❌ Missing | Implemented | ✅ Done |
| 14 | M14 | ❌ Missing | Implemented | ✅ Done |
| 15 | S1 | ❌ Missing | Implemented | ✅ Done |
| 16 | S2 | ❌ Missing | Implemented | ✅ Done |
| 17 | S3 | ❌ Missing | Implemented | ✅ Done |
| 18 | S4 | ❌ Missing | Implemented | ✅ Done |
| 19 | S5 | ❌ Missing | Implemented | ✅ Done |
| 20 | C1 | ❌ Missing | Implemented | ✅ Done |
| 21 | C2 | ❌ Missing | Implemented | ✅ Done |

**Total items:** 21
**✅ Done:** 21 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1–M14 | ✅ Covered | Evidence-based exact assertions. |
| S1–S5 | ✅ Covered | Delegate smoke + validation. |
| C1–C2 | ✅ Covered | Assumption boundary + normalization. |

---

## 6. Assumption Register

**Total assumptions:** 1

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Both alleles CN < 0.5 → reported as homozygous loss (`HlaLostAllele.Both`) at any p value, not as allele-specific LOH. The source defines a lost allele by CN < 0.5 and uses p < 0.01 only to avoid over-calling LOH; `AllelicImbalanceSignificant` reports the p test. | C1, C1b |

---

## 7. Open Questions / Decisions

1. The checklist by-area definition lists `HlaTyper.TypeHLA(bamFile)` (a full HLA genotyping caller). That caller requires a trained model / IPD-IMGT/HLA reference allele database whose behavior is not retrievable as an exact specification; fabricating it would violate the evidence-first policy. Per the "external evidence wins" rule, this unit instead implements the two retrievable, formally-specified pieces (nomenclature parsing per WHO; allele-specific HLA LOH per LOHHLA). Conflict recorded; checklist canonical-method note updated accordingly.
