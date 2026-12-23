# Test Specification: ONCO-NEO-001

**Test Unit ID:** ONCO-NEO-001
**Area:** Oncology
**Algorithm:** Neoantigen Candidate Peptide Window Generation (somatic missense mutation)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Hundal et al. (2020), pVACtools, Cancer Immunol Res 8(3):409–420 | 1 | https://doi.org/10.1158/2326-6066.CIR-19-0401 | 2026-06-14 |
| 2 | Li et al. (2020), ProGeo-neo, BMC Med Genomics 13:52 | 1 | https://doi.org/10.1186/s12920-020-0683-4 | 2026-06-14 |
| 3 | Jurtz et al. (2017), NetMHCpan-4.0, J Immunol 199(9):3360–3368 | 1 | https://doi.org/10.4049/jimmunol.1700893 | 2026-06-14 |
| 4 | NetMHCpan-4.1 web service (DTU) | 3 | https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/ | 2026-06-14 |
| 5 | Wells et al. (2020), TESLA, Cell 183(3):818–834 | 1 | https://doi.org/10.1016/j.cell.2020.09.015 | 2026-06-14 |
| 6 | pVACtools source (pvactools 7.1.7 = griffithlab/pVACtools master): `lib/fasta_generator.py`, `run_utils.py`, `pipeline.py`, `output_parser.py` | 3 | https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/lib/fasta_generator.py ; https://files.pythonhosted.org/packages/20/9a/c612047dee2e8c678e960882a46e3d01bad4a58500d643fcd530e37650f3/pvactools-7.1.7-py3-none-any.whl | 2026-12-23 |

### 1.2 Key Evidence Points

1. Class I candidate peptides are 8–11-mers — "8–11-mer for Class I MHC" — Hundal et al. (2020); class I benchmark "lengths 8-11" — pVACtools docs.
2. Candidate peptides are built by centring the substitution with flanks "on each side" of the mutation (21-mer, 10 flanks each side) and extracting the windows that overlap the mutated residue — Li et al. (2020).
3. Each mutant peptide is paired with the wild-type peptide at the same coordinates (the agretope); the two differ only at the substituted residue — Wells et al. (2020) DAI; Hundal et al. (2020).
4. Length 9 is the dominant class I ligand length but enumeration spans 8–11 because length preference varies by allele — NetMHCpan-4.1 service.
5. pVACseq builds one (2k−1)-residue window per epitope length (`pipeline.py` l.285, `fasta_generator.py` l.70-96), trims one non-standard residue from each end of the wild-type and mutant window and skips the length if one is left inside (l.272-286), and skips the length when every mutant k-mer of the window already occurs in the wild-type window (l.288-292); a trimmed window shorter than k is skipped (l.297-298) — pVACtools source.

### 1.3 Documented Corner Cases

- Low-complexity repeats: a length whose mutant k-mers all occur in the local wild-type window yields nothing (`AGGGGGGGGAGGG`, A10G: k = 8 dropped, k = 9–13 kept) — pVACseq `fasta_generator.py` l.288-292.
- Non-standard residues (`X`, `U`, `*`, `B`, `Z`, `J`, `O`, lower case) in the protein: one trimmed at each window end, otherwise the length is dropped — l.272-286; such residues never reach a returned peptide.
- `mutantResidue` must be a standard residue or `*`; anything else is rejected (pVACseq would treat `X` like a stop; see the Evidence).

- Mutation near a terminus: fewer than k windows of length k exist; only the windows that fit while spanning the mutation are produced (pVACtools centres / ProGeo-neo builds 21-mer "if possible").
- Variant producing no amino-acid change: no candidate peptide (only protein-altering variants — pVACtools).
- Length outside 8–11: outside the class I canonical band (NetMHCpan).

### 1.4 Known Failure Modes / Pitfalls

1. Off-by-one in window enumeration (missing the window ending exactly at the mutation, or one past the end) — derived from the spanning definition.
2. Treating a non-substitution (mutant == wild-type) as a neoantigen — would emit identical mutant/WT peptides; rejected as invalid input.

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `GenerateNeoantigenPeptides(wildTypeProtein, mutantResidue, mutationPosition, minLength, maxLength)` | OncologyAnalyzer | **Canonical** | Window enumeration + agretope pairing |

> Binding-affinity scoring (`ScoreNeoantigens` / IC50) is intentionally NOT implemented in this unit
> (caller-supplied / ONCO-MHC-001) — see Evidence Assumption 2.

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Every returned peptide has `Length` in `[minLength, maxLength]` and 8–14 by default | Yes | Hundal (2020) |
| INV-2 | Every peptide spans the mutation: `0 ≤ MutationOffset < Length` and `StartPosition + MutationOffset == mutationPosition` | Yes | Li (2020) |
| INV-3 | `MutantPeptide` and `WildTypePeptide` have equal length and differ at exactly one index — the `MutationOffset` | Yes | Wells (2020); Hundal (2020) |
| INV-4 | `MutantPeptide[MutationOffset]` == mutant residue; `WildTypePeptide[MutationOffset]` == original wild-type residue | Yes | Wells (2020) |
| INV-5 | For length k with the mutation ≥ k−1 residues from both ends, exactly k windows of length k are produced (unless INV-8 drops the length: repeats / non-standard residues) | Yes | windowing definition (Li 2020) |
| INV-6 | Peptides are ordered by length ascending, then start position ascending; count never exceeds Σ k over the range | Yes | implementation contract |
| INV-7 | Every returned peptide (mutant and wild type) consists of the 20 standard residues only | Yes | pVACseq `supported_amino_acids()` (run_utils.py l.172-173) |
| INV-8 | Per length the result is all-or-nothing with respect to the no-novel-epitope rule: if any spanning mutant k-mer is absent from the wild-type window, all spanning windows of that length (inside the trimmed windows) are returned; otherwise none | Yes | `fasta_generator.py` l.288-292 |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

Protein `MKTAYIAKQRSTVWLNDEFGH` (L=21), missense `Y5C` unless stated.

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Interior k=9 window count | One length, interior mutation | exactly 9 windows? No — p=5 is < k−1 from start, so 5 windows; start positions 1..5; each spans position 5 | Li (2020) windowing |
| M2 | Default range total | k=8..14 (default), Y5C | 35 peptides total (5 per length) | NetMHCpan-4.1 8–14; Li (2020) |
| M3 | Mutant/WT pairing | First 8-mer window | mutant `MKTACIAK`, WT `MKTAYIAK`, offset 4, differ only at index 4 (C vs Y) | Wells (2020); Hundal (2020) |
| M4 | All windows span mutation | every peptide in default result | `StartPosition + MutationOffset == 5`; `MutantPeptide[offset]=='C'`, `WildTypePeptide[offset]=='Y'` | Li (2020); Wells (2020) |
| M5 | Fully interior k=9 count | mutation `V10A` (p=10) so ≥ k−1 from both ends, k=9 | exactly 9 windows of length 9 | Li (2020); INV-5 |
| M6 | Terminal mutation truncation | `M1V` (p=1), k=9 | exactly 1 window: mutant `VKTAYIAKQ`, WT `MKTAYIAKQ`, start 1, offset 0 | ProGeo-neo "if possible" |
| M7 | C-terminal mutation | `H21R` (p=21), k=8 | exactly 1 window ending at 21: start 14, mutant ends `…NDEFGR`, offset 7 | ProGeo-neo "if possible" |

| R1 | pVACseq cross-check, C-terminal clamp | `E18K`, k=9 | starts 10–13; MT `RSTVWLNDK`,`STVWLNDKF`,`TVWLNDKFG`,`VWLNDKFGH`; WT with E | pVACtools source (fasta_generator/output_parser) |
| R2 | pVACseq default lengths | `Y5C`, maxLength 11 | 20 peptides | pVACtools `--class-i-epitope-length 8,9,10,11` |
| R3 | Stop-gain | `Y5*`, `V13*` (k=9), `H21*` (k=8) | empty result | pVACtools fasta_generator stop truncation |
| R4 | No novel epitope, repeat | `AGGGGGGGGAGGG` A10G, k=8..13 | k=8 empty; k=9..13 → 4+4+3+2+1 rows (exact strings in the test) | `fasta_generator.py` l.288-292, oracle |
| R5 | No novel epitope, period-2 repeat | `AGACACACACACACACAC` G2C, k=8..16 | k=8..15 empty; k=16 → 2 rows | same |
| R6 | Reversion in a run is not dropped | `AAAAAAAAGAAAAAAAA` G9A, k=6..7 | all spanning windows returned (6+7 rows) | same (window 2k−1 splits the run) |
| R7 | Non-standard residue inside the window | `X` / `U` / lower case inside; `X` beyond the window of the shorter k only | that length empty; shorter lengths unchanged | l.272-286 |
| R8 | Non-standard residue at the window end | leading `U`, trailing `X`, trailing `*`, leading lower case | one residue trimmed; windows containing it are not returned | l.273-276 |
| R9 | Two non-standard residues at one end; trimmed window shorter than k | `UUKTAY…`; `UKTAYIAK` k=8 | empty | l.277-286, l.297-298 |
| R10 | Wild-type X at the mutated end residue | `XKTAY…` X1C, `…FGX` X21C, k=8 | empty (no scorable agretope; pVACseq's own parser breaks) | documented divergence |
| R11 | `mutantResidue` alphabet | all 20 standard residues accepted; `X U B Z J O`, lower case, digits, space, `-`, `?`, `\t \n \0` → `ArgumentException` (`ParamName == "mutantResidue"`); `*` → empty | | `run_utils.py` l.172-173 |
| R12 | `maxLength = int.MaxValue` | Y5C, k=8..int.MaxValue | same as k=8..L; no hang | robustness |
| R13 | Randomised oracle equivalence (opt-in) | 6 000 cases from `pvacseq_windows.py --dump` | 0 differences | oracle |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Null protein | `wildTypeProtein` null | `ArgumentNullException` | input validation |
| S2 | Empty protein | `""` | `ArgumentException` | input validation |
| S3 | Non-substitution | mutant residue == wild-type at position | `ArgumentException` | failure mode 2 |
| S4 | Position out of range | position 0 or 22 (L=21) | `ArgumentOutOfRangeException` | bounds |
| S5 | Invalid length range | minLength 0, or maxLength < minLength | `ArgumentException` | bounds |
| S6 | Invalid mutant residue checked before windows | protein shorter than every length, `mutantResidue` `'X'` / `'x'` | `ArgumentException` | validation order |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Length exceeds protein | protein length 5, request k=8..11 | empty result (no window fits) | bounds handling |
| C2 | Single length subset | minLength=maxLength=10, Y5C | only 10-mers returned, all length 10 | range respected |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No prior tests for `GenerateNeoantigenPeptides` (new method). Sibling fixtures live in
  `tests/Seqeron/Seqeron.Genomics.Tests/OncologyAnalyzer_*_Tests.cs`. New canonical file created:
  `OncologyAnalyzer_GenerateNeoantigenPeptides_Tests.cs`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1 | ❌ Missing | new unit |
| M2 | ❌ Missing | new unit |
| M3 | ❌ Missing | new unit |
| M4 | ❌ Missing | new unit |
| M5 | ❌ Missing | new unit |
| M6 | ❌ Missing | new unit |
| M7 | ❌ Missing | new unit |
| S1 | ❌ Missing | new unit |
| S2 | ❌ Missing | new unit |
| S3 | ❌ Missing | new unit |
| S4 | ❌ Missing | new unit |
| S5 | ❌ Missing | new unit |
| C1 | ❌ Missing | new unit |
| C2 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/OncologyAnalyzer_GenerateNeoantigenPeptides_Tests.cs` — all cases above.
- **Remove:** none (no pre-existing tests).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| OncologyAnalyzer_GenerateNeoantigenPeptides_Tests.cs | Canonical | 18 before audit A1-7; 46 after (+28: 18 oracle `[TestCase]` rows in one data-driven test, 9 further tests, 1 `[Explicit]` randomised equivalence). `OncologyNeoantigenFuzzTests` 17 → 19 (arbitrary protein characters; invalid mutant residue). |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Implemented | ✅ Done |
| 2 | M2 | ❌ Missing | Implemented | ✅ Done |
| 3 | M3 | ❌ Missing | Implemented | ✅ Done |
| 4 | M4 | ❌ Missing | Implemented (property over result set) | ✅ Done |
| 5 | M5 | ❌ Missing | Implemented | ✅ Done |
| 6 | M6 | ❌ Missing | Implemented | ✅ Done |
| 7 | M7 | ❌ Missing | Implemented | ✅ Done |
| 8 | S1 | ❌ Missing | Implemented | ✅ Done |
| 9 | S2 | ❌ Missing | Implemented | ✅ Done |
| 10 | S3 | ❌ Missing | Implemented | ✅ Done |
| 11 | S4 | ❌ Missing | Implemented | ✅ Done |
| 12 | S5 | ❌ Missing | Implemented | ✅ Done |
| 13 | C1 | ❌ Missing | Implemented | ✅ Done |
| 14 | C2 | ❌ Missing | Implemented | ✅ Done |

**Total items:** 14
**✅ Done:** 14 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1 | ✅ | window count + start positions asserted |
| M2 | ✅ | total = 35 asserted (default 8–14) |
| M3 | ✅ | exact mutant/WT strings + offset |
| M4 | ✅ | property over all peptides |
| M5 | ✅ | interior k=9 → 9 windows |
| M6 | ✅ | N-terminal single window |
| M7 | ✅ | C-terminal single window |
| S1 | ✅ | ArgumentNullException |
| S2 | ✅ | ArgumentException |
| S3 | ✅ | ArgumentException |
| S4 | ✅ | ArgumentOutOfRangeException (×2) |
| S5 | ✅ | ArgumentException (×2) |
| C1 | ✅ | empty result |
| C2 | ✅ | single length subset |

---

## 6. Assumption Register

**Total assumptions:** 3

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Single-residue missense substitution only (no indel/frameshift/fusion neopeptides: NEO-INFRAME-001 / NEO-FRAMESHIFT-001 / NEO-FUSION-001) | scope of method |
| 2 | Binding affinity / IC50 out of scope (caller-supplied, ONCO-MHC-001) | scope of method |
| 3 | The wild-type protein is upper case; lower-case and other non-standard residues follow pVACseq's `supported_amino_acids()` rules (trimmed at the window ends, otherwise the length is dropped) | R7-R10 |

---

## 7. Open Questions / Decisions

1. Decision: class name is `OncologyAnalyzer` (per task instruction and existing project layout), not the
   `NeoantigenPredictor` placeholder named in the checklist Registry — recorded as a conflict; external/task
   requirement wins. Method placed alongside sibling oncology methods.
2. Decision: binding-affinity scoring deferred to ONCO-MHC-001; this unit produces only the well-defined
   candidate-peptide windows + agretope pairs (no fabricated MHC model).
