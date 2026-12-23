# Test Specification: MRNA-LINKER-001

**Test Unit ID:** MRNA-LINKER-001
**Area:** MolTools (mRNA construct design)
**Algorithm:** Epitope linker library and polyepitope junction assembly
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Schubert & Kohlbacher 2016, Genome Med 8:9 | 1 | https://doi.org/10.1186/s13073-016-0263-6 | 2026-12-23 |
| 2 | pVACtools/pVACvector source + docs | 3 / 2 | https://github.com/griffithlab/pVACtools (run_argument_parser.py, run.py, docs/pvacvector/run.rst) | 2026-12-23 |
| 3 | Chen, Zaro, Shen 2013, Adv Drug Deliv Rev 65:1357 (Arai 2001 via Chen) | 2 | https://doi.org/10.1016/j.addr.2012.09.039 | 2026-12-23 |
| 4 | Aguilar-Gurrieri 2023, Cancer Immunol Immunother | 1 | https://doi.org/10.1007/s00262-023-03409-3 | 2026-12-23 |
| 5 | Brinkman 2007 Vaccine; Invencao 2021 HVI (secondary) | 4 | https://pmc.ncbi.nlm.nih.gov/articles/PMC1885421 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC8506811 | 2026-12-23 |

### 1.2 Key Evidence Points

1. N epitopes are joined by N-1 spacers; spacer length 0 is legal — Source 1.
2. Neo-epitopes are windows of e_i+s_ij+e_j that span the junction — Source 1.
3. pVACvector default spacer list and order, "None" = no spacer — Source 2.
4. (GGGGS)n flexible; A(EAAAK)nA, n=2-5 rigid — Source 3.
5. Library sequences each carry an opened source (Evidence Dataset D); KK and HEYGAGVV are BLOCKED (no opened source).

### 1.3 Documented Corner Cases

- No-spacer design is valid (Source 1); "None" candidate (Source 2); n range 2-5 for Arai rigid linker (Source 3).

### 1.4 Known Failure Modes / Pitfalls

1. Wrong linker count for N epitopes (needs N-1) — Source 1.
2. Spacer optimisation, cleavage/immunogenicity scoring: out of scope (needs predictors; Evidence Assumption 1).

---

## 2. Canonical Methods Under Test (proposed API)

New file `src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaLinker.cs`, namespace `Seqeron.Genomics.MolTools`. XML summaries state "research-grade, alpha, not for clinical or diagnostic use" and cite the sources.

```csharp
public enum LinkerClass { Flexible, Rigid, CleavageDirecting, HelperEpitopeSpacer, DesignedSpacer, Candidate }

public sealed record EpitopeLinker(string Sequence, LinkerClass Class, string Source);   // Source = citation text, non-empty

public sealed record LinkedConstruct(
    string Sequence,
    IReadOnlyList<(int Start, int End)> EpitopeSpans,   // 0-based, end-exclusive
    IReadOnlyList<(int Start, int End)> LinkerSpans);   // empty spans allowed for "no spacer"

public static class MrnaLinkerLibrary
{
    public static IReadOnlyList<EpitopeLinker> Catalogue { get; }
    public static IReadOnlyList<string> PvacvectorDefaultSpacers { get; }                  // ordered, includes "None"
    public static EpitopeLinker? Find(string sequence);                                    // case-insensitive, null if absent
    public static IReadOnlyList<EpitopeLinker> GetByClass(LinkerClass linkerClass);
    public static string BuildFlexibleLinker(int repeats);                                 // (GGGGS)n, n >= 1
    public static string BuildRigidLinker(int repeats);                                    // A(EAAAK)nA, n in 2..5
    public static LinkedConstruct Join(IReadOnlyList<string> epitopes, IReadOnlyList<string> linkers);   // N-1 linkers; "None"/"" = empty
    public static LinkedConstruct Join(IReadOnlyList<string> epitopes, string uniformLinker);             // same linker at every junction
    public static IReadOnlyList<(int Start, int Length, string Peptide)> GetJunctionKmers(string left, string linker, string right, int k);
}
```

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `Catalogue`, `Find`, `GetByClass` | MrnaLinkerLibrary | Canonical | sourced entries only |
| `PvacvectorDefaultSpacers` | MrnaLinkerLibrary | Canonical | Source 2 |
| `BuildFlexibleLinker`, `BuildRigidLinker` | MrnaLinkerLibrary | Canonical | Chen/Arai |
| `Join` (both overloads) | MrnaLinkerLibrary | Canonical | Source 1/2 assembly |
| `GetJunctionKmers` | MrnaLinkerLibrary | Canonical | Source 1 junction windows |

Catalogue rows (sequence : class): GGS, GGGS, GGGGS : Flexible; EAAAK : Rigid; AAY, AAA, AAL, ADL, A, ALL, SSL : CleavageDirecting; GPGPG : HelperEpitopeSpacer; HH, HDH : DesignedSpacer; HHHH, HHAA, HHC, HHH, HHHD, HHL, HHHC : Candidate. Total = 3 Flexible + 1 Rigid + 7 CleavageDirecting + 1 Helper + 2 Designed + 7 Candidate = 21 entries (AAL appears once, as CleavageDirecting).

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `Join(...).Sequence.Length` = sum(epitope lengths) + sum(linker lengths) | Yes | string concatenation (Source 2 assembly) |
| INV-2 | Slicing `Sequence` by `EpitopeSpans`/`LinkerSpans` returns the inputs exactly | Yes | Evidence Dataset A |
| INV-3 | Linkers count = epitopes count - 1 | Yes | Source 1 |
| INV-4 | Every junction k-mer spans a spacer/epitope boundary: it is not fully contained in left or right; count = (L-k+1) - inside windows | Yes | Source 1 |
| INV-5 | Every Catalogue entry has non-empty Source and an upper-case standard-20 sequence | Yes | Evidence Dataset D |
| INV-6 | Catalogue contains no KK or HEYGAGVV | Yes | Evidence "could not be opened" |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Catalogue content | Catalogue sequence set and class per row of Section 2; 21 entries | exact set/classes | Evidence Dataset D |
| M2 | Sourced only | every entry has non-empty `Source`; `Find("KK")` and `Find("HEYGAGVV")` are null | holds | INV-5/6, Evidence blocked table |
| M3 | pVACvector default list | `PvacvectorDefaultSpacers` == [None, AAY, HHHH, GGS, GPGPG, HHAA, AAL, HH, HHC, HHH, HHHD, HHL, HHHC] in this order | exact | Source 2, Dataset B (oracle script) |
| M4 | Schubert construct | `Join({KLLEEVLLL,ALADGVQKV,SVASTTTGV},{HDH,HH})` | Sequence KLLEEVLLLHDHALADGVQKVHHSVASTTTGV; epitope spans [0,9)[12,21)[23,32); linker spans [9,12)[21,23) | Source 1 Fig. 2, Dataset A |
| M5 | No spacers | same epitopes, linkers {"None","None"} and uniform "" | KLLEEVLLLALADGVQKVSVASTTTGV (27); linker spans empty | Source 1 (k=0), Source 2 "None" |
| M6 | Uniform linker | `Join(3 epitopes, "AAY")` | each junction AAY; length = 27+6 | Source 2 assembly |
| M7 | Linker count | 3 epitopes with 1 or 3 linkers throws ArgumentException; single epitope with empty list returns the epitope | as stated | INV-3, Source 1 |
| M8 | Flexible builder | n=1,2,3 | GGGGS, GGGGSGGGGS, GGGGSGGGGSGGGGS; n=0 or negative throws ArgumentOutOfRangeException | Chen 2013 (Dataset C) |
| M9 | Rigid builder | n=2..5 | AEAAAKEAAAKA(12), …(17), …(22), …(27) exact strings of Dataset C; n=1 and n=6 throw | Chen 2013 / Arai 2001 |
| M10 | Junction k-mers, Dataset A first junction | k=9 | 11 peptides, starts 1..11, exact list LLEEVLLLH … HALADGVQK | Source 1, oracle |
| M11 | Junction k-mer counts | k=8,9,10,11 | 10, 11, 12, 11 | oracle; hand check (21-k+1 minus inside windows) |
| M12 | Input validation | null/empty epitope, residue outside ACDEFGHIKLMNPQRSTVWY (e.g. "KLX", "k l"), null list, bad k (<1) throw; lower-case epitope accepted and upper-cased | as stated | Evidence Assumption 4 |

### 4.2 SHOULD Tests

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Find case-insensitive | `Find("aay")` → AAY, class CleavageDirecting; `Find("ZZZ")` null | as stated | Dataset D |
| S2 | GetByClass | Flexible = {GGS, GGGS, GGGGS}; Rigid = {EAAAK}; HelperEpitopeSpacer = {GPGPG} | exact sets | Dataset D |
| S3 | Zero-length linker junction | `GetJunctionKmers("KLLEEVLLL","","ALADGVQKV",9)` | 8 k-mers (18-9+1=10 windows minus 2 inside) | INV-4 |
| S4 | k larger than total | k > |left|+|linker|+|right| | empty list | window arithmetic |
| S5 | Spacer "None" case-insensitive in list | "none" treated as empty | same as M5 | Source 2 |
| S6 | Determinism/immutability | repeated calls equal; returned lists read-only | holds | design |

### 4.3 COULD Tests

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | INV-1/INV-2 randomized (fixed seed) | random epitopes and catalogue linkers | length and slice round trip | invariant |
| C2 | INV-4 sweep | all k in 1..20 on Dataset A | count formula and boundary property | invariant |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary
- No existing tests; unit is new. Neighbours: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M12, S1–S6, C1–C2 | ❌ Missing | new unit |

### 5.3 Consolidation Plan
- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaLinkerLibrary_Tests.cs`
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| MrnaLinkerLibrary_Tests.cs | all cases | planned 12 M + 6 S + 2 C |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | all | ❌ | write tests (U4), then code (U5) | pending |

**Total items:** 1 **✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 1

### 5.6 Post-Implementation Coverage
To be completed after U5.

---

## 6. Assumption Register

**Total assumptions:** 4 (Evidence "Assumptions")

| # | Assumption | Used In |
|---|-----------|---------|
| 1 | Scope excludes cleavage/immunogenicity optimisation | whole unit |
| 2 | pVACvector-only candidates labelled `Candidate` | M1 |
| 3 | "GS" = Gly-Ser family, no standalone "GS" entry | M1 |
| 4 | Standard-20 uppercase alphabet | M12 |

---

## 7. Open Questions / Decisions

1. KK and HEYGAGVV: BLOCKED until an opened primary source exists (owner hand-off); they must stay out of the Catalogue until then (M2).
2. Whether a later unit (MRNA-EPITOPE-ORDER-001, needs NEO-RANK-001) should add scored spacer selection on top of `PvacvectorDefaultSpacers` order.
