# Test Specification: MRNA-MODNUC-001

**Test Unit ID:** MRNA-MODNUC-001
**Area:** MolTools (mRNA construct design)
**Algorithm:** Modified nucleosides (Psi, m1Psi, m5C, 5moU): sequence representation (full / partial substitution) and the effect of Psi-A pairs on base-pairing thermodynamics (Hudson 2013 nearest-neighbour stack substitution on the Turner 2004 energy of `RnaSecondaryStructure`)
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| E1 | Hudson, Bloomingdale & Znosko (2013), RNA 19:1474 (Tables 1 and 3; Methods) | 1 | https://doi.org/10.1261/rna.039610.113 (PMC3851715) | 2026-12-23 |
| E2 | Hopfinger, Kirkpatrick & Znosko (2020), NAR 48:8901 (Table 1 WC column; m5C only predicted) | 1 | https://doi.org/10.1093/nar/gkaa654 (PMC7498315) | 2026-12-23 |
| E3 | Kierzek et al. (2014), NAR 42:3492 (Psi duplex data; no NN set, no m1Psi) | 1 | https://doi.org/10.1093/nar/gkt1330 (PMC3950712) | 2026-12-23 |
| E4 | Karikó et al. (2008), Mol Ther 16:1833 (full substitution) | 1 | https://doi.org/10.1038/mt.2008.200 (PMC2775451) | 2026-12-23 |
| E5 | Karikó et al. (2005), Immunity 23:165 (abstract) | 1 | https://doi.org/10.1016/j.immuni.2005.06.008 | 2026-12-23 |
| E6 | Andries et al. (2015), J Control Release 217:337 (abstract) | 1 | https://doi.org/10.1016/j.jconrel.2015.08.051 | 2026-12-23 |
| E7 | Miles et al. (2026), Mol Ther Nucleic Acids (25/50/100 % substitution, 5moU) | 1 | https://doi.org/10.1016/j.omtn.2026.103058 (PMC13543807) | 2026-12-23 |
| E8 | ViennaRNA 2.8.0 (modified-base soft constraints; Hudson JSON; `sc_cb_mod.c`) | 3 | https://pypi.org/project/ViennaRNA/2.8.0/ | 2026-12-23 |

Details, verbatim extracts, unreachable sources and the BLOCKED list: `docs/Evidence/MRNA-MODNUC-001-Evidence.md`.

### 1.2 Key Evidence Points

1. Eight Psi-A nearest-neighbour dG37 values (AΨ/UA -2.80, CΨ/GA -2.77, GΨ/CA -3.29, UΨ/AA -1.62, ΨA/AU -2.10, ΨC/AG -2.49, ΨG/AC -2.20, ΨU/AA -2.74 kcal/mol) and a terminal Ψ-A penalty +0.31 (vs 0.45 for U-A) — Hudson 2013 Table 3 (E1), confirmed by the ViennaRNA JSON (E8).
2. Duplex dG37 = 4.09 + Σ NN + terminal penalties; reproduces the published prediction of all 24 melted duplexes within 0.011 — Hudson 2013 Methods + Table 1 (E1; oracle `duplex_pred`).
3. Full substitution = "one particular nucleotide is substituted with the modified nucleotide at every position" (E4); partial substitution is a fraction of the uridines (25 / 50 / 100 %, E7); m1Psi may be combined with m5C (E6).
4. Un-parameterised stacks keep the unmodified Turner value; the terminal term replaces the AU end penalty — ViennaRNA 2.8.0 `sc_cb_mod.c` (E8).
5. A Psi stabilises duplexes in a context-dependent way (E3); m1Psi / m5C / 5moU have no opened experimental NN set (BLOCKED).

### 1.3 Documented Corner Cases

- Two adjacent Psi-A pairs, Psi.G wobble, Psi-A next to G.U: no value in Table 3 (E1 scope) -> unmodified stack kept (E8).
- Terminal Psi-A: 0.31 instead of 0.45 (E1).
- Fractions: 0, 0.25, 0.5, 1.0 (E7).

### 1.4 Known Failure Modes / Pitfalls

1. ViennaRNA `eval_structure` with modified bases omits the exterior-stem terminal term, the MFE recursion charges it (Evidence F1): oracle uses the constrained-MFE path.
2. ViennaRNA charges the terminal term at hairpin/interior-loop closing Psi-A pairs and the repository Turner model charges its AU end term there too (interior loop, bulge > 1, triloop): the unit follows (F2, revised by U8). A single-nucleotide bulge is a stack (F3).
3. Presenting an unmodified energy as the energy of an m1Psi / m5C / 5moU sequence would be silently wrong -> refused (A7).

---

## 2. Canonical Methods Under Test

New class `MrnaModifiedNucleosides` in `src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaModifiedNucleosides.cs`, namespace `Seqeron.Genomics.MolTools`; parameter tables in a NEW file `MrnaModifiedNucleosideParameters.cs` (NOT in `Core/Turner2004Parameters.cs`).

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `enum ModifiedNucleoside { Pseudouridine, N1MethylPseudouridine, FiveMethylcytidine, FiveMethoxyuridine }`, `record struct NucleosideModification(int Position, ModifiedNucleoside Nucleoside)` (0-based) | MrnaModifiedNucleosides | Canonical (representation) | parent bases U, U, C, U |
| `char ParentBase(ModifiedNucleoside)` | MrnaModifiedNucleosides | Canonical | Psi, m1Psi, 5moU -> 'U'; m5C -> 'C' (E4, E6, E7, E8) |
| `IReadOnlyList<NucleosideModification> Substitute(string rna, ModifiedNucleoside n, double fraction = 1.0, int seed = 0)` | MrnaModifiedNucleosides | Canonical | full (1.0) / partial; count = round-half-away(f·N); A2 |
| `void ValidateModifications(string rna, IReadOnlyList<NucleosideModification> mods)` (also called by every method below) | MrnaModifiedNucleosides | Canonical | position in range, parent base matches, no duplicate position |
| `IReadOnlyDictionary<string,double> PseudouridineStackEnergies` (keys `"AP/UA"` … as Table 3, `P` = Ψ) and `double PseudouridineTerminalPenalty` (0.31) | MrnaModifiedNucleosideParameters | Canonical (data) | transcribed Table 3 |
| `double PredictDuplexFreeEnergy(string topStrand5to3, IReadOnlyList<NucleosideModification> mods)` | MrnaModifiedNucleosides | Canonical | Hudson Eq. 5: 4.09 + Σ NN + end penalties; WC NN from `Turner2004Parameters.StackingEnergies`; Ψ stacks from the table |
| `ModifiedFreeEnergy CalculateFreeEnergy(string rna, string dotBracket, IReadOnlyList<NucleosideModification> mods, double temperature = 310.15)` | MrnaModifiedNucleosides | Canonical | `Unmodified` = `RnaSecondaryStructure.CalculateFreeEnergy(rna, dotBracket)` (Ψ read as U); `Delta` = Σ(Ψ stack − Turner stack) + terminal corrections; `Modified` = sum; counters `ReplacedStacks`, `ReplacedTerminals`, `UnparameterisedStacks` |
| `ModifiedFreeEnergy EvaluateMfeStructure(string rna, IReadOnlyList<NucleosideModification> mods)` | MrnaModifiedNucleosides | Delegate | structure = `RnaSecondaryStructure.CalculateMfeStructure(rna).DotBracket`, energy by the previous method (an upper bound of the true modified MFE) |
| `RnaSecondaryStructure.CalculateFreeEnergy` / `CalculateStemEnergy` / `TurnerModel.Stack` | RnaSecondaryStructure | Internal (reused, not edited) | see integration point |

**Integration point (recorded from the code, not edited):** `RnaSecondaryStructure.CalculateFreeEnergy(string, string, double)` is the public structure evaluator (ViennaRNA `eval_structure` counterpart, d2); the stack term of every helix is `TurnerModel.Stack(pairType1, pairType2)` (internal, array-backed, NNDB values of `Core/Turner2004Parameters.StackingEnergies`, key `"XY/X'Y'"` = 5'-XY-3' / 3'-X'Y'-5', rounded to 0.01 at 37 °C) inside `RnaSecondaryStructure.HelixEnergy`; the terminal AU end term is `TurnerModel.TerminalAu` (0.45). There is no hook for per-position parameters, and none is added (Turner code is not edited). The unit therefore evaluates the unmodified structure with the repository code (Ψ read as U), then **substitutes** the stack energies: for every stacked pair doublet (i,j)/(i+1,j-1) of the dot-bracket that contains a Ψ·A pair next to a Watson-Crick pair, add `Ψ-stack − Turner2004Parameters.StackingEnergies[doublet with Ψ→U]` (the doublet is read from either strand); for every helix end facing a loop (not a stack, single-nucleotide bulge or 1x1 interior loop) closed by a Ψ·A pair add `0.31 − 0.45`. This is exactly the replacement ViennaRNA performs (E8); since the U8 check the end term is also replaced at hairpin / interior-loop / bulge (> 1) closing pairs (A3 revised) and a single-nucleotide bulge is processed like a stack. `MolTools` references `Analysis` and `Core` (csproj), so `Turner2004Parameters` and the public `RnaSecondaryStructure` API are directly usable; `TurnerModel` is internal and is not needed.

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `Substitute(rna, n, 1.0)` returns exactly the positions of the parent base (U or C), in increasing order; `fraction = 0` returns none | Yes | E4.1 |
| INV-2 | `Substitute(..., f)` returns round-half-away(f·N) positions, all parent-base positions, distinct, deterministic for a fixed seed | Yes | E7 (fractions) + A2 (rounding/choice) |
| INV-3 | A modification list with no Ψ·A pair next to a Watson-Crick pair leaves the energy unchanged (`Delta == 0`) | Yes | E8.2, oracle `[]` rows |
| INV-4 | Every parameterised Ψ·A stack lowers the stack energy (the 8 ddG of Table 3 are all < 0) and the terminal term lowers by 0.14; hence `Delta ≤ 0` for any structure | Yes | E1 Table 3 |
| INV-5 | `Modified = Unmodified + Delta`; `Unmodified == RnaSecondaryStructure.CalculateFreeEnergy(rna with Ψ as U, db)` | Yes | construction of the substitution (E8) |
| INV-6 | Table 3 consistency: dG37 = dH − 310.15·dS/1000 within 0.03 | Yes | E1 Eq. 4 |
| INV-7 | `PredictDuplexFreeEnergy` with Ψ→U equals the canonical Xia/NNDB prediction (init 4.09 + Σ WC NN + 0.45 per U-A end) | Yes | E1 Methods, E2 Table 1 |
| INV-8 | The energy of the unmodified-MFE structure under Ψ is ≥ the ViennaRNA modified MFE | Yes | MFE is a minimum (oracle `mfe` rows) |
| INV-9 | Reading a doublet from the other strand gives the same parameter | Yes | E1 Table 3 definition of the doublet (oracle sites 3/13/15) |

---

## 4. Test Cases

Oracle file: `TestData/MrnaModNuc/mrna_modnuc_oracle.jsonl.gz` via `Helpers/OracleData`; tolerance of every oracle comparison stated in the row.

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Table 3 values | the 8 stacks, terminal 0.31 | exactly the `table3` rows (dG37, ±1e-12) | E1 Table 3; oracle `table3` |
| M2 | Table 3 thermodynamic consistency | dH − 310.15 dS/1000 vs dG | within 0.03 for all 9 rows | E1 Eq. 4 (INV-6) |
| M3 | Duplex prediction, 24 melted duplexes | `PredictDuplexFreeEnergy` of each Table 1 top strand (Ψ at the `P` position) | = −(published predicted) within 0.011 (e.g. CGAΨACG −10.12, GCGCAΨ −9.71, ΨAGCGC −8.99) | E1 Table 1 + Methods; oracle `duplex_pred` |
| M4 | Duplex, hand computation written out | CGAΨACG: −2.36 −2.35 −2.80 −2.10 −2.24 −2.36 + 4.09 | −10.12 (±1e-9 against the written sum) | Evidence E1.8 |
| M5 | Duplex without modification = canonical | CGAUACG with no modifications | 4.09 + Σ WC NN (+0.45 per U-A end); equals the Ψ-free column of the hand sum | INV-7, E2 Table 1 |
| M6 | Hairpin, Ψ at 5' strand U (stack on both sides) | GCAUACG-GAAA-CGUAUGC, site 3 | `Delta` = −2.47 (hand_nndb_exml, ±1e-9); engine ΔE −2.50 within `tol_nndb_vs_vienna` | E1 + E8; oracle `structure` |
| M7 | Same hairpin, Ψ on the 3' strand (both strands) | sites 13 and 15 | `Delta` −1.82 and −1.79; the two strands are looked up from the flipped doublet | INV-9; oracle rows |
| M8 | All 67 `structure` rows (U8: bulges, interior loops, 24 seeded random MFE structures added) | `Delta` vs `hand_nndb_all` (±1e-9) and vs `dE_engine` (within `tol_nndb_vs_vienna_all` + 1e-9) | equal | E1/E8; oracle |
| M9 | Exterior-loop terminal Ψ-A | UGCGGAAACGCA site 0 | `Delta` = −0.09 (stack ΨG/AC −2.20 − (−2.11)) + (0.31 − 0.45) = −0.23; `ReplacedTerminals` = 1 | E1.4, E8.2; oracle |
| M10 | Two stems in the exterior loop | UGCGGAAACGCA ×2, sites 0 and 12 | −0.46; `ReplacedTerminals` 2 | oracle |
| M11 | Multiloop branch end + stem | GCGACUAGG…, sites [5, 17] | −1.69 (stack −1.46 and terminal −0.23); counters 3 / 1 | oracle |
| M12 | Un-parameterised contexts unchanged and counted | Ψ at both U of GCAUUCG stem (sites 3,4) — doublet ΨΨ/AA | the ΨΨ stack contributes 0 and is counted in `UnparameterisedStacks`; total equals oracle row [3,4,15] = −0.23 | E8.2 (A1); oracle |
| M13 | No Ψ, empty list | any structure | `Delta` 0, `Modified == Unmodified == RnaSecondaryStructure.CalculateFreeEnergy` | INV-3/5; oracle `[]` rows |
| M14 | Full substitution | GCAUACGGAAACGUAUGC, Ψ | positions {3,13,15} (every U), in order; also for m1Psi, 5moU; m5C marks every C | E4.1; INV-1 |
| M15 | Partial substitution | 8-U sequence, f = 0.25 / 0.5 / 1.0 / 0 | counts 2 / 4 / 8 / 0, subset of U positions, distinct, same seed -> same list, f=1 and f=0 deterministic | E7; INV-2, A2 |
| M16 | Parent-base validation | Ψ at a C / A / G position; m5C at a U; position −1 / ≥ length; duplicate position | `ArgumentException` / `ArgumentOutOfRangeException` | representation contract (A5) |
| M17 | Unsupported thermodynamics | `CalculateFreeEnergy` / `PredictDuplexFreeEnergy` with m1Psi, m5C or 5moU modifications | `NotSupportedException` (message names the missing source) | BLOCKED record, A7 |
| M18 | Temperature | `temperature != 310.15` | `ArgumentOutOfRangeException` | A4 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Modified MFE bound | the 8 `mfe` rows: `EvaluateMfeStructure` | structure = repository MFE structure; `Delta` = `hand_nndb_all` (±1e-9) and within tolerance of `dE_unmodstruct_engine`; `Modified ≥ mfe_mod_engine − tol` | INV-8 |
| S2 | Monotonic: Ψ never raises energy | all structure rows | `Delta ≤ 0` | INV-4 |
| S3 | Mixed modification classes | m1Psi at some U and m5C at some C in one list; `Substitute` for both | accepted, positions disjoint; thermodynamics refused (M17) | E6 |
| S4 | Case / DNA input | lower-case, `T` for `U` | same positions, same energy | A6 |
| S5 | Null / empty | null rna / dot-bracket / modification list | `ArgumentNullException`; empty sequence -> empty list | repository contract |
| S6 | Terminal term at hairpin / interior-loop closing Ψ·A (revised by U8) | rows `GCGUGAAAACGC [3]`, `GGCAAUGC… [5]` | `Delta` = `hand_nndb_all` (−1.19, −0.23), within the stack-rounding tolerance of the engine value (−1.28, −0.29); `ReplacedTerminals` 1 | A3 (revised), Evidence F2 |
| S8 | Single-nucleotide bulge (U8) | `GGCAUACGAAAGUAGCC [4]`, `[12]`, `GGCUACGAAAGUAAGCC [11]` | `Delta` −1.46 / −1.82 / −1.82 (hand), engine −1.47 / −1.89 / −1.89 | F3 |
| S7 | Ordering independence | modification list in any order | same result | order is not part of the input |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Text notation | `ToModifiedString` / `ParseModifiedString` with ViennaRNA codes P, 1, ? | round trip | E8 (rank 3 only) |
| C2 | Strand-swap symmetry | Ψ on strand 1 vs the mirrored structure with Ψ on strand 2 | equal `Delta` | INV-9 |
| C3 | Table 1 observed values | observed − predicted within 0.5 kcal/mol for the 24 duplexes | prediction quality statement of the paper (average 0.15) | E1 Results; weak (data, not code) |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No tests exist for `MrnaModifiedNucleosides` (new unit). `tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaMod*` is excluded in the test csproj by the B32 compile-removal glob until U4 lifts it. Sibling shape: `Unit/MolTools/MrnaSignal_Insert_Tests.cs`, `MrnaUtr*`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M18, S1–S7, C1–C3 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical files:** `Unit/MolTools/MrnaModifiedNucleosides_Substitute_Tests.cs` (M14–M16, S3–S5), `MrnaModifiedNucleosides_Duplex_Tests.cs` (M1–M5), `MrnaModifiedNucleosides_FreeEnergy_Tests.cs` (M6–M13, M17–M18, S1–S2, S6–S7).
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| (filled at U4/U5) | | |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | all | ❌ | written at U4 | ☐ |

**Total items:** 1 (the whole unit)
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 1 (to be 0 at U9)

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| (after U5) | | |

---

## 6. Assumption Register

**Total assumptions:** 7 (none concerns a numeric parameter; each is an API/engineering rule)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Un-parameterised Ψ contexts (ΨΨ, Ψ·G, Ψ·A beside G·U) keep the unmodified Turner value and are counted (rule of the reference implementation E8, silent in E1) | M12 |
| A2 | Partial substitution: round-half-away(f·N) positions, chosen by a seeded partial Fisher-Yates shuffle (E7 fixes only the fractions) | M15, INV-2 |
| A3 | Terminal Ψ-A correction at every helix end facing a loop (exterior, multi, hairpin, interior, bulge > 1), as ViennaRNA 2.8.0 and the repository Turner model (AU end term) do; revised after the U8 check, original A3 (exterior/multiloop only) withdrawn | M9–M11, S6 |
| A4 | 310.15 K only (Table 3 is a 37 °C table) | M18 |
| A5 | 0-based positions (ViennaRNA 1-based; oracle converts) | M14, M16 |
| A6 | DNA `T` read as `U`, case-insensitive | S4 |
| A7 | m1Psi / m5C / 5moU thermodynamics refused (`NotSupportedException`), not approximated | M17 |

## 7. Open Questions / Decisions

1. **BLOCKED — m1Psi (Dutta 2024 computational; Kierzek 2026 preprint), m5C (Hopfinger 2020 computational, layout ambiguous), 5moU, Ψ·G/Ψ·U/Ψ·C NN parameters:** primary tables unreachable or non-existent (Evidence "BLOCKED"). Hand-off: when the owner's machine can open bioRxiv/RSC, transcribe the Dutta/Kierzek m1Psi tables into the oracle (ViennaRNA 2.8.0 already ships both sets for an exact cross-check) and lift M17 for m1Psi.
2. **Request for the orchestrator:** none for other batches (no change to `RnaSecondaryStructure` is needed). If a per-position parameter hook is ever added to `TurnerModel`, the substitution of A3 could be replaced by an exact modified fold (then `EvaluateMfeStructure` would return the true modified MFE).
3. **Engine finding F1 (ViennaRNA `eval_structure` skips the modified exterior-stem terminal term)** is worth reporting upstream; not a repository defect.
