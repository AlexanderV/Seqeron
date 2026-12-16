# Test Specification: RNA-PKPREDICT-001

**Test Unit ID:** RNA-PKPREDICT-001
**Area:** RnaStructure
**Algorithm:** Pseudoknot structure prediction — at most one canonical H-type knot (pknotsRG class csr-PK, exact DP over the shared Turner 2004 model)
**Status:** ☑ Complete (re-reviewed 2026-11-25, Stage A / Stage B; helix rules audited 2026-12-03)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-03

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | URL | Accessed |
|---|--------|---------------|-----|----------|
| 1 | Reeder & Giegerich (2004), BMC Bioinformatics 5:104 — canonical simple recursive pseudoknots, rules 1–3, O(n⁴) | 1 | https://doi.org/10.1186/1471-2105-5-104 | 2026-11-25 |
| 2 | pknotsRG source: `pknotsRG-mfe.lhs` (`pknot`, `getbeta`), `Energy.lhs` (pkinit 900, npp 30, pbp 0), `Algebras.lhs` (`pk'`, `pkml` 600) | 3 | https://github.com/jensreeder/pknotsRG | 2026-11-25 |
| 3 | ViennaRNA 2.7.2 `RNA.E_Hairpin/E_IntLoop/E_MLstem/E_ExtLoop/fold` + NNDB-precision parameter file (oracle primitives) | 1 | PyPI sdist `ViennaRNA` | 2026-11-25 |
| 4 | Antczak et al. (2018) — crossing i<k<j<l | 1 | https://doi.org/10.1093/bioinformatics/btx783 | 2026-06-23 |
| 5 | Su et al. (1999) Nat Struct Biol 6:285 / PDB 437D (BWYV sequence) | 1 | https://www.rcsb.org/structure/437D | 2026-06-23 |

### 1.2 Key Evidence Points

1. Knot = a·u·b·v·a'·w·b'; helices as in pknotsRG-mfe: minimum-energy bulge-free helix of an outer pair (≥ 2 pairs, innermost pair encloses ≥ 3 nt; `stack'`) or, in the relaxed class (default), the minimum-energy helix with one 1-nt bulge (`stack`); `getbeta` cuts b back where it would overlap a'; a candidate whose w' would be negative is discarded; one nt after a and two nt before b' unpaired; v may be empty — Sources 1, 2.
2. Energy: 9.0 + 3·0.3 + stacks + 0.3/unpaired loop nt + helix ends (shared d2 model); 6.0 (`pkml`) for a knot as a multiloop / knot-loop component — Source 2.
3. The result is the exact optimum of that space; flanks and loops fold with the shared Turner 2004 engine; never above the plain MFE — Sources 1, 2.
4. Oracle: independent grammar implementation on ViennaRNA primitives agrees to 0.00 on ≈ 3 900 sequences (relaxed and strict); exhaustive table-free enumeration agrees on 70 small sequences + 5 bulged designs; helix rules verified against the compiled pknotsRG-mfe program (Evidence §Stage B, Audit round 1 WP-D).

### 1.3 Documented Corner Cases

- Knot only when strictly better than the pseudoknot-free optimum (tie → plain MFE structure).
- Sequences with NNDB-only terms ViennaRNA lacks (special C bulge, 1-nt bulge degeneracy, GGUC stack, special GU closure, all-C loops) are not oracle-comparable (excluded from the lock rows).
- BWYV: model optimum contains a knot (−10.51 vs −7.90); not claimed equal to the crystal pairing.

### 1.4 Known Failure Modes / Pitfalls (fixed 2026-11-25)

1. Flanks 5' of a / 3' of b' left unfolded and unscored → knots with a flanking hairpin lost (`GGGCGAAAGCCC…` −15.98 → −21.70).
2. Knot energy without bridging nt / helix ends / loop context (designed H-type −8.76 → −13.56).
3. v ≥ 1 and dropped overlap candidates (`UCAUGUUAGCUCAUGAAUGGCU` −4.22 → −5.93).

---

## 2. Canonical Methods Under Test

| Method | Type | Notes |
|--------|------|-------|
| `PredictStructurePseudoknot(string, int, double, bool relaxedHelices = true)` | Canonical | ≤ 1 knot in the exterior loop; engine shared with RNA-PKRECURSIVE-001; `relaxedHelices` false = strict bulge-free class |
| `rna_pseudoknot_structure` (MCP, `allowNestedKnots=false`, `relaxedHelices`) | Wrapper | `RnaPseudoknotStructureTests` |

---

## 3. Invariants

| ID | Invariant |
|----|-----------|
| INV-PK-01 | ΔG ≤ plain MFE |
| INV-PK-02 | HasPseudoknot ⇔ crossing pair in the pair set |
| INV-PK-03 | each position paired ≤ once, hairpins ≥ 3, dot-bracket round trip |
| INV-PK-04 | no knot ⇒ structure and ΔG = plain MFE |
| INV-PK-05 | recursive ≤ single ≤ MFE; relaxed ≤ strict |
| INV-PK-06 | DP = exhaustive enumeration of the search space |

---

## 4. Test Cases (`Unit/Analysis/RnaSecondaryStructure_PredictStructurePseudoknot_Tests.cs`)

| ID | Test | Expected |
|----|------|----------|
| M1 | designed H-type `GGGGAACCCCAACCCCAAGGGG` | pairs (0,15)…(9,18)…, `((((..[[[[..))))..]]]]`, −13.56 (MFE −7.84) |
| M2 | knot strictly beats plain MFE | ΔG < MFE − 1 |
| M3 | hairpin + knot `GGGCGAAAGCCCAAGGGGAACCCCAACCCCAAGGGG` | `((((....))))..((((..[[[[..))))..]]]]`, −21.70 (MFE −15.98) |
| M4 | empty middle loop `UCAUGUUAGCUCAUGAAUGGCU` | `(((((..[[[[)))))..]]]]`, −5.93 (MFE −4.22) |
| M5 | pknotsRG README sequence, BWYV | −12.31, −10.51 (oracle) |
| T1 | oracle rows (49: 29 earlier + 20 bulge / helix-choice designs) | energy, dot-bracket, no-knot ⇒ MFE structure, validity |
| T1s | strict oracle rows (49, `relaxedHelices: false`, single and recursive) | energy = oracle; relaxed ≤ strict |
| R1 | relaxed helices: 5' bulge, 3' bulge, bulge kept by the cut-back, bulged helix a (4 designs) | dot-bracket and ΔG = oracle; strict higher |
| R2 | default of `relaxedHelices` is true | equal to explicit true |
| H1 | minimum-energy helix not the longest (`AGCUUUGGCC…`, +0.30 GU stack): −18.35 | strict structure and ΔG |
| H2 | innermost pair encloses ≥ 3 nt (`GGGUUGCGGCCCGUCGCG`): −9.86 | structure and ΔG |
| H3 | w' discard (`AGACUAGCUCCGCGAGUCUCGGAGC`): −8.89, not the shortened −10.33 | ΔG |
| T2 | exhaustive enumeration, random + H-type-biased 11–16 nt (70), 4 designed, 5 bulged designs (relaxed and strict, 18–19 nt) | DP = enumeration (0.006) |
| I1 | random sweep (80, 11–40 nt) | ΔG ≤ MFE, no knot ⇒ MFE structure, valid, recursive ≤ single |
| I2 | two knots possible | single places exactly one (4 `[`), recursive two (8) |
| E1 | DNA / lower case; minLoopSize 0 → 3; temperature (310.15 = default, 298.15 lower); parallel calls; 150 nt | parity / clamp / monotone / deterministic / completes |
| E2 | null, empty, < 11 nt, hairpin, N / IUPAC | empty / plain MFE / valid |

MCP: `Seqeron.Mcp.Analysis.Tests/RnaPseudoknotStructureTests.cs` (schema + binding), contract list updated.


### 4.x Audit round 2, WP-J (R1, R2)

`PredictStructurePseudoknot` / `PredictStructurePseudoknotRecursive` take an optional trailing `CancellationToken` (polled per DP span and per knot cell; `MinimumPseudoknotLayers` / `AssignMinimumPseudoknotLayers` per search node). The knot layer visits only the (i,k) / (l,j) with a valid helix (sorted lists + binary search) and only the columns with a finite V / K in the loop-segment minimum; pairless input returns the plain open-chain structure without allocating the knot tables. Tests: `RnaSecondaryStructure_SparseAndCancellation_Tests.cs` (SP-001 pseudoknot energies and structures on 14 inputs <= 80 nt, SP-003, CX-001..CX-003), see `RNA-MFE-001.md` section 4.6.

---

## 5. Audit of Existing Tests

Replaced `RnaSecondaryStructure_PredictStructurePseudoknot_Tests.cs` (old expectations: knot-only energy −8.76, BWYV "no knot", "single method cannot place a second knot"). Heavy-tier files
(Fuzzing `RnaPseudoknotPredictFuzzTests`, Properties, Metamorphic, Combinatorial) kept; their nested-knot datasets updated to oracle-verified grammar cases. Shared helpers:
`PknotsRgBruteForce.cs`, `PknotsRgOracleData.cs`.
