# Test Specification: COMPGEN-REVERSAL-001

**Test Unit ID:** COMPGEN-REVERSAL-001
**Area:** Comparative
**Algorithm:** Reversal Distance (exact)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

See [Evidence](../../docs/Evidence/COMPGEN-REVERSAL-001-Evidence.md) (revision 2026-12-23) and
[algorithm doc](../../docs/algorithms/Comparative_Genomics/Reversal_Distance.md).

- Signed distance `d = n + 1 − c + t` (Hannenhalli–Pevzner; Bergeron–Mixtacki–Stoye Theorems 10.24–10.25).
- Unsigned distance = minimum signed distance over sign assignments; NP-hard (Caprara 1997).

## 2. Canonical Methods Under Test

| Method | Type |
|--------|------|
| `CalculateReversalDistance` | exact unsigned distance |
| `CalculateSignedReversalDistance` | exact signed distance |
| `CalculateReversalDistanceBounds` | bounds under a search budget |
| `CalculateReversalDistanceLowerBound` | breakpoint bound ⌈b/2⌉ |

## 3. Invariants

| ID | Invariant |
|----|-----------|
| INV-1 | d(π, π) = 0 |
| INV-2 | d ≥ 0 |
| INV-3 | d(α, β) = d(β, α) |
| INV-4 | unsigned d ≤ n − 1 (diameter, Bafna & Pevzner 1996) |
| INV-5 | ⌈b/2⌉ ≤ d ≤ number of reversals applied |

## 4. Test Cases

File `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ComparativeGenomics_CalculateReversalDistance_Tests.cs`.

| Case | Expected | Source |
|------|----------|--------|
| identity; empty; single gene | 0 | definition |
| Hunter permutation, unsigned | 3 (bound 2) | GRIMM, breadth-first search |
| reversed, swapped and rotated small orders | 1, 1, 1, 2 | breadth-first search |
| Gollan γ12 | 11 | GRIMM data set |
| arbitrary ids | relative order | definition |
| all unsigned orders n ≤ 7; all signed orders n ≤ 5 | breadth-first search | definition |
| Hunter signed; chapter P1, P2 | 4; 5; 13 | GRIMM, chapter |
| [2,1] signed; strands of both genomes | 3; 0/1/1 | breadth-first search |
| fortress (21 genes) | 16 | Hannenhalli–Pevzner formula |
| zero budget | bounds bracket 11, not exact | contract |
| random 100 genes | `InvalidOperationException` | contract (NP-hard) |
| different lengths, repeated/foreign/zero ids, null | `ArgumentException` / `ArgumentNullException` | contract |

The MCP wrapper is covered by `Seqeron.Mcp.Analysis.Tests/ReversalDistanceTests.cs`.

## 5. Assumption Register

1. Genome ends are fixed (linear genomes): a whole-genome reversal counts as one operation (GRIMM `-L`).
2. Invalid inputs throw (not specified by the sources).

## 6. Open Questions

None for the distance. An optimal sorting scenario is not computed.
