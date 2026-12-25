# Test Specification: COMPGEN-REVERSAL-001

**Test Unit ID:** COMPGEN-REVERSAL-001
**Area:** Comparative
**Algorithm:** Reversal Distance (exact)
**Status:** ☑ Complete
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-25

---

## 1. Evidence Summary

See [Evidence](../../docs/Evidence/COMPGEN-REVERSAL-001-Evidence.md) (revision 2026-12-23) and
[algorithm doc](../../docs/algorithms/Comparative_Genomics/Reversal_Distance.md).

- Signed distance `d = n + 1 − c + t` (Hannenhalli–Pevzner; Bergeron–Mixtacki–Stoye Theorems 10.24–10.25).
- Unsigned distance = minimum signed distance over sign assignments; NP-hard (Caprara 1997).
- Lower bound `d ≥ b − c`, c bounded by the surrogate alternating-cycle program (Caprara, Lancia & Ng 2001).

## 2. Canonical Methods Under Test

| Method | Type |
|--------|------|
| `CalculateReversalDistance` | exact unsigned distance |
| `CalculateSignedReversalDistance` | exact signed distance |
| `CalculateReversalDistanceBounds` | bounds under a search budget |
| `CalculateReversalDistanceLowerBound` | breakpoint bound ⌈b/2⌉ |
| `SortBySignedReversals` | optimal signed scenario |
| `SortByReversals` | optimal unsigned scenario |

All take `circular` (default false).

## 3. Invariants

| ID | Invariant |
|----|-----------|
| INV-1 | d(π, π) = 0 |
| INV-2 | d ≥ 0 |
| INV-3 | d(α, β) = d(β, α) |
| INV-4 | unsigned d ≤ n − 1 (diameter, Bafna & Pevzner 1996) |
| INV-5 | ⌈b/2⌉ ≤ d ≤ number of reversals applied |
| INV-6 | a scenario has d reversals, each lowering d by one, and ends at the second genome (same circle when circular) |
| INV-7 | circular distance is unchanged by rotating or reflecting either genome |
| INV-8 | an unsigned scenario has exactly d reversals and ends at the second genome |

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
| zero budget, family m = 6 | lower bound 10, not exact (d = 12) | Caprara–Lancia–Ng Theorem 7 family |
| zero budget, Gollan γ12 | exact 11 | reference program (scipy) |
| zero budget, family m = 2…6 | lower bound 4, 6, 7, 9, 10 | published value m/2 |
| random 60 genes | exact, cycle bound far above ⌈b/2⌉ | scenario certifies the upper bound |
| unsigned scenarios: all orders n ≤ 7 (linear, circular); Hunter, γ12, family; random arbitrary ids n < 30 | d steps ending at the second genome | breadth-first search |
| unsigned scenario: unproven, null, repeated id, negative budget | exceptions | contract |
| random 300 genes | `InvalidOperationException` | contract (NP-hard) |
| different lengths, repeated/foreign/zero ids, null | `ArgumentException` / `ArgumentNullException` | contract |
| circular rotations / reflections; [2,1], [-1], [1,-2] signed circles | 0; 0, 0, 1 | definition, breadth-first search |
| all circular unsigned n ≤ 7, signed n ≤ 6 | breadth-first search | definition |
| scenarios: all signed n ≤ 5 linear, n ≤ 6 circular | d steps, each d − 1 | definition |
| scenarios: chapter P1, P2, Hunter, [2,1], fortress | 5, 13, 4, 3, 16 steps | chapter, GRIMM, formula |
| scenarios: all forward orders n ≤ 8; random ids and strands n < 60 | optimal | Theorem 10.25 |
| segment wrapping past the last position | 1 step | breadth-first search |

The MCP wrapper is covered by `Seqeron.Mcp.Analysis.Tests/ReversalDistanceTests.cs`.

## 5. Assumption Register

1. Linear genome ends are fixed: a whole-genome reversal counts as one operation (GRIMM `-L`). Circular genomes
   are equal up to rotation and reflection (GRIMM `-C`).
2. Invalid inputs throw (not specified by the sources).

## 6. Open Questions

None.
