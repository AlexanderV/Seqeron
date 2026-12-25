# Reversal Distance

| Field | Value |
|-------|-------|
| Algorithm Group | Comparative Genomics |
| Test Unit ID | COMPGEN-REVERSAL-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Implemented (signed: exact, linear time, with optimal sorting scenarios; unsigned: exact branch and bound, NP-hard; linear and circular) |
| Last Reviewed | 2026-12-25 |

## 1. Overview

The reversal (inversion) distance between two gene orders over the same genes is the minimum number of
reversals of contiguous segments that turns one into the other.

- **Signed** orders (gene strand known; a reversal also flips the strands): polynomial, solved exactly by
  Hannenhalli–Pevzner theory [1][2].
- **Unsigned** orders: NP-hard [3]; solved exactly by searching sign assignments [4], with certified bounds
  when the search budget is exhausted.

## 2. Model

Each genome is one chromosome. Multichromosomal genomes are not covered by the reversal methods
(`CalculateDcjDistance` and `CalculateBreakpointDistance` are).

**Linear** (default): the ends are fixed. After relabelling the second order to +1…+n, the first is framed as
π = (0, π_1, …, π_n, n+1). A reversal of the whole genome costs one operation.

**Circular** (`circular: true`): a genome is a cyclic order, the same when read from another gene or in the
other direction (all strands flipped). A circular instance is equivalent to a linear one on n − 1 genes [7]:
read both circles from one common gene g, in the direction that gives g the strand it has in the second
genome; the other genes are the linear permutation (GRIMM `-C` does the same [5]). Unsigned genes carry no
strand, so the distance is the smaller of the two reading directions.

### 2.1 Signed distance [2, Theorems 10.24–10.25]

`d = n + 1 − c + t`

- `c`: cycles of the breakpoint graph (adjacencies are 1-cycles).
- A **component** is an interval i…i+j (or −(i+j)…−i) containing exactly those genes and not a union of
  shorter such intervals. It is **unoriented** if it has a breakpoint and all its breakpoints have the same sign.
- `t`: cost of an optimal cover of the tree of components and chains restricted to its unoriented components:
  with L leaves, t = L if L is even or some branch holding a leaf contains a single unoriented component,
  otherwise L + 1. This equals the hurdles-plus-fortress term of Hannenhalli and Pevzner [1].

### 2.2 Unsigned distance

Every unsigned sorting sequence gives signs to the genes (read the signs backwards from the all-positive
identity), so `d_unsigned = min over sign assignments of d_signed`. Genes in a strip of three or more
consecutive genes can take the strip's direction without losing optimality [4] (GRIMM does the same [5]).
The other signs are searched by branch and bound: a partial assignment is pruned when
`n + 1 − (largest number of cycles still possible)` cannot beat the best distance found.

Properties: d ≥ ⌈b/2⌉ (b = breakpoints; a reversal removes at most two); d ≤ n − 1 [6]; d is a metric.

### 2.3 Optimal sorting scenario (signed)

`SortBySignedReversals` returns exactly d reversals. On the relative permutation:

1. While some genes k and k+1 (frames 0 and n+1 included) have opposite strands, invert the elementary
   interval of such a pair that leaves the most such pairs (its *score*). The reversal adds a cycle and, at
   maximal score, creates no new unoriented component [2, Theorem 10.21][8].
2. Otherwise only unoriented components and adjacencies are left. Apply one operation of an optimal cover of
   the component tree [2, Propositions 10.18–10.19, Theorem 10.25]: with an even number of leaves merge leaf i
   and leaf i+k of the 2k leaves in depth-first order (inversion between the points after their left frame
   elements); with an odd number cut a short branch (invert the elementary interval of the component's left
   frame element v and v+1); in a fortress (no short branch) merge the two ends of a long branch.
3. Repeat until the identity.

Every step lowers d by one, so the scenario is optimal. It is one optimal scenario among possibly many. On a
circular genome the linear instance of §2 is sorted and each reversal is mapped back to positions of the first
genome; a segment may wrap past the last position, and the final genome equals the second one up to rotation
and reflection. Unsigned genomes have no scenario method.

## 3. Contract

| Method | Returns |
|--------|---------|
| `CalculateSignedReversalDistance(p1, p2)` | exact signed distance; entries are non-zero gene ids, sign = strand |
| `CalculateReversalDistance(p1, p2)` | exact unsigned distance; throws `InvalidOperationException` (with the bounds) if not proven within `DefaultReversalSearchNodes` |
| `CalculateReversalDistanceBounds(p1, p2, maxSearchNodes)` | `(LowerBound, UpperBound)`, `IsExact` when they coincide |
| `CalculateReversalDistanceLowerBound(p1, p2)` | breakpoint bound ⌈b/2⌉, linear time |
| `SortBySignedReversals(p1, p2)` | the reversals of one optimal scenario, lazily: `(Start, End, Genome)`, 0-based inclusive positions and the signed order after the step |

All five take `circular` (default false).

Ids are arbitrary integers (signed method: non-zero, identified by absolute value). Different lengths,
repeated ids or different gene sets throw `ArgumentException`; a null order throws `ArgumentNullException`.

MCP tool `reversal_distance` calls the unsigned method, or the signed one with `signed = true`; `circular`
selects circular genomes and `includeScenario` (signed only) adds the scenario.

## 4. Complexity and practical range

| Operation | Time |
|-----------|------|
| Signed distance | O(n) (cycle count, component stack algorithm [2, Algorithm 2], tree trimming) |
| Lower bound | O(n) |
| Signed scenario | O(n²) per reversal, O(n³) for the whole scenario |
| Unsigned distance | exponential in the number of genes outside long strips; O(n) per search node |

With the default budget, random orders of up to 40 genes were solved exactly in under 0.2 s; random orders of
50 or more genes generally exhaust it (bounds only). Orders separated by few reversals are solved for hundreds
of genes. A node costs one budget unit per started block of 128 genes; above 4,000 free genes no search is made.

## 5. Verification

- Signed: equal to breadth-first search over all reversals for every signed order with n ≤ 7 and a 1-in-7
  sample of n = 8 (2.2 million cases); equal to a direct implementation of the hurdle/super-hurdle/fortress
  definitions on 20,000 structured orders (288 fortresses).
- Unsigned: equal to breadth-first search for every order with n ≤ 9 and a 1-in-7 sample of n = 10; equal to
  GRIMM 2.01 (`-L -u`) on 900 orders with n = 11–20.
- GRIMM 2.01 (`-L`) agreed on the signed orders except on fortresses (33 of the instances compared), where it
  returned one less than the Hannenhalli–Pevzner formula; for the instance examined it could not produce a
  scenario of that length.

- Circular: equal to breadth-first search over all circles modulo rotation and reflection, signed for every
  order with n ≤ 8 and unsigned for n ≤ 9; equal to GRIMM 2.01 `-C` on 3,000 signed orders (n = 8–80) and 900
  unsigned orders (n = 11–18).
- Scenarios: every signed order with n ≤ 8, linear and circular, and every all-forward order with n = 10 (and
  n = 9) gives exactly d reversals, each lowering d by one (d itself checked by breadth-first search for
  n ≤ 8); 196,000 nested unoriented instances exercising every cover case, fortresses included, and random
  orders: no failure.

## 6. Example

```csharp
ComparativeGenomics.CalculateReversalDistance([2, 3, 1, 6, 5, 4], [1, 2, 3, 4, 5, 6]);          // 3 (bound ⌈4/2⌉ = 2)
ComparativeGenomics.CalculateSignedReversalDistance([-2, -3, 1, 6, -5, -4], [1, 2, 3, 4, 5, 6]); // 4
```

```csharp
foreach (var step in ComparativeGenomics.SortBySignedReversals([2, 1], [1, 2]))
    Console.WriteLine($"{step.Start}..{step.End} -> {string.Join(' ', step.Genome)}");   // three reversals
```

## 7. Related

- Tests: [ComparativeGenomics_CalculateReversalDistance_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ComparativeGenomics_CalculateReversalDistance_Tests.cs)
- Code: [ComparativeGenomics.Reversals.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Reversals.cs)
- Evidence: [COMPGEN-REVERSAL-001-Evidence.md](../../Evidence/COMPGEN-REVERSAL-001-Evidence.md)
- [Genome_Rearrangement_Detection.md](./Genome_Rearrangement_Detection.md)

## 8. References

1. Hannenhalli S, Pevzner PA. 1999. Transforming cabbage into turnip. J. ACM 46(1):1–27.
2. Bergeron A, Mixtacki J, Stoye J. The inversion distance problem (book chapter).
   https://gi.cebitec.uni-bielefeld.de/_media/teaching/2018winter/cg/inversionbergeron.pdf
3. Caprara A. 1997. Sorting by reversals is difficult. RECOMB'97, 75–83.
4. Hannenhalli S, Pevzner PA. 1996. To cut … or not to cut. SODA'96, 304–313.
5. Tesler G. GRIMM 2.01 source. https://mathweb.ucsd.edu/~gptesler/grimm/DIST/index.html
6. Bafna V, Pevzner PA. 1996. Genome rearrangements and sorting by reversals. SIAM J. Comput. 25(2):272–289.
7. Meidanis J, Walter MEMT, Dias Z. 2000. Reversal distance of signed circular chromosomes. Technical report
   IC-00-23, University of Campinas (not opened here; the reduction was confirmed by breadth-first search and GRIMM).
8. Bergeron A. 2001. A very elementary presentation of the Hannenhalli-Pevzner theory. CPM 2001, LNCS
   2089:106–117 (the score rule, used as restated in [2], Theorem 10.21).
