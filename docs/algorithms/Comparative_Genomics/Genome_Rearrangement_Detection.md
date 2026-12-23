# Genome Rearrangement Detection (Breakpoints)

| Field | Value |
|-------|-------|
| Algorithm Group | Comparative Genomics |
| Test Unit ID | COMPGEN-REARR-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Implemented (per-boundary labels are exact for single operations only, §5.3) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Genome rearrangement detection compares the gene order of two genomes and reports the
positions where their order is disrupted. Given orthologous markers in genome-1 order, the
algorithm builds the corresponding signed permutation, extends it with the standard sentinels
`0` and `n+1`, and reports every consecutive pair that is not an identity adjacency as a
*breakpoint* [1][3]. Each breakpoint marks a rearrangement boundary; the count `b` gives a lower
bound on the reversal distance (`d ≥ b/2`) [3]. Multichromosomal, circular and mixed genomes are
compared as sets of adjacencies and telomeres, with breakpoint distance `d_BP = n − a − e/2` [2].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Genomes evolve by inversions and transpositions, as well as by deletions, insertions, and
duplications of fragments [1]. When the order of conserved markers is more stable than their
sequence, gene-order comparison detects large-scale rearrangements that sequence alignment
misses [1]. A genome's marker order is modelled as a *signed permutation*: each marker is an
integer carrying a `+`/`−` sign for its strand [3].

### 2.2 Core Model

A signed permutation `α = (α(1), …, α(n))` over `{1,…,n}` is extended to
`(α(0), α(1), …, α(n), α(n+1)) = (0, α(1), …, α(n), n+1)` [1][3]. The target genome is
relabelled to the identity `β = (+1, +2, …, +n)`.

A consecutive pair `(x, y)` of the extended permutation is a **breakpoint** of `α` with respect
to `β` iff "neither `(x, y)` nor `(−y, −x)` appear in (extended) `β`" [3]. Because `β`'s
adjacencies are exactly the pairs `(i, i+1)`, this reduces to the single signed test
**`y ≠ x + 1`**: a reversal negates the signs of the block it reverses, so a reversed segment
`+k, +(k+1)` becomes `−(k+1), −k`, for which `y = x + 1` still holds and no internal breakpoint
is created [3]. The breakpoint count is `b(α)`, with `b(β) = 0` [3], and equals the breakpoint
distance (a chromosome with fixed ends). It is not the same number as `d_BP` below (e.g. the
Hunter permutation: `b = 6`, `d_BP = 5`).

**Multichromosomal / circular genomes [2].** A genome is a set of adjacencies of gene extremities
(head, tail) and telomeres; chromosomes are linear or circular and unoriented. With `n` common
markers, `a` common adjacencies and `e` common telomeres, `d_BP = n − a − e/2`; a fusion or fission
counts 1. Published example: `(1 2 3 4 5)` against five one-gene linear chromosomes gives 4 [2].

Operation signatures used for classification:
- **Inversion (reversal):** `α[i,j] = (…, −α(j), …, −α(i), …)` reverses a block and **negates its
  signs** [3]; a breakpoint flanked by a sign change is an inversion boundary.
- **Transposition:** `ρ(i,j,k)` "inserts an interval `[i, j−1]` … moving genes … to a new
  location" **preserving their orientation** [1]; an orientation-preserving (sign-stable)
  discontinuity is a transposition boundary.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Identical signed gene order ⇒ 0 breakpoints. | `b(β) = 0` [3]. |
| INV-02 | A pair `(x,y)` is a non-breakpoint iff `y = x + 1` (subsumes the `(x,y)` and `(−y,−x)` clauses). | Reversals negate signs [3]. |
| INV-03 | The permutation is extended with `0` and `n+1`; boundary pairs participate. | Extended-permutation definition [1][3]. |
| INV-04 | Breakpoint count ∈ `[0, n+1]` for `n` markers on one linear chromosome (n+1 internal pairs of the extended permutation). | n+1 consecutive pairs exist [3]. |
| INV-06 | `0 ≤ d_BP ≤ n`; identical karyotypes (any chromosome order or reading direction, any rotation of a circle) give 0. | Genomes are sets of adjacencies and telomeres [2]. |
| INV-05 | A boundary with a sign reversal ⇒ Inversion; an orientation-preserving discontinuity ⇒ Transposition. | Reversal negates signs [3]; transposition preserves orientation [1]. |

### 2.5 Comparison with Related Methods

| Aspect | Breakpoint detection (this) | Reversal distance (Hannenhalli–Pevzner) |
|--------|-----------------------------|------------------------------------------|
| Quantity | counts disrupted adjacencies | minimum number of reversals |
| Cost | `O(n)` after relabelling | polynomial (cycle/graph analysis) |
| Relation | `d_BP` is a lower bound | `d ≥ d_BP / 2` [3] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `genome1Genes` | `IReadOnlyList<Gene>` | required | Genome-1 genes in chromosomal order. | Non-null; `Strand` ∈ {`'+'`,`'-'`}. |
| `genome2Genes` | `IReadOnlyList<Gene>` | required | Genome-2 genes in chromosomal order (the reference/identity). | Non-null. |
| `orthologMap` | `IReadOnlyDictionary<string,string>` | required | genome-1 gene id → genome-2 gene id (anchors). | Non-null. |
| `circularChromosomes` | `IReadOnlyCollection<string>?` | `null` | `GenomeId` values of circular chromosomes. | Others are linear. |
| `rearrangement` | `RearrangementEvent` | required | A breakpoint event for `ClassifyRearrangement`. | — |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (return) | `IEnumerable<RearrangementEvent>` | One event per breakpoint, in genome-1 order. `Position` is the genome-1 `Start` of the marker just after the boundary; `Length` is `|x − y|` of the signed pair; `TargetPosition` is `"x->y"`. Multichromosomal/circular comparisons: `TargetPosition` names the two genome-2 extremities (`"h1_h\|h4_t"`, `"h2_h\|telomere"`), `Length` is 1 (adjacency) or 0 (telomere). |
| (return) | `double` | `CalculateBreakpointDistance`: `n − a − e/2`. |
| (return) | `RearrangementType` | `ClassifyRearrangement`: Inversion or Transposition for `"x->y"` events (INV-05); otherwise the stored `Type` (which may be Translocation). |

### 3.3 Preconditions and Validation

`DetectRearrangements` throws `ArgumentNullException` for any null argument (validated eagerly
before iteration). Fewer than 2 mappable orthologs yields no events (no internal adjacency).
Orthologs whose target gene is absent in genome 2 are skipped. Gene coordinates are taken as
0-based `Start`/`End`; strand `'-'` is reverse, anything else forward. `GenomeId` names the
chromosome; list order is the gene order within it. Anchors must be one-to-one (each marker once
per genome), otherwise `ArgumentException`. Markers common to both genomes form the induced
genomes; all other genes are ignored.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate arguments (null checks).
2. Index genome-2 genes by 1-based rank.
3. Collect the common markers of both genomes (reject repeated markers).
4. One linear chromosome on each side: relabel to genome-2 order positions `1..n` (sign from
   relative strand), walk `[0, π, n+1]`, emit an event for each pair with `y ≠ x + 1`.
5. Otherwise: build the adjacency/telomere sets of both genomes and emit an event for each genome-1
   element absent from genome 2. Type: Translocation if the disrupted adjacency (for a telomere,
   the genome-2 adjacency at that end) joins two chromosomes of the other genome; else Inversion if
   the two markers' relative orientation differs between genomes; else Transposition.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- **Breakpoint rule:** pair `(x, y)` is a breakpoint iff `y ≠ x + 1` (INV-02) [3].
- **Sentinels:** `LeftSentinel = 0`, right sentinel `= n + 1` [1].
- **Classification:** sign reversal across the boundary (or a negative value involved) ⇒
  Inversion; orientation-preserving positive discontinuity ⇒ Transposition (INV-05) [1][3].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `DetectRearrangements` | O(n log n) | O(n) | n = common markers; the `log n` term is the relabelling sort, the walk is O(n). |
| `CalculateBreakpointDistance` | O(n) | O(n) | plus O(N) to index genome 2. |
| `ClassifyRearrangement` | O(1) | O(1) | parses the stored signed pair. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ComparativeGenomics.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs)

- `ComparativeGenomics.DetectRearrangements(genome1Genes, genome2Genes, orthologMap)`: returns one breakpoint event per disrupted adjacency.
- `ComparativeGenomics.CalculateBreakpointDistance(genome1Genes, genome2Genes, orthologMap, circularChromosomes)`: `n − a − e/2` [2].
- `ComparativeGenomics.ClassifyRearrangement(rearrangement)`: maps a breakpoint event to its `RearrangementType`.

### 5.2 Current Behavior

The signed pair spanning each breakpoint is stored in `RearrangementEvent.TargetPosition` as
`"x->y"` so `ClassifyRearrangement` can re-derive the type without recomputation. The search is a
single linear scan over the relative permutation; no suffix tree is used because this is not a
substring/occurrence search — it is an adjacency comparison over an already-ordered marker list
(see §9 search-reuse note). Markers are relabelled to their genome-2 order rank so the breakpoint
test is the exact signed-permutation criterion regardless of absolute coordinates.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Extended signed permutation with sentinels `0` and `n+1` [1][3].
- Breakpoint criterion `(x,y)` is a breakpoint iff neither `(x,y)` nor `(−y,−x)` is an identity adjacency, realised as `y ≠ x + 1` [3].
- Inversion = sign-negating reversal; Transposition = orientation-preserving relocation [1][3].
- Multichromosomal / circular breakpoint distance `n − a − e/2` [2].

**Intentionally simplified:**

- Type labels use the **local** signature of each boundary; they are exact when a single reversal or transposition separates the genomes. With several operations a boundary alone does not determine the scenario: the output is breakpoint boundaries, not a minimal (DCJ / Hannenhalli–Pevzner) rearrangement scenario.

**Not implemented:**

- Deletion, Insertion, Duplication: genes outside the one-to-one common set are ignored. Reversal *distance* (minimum number of reversals) is the separate unit COMPGEN-REVERSAL-001 (`CalculateReversalDistance`).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Anchors supplied as ordered ortholog map | Assumption | anchor generation delegated to ortholog/synteny units | accepted | Evidence Assumption 1 |
| 2 | `Gene.Strand` encodes the permutation sign | Assumption | strand drives inversion classification | accepted | Evidence Assumption 2 |
| 3 | Deletion/Insertion/Duplication not reported | Scope | models over a common one-to-one gene set | accepted | §5.3 Not implemented |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Identical gene order | 0 events | `b(β) = 0` [3]. |
| Fewer than 2 mappable orthologs | 0 events | no internal adjacency [3]. |
| Ortholog target absent in genome 2 | anchor skipped, no crash | robustness; mirrors synteny unit. |
| Null argument | `ArgumentNullException` | contract §3.3. |
| Two anchors share a gene | `ArgumentException` on enumeration | single-copy marker model [2]. |
| Circular chromosome rotated or read backwards | 0 events | unoriented cycle [2]. |
| Empty genomes | 0 events, no exception | contract §3.3. |

### 6.2 Limitations

Requires one-to-one markers. It reports breakpoint boundaries, not a minimum-length rearrangement
scenario; a telomere-only fission is reported as Translocation (no Fusion/Fission type exists).

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// genome1 g0..g5 mapped so the signed permutation is (-2,-3,+1,+6,-5,-4) vs identity (Hunter Lecture 16).
var events = ComparativeGenomics.DetectRearrangements(genome1, genome2, orthologMap).ToList();
// events.Count == 6   (b(alpha) = 6)
var type = ComparativeGenomics.ClassifyRearrangement(events[0]); // Inversion or Transposition
```

**Numerical / biological walk-through:**

For `α = (−2, −3, +1, +6, −5, −4)`, extended `(0, −2, −3, +1, +6, −5, −4, +7)`, the consecutive
pairs failing `y = x + 1` are `(0,−2), (−2,−3), (−3,+1), (+1,+6), (+6,−5), (−4,+7)` → **6
breakpoints**; `(−5,−4)` passes (`−4 = −5 + 1`) and is not a breakpoint — exactly the Hunter
Lecture 16 example [3].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ComparativeGenomics_DetectRearrangements_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ComparativeGenomics_DetectRearrangements_Tests.cs) — covers `INV-01`..`INV-05`
- Evidence: [COMPGEN-REARR-001-Evidence.md](../../../docs/Evidence/COMPGEN-REARR-001-Evidence.md)
- Related algorithms: [Synteny_Block_Detection](./Synteny_Block_Detection.md), [Ortholog_Identification](./Ortholog_Identification.md)

## 8. References

1. Bafna V, Pevzner PA. 1998. Sorting by Transpositions. *SIAM Journal on Discrete Mathematics* 11(2):224–240. https://doi.org/10.1137/S089548019528280X
2. Tannier E, Zheng C, Sankoff D. 2009. Multichromosomal median and halving problems under different genomic distances. *BMC Bioinformatics* 10:120. https://doi.org/10.1186/1471-2105-10-120 (section "The breakpoint distance").
3. Hunter College CSCI Computational Biology. Lecture 16: Genome rearrangements, sorting by reversals (exposition of Hannenhalli–Pevzner / Bafna–Pevzner). https://www.cs.hunter.cuny.edu/~saad/courses/compbio/lectures/lecture16.pdf
