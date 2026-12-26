# Genome Rearrangement Detection (Breakpoints)

| Field | Value |
|-------|-------|
| Algorithm Group | Comparative Genomics |
| Test Unit ID | COMPGEN-REARR-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Implemented (per-boundary labels are exact for single operations only, §5.3) |
| Last Reviewed | 2026-12-25 |

## 1. Overview

Genome rearrangement detection compares the gene order of two genomes and reports the
positions where their order is disrupted. Given orthologous markers in genome-1 order, the
algorithm builds the corresponding signed permutation, extends it with the standard sentinels
`0` and `n+1`, and reports every consecutive pair that is not an identity adjacency as a
*breakpoint* [1][3]. Each breakpoint marks a rearrangement boundary; the count `b` gives a lower
bound on the reversal distance (`d ≥ b/2`) [3]. Multichromosomal, circular and mixed genomes are
compared as sets of adjacencies and telomeres, with breakpoint distance `d_BP = n − a − e/2` [2].

The double-cut-and-join (DCJ) distance with an optimal sorting scenario [7][4] gives the minimum number of
operations for the same genomes (§4.4); with unequal gene content (no duplicated genes) the DCJ-indel distance and
sorting [6][8] are in §4.5.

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

**Fusion and fission [4][5].** The double-cut-and-join operation on two telomeres "makes no cut, and it corresponds to
a fusion of chromosomes, its inverse operation is a fission that makes one cut in a chromosome" [5]: two telomeres
become one adjacency (fusion) or one adjacency becomes two telomeres (fission). On a circle the same operations are
circularization and linearization [4].

**Genes of one genome only [6].** With unequal gene content (no duplications) the markers of one genome between two
common extremities (or between a common extremity and a telomere, or a whole chromosome) form the label of a
*G-adjacency*; consecutive unique markers can be inserted or deleted in one operation [6].

Operation signatures used for classification:
- **Inversion (reversal):** `α[i,j] = (…, −α(j), …, −α(i), …)` reverses a block and **negates its
  signs** [3]; a breakpoint flanked by a sign change is an inversion boundary.
- **Transposition:** `ρ(i,j,k)` "inserts an interval `[i, j−1]` … moving genes … to a new
  location" **preserving their orientation** [1]; an orientation-preserving (sign-stable)
  discontinuity is a transposition boundary.

**Double cut and join [7][4].** A DCJ operation cuts at most two adjacencies / telomeres and rejoins the freed
extremities in another way (two adjacencies → two adjacencies; adjacency + telomere → adjacency + telomere; two
telomeres → one adjacency, and its inverse). The *adjacency graph* AG(A, B) has the adjacencies and telomeres of both
genomes as vertices and one edge per gene extremity. With `N` common genes, `C` cycles and `I` odd paths,
`d_DCJ = N − (C + I/2)` (Theorem 1 of [4]), equal to `b − c` of [7] (Remark 1 of [4]). Published example: for
`A = {(a c −d), circular (b e), (f g)}` and `B = {circular (a b), (c d), (e), circular (f g)}`, `d_DCJ = 5` [4].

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
| (return) | `RearrangementType` | `ClassifyRearrangement`: Inversion or Transposition for `"x->y"` events (INV-05); otherwise the stored `Type` (Translocation, Fusion, Fission, Deletion, Insertion). |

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
   element absent from genome 2. Type, first match: **Fission** if both extremities of the adjacency are
   telomeres of two different genome-2 chromosomes; **Fusion** if the telomere is joined in genome 2 to a
   telomere of another genome-1 chromosome (two events per fusion); **Translocation** if the disrupted
   adjacency (for a telomere, the genome-2 adjacency at that end) joins two chromosomes of the other genome;
   **Inversion** if the two markers' relative orientation differs between genomes; else **Transposition**.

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
| `FindUnsharedGeneSegments` | O(N log N) | O(N) | N = genes of both genomes (the sort of the common markers). |

### 4.4 DCJ distance and sorting

`CalculateDcjDistance` walks every path and cycle of AG(A, B) over the same extremity links as §4.1 step 5 (O(n)).
`SortByDcj` is Algorithm 2 of [4]: for each adjacency `{p, q}` of genome 2 whose extremities are in different elements
`u`, `v`, replace them by `{p, q}` and `(u∖{p}) ∪ (v∖{q})`; then split each adjacency of genome 1 that holds a telomere
of genome 2. Each step is returned with the cut and joined elements, the resulting genome and its effect on the
chromosomes (figures 2-4 of [4]): Inversion, Translocation, Fusion, Fission, Circularization, Linearization,
Excision, Integration, CircularFusion, CircularFission. Operations are produced lazily, O(n) each. The scenario is one
optimal scenario; it may pass through circular chromosomes even between linear genomes (the HP model, which forbids
them, is a different distance [4]).

**Unequal gene content.** DCJ is defined on equal, unduplicated gene sets [4]. `CalculateDcjDistance` / `SortByDcj`
remove genes without an ortholog first (distance between the induced genomes; a chromosome without a common gene
disappears) and count no indel; §4.5 counts them.

**Verification.** Exhaustive breadth-first search over all DCJ operations, independent of the library: distances for
all 583,696 ordered pairs of genomes on 4 genes (and all pairs on 1-3 genes); scenarios (each step a DCJ operation,
type, cut / joined, final genome, length = BFS distance) for 133,880 pairs on 1-7 genes; 0 differences.

### 4.5 DCJ-indel distance and sorting

Model [6][8]: DCJ operations, deletions of a contiguous segment of genome-1-only genes and insertions of a contiguous
segment of genome-2-only genes, each of cost 1; common genes are never deleted or inserted; no duplicated genes;
intermediate genomes may contain circular chromosomes (general, not the restricted model).

The relational graph has the common-gene adjacencies and telomeres of both genomes, each labelled with the unique genes
between its ends; a linear chromosome without a common gene is a path of its own, a circular one a *singleton*. A *run*
is a maximal sequence of labelled vertices of one genome along a component (empty labels do not break it); a component
with `Λ ≥ 1` runs has indel-potential `λ = ⌈(Λ + 1)/2⌉`, else 0 ([8] Proposition 17; singletons 1). Paths are typed by
their end genomes and runs (AA_A, AA_B, AA_AB, BB_A, BB_B, BB_AB, AB_AB, AB_BA), and

`d = d_DCJ + Σ λ(C) − 2P − 3Q − 2T − S − 2M − N` ([8] Theorem 8),

where P, Q, T, S, M, N count the recombination groups of [8] Table 5.3, applied greedily in that order.
`CalculateDcjIndelDistance` computes it (one walk per component). `SortByDcjIndel` follows [8] Algorithm 5.1 (sorting
with a minimum number of DCJs): path recombinations (AA with BB first, which are gaining), then in every DCJ-unsorted
component gaining DCJs that keep `λ`, then the deletions; operations are found on both genomes and those of genome 2
are reported reversed (a deletion there is an insertion). The DCJ inside a step is chosen by evaluating the formula
(cuts before or after a label), so every reported operation lowers the distance by exactly one. Cost: polynomial,
quadratic per operation within a component (1,000 common genes with about 400 unique: a few seconds); the distance is linear.

**Verification.** Independent Python search over gene-level DCJs, segment deletions and insertions. Exhaustive BFS:
about 950,000 genome pairs (0-3 common genes, up to 2 unique per genome; linear, circular, multichromosomal) with equal
distances, every checked scenario legal, of length = distance and with the smallest number of DCJs among optimal ones.
Random pairs up to 8 common genes: several hundred thousand legal scenarios of formula length that exercise all
recombination groups, and on over 2,000 pairs no operation (more than 1.2 million neighbours) lowers the formula by more
than one (together: exactness on those pairs).

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ComparativeGenomics.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs)

- `ComparativeGenomics.DetectRearrangements(genome1Genes, genome2Genes, orthologMap)`: returns one breakpoint event per disrupted adjacency.
- `ComparativeGenomics.CalculateBreakpointDistance(genome1Genes, genome2Genes, orthologMap, circularChromosomes)`: `n − a − e/2` [2].
- `ComparativeGenomics.CalculateDcjDistance(genome1Genes, genome2Genes, orthologMap, circularChromosomes)`: `N − (C + I/2)` [4] (`ComparativeGenomics.Dcj.cs`).
- `ComparativeGenomics.SortByDcj(...)`: one optimal DCJ scenario [4]. MCP: `dcj_distance`.
- `ComparativeGenomics.CalculateDcjIndelDistance(...)` / `SortByDcjIndel(...)`: DCJ-indel distance and one optimal scenario [6][8] (`ComparativeGenomics.DcjIndel.cs`). MCP: `dcj_distance` with `countIndels`.
- `ComparativeGenomics.ClassifyRearrangement(rearrangement)`: maps a breakpoint event to its `RearrangementType`.
- `ComparativeGenomics.FindUnsharedGeneSegments(genome1Genes, genome2Genes, orthologMap, circularChromosomes)`: one `Deletion` (genome 1) or `Insertion` (genome 2) event per maximal run of genes without an ortholog [6]; `Length` = number of genes, `GenomeId`/`Position` = first gene of the run, `TargetPosition` = the flanking extremities (`"h1_h|h2_t"`, `"telomere|h1_t"`, `"telomere|telomere"`; null for a whole circle).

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
- Fusion / fission labels as the telomere cases of DCJ on linear chromosomes [4][5].
- Unshared gene segments as the labels of the G-adjacencies [6].

**Intentionally simplified:**

- Type labels use the **local** signature of each boundary; they are exact when a single reversal, transposition, fusion or fission separates the genomes. With several operations a boundary alone does not determine the scenario: the output of `DetectRearrangements` is breakpoint boundaries, not a minimal rearrangement scenario (`SortByDcj` gives a minimal DCJ scenario).
- Unshared segments are reported as they stand in the given genomes. A DCJ scenario can accumulate several runs and delete or insert them at once [6], so the number of events is an upper bound of the indel operations; `CalculateDcjIndelDistance` (§4.5) gives the DCJ-indel distance.

**Not implemented:**

- `Duplication`: never produced. The models used here are defined without duplicated markers [2][6] and the input carries no homology between genes of one genome; an extra copy appears in an unshared segment. Reversal *distance* (minimum number of reversals) is the separate unit COMPGEN-REVERSAL-001 (`CalculateReversalDistance`).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Anchors supplied as ordered ortholog map | Assumption | anchor generation delegated to ortholog/synteny units | accepted | Evidence Assumption 1 |
| 2 | `Gene.Strand` encodes the permutation sign | Assumption | strand drives inversion classification | accepted | Evidence Assumption 2 |
| 3 | Duplication not reported; Deletion/Insertion only from `FindUnsharedGeneSegments` | Scope | breakpoint models are over a common one-to-one gene set | accepted | §5.3 |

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

Requires one-to-one markers. `DetectRearrangements` reports breakpoint boundaries; the minimum-length scenario is that of the DCJ model (§4.4),
not of Hannenhalli–Pevzner. Exchanges of adjacencies between circular chromosomes (excision / integration of a circle) are labelled
Translocation: they are not telomere operations.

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
4. Bergeron A, Mixtacki J, Stoye J. 2006. A unifying view of genome rearrangements. WABI 2006, LNBI 4175:163–173. https://www.techfak.uni-bielefeld.de/~stoye/files/wabi2006final.pdf
5. Bergeron A, Mixtacki J, Stoye J. 2008. On computing the breakpoint reuse rate in rearrangement scenarios. RECOMB-CG 2008. https://www.techfak.uni-bielefeld.de/~stoye/files/rcg2008final.pdf
6. Braga MDV, Willing E, Stoye J. 2010. Genomic distance with DCJ and indels. WABI 2010 (journal version: J. Comput. Biol. 18:1167–1184, 2011). https://www.techfak.uni-bielefeld.de/~stoye/files/wabi2010final_dcjindel.pdf
7. Yancopoulos S, Attie O, Friedberg R. 2005. Efficient sorting of genomic permutations by translocation, inversion and block interchange. *Bioinformatics* 21(16):3340–3346. https://doi.org/10.1093/bioinformatics/bti535
8. Braga MDV. Genome Comparison: Large-scale Rearrangements and Indels (habilitation thesis, Bielefeld), chapter 5. https://www.cebitec.uni-bielefeld.de/~mbraga/doc/bragaHabilitation.pdf
