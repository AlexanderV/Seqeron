# Overlap-Layout-Consensus (OLC) Assembly

> **Baseline / reference method.** OLC is an important classical assembler paradigm; de Bruijn approaches are often more practical for many read regimes. See [Legacy / Baseline Methods](../CANONICAL_MAP.md).

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-OLC-001 |
| Related Projects | Seqeron.Genomics.Alignment |
| Implementation Status | Heuristic (GREEDY layout; exact layout is NP-complete) |
| Last Reviewed | 2026-09-28 |

## 1. Overview

Overlap-Layout-Consensus (OLC) is a *de novo* genome-assembly paradigm that reconstructs
long contiguous sequences (contigs) from many shorter reads. It proceeds in three stages:
compute pairwise suffix-prefix **overlaps** between reads, arrange the reads into a
**layout** (a path through the resulting overlap graph), and read off a **consensus**
sequence for each layout [1][2]. OLC is a heuristic: exact layout is equivalent to
finding a Hamiltonian path through the overlap graph, which is NP-complete [1], so
practical implementations (including this one) use greedy overlap chaining. It is exact
for unambiguous (non-repeat) read tilings and degrades — splitting or mis-resolving — on
repeats longer than the read length [3].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Shotgun sequencing yields many reads sampled from unknown positions of a genome. When a
suffix of one read matches a prefix of another, the two reads likely overlap in the
genome ("first law of assembly") [3]. Assembly stitches such overlapping reads back into
the original sequence.

### 2.2 Core Model

For reads `A` and `B`, the overlap `overlap(A → B)` is the length of the **longest**
suffix of `A` that equals a prefix of `B`, provided that length is ≥ a minimum threshold
`l` [2 (p.5, p.10)][3 (p.16)]. The **overlap graph** has one node per read and a directed
edge `A → B` weighted by `overlap(A → B)` whenever that overlap is ≥ `l` [1][2 (p.20)][3 (p.23)].

The **layout** is a path through the overlap graph visiting reads in genome order; in the
ideal noise-free case it is a Hamiltonian path, and traversing it while merging
overlapping reads reconstructs the genome [1]. Because finding a Hamiltonian path is
NP-complete [1], real assemblers approximate the layout, typically by transitive-edge reduction
of the overlap graph and emitting one contig per non-branching stretch [2 (p.21–25)]. This
`AssembleOLC` approximates it **greedily** (§4.1 step 2, §5.2); the reduced string graph with unbranched-path (unitig) layout is the separate method `AssembleStringGraph` ([String_Graph_Assembly](String_Graph_Assembly.md)). The **consensus** assigns each column of the read pile-up its
majority-vote nucleotide [2 (p.28)].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Reads are error-free for the exact-overlap path (identity 1.0) | With sequencing error, true overlaps fall below the identity threshold or spurious branches appear; `minIdentity` < 1.0 admits mismatches but can also admit false overlaps [2 (p.11–15, p.26)] |
| ASM-02 | Repeats are shorter than the read length | Repeats ≥ read length collapse; the layout cannot determine which in-paths pair with which out-paths, so contigs split or mis-join [3 (p.58–62)] |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | The overlap graph contains no self-edge (`ReadIndex1 ≠ ReadIndex2`) | A read is not overlapped against itself [1][2 (p.5)] |
| INV-02 | Every reported overlap length is ≥ `minOverlap` and ≤ min(len(A), len(B)) | Threshold `l` and the suffix-prefix definition [2 (p.5, p.10)] |
| INV-03 | The reported overlap for an ordered pair is the single longest qualifying suffix-prefix match | "report only the longest suffix/prefix match" [2 (p.10)] |
| INV-04 | An assembled contig is a superstring of its constituent reads; its length ≤ Σ read lengths and ≥ the longest single read | Merging along a layout path concatenates non-overlapping suffixes [1][3 (p.26)] |
| INV-05 | When the overlap graph is edgeless, each read becomes its own contig | No edge ⇒ no chaining; reads pass through as singletons [1] |

### 2.5 Comparison with Related Methods

| Aspect | OLC (this algorithm) | de Bruijn graph (DBG) |
|--------|----------------------|------------------------|
| Graph node | one read | one (k−1)-mer |
| Layout target | Hamiltonian path (NP-complete) | Eulerian path (polynomial) [1] |
| Best fit | longer reads, fewer reads | very many short reads [1] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `reads` | `IReadOnlyList<string>` | required | Sequence reads (overlap-graph nodes) | null/empty → empty result |
| `parameters.MinOverlap` | `int` | 20 | Minimum overlap length `l` | ≥ 1; longer = stricter |
| `parameters.MinIdentity` | `double` | 0.9 | Minimum fractional identity over the overlap window | 0.0–1.0; 1.0 = exact match |
| `parameters.MinContigLength` | `int?` | null = 100 | Contigs shorter than this are discarded. 20 / 0.9 / 100 are Seqeron conveniences (20 / 0.9 = ABySS `MergeContigs` values); the OLC reference (GREEDY, Langmead `greedy_scs`) has no minimum overlap, identity or contig length. Per-assembler defaults (R4-WP2): the string graph uses SGA's 45 / 1.0 / 0, the de Bruijn graph Velvet's 2k − 1 | ≥ 0 |
| `minOverlap` (FindAllOverlaps) | `int` | 20 | Edge threshold `l` | ≥ 1 |
| `minIdentity` (FindAllOverlaps) | `double` | 0.9 | Edge identity threshold | 0.0–1.0 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `AssemblyResult.Contigs` | `IReadOnlyList<string>` | Assembled contigs (after the min-length filter) |
| `AssemblyResult.TotalReads` | `int` | Number of input reads |
| `AssemblyResult.N50` | `double` | N50 of the contig length distribution |
| `AssemblyResult.LongestContig` | `int` | Longest contig length |
| `AssemblyResult.TotalLength` | `int` | Sum of contig lengths |
| `FindAllOverlaps` → `Overlap` | record | Edge `(ReadIndex1 → ReadIndex2, OverlapLength, Position1, Position2)` |

### 3.3 Preconditions and Validation

Reads are 0-indexed. `AssembleOLC(null)` and `AssembleOLC([])` return an empty
`AssemblyResult` (no exception); a null *read* raises `ArgumentException`. `FindAllOverlaps(null)`,
`FindOverlap(null, …)`, `CalculateIdentity(null, …)` raise `ArgumentNullException` (a null read element in
`FindAllOverlaps`/`CalculateStats` raises `ArgumentException`; `CalculateStats` no longer counts a null contig as length 0). Overlap matching is **case-insensitive** (identity is
computed on upper-cased characters). The alphabet is unconstrained (any `char` strings;
DNA/RNA/protein all work). `Position2` of an overlap is always 0 (prefix of the second
read). Identity is the fraction of matching positions over the overlap window; an overlap
is accepted only if identity ≥ `minIdentity`.

## 4. Algorithm

### 4.1 High-Level Steps

1. **Overlap:** for every ordered pair (i, j), i ≠ j, find the longest suffix-of-read[i] /
   prefix-of-read[j] match of length ≥ `MinOverlap` and identity ≥ `MinIdentity`; record it
   as a weighted edge (`FindAllOverlaps` / `FindOverlap`).
0. **Containment:** a read `j` is *contained* in read `i` when `i` dominates it (longer, or
   equal length and lower index — identical copies keep the first) and some length-|j| window
   of `i` has identity ≥ `MinIdentity` (and |j| ≥ `MinOverlap`). Contained reads are removed
   from the overlap graph (Myers 2005) and later placed at their offset inside the container.
1. (Overlap step above, on the substring-free reads.)
2. **Layout — GREEDY** (Blum, Jiang, Li, Tromp & Yannakakis 1994): scan edges in
   non-increasing overlap order (ties: lower `ReadIndex1`, then lower `ReadIndex2`); take
   edge i → j iff i has no successor yet, j has no predecessor yet, and the edge does not
   close a cycle (union-find). Each resulting path, from a read with no predecessor, is one
   contig. This equals Langmead's `greedy_scs` (repeatedly merge the pair with maximal
   overlap) on a substring-free read set.
3. **Consensus:** reads are placed at ungapped column offsets
   (`offset(next) = offset(cur) + |cur| − overlap`; contained reads at container offset +
   window position). A one-read contig is the read verbatim; otherwise each column is resolved
   by majority vote via `SequenceAssembler.ComputeConsensus` (Biopython `dumb_consensus`
   rule, threshold 0.5; a column without a strict majority → `N`; residues upper-cased)
   [2 (p.28)]. Discard contigs shorter than `MinContigLength`, then compute statistics.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Edge weight = overlap length (no scoring matrix; no penalties). The only thresholds are
  the caller-supplied `MinOverlap` (`l`) and `MinIdentity` [2 (p.5, p.10)].
- Layout tie-break: edges processed in descending overlap length, then ascending
  (`ReadIndex1`, `ReadIndex2`); an edge is taken only if it keeps the layout a set of
  vertex-disjoint paths (out-degree ≤ 1, in-degree ≤ 1, acyclic).
- Default (ungapped) identity over a window = `(L − Hamming)/L`, Hamming from the canonical
  `SequenceExtensions.HammingDistance` (PAT-APPROX-001), case-insensitive.
- `MinOverlap < 1` or `MinIdentity ∉ [0, 1]` → `ArgumentOutOfRangeException` (a 0-length
  "overlap" is no overlap). Omitted parameters → `SequenceAssembler.DefaultParameters`
  (20 / 0.9 / 31 / 100).
- No biological constants are involved; there are no fixed numeric tables in the OLC path.

### 4.2.1 Gapped overlaps (`allowIndels`, R1-WP18, A1-2)

`FindOverlapGapped` / `FindAllOverlapsGapped` and `AssembleOLC(reads, parameters, includeReverseComplement, allowIndels: true)` replace the
Hamming window by an affine-gap suffix/prefix overlap alignment (`OverlapAlignment`, ABySS `alignOverlap` scoring 5/−4/−12/−4, Gotoh
optimum): an overlap needs `matches ≥ MinOverlap` and `matches / columns ≥ MinIdentity` (ABySS `MergeContigs` test; the reported overlap is the
best-scoring one, not the longest). Edges are taken GREEDY by descending matches (both strands: an edge is consumed with its twin, which must
qualify too). The consensus of a layout is the Biopython-`dumb_consensus` of a multiple alignment built by gluing the pairwise alignments of
consecutive path reads (a read's overlap residues go to its predecessor's columns, residues the predecessor lacks open a new gap column in every
earlier row), dropping columns where gaps outnumber bases among the rows spanning them. This is a progressive/star approximation of a true MSA
(neighbour alignments only); contained reads are still detected ungapped (Hamming window) and placed at their ungapped offset in the container.
No exact-seed prefilter exists for gapped overlaps (an indel breaks the pigeonhole diagonal argument): all N² pairs are aligned, O(N²·L²).
Oracle: the alignment step is checked against ports of EMBOSS/ABySS and Biopython (see `ASSEMBLY-OLC-001-Evidence.md`); the layout by
reconstruction tests (random tilings with 1 % indels: 40/40 within edit distance 6 of the genome).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `FindAllOverlaps` exact (`MinIdentity` = 1.0), generalized suffix array | O(N log² N) build + O(a') | O(N) | R3-WP5 (F421): Gusfield §7.10 / Ohlebusch & Gog 2010 on the suffix array + LCP array of S₀$₀…S_{k-1}$_{k-1} (prefix-doubling construction; a' = number of (i, j, length ≥ MinOverlap) suffix–prefix matches, ≥ the reported edges); edges and order identical to the all-pairs scan |
| `FindAllOverlaps` (`MinIdentity` < 1) | O(N log² N + Σ_L (h_L+1) · n_reads · seg log N + #end-aligned seed hits · n) expected | O(N + a) | per-length pigeonhole seeds ⌊L/(h_L+1)⌋ on the generalized suffix array, only occurrences lining up with the end of read i verified (R3-WP10, F450); output identical to the all-pairs scan; falls back to it when no exact seed is guaranteed (seed length < 1, e.g. `MinIdentity` 0) |
| `FindAllOverlaps` (all-pairs reference) | O(N²) = O(d²n²) | O(a) | d reads of length n, N = dn, a = #edges; Langmead OLC p.16 |
| `FindOverlap` (one pair) | O(n²) | O(1) | scans overlap lengths from longest down, O(n) identity each |
| `AssembleOLC` | O(containment + overlaps + a log a) | O(N) | exact mode (`MinIdentity` = 1.0): containment by substring search on the suffix array, O(Σ|read| log N + occurrences); approximate mode (R3-WP9, F440): containment by pigeonhole exact seeds on the same suffix array, O(Σ|read| log N + #seed hits · n) expected, output identical to the O(N²·n) window search; both-strand mode doubles the node count |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [SequenceAssembler.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs)

- `SequenceAssembler.AssembleOLC(reads, parameters)`: full OLC pipeline (overlap → greedy layout → chain merge → stats), single-strand (Blum GREEDY SCS).
- `SequenceAssembler.AssembleOLC(reads, parameters, includeReverseComplement)`: with `true` the reads are double-stranded DNA (Myers 2005 bidirected string graph, §5.2).
- `SequenceAssembler.FindAllOverlaps(reads, minOverlap, minIdentity)`: builds the overlap graph (edges).
- `SequenceAssembler.FindAllOverlaps(reads, minOverlap, minIdentity, CancellationToken, IProgress)`: cancellable/progress-reporting variant of the above (delegates to the same `FindOverlap`).
- `SequenceAssembler.FindOverlap(seq1, seq2, minOverlap, minIdentity)`: longest suffix-prefix overlap for one ordered pair (internal building block).

### 5.2 Current Behavior

- **Suffix-tree reuse evaluated, not used; seed-filtered all-pairs instead.** A generalized suffix
  tree gives O(N + a) for exact suffix-prefix overlaps [2 (p.6–10)] but cannot model the
  `MinIdentity` < 1.0 mismatches; Langmead notes the all-pairs scan "is more flexible, allowing
  mismatches" [2 (p.16)]. To avoid the O(N²·n²) cost, `FindAllOverlaps` front-loads a
  **pigeonhole k-mer prefilter** with *identical output*: an overlap of length L with identity ≥ `MinIdentity`
  has at most m(L) = max{h : (L − h)/L ≥ `MinIdentity`} mismatches, so one of m(L)+1 segments is mismatch-free
  and the two reads share an exact k-mer of length s = min over L ∈ [`MinOverlap`, longest read] of
  ⌊L/(m(L)+1)⌋ (e.g. 6 for 20/0.9, 7 for 30/0.9). Reads are indexed by their (case-folded) s-mers; every shared s-mer
  at suffix/prefix diagonal L is a candidate (i, j, L), and only candidates are verified (descending L, first that
  passes the identity test wins — the same "longest qualifying overlap" as `FindOverlap`). When s < 1 (e.g.
  `MinIdentity` = 0) the all-pairs scan is used. Differential test: 5000 random read sets equal the
  all-pairs reference edge for edge.
- **Strand model (`includeReverseComplement`).** Default `false`: single-strand GREEDY SCS (Blum et al.
  1994; Langmead `greedy_scs`), a read and its reverse complement are unrelated. With `true`
  (Myers 2005 / Kececioglu & Myers 1995 bidirected overlap graph): both orientations of every
  non-contained read are nodes; an overlap u → v implies its twin rc(v) → rc(u) of equal length; GREEDY takes an
  edge only if out(u) and in(v) are free and the two reads are in different components, and consumes the
  edge together with its twin (a read can never occur twice, not even as its own reverse complement);
  containment is tested on both strands and contained reads are placed (reverse-complemented where
  needed) for the consensus; each {contig, reverse complement} pair is reported once, as the ordinally smaller string
  (case-insensitive), like `AssembleDeBruijn`; `AssembledReads` counts reads on either strand. Oracle:
  `tools/review/oracles/B10/ASSEMBLY-OLC-001-strand.py` (whole-string greedy SCS over reads + RC), 2,300 random repeat-free tilings agree.
- The layout is the **GREEDY** superstring heuristic (degree + no-cycle constraints) rather
  than transitive reduction + Hamiltonian search; it resolves unambiguous chains exactly but
  does not optimally resolve repeats (see 5.3).
- Contained reads (incl. duplicate reads) are removed before layout and used only for consensus.
- Overlap matching is case-insensitive; `Position2` is always 0. Multi-read contigs are
  upper-case consensus strings; single-read contigs are the read verbatim.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Suffix-prefix overlap definition with minimum length `l`, reporting only the longest match per ordered pair [2 (p.5, p.10)].
- Overlap graph as a directed graph with one node per read and edges weighted by overlap length [1][2 (p.20)][3 (p.23)].
- Three-stage Overlap → Layout → Consensus structure; singleton reads with no edge pass through as their own contigs [1][2 (p.4, p.25)].

**Intentionally simplified:**

- Layout uses the GREEDY heuristic instead of an exact Hamiltonian-path search (NP-complete [1]); **consequence:** repeat-containing inputs may be split or mis-resolved rather than optimally laid out; GREEDY is a 4-approximation of the shortest superstring (Blum et al. 1994) [3 (p.57)].
- By default consensus is an ungapped per-column majority vote (overlaps are Hamming/ungapped, so indels inside an overlap are not modelled); the opt-in `allowIndels` mode (§4.2.1) models indels.

**Not implemented:**

- Transitive-edge reduction and unitig layout are **not part of `AssembleOLC`** (its layout is the GREEDY edge selection of §4.1, in the double-stranded mode over the bidirected overlap graph); they are implemented by `SequenceAssembler.AssembleStringGraph` (default: the real SGA pipeline preprocess / overlap / assemble; with `StringGraphOptions.Layout = CompactUnitig`: Myers 2005 Algorithm 1, containment removal, tip and bubble removal, unitigs): see [String_Graph_Assembly](String_Graph_Assembly.md).
- Spurious-branch (tip) pruning of the overlap graph [2 (p.26)] in `AssembleOLC` is an **opt-in** since R4-WP11b (A21-42, F592): `pruneTips`, `minTipLength` (default 300), `tipRounds` (default 10). Langmead's notes (p.26) only say that error-induced dead-end branches "should be pruned" and give no length, and the OLC reference (`greedy_scs`) has no such step, so the **default stays off** (no source defines a default for the greedy layout). The precise procedure is Myers (2005) / SGA `assemble`: on the transitively reduced overlap graph (Myers Algorithm 1, fuzz 10) the unbranched chains are compacted and every unit with no edge at one end and a spelled length below `trimLengthThreshold` (`assemble.cpp:73` = 300, option `-l`) is removed, up to `-x` = 10 rounds (`SGTrimVisitor`, the same `CleanStringGraph` code as `AssembleStringGraph`, with edge cap, small-repeat resolution and bubble smoothing off). The reads of a removed unit (and reads contained in them) take no part in the greedy layout and are not counted as assembled; the layout of the remaining reads is the unchanged GREEDY selection. SGA's rule also removes a short chain at a true end of the read set that a branch has cut off (it cannot tell it from an error tip); Velvet's `clipTips` (2k) is the de Bruijn analogue (`AssembleDeBruijn`). Bubble popping is not part of the OLC pruning (see `AssembleStringGraph`).
- Suffix-tree-accelerated overlap detection [2 (p.6–10)] **is implemented for exact overlaps** (R3-WP5, F421): with `MinIdentity` = 1.0 `FindAllOverlaps` and the containment search of `AssembleOLC` / `AssembleStringGraph` use a generalized suffix array (`SequenceAssembler.OverlapIndex.cs`, Gusfield §7.10 / Ohlebusch & Gog 2010; the library's `SuffixTree` project is not edited). **Approximate overlaps (`MinIdentity` < 1) use per-length pigeonhole seeds on the same suffix array (R3-WP10, F450)** (exact-match suffix-tree methods alone do not find mismatching overlaps — Langmead OLC p.16): for every overlap length L, h_L = max{h : (L−h)/L ≥ `MinIdentity`} (the verification's own expression) and the prefix of read j is cut into h_L+1 segments of ⌊L/(h_L+1)⌋ bases; one of them equals the aligned bases of read i exactly, hence it occurs in read i at offset |Sᵢ|−L+s (the occurrence lines up with the END of read i). Each distinct (segment length, offset) of read j is looked up once; an occurrence (i, q) implies L = |Sᵢ|−q+s, kept only if the seed parameters of that L accept it, and survivors are verified with the unchanged identity test (longest L per pair wins). Edges and order equal the all-pairs scan (differential: 2 700 + 400 random read sets, identities 0.8/0.9/0.95, minOverlap 5–40, N, mixed case, periodic genomes, duplicates, reverse complements; the previous single-global-seed k-mer prefilter stays `internal` as `useSuffixArray: false`). Debug: 4 400 reads × 100 bp at 0.9 / MinOverlap 20: 2.1 s (was 59 s); 1 500 reads 0.23 s (was 2.5 s). **Gapped overlaps (`allowIndels`) keep the all-pairs alignment: no sourced exact-seed prefilter exists (an indel shifts the diagonal, §6.2 of this page).** **Approximate containment (default `MinIdentity` 0.9) uses the same pigeonhole argument (R3-WP9, F440):** a read of m bases with identity ≥ `MinIdentity` in a host window has ≤ h = max{h : (m−h)/m ≥ `MinIdentity`} mismatches, so one of its h+1 disjoint segments of ⌊m/(h+1)⌋ bases matches the window EXACTLY; every segment is looked up in the generalized suffix array of all reads (and reverse complements), each hit gives one candidate window, and the candidates are verified with the unchanged identity test. No qualifying window can be lost, so container, strand and offset equal the `FindContainer` window search read for read (kept `internal` as the reference; differential tests: 1 200 + 1 200 random read sets, identities 0 – 0.99, N, mixed case, both strand models). Reads for which no seed is guaranteed (⌊m/(h+1)⌋ < 1, e.g. `MinIdentity` ≈ 0) use the scan. Measured (Debug): 4 400 reads × 100 bp at 0.9: 0.74 s versus ≈ 31 s for the window search (extrapolated from 291 reads).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Greedy layout vs Hamiltonian-path layout | Deviation | Repeat-containing genomes may not be optimally reconstructed | accepted | Exact layout NP-complete [1]; see ASM-02 |
| 2 | Empty read set → empty result | Assumption | Defines unspecified behavior | accepted | No source specifies; trivial identity case |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| `reads` null or empty | empty `AssemblyResult` (TotalReads 0, TotalLength 0) | Contract; no source-specified behavior |
| No pair overlaps ≥ threshold | each read is a singleton contig | Edgeless overlap graph [1] (INV-05) |
| Overlap exactly = `minOverlap` | accepted; one shorter rejected | Threshold `l` [2 (p.5)] (INV-02) |
| Lowercase reads | same overlaps as uppercase | case-insensitive identity |
| Unambiguous chain | single merged contig = superstring of all reads | INV-04 [1][3 (p.26)] |
| Repeat ≥ read length | contigs may split / not collapse below longest read | ASM-02 [3 (p.58–62)] |

### 6.2 Limitations

Does not build a transitively reduced string graph (use `AssembleStringGraph`, [String_Graph_Assembly](String_Graph_Assembly.md)), does not perform error-aware branch pruning, does not model paired-end/scaffolding within
`AssembleOLC`, and uses a greedy (suboptimal) layout — greedy maximal-overlap merging can
produce a longer-than-minimal superstring [3 (p.57)]. Repeats longer than the read length
are not resolvable from overlaps alone [3 (p.58–62)]. Containment and overlap detection are sub-quadratic since R3-WP5/R3-WP9 (suffix array + pigeonhole seeds), but the whole assembler is in memory (suffix array of all reads), so it is
not suited to datasets with hundreds of millions of reads [2 (p.29)].

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var reads = new[] { "AAAAACCCCC", "CCCCCGGGGG", "GGGGGTTTTT" };
var result = SequenceAssembler.AssembleOLC(
    reads,
    new SequenceAssembler.AssemblyParameters(MinOverlap: 5, MinIdentity: 1.0, MinContigLength: 10));
// result.Contigs == [ "AAAAACCCCCGGGGGTTTTT" ]  (one contig, length 20)
```

**Overlap-graph walk-through:** the 6 distinct 6-mers of `GTACGTACGAT`
(`GTACGT, TACGTA, ACGTAC, CGTACG, GTACGA, TACGAT`) with `minOverlap = 4` yield 12
directed edges with weights 4 and 5 — e.g. `GTACGT → TACGTA` (5), `GTACGT → ACGTAC` (4),
`CGTACG → TACGAT` (4), `GTACGA → TACGAT` (5) — reproducing the edge weights on Langmead
SCS p.24–25 [3].

### 7.2 Performance Baseline

Overlap detection (`FindAllOverlaps`, 2,000 reads of length 100 from a 20 kb genome, 2 % substitutions, minOverlap 30,
identity 0.9, Debug build): seed prefilter 1.08 s vs all-pairs scan 250.9 s (232×), 13,935 identical edges
(`FindAllOverlaps_SeedPrefilter_IsFasterThanBruteForce_N2000`). The older all-pairs numbers (Release, 5,000-base genome) were 251 ms /
678 ms / 2,737 ms for 100 / 200 / 400 reads (quadratic).

Exact overlaps (`MinIdentity` = 1.0, R3-WP5, Debug build, 100-base reads from a 60 kb genome, minOverlap 30): generalized suffix array 4,000 reads in 0.78 s (18,837 edges) vs the all-pairs scan 176.5 s for 1,500 reads
(`ExactPath_ScalesNearLinearly_AndAgreesWithTheScanOnAGenomeSample`; the scan is quadratic in the number of reads, the suffix array is not). Differential tests: 2,500 random read sets (alphabets 2-8 letters incl. N and mixed case,
periodic genomes, duplicates, reverse-complement reads, minOverlap 1-8) give edge-for-edge identical output, and 2,500 read sets x 2 strand models give identical containers/offsets.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [SequenceAssembler_AssembleOLC_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Alignment/SequenceAssembler_AssembleOLC_Tests.cs) — covers `INV-01`–`INV-05`, `ASM-02`.
- Evidence: [ASSEMBLY-OLC-001-Evidence.md](../../../docs/Evidence/ASSEMBLY-OLC-001-Evidence.md)

### 7.4 2026-09 review

Defects fixed (ASSEMBLY-OLC-001, campaign 2026-09): (F1) the layout picked each read's single
best successor with no in-degree or cycle check — reads whose best successors formed a cycle
(e.g. the GTACGTACGAT 6-mers, or duplicate reads) fell out of the layout as unmerged
singletons, and a read whose best head was taken never used its next-best successor;
(F2) contained reads produced spurious extra contigs; (F3) consensus kept the first read's
bases instead of the majority; (F4) `MinOverlap ≤ 0` created 0-length edges chaining every
read; (F5) `AssembleOLC(reads)` without parameters ran with zero-initialised parameters
(MinOverlap 0, MinIdentity 0, MinContigLength 0) instead of 20/0.9/100. Reference: Langmead
`greedy_scs` (Coursera code, mirrored in kywertheim/Greedy_shortest_common_superstring) →
GTACGTACGAT 6-mers at k=4 → `GTACGTACGAT`.

(A1-1/A1-4, R1-WP17) Added the double-stranded model `includeReverseComplement` and the seed prefilter (see §5.2).

## 8. References

1. Compeau PEC, Pevzner PA, Tesler G. 2011. How to apply de Bruijn graphs to genome assembly. *Nature Biotechnology* 29(11):987–991. https://doi.org/10.1038/nbt.2023
2. Langmead B. Overlap Layout Consensus assembly (lecture notes, Johns Hopkins University). https://www.cs.jhu.edu/~langmea/resources/lecture_notes/assembly_olc.pdf
3. Langmead B. Assembly & Shortest Common Superstring (lecture notes, Johns Hopkins University). https://www.cs.jhu.edu/~langmea/resources/lecture_notes/16_assembly_scs_v2.pdf
4. Blum A, Jiang T, Li M, Tromp J, Yannakakis M. 1994. Linear approximation of shortest superstrings. *J ACM* 41(4):630–647. https://doi.org/10.1145/179812.179818
5. Myers EW. 2005. The fragment assembly string graph. *Bioinformatics* 21(Suppl 2):ii79–ii85. https://doi.org/10.1093/bioinformatics/bti1114
