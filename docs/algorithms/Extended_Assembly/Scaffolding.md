# Scaffolding (Joining Ordered Contigs with N-Gaps)

| Field | Value |
|-------|-------|
| Algorithm Group | Extended Assembly |
| Test Unit ID | ASSEMBLY-SCAFFOLD-001 |
| Related Projects | Seqeron.Genomics.Alignment |
| Implementation Status | Implemented (greedy path merging with σ-guided interleaving, happy/unhappy test, opt-in transitive reduction; see §5.3, §5.6) |
| Last Reviewed | 2026-12-03 |

## 1. Overview

Scaffolding orders and orients a set of contigs into longer sequences (scaffolds) using
paired-end / mate-pair link information, bridging the unknown stretches between contigs with runs
of the gap character `N` [1][4]. This unit consumes pre-computed links — `(contig1, contig2, gapSize)`
triples, or oriented, weighted `ScaffoldLink`s — selects a consistent set of them with the greedy
path-merging rule [5], and emits the scaffolds: oriented contigs along a path are concatenated,
interspersed with a run of `N` whose length is the distance estimate [1], and a negative estimate
whose overlap is confirmed by the sequences is collapsed [1][6]. It is deterministic and specification-driven. The gap estimates themselves can be
computed with `SequenceAssembler.EstimateGapSize` (maximum-likelihood GapEst estimator [3]),
`MateEdgeLength` and `BundleMateEdges` (Huson et al. 2002 §2.1–2.2 [5], see §5.5); `Scaffold` itself still takes the
finished `gapSize` (and optionally σ) per link.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

After contigs are assembled, scaffolding "link[s] together a non-contiguous series of genomic
sequences into a scaffold, consisting of sequences separated by gaps of known length" [4]. Links
are derived from read pairs that map to two different contigs; greedy scaffolders (e.g. Bambus)
join contigs with the most links first [4]. The gap between two contigs is the unknown distance `d`
separating them in the genome [3].

### 2.2 Core Model

For a path of ordered contigs `c0, c1, …, ck`, the scaffold is the concatenation of the contig
sequences, "interspersed with gaps represented by a run of the character N, whose length
corresponds to the estimate of the distance between those two contigs" [1]. Thus a link
`(i, j, g)` appends `contigs[j]` after `contigs[i]` preceded by `g` copies of the gap character
when `g > 0` [1].

A distance estimate may be negative, "indicating that the two contigs should in fact overlap" [1];
this case is frequent because a de Bruijn assembler splits contigs at a node leaving an overlap of
one k-mer length [3]. "If such an overlap is indeed found in the contig overlap graph, the two
contigs are merged" [1]; ABySS `MergeContigs` merges when the last −d bases of the scaffold so far
and the first −d bases of the next contig agree (equal ignoring case, or one is `N`) [6]. When the
overlap is not found, no positive run of `N` represents it. The
governing file-format convention requires gap lengths to be positive — "Negative gaps and gap lines
with zero length are not valid" — and for "negative gaps, or gaps of unknown size, use … 100 as the
gap size, since 100 is the GenBank/EMBL/DDBJ standard for gaps of unknown size" [2].

### 2.3 Greedy path merging and orientation

The contig-mate-pair graph has two nodes per contig (its two ends) joined by a contig edge; a link
(mate-edge) joins one end of each of two contigs and carries a weight (number of mate pairs) and a
length (the gap; negative = overlap) [5 §2]. Huson, Reinert & Myers' Algorithm 5.1 [5 §5]: select
all contig edges; "for each mate-edge e in descending order of weight", if its end nodes lie on
different selected paths P1 ≠ P2, merge them, maintaining "the invariant that every node is
adjacent to at most two selected edges". Bambus likewise "joins together contigs with the most links
first" [4]. A selected path is a scaffold: an ordering *and orientation* of its contigs. A link
`A(o1) → B(o2), d` (ABySS notation `A+ B-,d`; AGP orientation `+`/`-`) joins the exit end of A
(3′ if `+`, 5′ if `-`) to the entry end of B (5′ if `+`, 3′ if `-`); read from the other strand it is
`B(¬o2) → A(¬o1), d`.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | A `gapSize > 0` link emits a contiguous run of exactly `gapSize` gap characters between the two contigs | Run length = distance estimate [1] |
| INV-02 | `gapSize = 0`, or `gapSize < 0` whose −gapSize overlap does not agree (or exceeds a contig / the bases since the last gap), emits exactly `unknownGapLength` (default 100) gap characters; an agreeing overlap is collapsed | [2]; [1][6] |
| INV-03 | Scaffold length over a path = Σ(contig lengths) + Σ(emitted gap lengths) − Σ(collapsed overlaps) | Concatenation + gap runs [1], overlap merge [6] |
| INV-04 | Each contig appears in exactly one scaffold, in one orientation | Selected paths cover the nodes disjointly [5] |
| INV-05 | Each contig (or its reverse complement, for `-`) is preserved verbatim, in path order | "sequences … are concatenated" [1] |
| INV-06 | Every contig end carries at most one selected link; selected links form no cycle | Algorithm 5.1 invariant, P1 ≠ P2 [5] |
| INV-07 | A heavier link is considered before a lighter one; equal weights in input order | "descending order of weight" [5]; most links first [4] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `contigs` | `IReadOnlyList<string>` | required | Contigs indexed by position | non-null; indices referenced by links |
| `links` | `IReadOnlyList<(int contig1, int contig2, int gapSize)>` | required | Forward links (both `+`, weight 1) | non-null; each index in `[0, contigs.Count)` and `contig1 ≠ contig2` (else `ArgumentOutOfRangeException` / `ArgumentException`) |
| `links` (overload) | `IReadOnlyList<ScaffoldLink>` | required | `ScaffoldLink(Contig1, Contig2, GapSize, Contig1Reversed=false, Contig2Reversed=false, Weight=1)` | non-null; `Weight ≥ 1` else `ArgumentOutOfRangeException` |
| `links` σ | `ScaffoldLink.StdDev` | 0 | σ(e) of the distance; > 0 enables interleaving + happy test (§5.6) | finite, ≥ 0 else `ArgumentOutOfRangeException` |
| `transitiveReduction` | `bool` | false | Huson §2.3 reduction of the links first (§5.6) | – |
| `gapCharacter` | `char` | `'N'` | Character used to fill gaps | any char |
| `unknownGapLength` | `int` | 100 (`SequenceAssembler.DefaultUnknownGapLength`) | Gap characters emitted for a gap of unknown size (zero estimate, unresolved negative estimate); AGP v2.1 uses 100, ABySS/SSPACE a single `n` (= 1) | ≥ 1 else `ArgumentOutOfRangeException` (A5-4a) |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (return) | `IReadOnlyList<string>` | One string per scaffold, listed by the scaffold's lowest contig index |

### 3.3 Preconditions and Validation

Null `contigs` or `links` raise `ArgumentNullException`; a null contig raises `ArgumentException`. An empty
`contigs` list returns an empty result. Link indices are 0-based positions into `contigs`; a link whose
`contig1` or `contig2` is out of range raises `ArgumentOutOfRangeException` and one whose endpoints are equal
raises `ArgumentException` (invalid links are rejected eagerly, never silently dropped; R1-WP2 / A5-6). Contigs without a selected link are
single-contig scaffolds. Case is preserved; reverse complements use the Core IUPAC complement.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate `contigs`/`links` non-null and weights ≥ 1; empty contigs → empty result.
2. Sort links by descending weight (stable: input order breaks ties) [5].
3. For each link (in-range, distinct contigs): let `x` = exit end of contig1, `y` = entry end of
   contig2. Select it iff `x` and `y` carry no selected link and the contigs are on different paths
   (union–find); record the gap on the join. Otherwise it is a conflict (branch) or a cycle and is
   dropped.
4. For each path (by lowest contig index): read it from a terminal contig (free end first), each
   contig in the orientation the joins imply; keep the reading with more forward contigs (tie: the
   lowest-index contig forward).
5. Spell it: `gap > 0` → `gap` gap characters; `gap < 0` with an agreeing −gap overlap → collapse
   via `MergeContigs(tail, next, −gap, resolveOverlapConflicts: true)`; otherwise 100 gap characters.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Selection: descending weight, end nodes free, no cycle (Algorithm 5.1 restricted to end-to-end
  merges) [5].
- Orientation of the reported strand: majority of contigs forward (SSPACE reverses a scaffold that
  is wholly reverse-complemented [7]); tie → lowest-index contig forward. Forward-only links always
  yield forward scaffolds.
- Overlap: agreement = equal ignoring case, or either base `N` (ABySS `createConsensus`) [6]; the
  overlap may not exceed the next contig or the bases placed since the previous gap.
- Gap length: positive estimate verbatim [1]; otherwise 100 — the GenBank/EMBL/DDBJ standard length
  for a gap of unknown size, also mandated for negative gaps [2].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `Scaffold` | O(n + L log L + S) | O(n + L + S) | n = contigs, L = links (sorted once), S = total output length including gaps |

This is below O(n²). The dominant term is producing the output string `S`.

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [SequenceAssembler.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs)

- `SequenceAssembler.Scaffold(contigs, IReadOnlyList<(int,int,int)> links, gapCharacter)`: forward links, weight 1 (delegates).
- `SequenceAssembler.Scaffold(contigs, IReadOnlyList<ScaffoldLink> links, gapCharacter)`: oriented, weighted links.
- MCP `scaffold_contigs` (Alignment server) delegates; `ContigLinkInput` carries the optional orientation flags and weight.

### 5.2 Current Behavior

See §4 and §5.6. Reverse complement: Core `SequenceExtensions.TryGetReverseComplement`; overlap collapse:
`SequenceAssembler.MergeContigs`. No substring search over sequence data is performed (links are
integer contig ids), so the suffix tree is not applicable.

### 5.3 Conformance to Theory / Spec

**Implemented:** interleaving merge (Alg. 5.2) with the happy/unhappy gain test and opt-in transitive reduction for σ-carrying links (§5.6); greedy selection in descending weight with the ≤ 2-selected-edges-per-node and
P1 ≠ P2 rules [5]; orientation via bidirected end nodes [5][6]; gap runs of the estimated length [1];
overlap collapse when the −d bases agree [1][6]; 100-character unknown gap otherwise [2].

**Not implemented (documented):**

- `Scaffold` itself takes already-bundled contig-level links; the SSPACE read-pair counting, `-k` / `-a` / `-z` filters and
  layout [7] are the separate step `BuildScaffoldLinks` (§5.7), fed from unaligned pairs by `BuildScaffoldLinksFromPairs` (§5.7.1). Huson's biconnected-component pruning of the
  transitive-reduction search (§2.3) is implemented (R4-WP8, A21-30, §5.6): it only prunes paths that cannot close a cycle with the reduced edge, so it
  does not change the result (property-tested). Huson §6 "additional combinatorial constraints" are the opt-in `combinatorialConstraints` (§5.6.1); without it the placement is fully determined by the guiding edge's distance.
- Velvet Pebble read-pair repeat resolution on the de Bruijn graph (as opposed to contig-level scaffolding) is the separate opt-in `ResolveRepeatsWithReadPairs`, De_Bruijn_Graph_Assembly.md §5.3.2 (R1-WP31); its `-scaffolding` gap jumps (N runs of `max(distance - L/2 - L'/2, 10)`, F561), single-read connections (F560) and second / mate-pair (shadow) libraries with the circularised-library orientation (F562) are modelled (§5.3.2); `correctGraphLocally` and the incremental local-scaffold recentering are modelled in the node/arc model `VelvetPebbleRun` (F760-F761, completed in F950-F959), which is the only route since R21a (F1510-F1511: the older string model was retired and an even k is decremented as `velveth` does). Long-read repeat resolution (Velvet Rock Band) is the separate opt-in `ResolveRepeatsWithLongReads`, De_Bruijn_Graph_Assembly.md §5.3.3 (R4-WP7a).
- (Implemented since R1-WP18, A5-4b, §5.9: ABySS's fallback gapped overlap alignment and IUPAC union consensus.)
- Gap-distance estimation is a separate step (§5.5); `Scaffold` takes the finished `gapSize`. GapEst's `stddev_given_d` and BESST's
  library insert-size estimator are in §5.5.1 (R2-WP7); BESST's log-normal gap estimator (`log_normal_param_est.GapEstimator`, the consumer of the log-normal library parameters) is §5.5.2 (R2-WP8). (An earlier "Not implemented: EM estimators" sentence was removed in R4-WP11b, A21-44: neither GapEst nor BESST uses an EM estimator, see the Evidence file.)

### 5.6.1 Combinatorial constraints (R2-WP4, A19-15)

`Scaffold(…, combinatorialConstraints: true)` implements Huson §6 [5]. When a σ-carrying guide merges P1 into P2 and σ is large, the contig's slot in P2 is not fixed by the guide: the order is taken from further mate-edges — (a)/(b) an unselected edge between the active path and a contig X of P2 puts it before/after X; (c)/(d) through a third path P3: edge c (active a — Y in P3) and d (X in P2 — Z in P3): `a<Y, Y≤Z, Z<X ⇒ a<X` and `X<Z, Z≤Y, Y<a ⇒ X<a`. The paper's implementation hint is followed: every contig carries its path number (union-find root; P3 ≠ P1, P2) and the parity condition is the orientation check (both edges must read P3 in one orientation). **Interpretation** (the paper gives no scoring): the constraints choose among the integer placements of P1 within the guide's ±⌊3σ⌋ window (the §3 tolerance) by maximal satisfied-minus-violated link weight (third-path pair: min of both weights); ties go to the guide's exact distance, then the smaller shift; a placement moved off the exact distance must fit into a gap (≥ 1 base to its neighbours of the other path). No constraint ⇒ exact distance (no behaviour change, default off). The whole P1 moves rigidly (the paper zippers contig by contig). Oracle `scaffold_huson6_oracle.py`: 400/400 random link graphs, 61 change the result.

### 5.6 Interleaving merge and transitive reduction (R1-WP15, A5-1, A5-3)

`ScaffoldLink.StdDev` (σ(e), default 0 = unknown) and `Scaffold(…, transitiveReduction: false)`. With every σ = 0 and the flag
off the behaviour is exactly that of §4 (end-to-end joins only; a link hitting a path interior is a conflict).

- **Layout φ** [5 §5]: a selected path is an ordering and orientation of contigs: φ(first contig) = 0, each next contig starts
  at (end of the previous) + (gap of the selected edge); contig edge length = contig length. Mirror image = the path read from the
  other strand.
- **Happy edge** [5 §3]: for a link a(o1) → b(o2), m, σ whose contigs are on the layout: in the orientations o1, o2 the distance
  `φ(start b) − φ(end a)` (mirrored if both orientations are inverted) must satisfy `|distance − m| ≤ 3σ`; any other relative
  orientation is unhappy. H(P) / U(P) = total weight of happy / unhappy σ-links with both contigs on P (including unselected chords).
- **Algorithm 5.2 (merging two paths guided by e0)** [5 §5, Fig. 3]: P1 is placed in P2's coordinates so e0's distance holds
  exactly (end of a + m = start of b); the contigs of both paths are then ordered by position, i.e. P1 is zippered into P2 to the
  right and left of e0; the gaps of the merged path (the *inferred edges*) are the distances between consecutive contigs.
  The paper says merging fails when the active contig "must overlap with some contig in P2 by a significant amount, but no such
  alignment (of sufficiently high quality) exists". Here: it fails when (i) the guide's overlap exceeds either contig, (ii) two contigs of
  different paths overlap other than as one adjacent overlap whose bases agree (the same agreement test as the overlap collapse
  of §4, equal ignoring case or N; the guided pair itself keeps the end-to-end semantics, i.e. a non-agreeing overlap becomes the
  unknown gap at spelling), (iii) a path's own contig order would change. **Interpretation:** the paper leaves "significant" and
  "sufficiently high quality" unspecified; exact positions with sequence-confirmed adjacent overlaps are used, and σ is not
  propagated to inferred edges (only original mate-edges count in H/U).
- **Algorithm 5.1 gain test** [5 §5]: the merge is kept iff `H(P) − (H(P1)+H(P2)) ≥ U(P) − (U(P1)+U(P2))`. This test is part of
  Algorithm 5.1 itself, so it applies to every σ-carrying guide; σ = 0 links never enter it, hence no behaviour change without σ.
- **Transitive reduction** [5 §2.3] `SequenceAssembler.TransitiveReduceLinks(contigLengths, links, c = 3, maxMateEdges = 5)`:
  mate-edge e (v, w) is removed if an alternating path P of ≥ 2 mate-edges and contig edges (≤ 5 mate-edges, no repeated node)
  joins v and w with `|l(e) − l(P)| ≤ C·max{σ(e), σ(P)}`, `l(P) = Σ l(mᵢ) + Σ l(bᵢ)`, `σ(P) = √Σ σ(mᵢ)²`; the weight of every mᵢ grows
  by w(e). Edges are tried longest first, each against the first qualifying path in depth-first order (the paper does not fix the
  order). The reduced list feeds the greedy merge (`transitiveReduction: true`; MCP `transitiveReduction`).
  *Biconnected pruning (R4-WP8, A21-30).* The paper's branch-and-bound search is run "if we first compute the set of biconnected components of the graph and then only
  consider paths that stay within the same component, as two nodes must be in the same component to admit a reduction". The graph is the contig-mate-pair graph (nodes = contig ends,
  edges = contig edges and mate-edges); its blocks are computed once with the Hopcroft & Tarjan (1973) edge-stack algorithm (`BiconnectedEdgeBlocks`, iterative, parallel edges handled, a
  self-loop has no block); a path edge (mate-edge or contig edge) is only followed when it lies in the block of the edge being reduced. A reduction path P closes a simple cycle with
  the reduced edge e and every edge of a simple cycle lies in one block, so the pruning **cannot change the result** (verified on 400 + 400 random link graphs, identical lists and weights) and
  only cuts the search (162 of 400 oracle graphs explore fewer path extensions).
- Oracle: `tools/review/oracles/B10/scaffold_zipper_oracle.py` (independent port, absolute-coordinate paths).

### 5.5 Gap-size estimation (R1-WP11, A5-5)

- `SequenceAssembler.MateEdgeLength(m, l(B), p1(f), p1(g))` = `m − (l(B) − p1(f)) − p1(g)` [5 §2.1].
- `SequenceAssembler.BundleMateEdges(edges)` [5 §2.2]: greedy median-length edge, bundle all edges within 3σ(e), `l = p/q`,
  `σ = 1/√q`, `p = Σ l/σ²`, `q = Σ 1/σ²`, `w = Σ w`; `MateEdge.ToScaffoldLink` gives a `ScaffoldLink` (rounded length, weight).
- `SequenceAssembler.EstimateGapSize(μ, σ, r, c1, c2, observedDistances)` [3]: spanning pair o = o1 + o2 has density
  `N(o + d; μ, σ) w(o) / G(d)` (w = number of (o1, o2) positions with that sum, piecewise linear), ML condition
  `μ − mean(o) = d + σ² G′(d)/G(d)` solved by bisection in GapEst's bracket; naive gap `μ − mean(o)` when a contig ≤ 2σ.
  MCP `estimate_gap_size`, `bundle_mate_edges`.

#### 5.5.1 `stddev_given_d` and BESST insert-size estimation (R2-WP7, A19-16 a/b)
- `EstimateGapSize(...).StdDevGivenGap` = `SequenceAssembler.GapObservationStdDev(μ, σ, r, c1, c2, d)` at the ML gap: BESST `stddev_given_d`
  (mathstats `param_est.py`; Sahlin et al. 2014 supplement, `var = b/g − (a/g)²`): the standard deviation of the observed distance o under
  `N(o + d; μ, σ) w(o) / G(d)`. The three linear pieces of w are integrated on `[d+2r−1, min(c_min+d+r, μ+5σ)]`, `[…, min(c_max+d+r, μ+5σ)]`,
  `[…, min(c_min+c_max+d+1, μ+5σ)]` (BESST's 5σ clamp); returns 0 for a negative / NaN variance as BESST. Evaluated with centred closed-form truncated-normal
  moments (the source's un-centred antiderivatives overflow or cancel for small σ/μ — 22 of the 240 oracle cases — and are not reproduced there).
- `SequenceAssembler.EstimateInsertSize(inserts, contigLengths?, minObservations = 1000)` = BESST `libmetrics.get_metrics` / `getdistr`:
  (1) tail trimming — repeat { drop x ≥ mean + k·s or ≤ mean − k·s, `k = 1.5·MaxObsDistr(n, 0.95)` (A&S 26.2.23 quantile), re-estimate } until stable;
  (2) per-size weights `1/max(S_i − (i−1)·N_i, 10000)` (contig-length bias, ≤ 1000 longest contigs; source quirks kept: table shift by one, stale contig length in the
  inner loop) → adjusted mean / population sd / skewness / median / windowed mode (median of the fullest-window centres for window sizes 1, 6, …, 101);
  (3) log-normal when skewness > 0.5 and `ln(median) > ln(mode)`: `μ = ln(median)`, `σ = √(ln(median) − ln(mode))`. Without `contigLengths` the weights are 1.
  MCP `estimate_insert_size`; `estimate_gap_size` returns `stdDevGivenGap`.

#### 5.5.2 BESST log-normal gap estimator (R2-WP8, A19-16 remainder)
`SequenceAssembler.EstimateGapSizeLogNormal(μ, σ, r, c1, c2, observations, method = NewtonRaphson, stepSize = 0)` (and an overload taking the
`InsertSizeEstimate` of §5.5.1, which must be log-normal) is BESST 2.2.8's `mathstats.log_normal_param_est.GapEstimator` (called from `MakeScaffolds.py` /
`order_contigs.py` when `param.lognormal`). The gap is the crossing of `n·g′(d)/g(d)` and `Σ (μ − σ² − ln(o+d)) / (σ²(o+d))` (closed forms of the trapezoid
weight against the log-normal density at six break points clamped at `e^{μ+σ²/2} + 5000·sd`) in the bracket
`[max(−⌊o_min/2⌋+1, −c_min+⌊2r⌋, e^{μ−σ²}−o_max), ⌊q − mean(three largest o)⌋]`, `q = e^{μ+σ²/2} + 5·sd` (lower bound returned when it exceeds the upper);
Newton–Raphson on 1-bp finite-difference tangents (stop |x′−x| < 0.5; x′ < x → x; x′ > upper → upper), linear-search fallback when the result is ≤ lower + 1.
Quirks kept and documented on the method: the plateau weight `max((c_min−r+1)/2, 1)` and the ½-factor sloped pieces (g matches the numerical integral of the
trapezoid only to ≈ 1 %), the dead lower clamp of the break points, `g′` without weight, linear-search `range(int(lower), int(upper), int(step))` with the fractional step in
`(d + (d − step))/2`, default step `min(sd/10, 300)`, `sum(obs[-3:])/3` for fewer than three observations, the source's sort of the caller's list (a copy here), and the raises (zero g, zero slope
difference, log of a non-positive number → `InvalidOperationException`; a NaN iterate, an endless loop in the source, throws too). `StdDevGivenGap` is NaN (mathstats defines no
`stddev_given_d` for the log-normal case); `NaiveGap` = `e^{μ+σ²/2} − mean(o)`. `erf` is the fdlibm/C-library `erf` (`FdlibmErf`) because g is a difference of terms ~10² that is ~10⁻⁸ for far-out
observations and a different erf moves the root. MCP `estimate_gap_size(logNormalMu, logNormalSigma, logNormalMethod, logNormalStepSize)`.
Verification: `besst_lognormal_oracle.py` (literal transcription of the source + scipy quad of g, ratio 0.991–1.000): 320 cases (240 NR, 80 linear, 16 where Python raises), C# equals the
transcription to 1e-6 relative (or throws where Python raises) on every case flagged stable (295; 25 are ill-conditioned: 1-ulp jitter of `erf` or of μ/σ moves the source's own root or its zero division). The C# `erf` (fdlibm) differs from CPython's `math.erf` on 2.9 % of random arguments by 1 ulp (libm-specific), so bit-exactness of the source is not attainable.

### 5.7 SSPACE read-pair links (R1-WP16, A5-2)

`SequenceAssembler.BuildScaffoldLinks(contigLengths, placements, insertMean, insertSd, minLinks = 5, maxLinkRatio = 0.7, orientation = FR,
minContigLength = 0, insertSizeError = sd/insert, maximumLikelihoodGaps = false, reportStdDev = false)` turns aligned read pairs
(`ReadPairPlacement`: contig, 0-based leftmost start, length, strand of both mates; optional read bases for duplicate filtering) into
`ScaffoldLink`s that feed `Scaffold`. It is a transcription of SSPACE-Basic v2.0 [7] (`PairingAndScaffolding.pl`):

1. **Counting (`pairContigs`)** — nodes are contig ends `f`/`r`. Positions: a `+` read has start = left, end = left + length; a `−`
   read start = left + length, end = left. The library orientation swaps start/end of mate 1 when its letter is `R` and of mate 2
   when its letter is `F`. With A = mate 1, B = mate 2: A→ ←B: `d = insert − ((len A − startA) + startB)`, link fA → fB;
   A→ →B: `d = insert − ((len A − startA) + (len B − startB))`, link fA → rB; ←A →B: `d = insert − ((len B − startB) + startA)`,
   link fB → fA; ←A ←B: `d = insert − (startB + startA)`, link rB → fA. The mirror link (the same adjacency on the other strand)
   is counted too. A pair is used only when `d ≥ −error·insert` (`min_allowed`, the library file's "insert size error"); pairs inside one
   contig and pairs touching a contig shorter than `-z` are not used; a pair whose `seq1:seq2` (or reverse complement) was seen is skipped.
2. **Repeat filter (`determineRepeats`)** — contigs longest first, end `r` then `f`: partners with ≥ `-k` links (one orientation per
   partner contig, at most two, best first). Two partners linked to each other with ≥ k links → `establishLink` keeps only that
   adjacency (and deletes the mirrors). Otherwise ratio₁ = round₂(links₂/links₁) and ratio₂ = (links per space of the weaker)/(of the
   denser), where space = partner length (or `int(insert − int(meanGap))` when length + gap ≥ insert, gap clipped at 0); the end is
   a repeat when ratio₂ ≥ `-a` or ratio₁ ≥ `-a` or the best-links and best-density partners differ: all its links are removed;
   otherwise every link but the best partner's. Removals are applied to both directions of each pair.
3. **Layout (`computeLayout`)** — seeds longest first; extend right from `f` and left from `r`: candidates are the partners with ≥ k links,
   not yet used (the first failing partner of the list stops the scan), at most two; two candidates that are linked to each other
   (≥ k links) are both appended in order of mean gap, otherwise the best is taken when links₂/links₁ (rounded to two decimals) ≤ `-a`,
   else the extension stops. The mean gap of a chain link is the truncated mean distance (`int`); the chain links are returned
   (weight = pairs; `Scaffold` reproduces the chains).
4. **Options beyond the script**: `maximumLikelihoodGaps` replaces the truncated mean by `EstimateGapSize` (§5.5) on the bundle's
   mean distance (observations o = insert − d; read length = shortest read of the bundle); `reportStdDev` sets `StdDev = σ/√links`.

**Deviations (documented):** where Perl hash order decides (equal link counts, equal mean gaps, equal contig lengths) the lower contig
index, `f` before `r`, is taken; Perl's rvalue auto-vivification of empty partner entries is not modelled (an accident of the script that
only matters when A → Y and Y → A links coexist); a zero `space` in `estimateLinksPerGap` (division by zero that stops SSPACE) is taken as 1;
SSPACE maps reads itself (Bowtie) and only the two contig ends within insert + 200 bases, which the explicit placement and the `d ≥ min_allowed`
rule make equivalent; contig extension (`-x`), multiple libraries and iterative library rounds are not part of the link builder (they are `RunSspace`, §5.12).
Oracle: `tools/review/oracles/B10/sspace_links_oracle.py` (line-by-line transcription; 20 000/20 000 random and genome-simulated cases identical).

### 5.7.1 Read pairs to links end to end (R1-WP27b, A2-6a; default F2260)

`BuildScaffoldLinksFromPairs(contigs, pairs, insertMean, insertSd, ..., placement = null, uniqueOnly = true, maxMismatches = 0)` computes the links as
`sspace -x 0` does for one library: contigs shorter than `minContigLength` (`-z`) are removed **before** the mapping (`SSPACE_Basic_v2.0.pl` /
`ExtendOrFormatContigs.pl` `FormatContigs`), both mates are mapped by `PlaceReadPairsSspace` (§5.12: `bowtie -v maxMismatches -m 1` on the contig edges,
pairs with an `N` dropped) and the placements go to `BuildScaffoldLinks`; link indices refer to the input contigs. SSPACE always maps with `-m 1`, so
`uniqueOnly = false` needs a placement model. Real sspace 2.1.1 (`.final.evidence`): equal on all 80 runs of `sspace_real_oracle` and on 64 runs of
`sspace_default_links_real_oracle` (`-g` 0-2, `-z`, reads with `N`, mismatching reads; without the pre-mapping `-z` removal some runs differ).

Passing a `placement` selects the generic mode (not what SSPACE does): `PlaceReadPairs` places each mate with that model on the whole contigs
(`ReadPlacementOptions.EndToEnd` = Bowtie 2 end-to-end heuristic, the default until F2260; `Exhaustive`; `Bowtie1Exact`), a mate being used only when exactly
one contig carries a valid alignment without a second-best one (`uniqueOnly`; false = best score, ties to the lower contig). The Bowtie 2 model differs from
SSPACE on 69 of 80 runs (F1380) and is locked against real bowtie2 2.5.2 placements on 34 cases (`readpairs_links_real_oracle`), the exhaustive model against
the brute-force Hamming corpus (`readpairs_links_oracle`, 34 cases). MCP `placement`: `sspace` (default), `bowtie2`, `bowtie2-exhaustive`, `bowtie1-exact`.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Unresolved negative / zero estimate → 100 N by default | Spec choice, now a parameter | AGP v2.1 mandates 100 for negative/unknown gaps [2]; ABySS and SSPACE emit a single `n` | resolved (A5-4a) | `unknownGapLength` (default 100; 1 = ABySS/SSPACE); oracle: scaffold_oracle.py with UNKNOWN = 1/7/100 (750 random cases x 7 seeds identical) |
| 2 | Orientation of the reported strand (majority forward, tie lowest-index forward) | Convention | Either strand is the same scaffold | accepted | SSPACE reverses wholly-reversed scaffolds [7] |

### 5.14 ABySS 2.3.7 `PathOverlap` (R20c, F1940)

`SequenceAssembler.AbyssPathOverlap(adjText, pathText, AbyssPathOverlapOptions)` ports the path logic of `PathOverlap/PathOverlap.cpp` on the graph model of `ContigGraph<DirectedGraph>` (two vertices per contig, index = 2 id + sense, out edges in insertion order, `AdjIO.h` reads one directed edge per listed neighbour without a complement edge, `ContigGraph::add_edge` adds the complement edge unless `u = ~v`, `clear_vertex` / `remove_vertex` act on both strands, `copy_out_edges` / `copy_in_edges` / `merge` of `ContigGraphAlgorithms.h`). Overlap search: a `multimap<ContigNode, Vertex>` of the first node of every path and of the reverse complement of the last node; for every vertex (path, either strand) and every unambiguous node a seed match requires the whole remaining stretch to equal the start of the seed path (`startsWith`), `addProp` asserts an edge between consecutive unambiguous nodes. `--trim`: per path the largest overlap at either end is removed (`removed[!source.sense]`, `removed[target.sense]`), ambiguous end nodes are dropped, repeated until no overlap is found, single-contig paths are cleared, trimmed contigs are collected for `-r`. `--assemble`: the path vertices are merged into the graph (in edges of the first, out edges of the last contig), the contigs of paths are removed, overlap edges are added as parallel edges, then `assemble_if` walks every vertex that has a contiguous out edge but no contiguous in edge along non-palindromic edges whose two ends are path vertices that overlap (`--SS`: forward vertices only), merges the walk, and `mergePaths` concatenates the paths minus the overlapping contigs; new ids count on from the last input id. The `-g` graph (and the graph `--overlap` writes to standard output instead of paths) is produced in ADJ format: vertex length / coverage sums (`addProp`: edge distances added to the length, an ambiguous node counts `n + k - 1` bases), overlap-edge distance = `-addProp(...).length` of the overlapping stretch, edges with the default distance `-(k-1)` written without `[d=...]`. Not ported: the other graph formats (`--dot`, `--asqg`, `--gfa`, `--sam`), `--db`.

Oracle `tools/review/oracles/B10/abyss_pathoverlap_real_oracle.py` (random complement-closed graphs including palindromic edges, chain graphs, random walks and overlapping pieces of walks, reverse-complemented pieces, gap nodes): 960 / 960 runs of the real `PathOverlap` equal on the written paths, the repeat-contig file and the `-g` graph.

### 5.15 ABySS 2.3.7 `MergePaths`, `PathConsensus`, `PopBubbles`, `abyss-scaffold` (branching graphs), `abyss-filtergraph` and the pipeline stage by stage (R23a, F2140-F2147)

Ports (source of tag 2.3.7 read as text only; apt `abyss` 2.3.7-2ubuntu3 as the oracle) that reuse the graph model of §5.14 (`PoGraph`) and a shared graph-algorithm file (`SequenceAssembler.AbyssGraphAlgorithms.cs`: `depthFirstSearch`, `assembleDFS`, `find_transitive_edges`, `constrainedSearch`, `discoverBubbles`, `longestPath`):

| Tool | Entry point / MCP tool | Source files | Real runs equal |
|------|------------------------|--------------|-----------------|
| `MergePaths` | `AbyssMergePaths` / `abyss_merge_paths` | `MergePaths/MergePaths.cpp`, `Graph/GraphAlgorithms.h`, `Graph/Assemble.h` | 1000 generated LEN / PATH sets (500 `--greedy`, 500 `--no-greedy`, `-s`, `-G`, `-g`) |
| `PathConsensus` | `AbyssPathConsensus` / `abyss_path_consensus` | `MergePaths/PathConsensus.cpp`, `Graph/ConstrainedSearch.h`, `Align/alignGlobal.cc` | 700 generated sequence-consistent graphs (`-p -a -d -g`) |
| `PopBubbles` | `AbyssPopBubbles` / `abyss_pop_bubbles` | `PopBubbles/PopBubbles.cpp`, `Graph/PopBubbles.h` | 800 generated graphs (`-a -b -p -c --scaffold --SS -g --bubble-graph`) |
| `abyss-scaffold` | `AbyssScaffold` / `abyss_scaffold` | `Scaffold/scaffold.cc`, `Graph/ContigGraphAlgorithms.h`, `Common/Estimate.h` | 700 generated branching graphs (`-n`, `-n A-B:S`, `-s A-B`, `--grid`, `--line`, `--complex`, `--SS`, `--min-gap`, `--max-gap`, `-G`, `-g`, dot inputs) |
| `abyss-filtergraph` | `AbyssFilterGraph` / `abyss_filter_graph` | `FilterGraph/FilterGraph.cc` | 700 generated graphs (shims, islands, tips, `-c -C -l -L -m`, `-i`, `-r`, FASTA edge check, `--assemble --SS`) |

Observations that the real binaries fix (each is reproduced and locked by the corpora): MergePaths colours its depth-first search per contig, not per vertex; `removeSubsumedPaths` reads the map end iterator when the last erased id is the last element (not reproduced: treated as no match, no corpus row differs); PathConsensus's `align(seqs)` for more than two alternatives is the progressive pairwise alignment of `alignGlobal.h` whose match count is `min(0, ...)` = 0 (the DIALIGN-TX aligner that is initialised is never called), so such gaps only resolve with `-p 0`; `abyss-scaffold` evaluates `-s A-B` on `s = round(cbrt(10)^i)` where `cbrt(10)` is the compile-time constant 2.154434690031884 (glibc's run-time `cbrt(10)` is one ulp lower and changes `s = 10` to 9), its statistics always use the start of `-s` as the minimum length, the histogram of the scaffold lengths re-adds every contig that is not in a path (also those removed as short), and `--max-coverage` of `abyss-filtergraph` clears vertices that are already removed or ignored.

Stage by stage (`abyss_pipeline_real_oracle`): 44 generated paired libraries (genomes with repeat families and diverged copies) and the 36 `abyss-pe` libraries of the R19e corpus were run with `graph=adj`; for every stage the real input files feed the port and the output files are compared, so errors cannot accumulate: filtergraph (`x-1.adj` -> `x-2.adj1`), PopBubbles (`x-2` -> `x-2.path`, `x-3.adj`), MergePaths (`x-4.path1` -> `x-4.path2`; 27 non-empty), PathOverlap `--assemble` (-> `x-4.path3`), PathConsensus (-> `x-5.path` / `x-5.fa` / `x-5.adj`), PathOverlap `--overlap` (-> `x-6.adj`), `abyss-scaffold -s100-5000 -n15-20` (-> `x-6.path`, `x-6.path.dot`; 16 non-empty) and the second PathConsensus (-> `x-7.*`): 80 / 80 libraries equal at every stage. `PopBubbles` pops nothing in any of the 80 libraries (`x-2.path` is empty): the 4 of 36 libraries whose final unitigs differ from the ABYSS output are explained by `abyss-filtergraph` shim removal followed by `MergeContigs`.

Branch order of a popped bubble is libstdc++ `std::sort` by decreasing coverage (F2280): above 16 branches (`-a`) equal coverages are not kept in input order; 80 graphs with 17-120 branches (`abyss_popbubbles_many_real_oracle`) equal the binary (bubble graph, popped names, `-g` graph).

Not ported: `--db`, the verbose output of all tools, the OpenMP `-j > 1` edge insertion order of `MergePaths` (the oracle runs `-j1`). The other tools, inputs and graph formats that were missing in R23a are section 5.16 (R25a).

### 5.16 ABySS 2.3.7 `AdjList`, `MergeContigs`, `abyss-map`, `Overlap`, `SimpleGraph`, the graph formats and the whole `abyss-pe` pipeline (R25a, F2300-F2306)

`SequenceAssembler.AbyssPe` composes one forward-reverse paired-end library exactly as `abyss-pe name=N k=K lib=L L="p1 p2" [se=S] scaffolds scaffolds-graph stats` runs it when neither `np` nor `B` is given (the single-process `ABYSS`; `np=1`, `mp=`, several libraries and `long=` are section 5.17):

| Stage | Tool | Port |
|-------|------|------|
| `-1.fa`, `-bubbles.fa`, `coverage.hist` | `ABYSS -k -q3 [-e -E -t -c --kc -b --SS]` | `AssembleAbyss` with `BinaryContigOrder` |
| `-1.$g` | `AdjList -k -m [--SS]` | `AbyssAdjList` |
| `-2.$g1`, `-1-rr.path` | `abyss-filtergraph -k -g` | `AbyssFilterGraph` |
| `-2.fa`, `-2.$g`, `-3.fa`, `-6.fa`, `-8.fa` | `MergeContigs` | `AbyssMergeContigs` |
| `-2.path`, `-3.$g` | `PopBubbles -p0.9 [-a -b] -g` | `AbyssPopBubbles` |
| `-3.dist`, `-3.hist`, `-6.hist`, `-6.dist.dot` | `abyss-map -l`, `abyss-fixmate -l`, `sort -snk3 -k4`, `DistanceEst` (`--dot --median` for `-6`), `abyss-todot --dist -e` | `AbyssMap`, `AbyssFixMate`, `EstimateAbyssDistances` |
| `-4.fa`, `-4.$g` | `Overlap -k` | `AbyssOverlap` |
| `-4.path1` | `SimpleGraph -s -n [-d]` | `AbyssSimpleGraph` |
| `-4.path2`, `-4.path3` | `MergePaths`, `PathOverlap --assemble` | `AbyssMergePaths`, `AbyssPathOverlap` |
| `-5.*`, `-7.*` | `PathConsensus -p0.9` | `AbyssPathConsensus` |
| `-6.$g`, `-8.$g` | `PathOverlap --overlap` | `AbyssPathOverlap` |
| `-6.path`, `-6.path.dot` | `abyss-scaffold -s$S -n$N -g` | `AbyssScaffold` |
| `-stats.tab`, `-stats.csv` | `abyss-fac` | `CalculateAbyssContiguity` |

Options of the make file added in F6104 / F6105: `xtip=1` (`AbyssPeOptions.XTip`) gives `abyss-filtergraph -t` 2k, and `SIMPLEGRAPH_OPTIONS=--max-cost=C` (`AbyssPeOptions.SimpleGraphMaxCost`, `AbyssSimpleGraphOptions.MaxCost`, default 100000, `unsigned`) bounds the search of `SimpleGraph` ("Too complex").

Behaviour of the binaries that decides the output and is reproduced: `ABYSS` visits k-mers in the bucket order of a google `sparse_hash_map` (2^30 buckets while loading, maximum load 0.4, shrunk below 0.2 after loading and after every cleanup), keyed by the first-seen orientation of each k-mer and hashed with CityHash64 over the first `bytes-1` bytes of the packed k-mer; that order gives the contig ids, the orientation of one-k-mer contigs and the order of bubble popping. `AdjList` keeps `N` in the k-1 ends and then aborts; with `m=1` it aborts in `chop`. Every tool re-reads the graph file of the previous one, so with `graph=gfa1|gfa2` (one edge of each pair is listed) the edge order, and in `abyss-scaffold` the standard deviation of an overlap edge (`DistanceEst(d)`, equal to d), differ from the `dot` run. `graph=asqg` fails in real `abyss-pe` (`MergeContigs` has no `--asqg`). `DistanceEst` with a single contig calls `exit` before its dot header is flushed (empty file). A SAM graph cannot be read back into a contig graph. `MergeContigs -g` removes the contig of an empty path without clearing its edges, so the writers then assert.

Verification (apt abyss 2.3.7): 184 generated libraries (64 plus 120 option variants: k 21-64, graph dot/adj/gfa1/gfa2/asqg, `ss=1`, `se=`, diploid genomes, `a b p d G e E t c kc m s n l S N`), every output file byte for byte, 44 runs that the real pipeline aborts fail here too; per tool 181 `AdjList`, 238 `abyss-todot`, 204 `MergeContigs`, 160 `abyss-map`, 240 `Overlap`, 233 `SimpleGraph` and 136 `abyss-scaffold` (GFA / ASQG / SAM / FASTA / dot graph inputs) runs equal, and every aborted run fails. Oracles `tools/review/oracles/B10/abyss_pe_real_oracle.py`, `abyss_tools_r25a_real_oracle.py`.

Further variables: section 5.17.

### 5.17 `abyss-pe` with several libraries, mate pairs, FASTQ, long sequences and `np=1` (R27c, F2580-F2585)

`SequenceAssembler.AbyssPeWithLibraries(libraries, options, singleReads, longLibraries)`:

- **Libraries** (`lib` / `pe` / `mp`). `ABYSS` reads the paired-end libraries file by file, then `se`; each paired-end library gets its own `abyss-map` / `abyss-fixmate` / `DistanceEst`, and `abyss-todot --dist -e` merges the estimates (`BetterDistanceEst`: smaller standard deviation, then larger distance; pair counts added). Each mate-pair library gets its own `-6` estimate and `abyss-scaffold` reads them all. `mp=` given implies `m=0`. A mate-pair-only library uses `l=L`, `s` = the start of `S`, `n=N`; with a range `N` (the default `15-20`) real `DistanceEst` stops with `invalid option`, so this throws.
- **FASTQ** (`TrimAbyssRead`): `ABYSS` drops unchaste reads, trims lower-case ends, trims the ends below `q` (default 3; an all-poor read keeps one base) and masks bases below `Q`; `abyss-map` aligns the untrimmed reads.
- **`long=`**: `bwa mem -a -S -P -k l` against the scaffolds (the `BwaMem` port), `abyss-longseqdist` (`AbyssLongSeqDist`), `abyss-scaffold -n1`, `PathConsensus`, `MergeContigs`, `PathOverlap`; one file per library (two files are aligned as pairs).
- **`np=1`** (`AbyssPeOptions.Np1`, `AbyssAssemblyOptions.MpiOneProcess`): `ABYSS-P` with one process. Differences from `ABYSS` in the source and reproduced: 2^31 initial buckets, no table shrink after tip trimming unless the coverage pass follows, none after an erosion that removes nothing, bubbles all discovered first and then popped in discovery order. `np>1` is not offered: the output depends on MPI message timing (6 distinct outputs in 12 runs of `-np 2` on one input).
- **Statistics**: `-stats.md` (`abyss-tabtomd`) and `-stats.html` (pandoc 3.1 table writer).
- **`v=-v`**: only stderr and the `@PG` command line of the `.sam.gz` alignments change.

Verification (apt abyss 2.3.7, bwa 0.7.17, pandoc 3.1.3): 120 runs with libraries / mate pairs / FASTQ, 100 `long=` runs and the 184 earlier runs, every returned file equal (`abyss_pe_libs_real_oracle.py`); `ABYSS-P -np 1` 400 / 400 libraries (`abyss_p_np1_real_oracle.py`, 24 of them differ from `ABYSS`).

Not ported: `lr=` (the `tigmint` and `ARCS` programs are not part of ABySS, not installed and not in the apt sources here; only its `abyss-scaffold` step is available); `aligner=dida` (section 5.19); `db=` and `aligner=bowtie` are section 5.20. `B=`, `cs=` and `aligner=kaligner|bwamem` are section 5.18; `K=` without `B` and the other aligners are section 5.19.

### 5.19 `abyss-pe K=` without `B`, the other aligners and threads (R29a, F2660-F2667)

- **`K=`** (`AbyssPeOptions.SingleKmer`, `AbyssAssemblyOptions.SingleKmer`): `abyss-paired-dbg` is `ABYSS` compiled with `PAIRED_DBG`. A vertex is the first and last K bases of a span of k bases, extensions are 16 dinucleotides, the hash is the XOR of the two k-mer hashes, contigs hold `N` where no pair covers a base and an IUPAC code where the k-mers disagree; with k = 2K the serial binary (not the MPI one) removes edges that disagree. It writes its own graph (`-g`, `AbyssAssemblyOptions.WriteGraph`). `abyss-filtergraph` gets `--assemble --shim-max-degree=2`. With `np=1` the assembler is `abyss-paired-dbg-mpi` and the graph comes from `AdjList -K`, which compares only the K-1 bases at both ends of a k-1 overlap. `--SS` without `np` fails in the binary (assertion in the `-g` writer), so it throws.
- **`aligner=bwa`**: `abyss-tofastq -i` (unchaste reads dropped; the longer file's remaining reads kept) into `bwa aln` + `bwa samse` with the default options (`BwaMemIndex.AlignAlnSamse`; the records carry the optional fields of `bwa samse` and the header its `@PG` line).
- **`aligner=bowtie2`** (`AbyssBowtie2`): the shipped wrapper calls `bowtie2-align INDEX READS`; the Debian package has no program of that name and Bowtie 2 2.5 refuses the positional form, so the real pipeline always fails. The port runs the intended `bowtie2 --local` on FASTQ reads with the existing Bowtie 2 search, framing the dynamic programming on the contig of the hit. The header comment of a read is part of Bowtie 2's read seed (`AbyssPeRead.Comment`).
- **`aligner=bwasw`**: `bwa bwasw` of the interleaved reads ([BWA-SW](../Alignment/BWA_SW.md)). The wrapper keeps the first of consecutive SAM records of one name and `bwa` strips `/1`, `/2`, so normally no pair survives and the pipeline stops, as the real one does; where discarded unchaste reads shift the interleaving, pairs survive and the pipeline runs on their alignments.
- **`aligner=map-ssq`** and `ssq=1`: the output files equal those of `map` (8 real runs); only the `.sam.gz` alignments carry SEQ and QUAL.
- **`aligner=bwamem`** now drops unchaste reads as `abyss-tofastq` does.
- **`B=` with `j>1`**: real `abyss-bloom-dbg -j4` wrote 4 different FASTA files in 4 runs on 30,000 read pairs (same contigs up to strand, other order, ids and orientation); `j=1` wrote the same file 4 times. The port reproduces `j=1`.
- **Not ported**: `aligner=dida` (`dida-wrapper` is not installed and not in the apt sources).

### 5.20 `abyss-pe aligner=bowtie` and `db=` (R31a, F2740-F2741)

- **`aligner=bowtie`** (`AbyssPeAligner.Bowtie`, public `AbyssBowtie(reads, targetFasta, BowtieSeedOptions?)`): the wrapper pipes `abyss-tofastq -i` into `bowtie -S TARGET -`, i.e. Bowtie 1.3.1's default `-n 2 -l 28 -e 70 -k 1` search of unpaired FASTQ reads (FASTA reads make the real pipeline fail). Ported: the four-phase search of `seededQualSearchWorkerFull`, the quality-aware randomized depth-first backtracker with its half-and-half boundary rules and the 125-backtrack limit, partial alignments, Maq quality rounding, the per-read seed (`genRandSeed` over bases, qualities and the whole header line), the joined reference of unambiguous stretches whose mirror index reverses **each stretch** in place, and the random row choice that skips hits straddling a stretch. `-n`, `-l`, `-e`, `--maxbts`, `--nomaqround` and `--seed` are exposed; `--best`, `-v`, `-m`, `-k` and paired alignment are not (the wrapper uses none). The `-v` mapping of SSPACE stays in `SspaceReadMapper`.
- **`db=`** (`AbyssPeOptions.Db`, `AbyssPeResult.Database`, MCP `abyss_pe` `db`): one `AbyssDbRow(Table, Counters)` per tool run, in execution order, without the run id, time, path, command line and species/strain/library columns. Tables: `ABYSS_assembly`, `AdjList`, `MergeContigs`, `abyss_map`, `abyss_fixmate`, `DistanceEst`, `SimpleGraph`, `MergePaths`, `PathOverlap`, `PathConsensus`, `abyss_scaffold`. Reference behaviour kept: the first value added under a name wins (so `abyss-scaffold` reports the first evaluated `s`/`n` and the first input graph, `ABYSS` the first input file); `ABYSS-P` records another subset and names the column `K`; `contigs_assembled` is 0 (counted only with `-v`); percentages of an empty graph are `INT_MIN`; unset minima of `SimpleGraph` are -1. As in the real pipeline `db=` fails with `aligner=kaligner|bwa|bwamem|bwasw|bowtie|bowtie2` (the programs or wrappers refuse `--db`) and whenever `DistanceEst` sees a single contig (no counter to insert: SQL error).

Verification (apt abyss 2.3.7, bowtie 1.3.1, python `sqlite3`): every row of every table and every `aligner=bowtie` output file equal the real ones, and real failures fail (`abyss_bowtie_db_real_oracle.py`; numbers in the Evidence file).

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty contigs | Empty result | No contigs → no scaffolds |
| No links | One single-contig scaffold per contig | Length-1 paths |
| Link into a lower-index contig, e.g. `(1,0,2)` over `AA,TT` | `TTNNAA` | Paths are read from their terminal, not from index 0 |
| Two successors at one end `(0,1)`, `(0,2)` | Heavier (else first) wins; the other contig is a singleton | ≤ 1 link per end [5] |
| Cycle `0→1→2→0` | Cycle-closing link dropped | P1 ≠ P2 [5] |
| `gapSize = 0` | 100 gap characters | Zero-length gap invalid [2] |
| `gapSize < 0`, overlap agrees | Collapsed (`ACGTAC`+`TACGGA`, −3 → `ACGTACGGA`) | [1][6] |
| `gapSize < 0`, overlap disagrees or too long | 100 gap characters | [2] |
| Out-of-range / self link | `ArgumentOutOfRangeException` / `ArgumentException` | Indices must reference distinct existing contigs (R1-WP2 / A5-6) |
| `Weight < 1` | `ArgumentOutOfRangeException` | Weight = number of mate pairs |
| Null `contigs` / `links` | `ArgumentNullException` | Input validation |

### 6.2 Limitations

See §5.3 "Not implemented". Gap estimation: §5.5.

### 5.18 `abyss-pe` with `B=`, `cs=` and `aligner=kaligner|bwamem` (R28a, F2620-F2627)

All opt-in (`AbyssPeOptions.BloomSize/BloomHashes/SpacedSeed/SingleKmer/Cs/Aligner/ContigsOnly`, MCP `abyss_pe`); the defaults are unchanged.

- **`B=`, unitigs** (`AssembleAbyssBloomDbg`): `abyss-bloom-dbg -j1`. ntHash of every k-mer into a counting Bloom filter of `round(B / 1.125)` byte counters (rounded up to 64; incremented where minimal), solid = count >= `kc` (2). Each read that is ACGT only, not at a blunt end, all solid and not yet in the assembled-k-mer Bloom filter is extended in both directions (`ExtendPath.h`: branches no longer than `t` = k k-mers are ignored); branch k-mers are trimmed, short contigs de-duplicated by their end k-mers, longer ones by the assembled filter. Header `id length coverage read:ID`. Bloom false positives are reproduced because the hash and filter sizes are exact. `-K` / `x` are spaced seeds. `e`, `E`, `c` are not options of the program (rejected).
- **`B=`, repeats** (`AbyssRResolver`): `abyss-rresolver-short -j1 -f0.8 -h name-1-rr`, between `AdjList` and `abyss-filtergraph`. Read lengths of the first 100,000 reads per file give the r value `min(k + 60, length - 3)`; r-mers of the reads go into a `btllib` 1.4.10 Bloom filter (7 hashes); every short repeat tests each in/out contig pair with a sliding window; supported combinations get their own copy of the repeat and unambiguous paths are merged (up to two subiterations).
- **`cs=1`**: `MergeContigs` on the merged paths (`-cs.fa`), `KAligner --seq -m -l l` of all reads and `Consensus` (`-6.fa`), instead of `PathConsensus`. Contigs below 90 % agreement are dropped; record order is that of the program's `std::unordered_map`. The result does not depend on the thread count (base counts are sums). `DistanceEst` requires the contigs in id order, so scaffolding after `cs=1` stops in the real pipeline whenever several contigs come out of order; the port fails the same way, and `ContigsOnly` (`contigs contigs-graph`) stops before.
- **`aligner=kaligner`** (`AbyssKAligner`, `AbyssParseAligns`): `KAligner -l l` (repeated target k-mers ignored) and `ParseAligns -h`.
- **`aligner=bwamem`**: `abyss-bwamem` = the two read files one after the other into `bwa mem -k l` (single end), the wrapper's `awk` (first line of consecutive equal names), `abyss-fixmate`. The index files `.amb .ann .bwt .pac .sa` are not produced.
- **F2620 (defect)**: the port of libstdc++ `std::sort` shared with `MergeContigs` replaced the heap-sort fallback by an insertion sort (noted as unreachable for `MergeContigs`); `KAligner` reaches it, and the insertion sort orders equal keys differently. The fallback is now libstdc++'s `make_heap` / `sort_heap`.
- **F2626**: the pipeline now stops like `DistanceEst` ("input must be sorted") when the contig ids of the target are out of order.

Verification (apt abyss 2.3.7, bwa 0.7.17; source of tag 2.3.7 and `btllib` 1.4.10 read as text only): `abyss-bloom-dbg` 420 random runs, `abyss-rresolver-short` 200 random graphs (194 changed by resolution; contigs, graph and histograms), `abyss-pe` `B=` 150 runs (121 equal on every file, 29 fail in both), `cs=1` 40 runs, `aligner=kaligner` 40 runs (38 equal, 2 fail in both), `aligner=bwamem` 24 runs; no difference. `j` > 1 was not compared for `B=` here. Frozen corpus `abyss_r28a_real_oracle.jsonl.gz` (`tools/review/oracles/B10/abyss_r28a_real_oracle.py`).

### 5.21 `abyss-pe seal-scaffolds`: ABySS 2.3.7 `abyss-sealer` (B10 P35)

`SequenceAssembler.AbyssSealer` ports `Sealer/sealer.cc` with the Konnector code it calls. For every run of `N` the scaftig ends (`-L` 100) form a pseudo read pair (right end reverse complemented). The graph is implicit: a cascading two-level Bloom filter of the reads (`-b` bytes in total, one hash `CityHash64WithSeed(packed canonical k-mer)`), a k-mer being present when seen twice. Start and goal are the k-mers nearest the gap that begin a run of three present k-mers; `ConstrainedBidiBFSVisitor` searches both directions (maximum path length `G + 2L - k + 1` less the skipped bases; `-C` 100000 edges, `-P` 2 common edges, `-B`, `-s` memory estimate), `allPathsSearch` enumerates the paths through every common edge in the iteration order of the `std::unordered_set` (bucket count = the constructor hint `-P`), and several paths give their `alignGlobal` consensus. Each `-k` of `sealer_ks` (90..30) works on the gaps still open. Quirks kept: lower-case ends are trimmed (`trimMasked = 1`, although the help says no-trim), `-m` only changes counters, gaps with identical flank pairs share one entry, percentages of 0 gaps print `-nan`. `-P nolimit` / `-n` abort the binary with `std::bad_alloc` and are not offered; a filter under 2000 bytes divides by zero in `ConcurrentBloomFilter` and is rejected. `AbyssBuildKonnectorBloom` writes the `abyss-bloom build -t konnector` file that `-i` loads. Oracle: `abyss_sealer_real_oracle.py` (1300 runs, every output file including the per-gap search trace, equal).

### 5.22 `abyss-pe scaftigs`: ABySS 2.3.7 `abyss-fatoagp` (B10 P35)

`SequenceAssembler.AbyssFatoAgp` ports the Perl script: scaftigs shorter than `-S` (50) are masked with `N`, terminal `N` removed, scaffolds with fewer than `-s` (200) A, C, G, T skipped; AGP objects `scaffold<id>`, components `contig<id>_<n>`, gap rows `N len scaffold yes paired-ends`. Oracle: `abyss_goals_real_oracle.py` (400 script runs and 100 `abyss-pe ... scaftigs seal-scaffolds` runs, equal).

### 5.23 `abyss-pe`: single-end reads only, the goals and the `*_OPTIONS` variables (B10 P40)

Without `lib`, `pe` and `mp` are empty: the default goals of the make file are `unitigs` and `stats` (`stats` also depends on `long-scaffs` with `long=`, so every level is then built), and the other goals can be named. `contigs` then runs `abyss-todot` without estimates; `scaffolds` runs `abyss-scaffold` on the contig graph alone. `stats` has a contigs row only with paired-end input and a scaffolds row only with `mp` (which defaults to `pe`). The `*-graph` files of `-8` / `-10` are written only when the graph goals are requested (default goals only with `mp`). `AbyssPeOptions.Goal` and empty `libraries` express this.

`AbyssPeOptions.Stages` (`AbyssPeStageOptions`) holds the `*_OPTIONS` variables as typed values. The make file appends each after its own arguments (`DISTANCEEST_OPTIONS`, `SCAFFOLD_DE_OPTIONS` and `NAME_de` before `-l -s -n`); `SCAFFOLD_DE_OPTIONS` defaults to `DISTANCEEST_OPTIONS`; `-n`/`-s` of `SCAFFOLD_OPTIONS` apply to the long scaffolds too. Three behaviours of the binaries showed in the comparison: the FASTA reader appends `/1` or `/2` of a CASAVA comment to a read name of more than two characters that has none (visible with `--no-chastity`); a stage that removes every contig (`POPBUBBLES_OPTIONS=-c`) leaves a graph file with the format header only; `DistanceEst` asserts on any alignment record when there is one contig (`FIXMATE_OPTIONS=--all`).

Two searches of the ports recursed without a useful bound and could overflow the stack of the calling process; both now use an explicit stack and give the same results: `trueBranch` of `abyss-bloom-dbg` (its depth restarts at every change of direction; with a saturated filter the real binary dies with a segmentation fault at the default stack) and `constrainedSearch` of `SimpleGraph` / `DistanceEst` (up to `--max-cost` frames). A branch search of `abyss-bloom-dbg` longer than 2^21 k-mers fails with `InvalidOperationException`. The tail recursion of `identifySubsumedPaths` is a loop, and the recursion of the `MergePaths` aligner over ambiguous nodes checks the remaining stack.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var contigs = new[] { "ACGT", "TTGG", "CCAA" };
var links = new[] { (0, 1, 3), (1, 2, 2) };
IReadOnlyList<string> scaffolds = SequenceAssembler.Scaffold(contigs, links);
// scaffolds[0] == "ACGTNNNTTGGNNCCAA"  (4 + 3 + 4 + 2 + 4 = 17 chars)

var oriented = new[]
{
    new SequenceAssembler.ScaffoldLink(0, 1, 2),
    new SequenceAssembler.ScaffoldLink(0, 2, 3, Contig2Reversed: true, Weight: 4),
};
SequenceAssembler.Scaffold(new[] { "AAAA", "CCCC", "GGTT" }, oriented);
// ["AAAANNNAACC", "CCCC"]: the weight-4 link takes contig 0's 3' end; 0→1 is a conflict.
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [SequenceAssembler_Scaffold_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Alignment/SequenceAssembler_Scaffold_Tests.cs) — covers `INV-01`–`INV-05`
- Evidence: [ASSEMBLY-SCAFFOLD-001-Evidence.md](../../../docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md)
- Related algorithms: [Contig_Merging](Contig_Merging.md)

## 8. References

1. Jackman SD, Vandervalk BP, Mohamadi H, Chu J, Yeo S, Hammond SA, Jahesh G, Khan H, Coombe L, Warren RL, Birol I. 2017. ABySS 2.0: resource-efficient assembly of large genomes using a Bloom filter. *Genome Research* 27:768–777. https://genome.cshlp.org/content/27/5/768
2. NCBI. AGP Specification v2.1 — Accessioned Golden Path file format. National Center for Biotechnology Information. https://www.ncbi.nlm.nih.gov/assembly/agp/AGP_Specification/
3. Sahlin K, Street N, Lundeberg J, Arvestad L. 2012. Improved gap size estimation for scaffolding algorithms. *Bioinformatics* 28(17):2215–2222. https://academic.oup.com/bioinformatics/article/28/17/2215/246308
4. Pop M, Kosack DS, Salzberg SL. 2004. Hierarchical Scaffolding With Bambus. *Genome Research* 14(1):149–159. https://en.wikipedia.org/wiki/Scaffolding_(bioinformatics)
5. Huson DH, Reinert K, Myers EW. 2002. The greedy path-merging algorithm for contig scaffolding. *Journal of the ACM* 49(5):603–615. doi:10.1145/585265.585267 (PDF: https://publications.mpi-cbg.de/Huson_2002_6349.pdf)
6. ABySS source, `MergePaths/MergeContigs.cpp` (`mergeContigs`, `createConsensus`). https://github.com/bcgsc/abyss
7. Boetzer M, Henkel CV, Jansen HJ, Butler D, Pirovano W. 2011. Scaffolding pre-assembled contigs using SSPACE. *Bioinformatics* 27(4):578–579; SSPACE-Basic source `SSPACE_Basic.pl`, `bin/PairingAndScaffolding.pl` (https://github.com/nsoranzo/sspace_basic).

### 5.9 Gapped overlap fallback for negative gaps (R1-WP18, A5-4b)

`Scaffold(…, alignOverlaps = true, minAlignedOverlap = 20, minAlignedIdentity = 0.9)`. For a negative estimate −d whose last d placed
bases and next-contig head do not agree exactly, ABySS `MergePaths/MergeContigs.cpp` `mergeContigs` [6] runs `alignOverlap`
(`Align/smith_waterman.cpp`: suffix of the placed tail against prefix of the next contig, match 5 / mismatch −4 / gap open −12 /
gap extend −4, IUPAC-compatible bases and `N` match) and accepts it iff `matches ≥ minOverlap` and `matches / columns ≥ minIdentity`
(ABySS defaults 20 and 0.9); the tail is then cut at the alignment start and replaced by the column consensus (agreeing base kept,
`N` yields, mismatch = IUPAC union, gap column = base in lower case), followed by the rest of the next contig after the aligned
prefix (`Sequence(s, overlap_h_pos + 1)`). Otherwise the unknown-size gap (default 100 N) is emitted as before. Implemented with
`OverlapAlignment` (Gotoh, exact optimum) — ABySS's own DP derives gap extension from back-pointers and is not an exact Gotoh optimum
(below). `alignOverlaps: false` restores the exact-agreement-only behaviour.

Oracle: Python port of `alignOverlap`/`Backtrack`/`createConsensus` + the join rule. C# `Scaffold` equals it on 5959/6000 random
two-contig joins (negative gaps 18-47 with substitutions/indels in the overlap, gap estimate off by up to ±2); in the other 41 the
ABySS port ends at an alignment of lower score than the exact Gotoh optimum (ABySS's heuristic pointer-based gap extension), so the
two merge different alignments. Over 6000 random read pairs the exact score is ≥ the ABySS-port score in 100 % (equal in 94.6 %,
strictly better in 323). Implemented since R2-WP7 (A19-16 c): ABySS's retry after chomping trailing lower-case `n` of the placed tail
(`do { ao = tail(seq); o = createConsensus(ao, bo); if (o) merge } while (chomp(seq, 'n'))`; the chomped characters stay removed;
`Scaffold(..., chompTrailingN = true)`, MCP `scaffold_contigs.chompTrailingN`; oracle `scaffold_chomp_oracle.py`, 240 cases). Not implemented:
ambiguity codes beyond the 15 IUPAC DNA codes.

### 5.10 ABySS 2.3.7 real-binary parity (R16-WP7, A23-4)

Oracle: the apt `abyss` 2.3.7 binaries (`DistanceEst`, `abyss-fixmate`, `abyss-scaffold`, `MergeContigs`, `abyss-fac`) run on generated genomes,
contigs and bwa / bowtie2 mapped pairs; the C# output equals the real stdout / merged sequence byte for byte on every frozen run (88 + 600 + 400 + chain
layouts; corpora `TestData/Assembly/abyss_*_real_oracle.jsonl.gz`, oracles `tools/review/oracles/B10/abyss_*_real_oracle.py`; Evidence R16-WP7).

- **DistanceEst** (`SequenceAssembler.EstimateAbyssDistances`, `FormatAbyssDistances`; MCP `abyss_distance_est`): ABySS does not use the GapEst / BESST model of §5.5
  (that stays `EstimateGapSize`). It cleans the library histogram (negate for reverse-forward, drop negative sizes, noise, outliers beyond Q1 − 20 IQR / Q3 + 20 IQR and
  the outer 0.01%), builds the empirical PMF (count / n, floor 1 / n), and for every seed contig (≥ `-s`) and neighbour estimates the distance from the de-duplicated
  provisional fragments by the maximum of a Hann-smoothed log-likelihood Σ n·log f(x + θ) − N·log c(θ) (c = Σ f(i)·w(i − θ), w the triangle-with-flat-top window of the
  two contig lengths, integer θ, `-l` shortening the contigs by l − 1 and forward-reverse fragments by 2(l − 1)) or by the population-minus-sample mean / median.
  Pairs are the samples that fit the PMF, the standard deviation is σ/√pairs; an alignment shorter than `-l` counts as unmapped; forcing the orientation opposite to
  the library empties the histogram and leaves only the seed lines, as the original does.
- **abyss-fac** (`CalculateAbyssContiguity`, `FormatAbyssContiguity`; MCP `abyss_contiguity_stats`): ACGT-only lengths, `-s` filter, N50 = smallest length whose *ascending*
  cumulative length reaches ceil(½·sum) in single precision (so {10, 5, 5} gives 5 where QUAST's `CalculateStats` gives 10), L50 counts ties, N75 / N25, E-size, NG50 / LG50,
  `--trim-masked`, `--count-ambig`, the chastity filter and the `12.7e6` engineering notation.
- **MergeContigs** (`Scaffold(…, abyssKmer: k)`; MCP `scaffold_contigs.abyssKmer`): the path `A mN B` with m = gap + k − 1 is spelled exactly as the original does: the ambiguous
  node (`n` when m < k, `N` otherwise) and a k − 1 base window merged by `createConsensus` (lower case marks the bases that overlapped the `n` node, so a negative or zero
  gap lower-cases bases of the next contig), the chomp-`n` retry that first eats the ambiguous node, then `alignOverlap` (a literal port of `smith_waterman.cpp` including its
  non-Gotoh back-pointer gap extension and libstdc++'s `std::sort` order of equal scores) and finally `n` + the contig; the reverse complement keeps the case. The generic
  `Scaffold` (no `abyssKmer`) keeps collapsing a −d window with the exact-optimum `OverlapAlignment` (AGP-style output); the real run shows it agrees with ABySS only when the
  window agrees exactly and differs in case, in the chomp expansion (ABySS shifts the k − 1 window across the ambiguous node) and in ties of the overlap alignment.
- **abyss-scaffold**: on chain layouts `DistanceEst → abyss-scaffold → MergeContigs` equals the port DistanceEst → links → `Scaffold(abyssKmer)`; learned rules: path N count =
  max(d, `--min-gap` (50)) + k − 1, a distance below −(k − 1) is dropped by abyss-scaffold, a gap of 0 prints no N and lower-cases the first k − 1 bases of the next contig.
  Branching graphs (`--complex`, `--SS`, `-n A-B:S`), `PathOverlap`, `PathConsensus`, `MergePaths`, `PopBubbles` and `abyss-filtergraph` are compared with the real binaries in §5.14 / §5.15 (R20c, R23a); `abyss-fixmate` is §5.13.

### 5.11 SSPACE-Basic 2.1.1 real-binary parity (R16-WP8, A23-8)

Oracle: apt `sspace` 2.1.1+dfsg-7 (Perl, with apt `bowtie` 1.3.1) run on 20 generated genomes (2-5 contigs, gaps 20-300, 30% reversed, error-free FR and RF libraries,
260-680 pairs) x 4 option sets (`-k`, `-a`, `-z`); frozen in `TestData/Assembly/sspace_real_oracle.jsonl.gz` (`tools/review/oracles/B10/sspace_real_oracle.py`). The Perl source
(`SSPACE_Basic_v2.0.pl`, `bin/PairingAndScaffolding.pl`) ships in the package and was read as text.

- **Links** (`BuildScaffoldLinks` / `BuildScaffoldLinksFromPairs`): with `ReadPlacementOptions.Bowtie1Exact` (whole-read exact matches, `-m 1`; MCP `build_scaffold_links_from_pairs`
  `placement: "bowtie1-exact"`) the link set (contig ends, orientations, link counts, truncated-mean gaps) equals SSPACE's `.final.evidence` on all 80 runs. `-z` drops the short contigs and
  SSPACE renumbers the rest (tig1, tig2, ...), the port keeps the input indices.
- **Contig merging** (`Scaffold(…, sspaceMinOverlap: n)`; MCP `scaffold_contigs.sspaceMinOverlap`): SSPACE does not collapse a negative estimate by its value. For an estimate ≤ 0 it takes the last
  50 bases of the previous contig, shortens them from the left down to `-n` bases (then up to 10 times from the right) until they occur in the first 50 bases of the next contig, and merges
  when that occurrence starts within the first 10 bases (the overlap is written in lower case); otherwise one `n` joins the contigs. A positive estimate is that many `N`. The generic collapse
  (§2.2, §5.9) differs: it trusts the estimate (a -2 estimate collapses a 2-base overlap, SSPACE keeps the contigs and 1 `n` unless a ≥ 15-base overlap is found by sequence). Equal to the real
  `.final.scaffolds.fasta` on all 78 comparable runs (strand-independent; the real tool also leaves the short `-z` contigs out of the scaffolds file).
- Since F2260 `BuildScaffoldLinksFromPairs` maps as SSPACE does by default (§5.7.1); `Scaffold` keeps the generic collapse unless `sspaceMinOverlap` is given.

### 5.12 SSPACE-Basic 2.1.1: contig extension, several libraries, `-g`, edge mapping, repeat decisions, summary statistics (R19f, F1780-F1788)

Oracle: apt `sspace` 2.1.1+dfsg-7 and `bowtie` 1.3.1, 5 corpora x >= 90 real runs (`TestData/Assembly/sspace_{ext,gap,multi,repeat,edge}_real_oracle.jsonl.gz`,
`tools/review/oracles/B10/sspace_features_real_oracle.py`); the Perl source (`SSPACE_Basic_v2.0.pl`, `bin/ExtendOrFormatContigs.pl`, `bin/readLibFiles.pl`, `bin/PairingAndScaffolding.pl`) ships in the package and was read as text.
New API: `ExtendContigsSspace`, `PlaceReadPairsSspace`, `BuildScaffoldLinksWithStatistics`, `RunSspace`; MCP `sspace_scaffold`, `build_scaffold_links_from_pairs` `placement: "sspace"` + `maxMismatches`.

- **Contig extension** (`-x 1`; `-m -o -r -t`, `-g`, `-u`; `ExtendContigsSspace`). Reads of every library (a pair with an `N` in either mate is dropped, both mates used) and the unpaired reads that `bowtie -v g` does not align to the contigs
  (either strand) are stored with their reverse complements keyed by their first 10 bases. A contig of at least 16 bases and `-m` is extended to the right and then, on its reverse complement, to the left:
  `span` runs from `min(contig, longest unmapped read) - 1` down to `-m`; the reads that start with the last `span` bases vote for the bases of their overhang (weight = number of copies of the read);
  position by position the consensus continues while the votes reach `-o` and the best base is strictly more frequent than the second and holds at least `-r` of the votes (a tie at the top ends it);
  the new bases are accepted only when a read that lies inside the extended end carries them (those reads and their reverse complements are deleted from the table, their count and bases feed `read` / `cov`);
  when nothing more is found the contig is trimmed by one base and the extension restarts, `-t` times (the trimmed bases stay trimmed, also on contigs that do not grow; a contig of 16 bases is not trimmed).
  Headers: `extcontig{n}|size{len}|read{reads}|cov{bases/len, 2 decimals}|seed:{name}` or `contig{n}|size{len}|read0|cov0.00|seed:{name}`, `n` 1-based.
  Equal to the real `.extendedcontigs.fasta` (sequence and header) on all 160 runs (112 `-g 0` runs, 65 with `-t > 0`; 48 runs with `-g 1..3` and noisy reads) and to the counters of the summary file (unmapped reads used, contigs extended).
  Positions beyond twice the contig length that are seen by a single base make the Perl loop skip the position without stopping (only one base in the sorted list); the port keeps that.
- **`-z` with `-x 1`.** `FormatContigs` reads the global input file, not the extended one: with `-z > 0` SSPACE scaffolds the filtered *original* contigs and the extension only appears in `.extendedcontigs.fasta` (28 runs). Reproduced by `RunSspace`.
- **Mapping with `-g` and edges** (`PlaceReadPairsSspace`). `bowtie -v g -m 1` is an exhaustive Hamming search (no gaps, no qualities) over both strands: a read is used when exactly one (contig, strand, offset) is valid,
  a palindromic read counts twice. Only the first and last `insert*(1+error)+200` bases of a contig longer than `2*that + 100` are indexed (joined by `NNN`; reads cannot span it, uniqueness is judged on the edges);
  far-edge offsets are re-based to the contig by `StoreResults` (with its floating-point offset, kept as `ReadPairPlacement.Shift`; all 112 edge runs and the `insert * (1 + error)` values of the corpora are integral, so the fractional branch is
  transcribed but not exercised by an oracle). A pair with an `N` is removed before mapping; the duplicate-pair filter compares the reads as sequenced (`seq1:seq2` and its reverse complement) and runs before the same-contig test.
  The earlier `Bowtie1Exact` placement (whole contigs) equals SSPACE on the chain and repeat corpora but is exact only for `-g 0` and long contigs without repeats between their middle and edges (measured in the Evidence).
- **Several libraries** (`RunSspace`): library by library; the scaffolds of one library (seed = longest contig first, written with the seed forward, overlaps lower case, `n` / `N` gaps) are the contigs of the next;
  a library name equal to the previous one is skipped as in the script. 90 runs (2-3 libraries: FR 300, FR 900, RF 2500) equal the real `.final.scaffolds.fasta` and the per-library summary counters.
- **Repeats and branching graphs** (`BuildScaffoldLinks`, unchanged): 96 runs of a collapsed repeat contig between 2-3 unique flank pairs (56 with "repeated edges" > 0, `-k` 2/3/5, `-a` 0.2-1.0) equal the real scaffolds, so the
  `determineRepeats` / `establishLink` / `computeLayout` transcription needs no change; where Perl's result depends on hash order (equal link counts, equal gaps) the lower contig index is still taken (no run in the corpora hits such a tie).
- **Read-pair statistics** (`BuildScaffoldLinksWithStatistics`): "Assembled pairs", the pairs inside one contig that satisfy / violate the distance window or the logic, the pairs across contigs that satisfy / violate it,
  "based on n pairs", the mean (integer part) and the median insert size, "single reads found on contigs" and "pairs used / total pairs": equal to the real `.summaryfile.txt` on every run of the five corpora.

**TAB libraries, `-T`, `-p` (R25b, F2350-F2353).** A library line `name TAB file insert error orientation` gives the pairs as positions on the contigs (`SspaceLibrary.TabRecords`, `ParseSspaceTabFile`: `contig1 start1 end1 contig2 start2 end2`, start > end = reverse strand, names = first word of the `-s` headers, `SspaceOptions.ContigNames`). `parseTabFile` pairs a line only when both reads lie within `insert*(1+error)+200` of a contig end; there is no mapping, no `N` filter and no duplicate filter, and `-z > 0` is refused. For every library after the first the positions are carried onto the scaffolds of the previous library through its evidence file (`parseEvidenceFile`: offset per contig, `merged` subtracted, a negative gap counted as 1, mirrored for a reversed contig). `SspaceResult.Evidence` is the `.final.evidence` text and `SspaceDotGraph` the `-p 1` `.dot` graph; `-p` changes no result. `-T > 1` changes no result either (the multi-threaded reader pairs by read name; 96 real runs of read libraries with `-T 2` / `-T 4` give the files of `-T 1`); it has no parameter. One defect of the script is not reproduced: with `-T > 1` the converter threads of a library that is followed by no other library are never joined when the last library-file line is a `TAB` line. Verified against the real sspace on 150 runs (1-3 libraries, TAB and read libraries mixed, `-T` 2/4, `-p 1`, `-x 1`): scaffolds, evidence, dot file and summary statistics identical. The reverse complement of the merge step is Perl's `tr/ATGC/TACG/` (lower-case merged bases are reversed, not complemented).

### 5.13 ABySS 2.3.7 `abyss-fixmate` (R19f, F1745-F1746)

`AbyssFixMate(samLines, AbyssFixMateOptions)` / MCP `abyss_fixmate` is a port of `ParseAligns/abyss-fixmate.cc` with `SAMRecord::fixMate`, `CigarCoord` and `Histogram` (source read as text, tag 2.3.7): alignments are paired by read name,
the mate fields and the fragment size (`isize` = the mate's target position at the query start minus its own, extrapolated through the CIGAR soft / hard clips, 0 when the mate is unmapped; an unaligned mate takes its mate's position)
are set, pairs on different contigs get the smaller mapping quality and are the standard output, same-contig opposite-strand pairs go to the histogram (`isize` of the forward read) and the `-s` file, `-c` gives the physical coverage in wiggle format;
`-l`, `--qname`, `--all` are supported. Equal to the real binary on 240 runs of 60 generated SAM files (stdout, `-s`, `-h`, `-c`, counters; mateless alignments of `--all` in the binary's hash order are compared as a set).
Not modelled: the binary's progress output, the `--db` options, and the order of mateless alignments with `--all`.

