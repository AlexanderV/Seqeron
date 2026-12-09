# De Bruijn Graph (DBG) Assembly

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-DBG-001 |
| Related Projects | Seqeron.Genomics.Alignment |
| Implementation Status | Reference |
| Last Reviewed | 2026-11-25 (audit round 1, WP4: A2-4, A2-5) |

## 1. Overview

De Bruijn graph (DBG) assembly is a *de novo* genome-assembly paradigm that builds
contiguous sequences (contigs) from short reads by decomposing them into fixed-length
k-mers. Every distinct (k-1)-mer becomes a node and every k-mer becomes a directed edge
from its prefix (k-1)-mer to its suffix (k-1)-mer [1][3][4]. Because real reads leave gaps
in k-mer coverage, overlap each other and contain repeats, a single Eulerian walk through
the whole graph is neither guaranteed to exist nor unique [1]; assemblers therefore output
**contigs — the strings spelled by the maximal non-branching paths (unitigs) of the
graph**, which "must be present in any assembly with a given k-mer composition" [4]. Velvet
merges exactly these chains ("whenever a node A has only one outgoing arc that points to
another node B that has only one ingoing arc, the two nodes are merged") [5].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Shotgun sequencing yields many short reads sampled from an unknown genome. Assembly
recovers the genome (or long fragments of it) from these reads. The DBG approach trades
the per-read overlap graph of OLC for a per-k-mer graph: nodes are (k-1)-mers and edges
are k-mers, so the number of nodes is bounded by the k-mer space rather than by the number
of reads [3].

### 2.2 Core Model

For a read `r` and k-mer length `k`, each length-k substring `r[i..i+k]` (`0 ≤ i ≤ |r|−k`)
is an **edge** whose endpoints are its left (k-1)-mer `r[i..i+k−1]` (prefix) and right
(k-1)-mer `r[i+1..i+k]` (suffix); the edge is directed prefix → suffix [1]. The graph
`G(V, E)` is a directed **multigraph**: a k-mer that occurs more than once contributes a
repeated edge [1].

A node is **1-in-1-out** when `indegree(v) = outdegree(v) = 1`. A path is
**non-branching** when all its internal nodes are 1-in-1-out; a **maximal non-branching
path** cannot be extended, i.e. its first and last nodes are not 1-in-1-out. A connected
component consisting only of 1-in-1-out nodes is an **isolated cycle**; the book's
`MaximalNonBranchingPaths` emits each isolated cycle as an additional path [4]:

```
MaximalNonBranchingPaths(Graph)
  Paths ← empty list
  for each node v in Graph
    if v is not a 1-in-1-out node and out(v) > 0
      for each outgoing edge (v, w) from v
        NonBranchingPath ← the path consisting of the single edge (v, w)
        while w is a 1-in-1-out node
          extend NonBranchingPath by the outgoing edge (w, u) from w;  w ← u
        add NonBranchingPath to Paths
  for each isolated cycle Cycle in Graph
    add Cycle to Paths
  return Paths
```

A path `p = (p₀, p₁, …, p_m)` is spelled as

```
contig = p₀ · (last char of p₁) · (last char of p₂) · … · (last char of p_m)
```

i.e. emit the first (k-1)-mer in full, then append the final character of each subsequent
node [1][4].

**Multiplicity.** `BuildDeBruijnGraph` builds the textbook `DeBruijn(Patterns)`
multigraph of a k-mer *composition*, in which a repeated k-mer is a repeated edge [1][4].
Read data cannot distinguish a genomic repeat from coverage, so the assembler uses the set
of **distinct** k-mers: "the fundamental data structure in the de Bruijn graph is based on
k-mers, not reads, thus high redundancy is naturally handled by the graph without affecting
the number of nodes" (Velvet [5]); unitigs are defined over the k-mer set (BCALM 2 /
Chikhi et al. 2016 [6]).

**Strands (default: both).** Each k-mer is entered with its reverse complement ("each k-mer is
recorded simultaneously to its reverse complement ... this ensures that overlaps between
reads from opposite strands are taken into account" [5]); the resulting graph is
reverse-complement symmetric, so each unitig's reverse complement is also a unitig and each
such pair is reported once, as the ordinally smaller of the two strings. Velvet always builds this
double-strand graph, so `AssembleDeBruijn(reads, parameters)` does too; `includeReverseComplement: false`
selects the single-strand textbook model (Rosalind BA3K/BA3M), which the oracle values of the BA3M tests use.

**Non-ACGT symbols (Velvet read rule).** Velvet's read loader `velvetifySequence` (`src/readSet.c`) keeps
A/C/G/T (either case) and turns every other symbol into `N`; `writeNucleotide` (`src/tightString.c`) stores `N`
as Adenine. `AssembleDeBruijn` therefore upper-cases each read and replaces every symbol outside A/C/G/T —
`N`, IUPAC codes, `U`, `-`, any non-ASCII character — by `A` before the k-mers are taken, so a k-mer that
contains such a symbol is the k-mer with an A in that position, the contigs are over {A, C, G, T}, and
`AssembledReads` is counted on the folded reads. The textbook primitives `BuildDeBruijnGraph` /
`FindMaximalNonBranchingPaths` take arbitrary symbols verbatim (Langmead / Rosalind text examples).

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every edge runs from the (k-1)-prefix to the (k-1)-suffix of some input k-mer | construction rule [1] |
| INV-02 | `BuildDeBruijnGraph`: total #edges = total #k-mers chopped from all reads (multigraph) | one edge per k-mer occurrence [1] |
| INV-03 | A read of length < k contributes zero edges | the chop bound `i ∈ [0, |r|−k]` is empty [1] |
| INV-04 | A sequence with no repeated (k-1)-mer is a single simple path ⇒ one contig equal to the sequence (for any read coverage of it) | maximal non-branching path [4] + distinct k-mers [5] |
| INV-05 | Every distinct input k-mer lies in exactly one contig and no contig contains a k-mer absent from the input (unitigs partition the k-mer set) | every edge lies on exactly one maximal non-branching path [4][6] |
| INV-06 | `TotalLength` = Σ contig lengths and `LongestContig` = max contig length | statistics definition |
| INV-07 | Contigs do not depend on read order or on how many times a k-mer is covered | distinct k-mer set, ordinal ordering |

### 2.5 Comparison with Related Methods

| Aspect | De Bruijn (unitigs) | Overlap-Layout-Consensus (Hamiltonian) |
|--------|---------------------|-----------------------------------------|
| Graph node | (k-1)-mer | read |
| Graph edge | k-mer | pairwise suffix-prefix overlap |
| Contig definition | maximal non-branching path — linear time in \|E\| [4] | greedy layout path (Hamiltonian path NP-complete) [3] |
| Scales with | k-mer diversity | number of reads (all-pairs overlap) |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `reads` | `IReadOnlyList<string>` | required | input reads | null/empty → empty result; null reads and reads of length < k skipped |
| `parameters` | `AssemblyParameters?` | `DefaultParameters` (all members null) | null / null member → k = 31 (Seqeron convenience: `velveth` has no default) and MinContigLength 2k − 1 (Velvet) | `AssemblyParameters` members are nullable since R4-WP2: `new AssemblyParameters()` is the all-default value; each assembler resolves its own default (`ResolveDeBruijn()`) |
| `parameters.KmerSize` (k) | `int` | 31 | k-mer length | ≥ 2, else `ArgumentOutOfRangeException` (checked before the reads) |
| `parameters.MinContigLength` | `int?` | null = 2k − 1 | minimum emitted contig length: Velvet `velvetg -min_contig_lgth` default (`run2.c:580-583`: nodes of at least k k-mers = 2k − 1 bases; help text says 2k; `graphStats.c:983`). The former 100 stays available explicitly | contigs shorter than this are discarded |
| `includeReverseComplement` | `bool` | **true** (both overloads of the 2-argument form; MCP default true) | add the reverse complement of every k-mer (Velvet); false = forward strand only (BA3M) | odd k recommended (no k-mer is its own reverse complement) |
| `clipTips` | `bool` | **true** | Velvet tip clipping (`clipTips_pg` + `clipTipsHard`, `run2.c` runs it unless `-conserve_long`); false = unclipped textbook unitigs | `false` is the BA3K/BA3M opt-out |
| `arcsFromReadAdjacencyOnly` | `bool` | **true** (R3-WP2, A20-1; MCP default true) | Velvet read-consecutive arcs (`connectPreNodes`: arcs only between consecutive k-mers of one read); false = every (k-1)-overlap of the k-mer set (textbook k-mer-composition graph, Rosalind BA3K/BA3M; also `AssembleDeBruijnFromKmerComposition`) | reads of exactly k bases have no arcs by default |
| `minTipLength` | `int` | 0 (= 2k) | tip cut-off in k-mers (Velvet `2 * wordLength`); a chain of exactly this length is not a tip | ≥ 0, else `ArgumentOutOfRangeException` |
| `coverageCutoff` | `double` | 0 (off) | Velvet `-cov_cutoff`: unitigs whose integer quotient `total k-mer coverage / length` is below it are removed | ≥ 0 and not NaN, else `ArgumentOutOfRangeException` |
| `autoCoverageCutoff` | `bool` | false | Velvet `-cov_cutoff auto` = `estimated_cov / 2` (length-weighted median unitig coverage) | used only when `coverageCutoff` is 0 |
| `removeBubbles` | `bool` | **true** | Velvet Tour Bus (`correctedGraph.c correctGraph`; `run2.c` always runs it); false = keep every bubble branch | `false` (with `clipTips: false`) gives the uncleaned textbook unitigs |
| `maxBubbleLength` | `int` | 100 | Velvet `-max_branch_length` (`MAXREADLENGTH`): a branch (sum of the node lengths after the divergence node, join node excluded - `extractSequence` stops before the terminal marker, k-mers = bp) longer than this is not compared; the walk gives up after `2 *` this many nodes (`MAXNODELENGTH`) | ≥ 0, else `ArgumentOutOfRangeException` |
| `maxBubbleDivergence` | `double` | 0.2 | Velvet `-max_divergence` (`MAXDIVERGENCE`): `1 - LCS / longer length` must not exceed it | [0, 1] and not NaN |
| `maxBubbleGaps` | `int` | 3 | Velvet `-max_gap_count` (`MAXGAPS`): LCS must be ≥ longer length - this | ≥ 0 |
| `explicitTourBus` | `bool` | **true** (R4-WP8b, F548; MCP default true) | run the Tour Bus on Velvet's explicit node / arc / passage-marker graph (§4.1 "Explicit node / arc graph"); false = the earlier unitig-graph model | needs twin nodes (`includeReverseComplement: true`); the single-strand model always uses the unitig-graph model |
| `readOrderNodeNumbering` | `bool` | **true** (R7-WP2, F710-F714; MCP default true) | with `explicitTourBus`: run the Tour Bus on Velvet's own graph of the reads (node ids and arc-list order of `preGraphConstruction.c` / `concatenatedPreGraph.c` / `graphReConstruction.c`, §4.1 "Read-order graph"); false = the unitig graph (node pair j = j-th spelling in ordinal order) | needs `arcsFromReadAdjacencyOnly: true`, `includeReverseComplement: true` and odd k; otherwise the unitig graph is used |
| `velvetNodeContigs` | `bool` | false (R8-WP1, F732; MCP default false) | read-order explicit Tour Bus that merged at least one bubble: stay on Velvet's node graph (`concatenateGraph`, `clipTipsHard`, `-cov_cutoff` = `removeLowCoverageNodesAndDenounceDubiousReads`, `clipTipsHard`) and report its nodes (`exportLongNodeSequences`, `expandNode`); false = re-enter through the k-mer set (arcs between nodes with mismatching overlaps are lost) | |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `Contigs` | `IReadOnlyList<string>` | upper-case spelled maximal non-branching paths and isolated cycles, after length filtering |
| `TotalReads` | `int` | number of input reads |
| `AssembledReads` | `int` | reads (folded) with at least one k-mer — on either strand when double-stranded — in a reported contig (Velvet `usedReads`) |
| `N50` / `LongestContig` / `TotalLength` | numeric | `CalculateStats` over the emitted contigs (ASSEMBLY-STATS-001) |

`BuildDeBruijnGraph(reads, k)` returns the out-adjacency multimap
`Dictionary<string, List<string>>` of the k-mer composition (case preserved).
`FindMaximalNonBranchingPaths(graph)` returns the paths (node lists) of any out-adjacency
(multi)graph, e.g. Rosalind BA3M/BA3K.

### 3.3 Preconditions and Validation

Null or empty `reads` returns an empty `AssemblyResult`. k < 2 throws
`ArgumentOutOfRangeException` in both `AssembleDeBruijn` and `BuildDeBruijnGraph`.
`AssembleDeBruijn` folds each read (upper-case, non-ACGT -> A, Velvet) and counts k-mers through the canonical
`SequenceExtensions.CountKmersSpan` (upper-case keys); `BuildDeBruijnGraph` takes k-mers
verbatim (any alphabet). `FindMaximalNonBranchingPaths(null)` throws `ArgumentNullException`.

## 4. Algorithm

### 4.1 High-Level Steps

1. **Distinct k-mers:** fold each read (Velvet: upper-case, non-ACGT -> A); for each read of length ≥ k, collect its
   k-mers (`CountKmersSpan`); by default add each k-mer's reverse complement.
2. **Build graph:** one edge per distinct k-mer from its (k-1)-prefix to its (k-1)-suffix;
   k-mers are inserted in ordinal order.
3. **Unitigs:** `FindMaximalNonBranchingPaths` (BA3M, above), including isolated cycles.
4. **Spell:** first node, then the last character of each subsequent node.
5. **Strand pairs (double-stranded, the default):** skip a path whose first k-mer is already covered by an
   emitted path or its reverse complement; emit the ordinally smaller of the spelled path and
   its reverse complement.
6. **Filter:** keep contigs of length ≥ `MinContigLength`; compute statistics.

Between steps 1 and 2 the Velvet graph cleaning of `SequenceAssembler.DeBruijnCleaning.cs` runs on the
unitig graph (nodes = unitigs, length = k-mers, arcs = (k-1)-overlaps, arc multiplicity = (k+1)-mer
occurrences, node coverage = k-mer occurrences, a node takes its reverse-complement twin with it), in the
`run2.c` order: (a) `clipTips_pg` (`concatenatedPreGraph.c isEligibleTip`): a dead-end chain shorter than 2k
k-mers goes when it is isolated, or its arc at the junction has multiplicity 1 or is a strict minority;
(b) bubble removal, the Tour Bus of `correctedGraph.c correctGraph` (below);
(c) `clipTipsHard` (`correctedGraph.c`, the last step of `correctGraph`): every dead-end chain shorter than
2k goes whatever its multiplicity (this also deletes isolated unitigs shorter than 2k); the tip stages iterate
to a fixed point and the graph is re-concatenated between the stages; (d) optional coverage cut-off, applied in two passes with a re-concatenation in
between (`graphStats.c removeLowCoverageNodesAndDenounceDubiousReads`), then `clipTipsHard` again.
The cleaned k-mer set is re-spelled into maximal non-branching paths (steps 2-6). A unitig that is its own
reverse complement is two twin nodes joined by a hairpin arc (Velvet never concatenates across one).

**Tour Bus** (`tourBus`, `tourBusNode`, `tourBusArc`, `comparePaths`, `cleanUpRedundancy`; Zerbino & Birney 2008
"Error removal"): starting points are the oriented nodes in decreasing order of their heaviest outgoing arc; from
each unvisited one a Dijkstra-like walk runs, the time of an arc being `length(origin) / multiplicity(arc)`, so
the path with the higher multiplicity is reached first ("fast"). When a node is reached a second time the two
paths back to their meeting node are extracted (the sequences of the nodes after the meeting node, each node
contributing its first `length` bases; longer than `maxBubbleLength` fails) and compared by `compareSequences`:
score = longest common subsequence (match 1, mismatch and gap 0); the paths are merged when
`LCS >= longer - maxBubbleGaps` and `1 - LCS / longer <= maxBubbleDivergence`. Merging keeps the fast path
(`cleanUpRedundancy`, R4-WP8 A21-29): the loop walks the two marker lists (node, start, finish in path coordinates). Coinciding nodes stay;
a slow node of the same aligned length is remapped onto its fast counterpart (`remapNodeOntoNeighbour`: virtual coverage and the multiplicity of
the path arcs added, the node disappears, times / predecessors / heap entry carried over); when the aligned lengths differ
`remapBackOfNodeOntoNeighbour` splits the longer node at the halfway point `halfway = (targetToSource[targetFinish - 1] - sourceStart + 1) * realLength / alignedLength`
(C integer division), the front becomes a marker on the shorter node, the virtual coverage is shared as `coverage * halfway / alignedLength`
(`splitNodeDescriptor`: the source keeps the back, a slow target takes the front of the fast sequence) and the loop continues with the remainder;
a slow node that is the twin of a fast node is folded (`foldSymmetricalNode`); the fast sequence always survives. The order of every
tie is Velvet's: the Tour Bus queue and the starting-point queue are ports of the Fibonacci heaps `dfib.c` / `fib.c`
(`VelvetFibHeap`: `dfh_consolidate`, `dfh_cut`, `dfh_cascading_cut`; `dfh_delete` = key INT_MIN + extract; `dfh_insertel` replaces the minimum only on a strictly smaller key),
the starting points are inserted as +1, -1, +2, -2, ... with key -(highest outgoing arc multiplicity), the tickets of a node are sorted by the **signed** id of the
destination. Example: a 60-nt genome at 3x with one SNP copy at 1x, k = 7 (the two branches are 7 descriptor characters each, LCS 6, divergence 1/7 = 0.143;
`extractSequence` stops before the terminal marker, so the join node is **not** compared): the SNP branch (multiplicity 3 against 9) is removed and the genome is one contig;
`maxBubbleDivergence` 0.14 keeps the bubble.

**Read-order graph (R7-WP2, F710-F714; default `readOrderNodeNumbering: true`).** Velvet numbers the nodes in the order in which `velveth`/`velvetg` create them, and that
numbering decides the Tour Bus: `determineEligibleStartingPoints` inserts +n then -n into the heap with the key -(highest outgoing multiplicity), an arc and its twin arc have equal
multiplicity, so the heap order of equal keys (the ids) picks the starting strand. The port builds the graph the way Velvet does: (1) `splayTable.c printAnnotations` - canonical
k-mer table of (sequence, novel coordinate), every read yields annotations (runs of already seen k-mers; negative sequence ids for the opposite strand); (2) `preGraphConstruction.c` - insertion
markers (start and finish of every annotation in the referenced read), pre-nodes created per read in read order between annotations and markers (a stretch of novel k-mers after the last
annotation / marker of its read gets no pre-node, so k-mers seen once at a read end are not in Velvet's graph), marker conversion to node ids, arcs created by walking every read through
its pre-nodes and annotations (`createPreArc_pg` inserts at the head of the arc list, a hairpin arc counts twice); (3) `concatenatePreGraph_pg` (the loop stops before the last pre-node; the lowest id
of a chain survives, with the orientation of that id) and `clipTips_pg` (`isEligibleTip`, cut-off 2k, loop until stable, concatenation), `renumberPreNodes_pg` after each concatenation;
(4) `readPreGraphFile` + `threadSequenceThroughGraph` - descriptor = last nucleotide of every k-mer, one virtual-coverage count per read k-mer, `createArc` for every node change in read order, a read stops at its first k-mer that is
not in the graph once it has met a node. The Tour Bus, `concatenateGraph` and `clipTipsHard` then run unchanged on this graph and the surviving k-mers continue through the pipeline;
k-mers that Velvet's graph does not hold (the read-end stretches above) are kept as they are, so a lone read still assembles to itself.
Row 13 is explained by it: with the unitig numbering 123 of 240 planted bubbles were recovered, with the read-order numbering 240 of 240 (fuzz `PlantedBubbles_RemovalRecoversTheErrorFreeGenome`); the Tour Bus order now depends on the read order, as in Velvet.

**Read starts and node contigs (R8-WP1, F730-F732).** `VelvetGraph` carries Velvet's read-start arrays (`graph.c` `ShortReadMarker`: read id, coordinate of the read's first k-mer on the node, index of that k-mer in the read; `-1` = blurred when the read meets the node twice): `ActivateReadStarts`, `AddReadStart`, `BlurLastShortReadMarker`, `OrderNodeReadStartArrays`, and the moves the Tour Bus makes on them - `remapNodeMarkersOntoNeighbour` (coordinates through the slow-to-fast alignment, arrays merged by `injectShortReads`), `remapBackOfNodeMarkersOntoNeighbour` (`extractBackOfNodeReads` / `extractFrontOfNodeReads`, saddle reads, coordinate mapping only for slow-to-fast), `foldSymmetricalNodeReads`, `commonNodeReads` + `spreadReadIDs` for an empty path, `concatenateReadStarts` for every concatenation; `destroyNode` frees both arrays. The builder fills them in the read-tracking branch of `threadSequenceThroughGraph` (`BuildVelvetReadGraph(..., readTracking: true)`); the pipeline does not read them yet (Pebble re-derives its markers, see the Pebble document). With `velvetNodeContigs: true` the assembly stays on the node graph after the Tour Bus, so arcs between nodes whose overlaps differ (arcs the Tour Bus re-pointed, which no (k+1)-mer of a read supports) are kept instead of being dropped at the k-mer re-entry; the contigs are `expandNode` of the nodes (first k characters from the twin descriptor, the rest from the descriptor). Default false because the k-mer route keeps the stretches of k-mers seen once at a read end for which Velvet makes no node (F711).

**Explicit node / arc graph (R4-WP8b, F545-F549; default `explicitTourBus: true`, double-stranded model).** The Tour Bus runs on `VelvetGraph` (`graph.c` nodes with a twin, a descriptor
per strand, a virtual coverage and doubly linked arc lists whose twin arc lives at the twin of the destination; a hairpin arc is its own twin; `passageMarker.c` two-orientation markers
whose node lists are mirrored on the twin) through `VelvetCorrectedGraph` (`correctedGraph.c` function by function): `remapBackOfNodeOntoNeighbour` (marker split with the halfway point,
`splitNodeDescriptor`, `remapBackOfNodeTimesOntoNeighbour` = the Dijkstra identity swap `previous[source] = target`, `remapBackOfNodeArcsOntoNeighbour`: the twin's arcs move onto the target's twin
and an arc target -> source of the summed outgoing multiplicity is created, heap references of the twins, starting node), `remapNodeOntoNeighbour` + `remapNodeArcsOntoTarget`
(`createAnalogousArc` merges multiplicities, hairpin arcs halve / double), `remapEmptyPathOntoMiddlePath` (simple: the arc start -> finish is replaced by the path through the other branch;
devious: the markers only), `concatenateTodoLists` (the sorted ticket lists of two nodes merged, with the progress status of the active node), `foldSymmetricalNode` (markers halved and re-inserted,
Dijkstra state, the twin's arcs re-pointed onto the node and a hairpin arc twin -> node of the summed multiplicity), `transferNodeData` + `concatenateNodesAndVaccinate` (`simplifyNode` after every merge,
which changes the node a later ticket refers to), `concatenateGraph`, `clipTipsHard`. The node graph is built from the unitig graph (pair j = ordinal rank of the smaller spelling; descriptor = last
nucleotide of every k-mer; coverage; arcs with their (k+1)-mer multiplicity), the surviving nodes are spelled back into a strand-closed k-mer set (a node shorter than k - 1 takes the missing
middle from its first predecessor; only k-mers that existed before the Tour Bus are kept, a merge never creates one) that continues through the rest of the cleaning pipeline. `explicitTourBus: false` keeps the earlier unitig-graph model; `includeReverseComplement: false`
(no twins) always uses it. Not modelled: read markers / read starts / reference sequences (velveth without read tracking has none), arcs that the k-mer set cannot represent are
lost when the pipeline continues from the k-mer set (an arc re-pointed onto a node whose last k - 1 characters differ from the next node's first k - 1).

**Local correction (`correctGraphLocally`, R4-WP8b, F549).** `VelvetLocalCorrection` is `locallyCorrectedGraph.c`, the local Tour Bus that Velvet's Pebble stage (`shortReadPairs.c`
`expandLongNode`) runs inside the node area it has marked (status 1): `clipTipsVeryHardLocally` handicaps (status 10 / -10) the marked nodes that are dead ends of the area on either
strand (unique nodes excepted), the local Tour Bus walks the arcs directly (no tickets, destinations of another status skipped), compares the two branches with the same LCS rule
(without the `WORDLENGTH - length` test) and handicaps the slow branch instead of merging it; the graph is never changed. Internal (`SequenceAssembler.VelvetLocalCorrection`), tested
against the oracle `tourbus_explicit_oracle.py local` (160 runs); the Pebble port calls it (R4-WP13, F642, §5.3.2) on an explicit snapshot of its working nodes before every Pebble step.

**Node / twin model (R4-WP8, deviation 12).** Velvet has no single-strand mode; its graph is always bidirected (`graph.c`: node n and `getTwinNode(n)` = id -n carry
reverse-complement descriptors, an arc a -> b implies b' -> a'). Here a unitig is a Velvet node, the unitig of the reverse-complement spelling is its twin (a
self-complementary unitig is two twins joined by a hairpin arc), a node pair is numbered once (pair j = the j-th pair in the ordinal order of the spelled
unitigs, +j = the smaller spelling) and every Velvet routine that tries +n then -n (`determineEligibleStartingPoints`, `initializeTodoLists`, `remapNodeOntoNeighbour`, `remapNodeTimesOntoNeighbour`)
does so on these ids. `includeReverseComplement: false` is the same machinery without twins (ids 1..n, no -n, no fold).
### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

Start nodes are visited in ordinal order and their out-edges in stored (ordinal) order; an
isolated cycle starts and ends at its ordinally smallest node. A 1-in-1-out node has a single
out-edge, so "visited" is tracked per 1-in-1-out node. Output order is therefore
deterministic and independent of read order.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| k-mer collection | O(N·k) | O(D·k) | N = total read length, D = distinct k-mers |
| graph build | O(D log D · k) | O(D·k) | ordinal sort for determinism |
| `FindMaximalNonBranchingPaths` | O(\|V\| log \|V\| + \|E\|) | O(\|V\| + \|E\|) | sorted node set |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [SequenceAssembler.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs); graph cleaning in [SequenceAssembler.DeBruijnCleaning.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.DeBruijnCleaning.cs), Tour Bus in [SequenceAssembler.DeBruijnBubbles.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.DeBruijnBubbles.cs)

- `SequenceAssembler.AssembleDeBruijn(reads, parameters)` and
  `AssembleDeBruijn(reads, parameters, includeReverseComplement, clipTips, minTipLength, coverageCutoff, autoCoverageCutoff, removeBubbles, maxBubbleLength, maxBubbleDivergence, maxBubbleGaps)`.
- `SequenceAssembler.BuildDeBruijnGraph(reads, k)`: k-mer-composition multigraph.
- `SequenceAssembler.FindMaximalNonBranchingPaths(graph)`: BA3M.
- Canonical helpers used: `SequenceExtensions.CountKmersSpan` (k-mer counting),
  `SequenceExtensions.TryGetReverseComplement` (reverse complement).
- MCP: `assemble_de_bruijn` (Alignment server) delegates to the overload above.

### 5.2 Current Behavior

Not a substring-search unit, so the repository suffix tree is not applicable. A repeat
longer than k-2 creates branch nodes, so repeated regions become separate contigs; a
self-loop (homopolymer / tandem repeat of period 1) makes its node branching.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):** nodes = (k-1)-mers, edges = k-mers
[1]; contigs = maximal non-branching paths incl. isolated cycles [4]; distinct k-mers, reverse-complement k-mers (default) and the non-ACGT -> A read rule as in Velvet [5][7].

Tip clipping (default, `clipTips`) and the coverage cut-off (`coverageCutoff`,
`autoCoverageCutoff`) follow Velvet 1.2.10 `clipTips_pg`, `clipTipsHard`,
`removeLowCoverageNodesAndDenounceDubiousReads` and `estimated_cov` (R1-WP5, A2-1/A2-2; oracle
`tools/review/oracles/B10/wp5_oracle.py`). Bubble removal (`removeBubbles`, default true) is Velvet's Tour Bus
(`correctGraph`, `compareSequences`, `cleanUpRedundancy`; R1-WP14, A2-3; oracle
`tools/review/oracles/B10/wp14_oracle.py`).

**Not implemented inside the assembler:** read error correction (a separate pre-processing step, `ErrorCorrectReads`, ASSEMBLY-CORRECT-001; tip clipping, the coverage cut-off and Tour Bus bubble removal above are implemented),
Velvet's node-splitting remap of unequal-length bubble branches and the fold of palindromic bubbles
(Deviations 9-10), and repeat resolution with
long reads (Velvet Rock Band is the opt-in port `ResolveRepeatsWithLongReads`, §5.3.3, with `-long_cov_cutoff` and the opt-in pre-resolution cleaning (R4-WP7c); paired-end repeat resolution is the opt-in Pebble port
`ResolveRepeatsWithReadPairs`, §5.3.2; the paired-end information is also used
for scaffolding, `BuildScaffoldLinksFromPairs`, Scaffolding.md §5.7.1); **users should rely on:** production assemblers (SPAdes, Velvet)
for real sequencing data. Iterating over several k is implemented as `AssembleDeBruijnMultiK` (§5.3.1, IDBA-UD) and `AssembleDeBruijnSpades` (§5.3.4, SPAdes; k-mer coverage model, parallel bulge remover, self-conjugate disruptor).

### 5.3.1 Iterative multi-k assembly (R1-WP27b, A2-6b)

`AssembleDeBruijnMultiK(reads, kSizes, minContigLength = 200, minSupport = 1, includeReverseComplement = true, clipTips, removeBubbles, coverageCutoff, readAdjacencyEdges = true, correctReads = true, correctionOptions = null, firstIterationHashGraph = false, minCount = 2)`
follows IDBA-UD (Peng, Leung, Yiu & Chin 2012, Bioinformatics 28:1420; loneknightpy/idba `idba_ud.cpp` main loop, `assembly_utility.cpp`
`IterateHashGraph` / `InsertIterativeKmers` / `InsertExistKmers` / `AlignReads` / `CorrectReads`, `graph/hash_graph.cpp`, `misc/hash_aligner.cpp`, read as text). The first size is `AssembleDeBruijn` (its cleaning options apply to this iteration
only) or, with `firstIterationHashGraph`, `BuildHashGraph` (R4-WP9a, F580): k-mers with >= `minCount` occurrences, `RefreshEdges`, `InsertInternalKmers` (the low-count k-mers of a read between two present k-mers that
have no real edge across the gap, and past a dead-end first/last present k-mer, are inserted; single thread = read order), `RestoreAndMergeEdges`, unitigs.
**Read correction (F581):** after every iteration but the last `CorrectReadsIdba` aligns the reads (`HashAligner`: seed k-mers `--seed_kmer 30` of the contigs of at least `--min_contig` bases at every second forward position, all read k-mers looked up on both strands,
one placement fully inside a contig with `(int)(|read| * --similar 0.95)` matches, a second accepted placement discards the read) and corrects: a contig position is confirmed when the top read vote is more than four times the second and >= 4 and a read covers it at least `floor(median read length / 3)` bases
from both its ends; the contig base becomes the winner; a read whose bases are all confirmed and which differs from the corrected contig in at most `--max_mismatch 3` bases is replaced by the contig segment. For every further size k (previous k', d = k - k') the k-mer set is: (1) the k'-mers of the first and last `min(k, |c|)` bases
of every (re-assembled: `InsertUncountKmers` + `AddAllEdges` + `Assemble`) previous contig c ("end k'-mers"); (2) read k-mers all of whose d + 1 contained k'-mers are end k'-mers, counted per occurrence
and kept when the count is >= `minSupport` (`RefreshVertices(min_support)`); (3) every k-mer of every previous contig, uncounted
(`InsertUncountKmers`). **Edges (F580):** IDBA's hash graph stores in/out edge bits per k-mer set by `InsertExistKmers` / `InsertIterativeKmers` / `InsertUncountKmers` from the base before and after each occurrence in a read or contig and removes edges to missing k-mers (`RefreshEdges`);
an edge is therefore a (k+1)-mer of a read or of a previous contig whose two k-mers are vertices (the Velvet read-arc model), not every (k-1)-overlap (`readAdjacencyEdges: false` = the earlier implicit model). The contigs of the iteration are the unitigs (`GetNextVertexAdaptor`: out-degree 1, next in-degree 1; palindromic k-mers are never chained); the contigs of the last size are
returned (filtered by `minContigLength`). Oracles: `tools/review/oracles/B10/multik_oracle.py` (implicit-edge model, `readAdjacencyEdges: false, correctReads: false`; 60/60 random cases identical, 59 differ from the first-k assembly) and `idba_oracle.py` (R4-WP9a, independent transcription of the C++ vertex table with 4+4-bit
edge masks, strand adaptors, `InsertInternalKmers` and the seed-index `HashAligner`; 150 simulated genomes with a repeat, errors on both strands and uneven coverage, 113 with correction, 51 with the hash-graph first iteration: C# identical in 150/150).
**Defaults:** `readAdjacencyEdges` and `correctReads` follow idba_ud (the oracle shows the earlier defaults give different contigs); both need the double-stranded model, with `includeReverseComplement: false` the single-strand k-mer-set rule is used. `firstIterationHashGraph` stays off by default (it is the unitig graph without the contig-graph cleaning; the opt-in `contigGraph` pipeline adds the cleaning).
**IDBA-UD contig graph and local assembler (opt-in `contigGraph: IdbaContigGraphOptions`, R4-WP9b, F584-F589).** With the option the loop of `idba_ud.cpp` runs including the `ContigGraph`: the first iteration is `BuildHashGraph` with its k-mer counts, then for every k the hash-graph unitigs (`ContigInfo`: per-k-mer counts, edge masks) become a `ContigGraph` (vertices = unitigs overlapping by k - 1) that is cleaned exactly as `Assemble(HashGraph&)`: `RemoveDeadEnd(min_contig)` (`Trim` at 2, 4, ... min_contig), `RemoveBubble` (branch groups of <= 4 paths of length <= k + 2 re-converging on one vertex; the path with the largest k-mer count is kept) + `MergeSimilarPath` (sibling contigs with the same edges and ends and edit similarity > 0.98), `RemoveLocalLowCoverage(min_cover, min_contig, 0.1)` (a short tip/isolated contig is removed when its coverage is below min(min_cover, 0.1 x the local mean coverage of the <= 32 contigs within 1000 k-mers), `min_cover = max(1, k == mink ? min_count : min_support)`), `SortVertices` (= `graph-k.fa`), then `IterateLocalCoverage(min_contig, max(0.5 or 0.2 at the last k, 2 / mean vertex count), min_cover, 1e100, 1.1)` + `MergeSimilarPath` + `SortVertices` (= `contig-k.fa`). Between the iterations the reads are aligned once; the insert size is estimated (`EstimateIdbaInsertDistance`), the reads/contigs corrected, and, when the estimate is valid, the `LocalAssembler` assembles for every contig end (>= min_contig) the mates (read id xor 1 of consecutive mates) of reads aligned within `min(2 x mean, mean + 3 sd)` of that end (more than `(int)(mean / read length)` of them, at most three per `(distance to end, mismatches)` key) together with the contig's end region by `IterativeAssemble` (inner k = inner_mink, + inner_step, up to the next k: hash graph, `RemoveDeadEnd(2k)`, `RemoveBubble`, `IterateCoverage(2k, 1, percentile)`). The next iteration's old contigs are the corrected contigs, the local contigs and the graph-k contigs. `std::sort` ties follow libstdc++ (ported introsort, verified against g++ on 48 inputs); hash-table order is replaced by sorted order. Oracles: `idba_contig_graph_oracle.py` ops 80/80 and pipeline 80/80 identical (see Evidence R4-WP9b). **Not modelled:** the `ContigGraph` methods idba_ud never calls (`Prune`, `RemoveStandAlone`, `Trim(min_length, min_cover)`, `RemoveDeadEnd(min_length, min_cover)`, `IterateComponentCoverage`, `RemoveComponentLowCoverage`, `SplitBranches`, `Decomposite`, `GetComponents`, `GetConsensus`, `FindPath`; R6-WP2 checked by search that `idba_ud.cpp`, `local_assembler.cpp` and `scaffold_graph.cpp` call only methods already ported; `LocalAssemblerWithReference` and the reference contig graph are behind the commented-out `--reference` option). Even k: a palindromic k-mer forms its own contig as in IDBA, an isolated cycle is spelled from its smallest k-mer (the reference's rotation is implementation-defined). SPAdes' iteration (previous-k edges fed as coverage-free trusted contigs) is a different
rule, implemented separately as `AssembleDeBruijnSpades` (§5.3.4).

**IDBA-UD `--pre_correction`, scaffolding, long reads (opt-in, R6-WP2, F690-F695).** `IdbaContigGraphOptions.PreCorrection` (idba_ud `--pre_correction`) runs `BuildHashGraph(k)` + `Assemble` at `k = (mink + maxk) / 2` (the stage's `min_cover` uses `min_count` only when that k equals mink), aligns the reads to the resulting contigs (`HashAligner`, `min_contig`) and runs `CorrectReads` before the main loop; the corrected reads feed all iterations (no effect with `--no_correct`: `CorrectReads` returns at once). `AssembleIdbaUd` is the whole program: the contig-graph assembly followed by `Scaffold` (`ScaffoldIdba`): per library (level 0 = the original reads of `--read`, then `--read_level_2..5`) the reads are aligned to the contigs of the last k (all lengths, `contig-maxk.fa`; unique placements), the insert size is estimated (`EstimateDistance`, rejected when `median < 0 || sd > 2 median`), and every pair of reads on two different contigs longer than `min_contig` with `ref_from1 > len1 - median - 3 sd` and `ref_to2' < median + 3 sd` becomes a pair with distance `d = (int)(median - (len1 - ref_from1) - ref_to2')` between the strand-vertices `2 id + is_reverse`. Per level `BuildEdges` maps the pairs to the scaffold vertices of the previous level (positions inside the scaffold paths correct the distance), `FilterEdges(min_pairs, (int)(4 sd))` drops edges with fewer pairs or shorter end vertices, `ParseEdges` takes the median distance and drops an edge with fewer pairs than 0.3 x `ExpectedEdges` (the sum over start positions of the normal-CDF probability that a pair spans the gap, with the Monte-Carlo CDF table of `basic/math.cpp` transcribed digit for digit, times coverage / 2) or distance above 0.75 median or below `-2 sd - maxk`, `RemoveTransitiveConnections` removes an edge when its end is reachable otherwise (breadth-first search limited to 499 expansions), and `Assemble` extends a vertex while it has exactly one edge and the next vertex exactly one back edge; positive distances become runs of `N`, non-positive ones overlap (`ContigBuilder::Append`). The paths of a level are the vertices of the next level. `--long_read` and the extra read levels are also assembly input: their k-mers enter every hash graph (`InsertKmersWithPrefix`, `InsertInternalKmers`, `InsertIterativeKmers`, `InsertExistKmers` loop over `long_reads`) but they are never aligned, corrected or given to the local assembler. Oracles `idba_scaffold_oracle.py`: 150 scaffolding cases (125 merge contigs; 254 levels, 311 live edges, 64 rejected libraries) and 140 whole-program cases (116 with pre-correction, 109 with scaffolding, 47 with long reads, 45 with an extra level) identical. **Deviations (reference undefined/unreproducible):** a trailing odd read of a library is ignored (the reference pairs it with the previous pair's records), a normal-CDF argument of NaN/infinity (sd = 0, `table[INT_MIN]` in the reference) evaluates to its limit, trailing non-ACGT bases of library reads are trimmed (`ReadLibrary` -> `TrimN`) and inner ones read as A, `ParseEdges(is_uneven = true)` and `AssembleMulti` (never called by idba_ud) are not ported, single thread.

### 5.3.2 Read-pair repeat resolution - Velvet Pebble (R1-WP31, A2-6c; R4-WP7b/c/d, F560-F562)

`ResolveRepeatsWithReadPairs(reads, pairs, k, insertLength, insertStdDev, expectedCoverage, minPairCount = 5, pairedExpFraction = 0.1, minContigLength = 0, singleReadConnections = true, scaffolding = true, cleanGraph = false, coverageCutoff = 0, localCorrection = true)`
and `ResolveRepeatsWithLibraries(reads, libraries, k, expectedCoverage, ...)` (`expectedCoverage` is `double?`: `null` = `-exp_cov auto`; `PebbleLibrary.InsertLength` / `InsertStdDev` are `double?`: `null` = estimated / insert/10) (up to two `PebbleLibrary` records = Velvet categories, `CATEGORIES` = 2) are opt-in (`AssembleDeBruijn` is unchanged). Sources read as text (Velvet 1.2.10, `dzerbino/velvet`): `run2.c` (pipeline: `readCoherentGraph` -> `exploitShortReadPairs`, `pebbleRounds = 1 + pairedCategories`, `-scaffolding` = `force_jumps`, `-shortMatePaired[N]` = `shadows`),
`readCoherentGraph.c` (`isUniqueSolexa`: length > 50, `LN2/2 + L/(2E)(E^2 - d^2/2) > 5`, `LN2 = 0.693147`), `scaffold.c` (`projectFromReadPair`, `projectFromSingleRead`, `projectFromShortRead`, `projectFromNode`, `computeNodeToNodeMappings`, `createConnection`,
`readjustConnection`, `expectedNumberOfConnections`, `testConnection`, `removeUnreliableConnections`, `setAllConnectionsClean`), `shortReadPairs.c` (`markInterestingNodes`,
`integrateDerivativeDistances`, `pathIsClear`, `pushNeighbours`, `findOppositeNode`, `expandLongNode(s)`, `exploitShortReadPairs`), `graph.c` (`appendGap`, `appendNodeGaps`), `graphStats.c` (`exportLongNodeSequence`: `N` for gap positions), `readSet.c` (`pairedCategories`) and the Velvet manual (3.2.3, 4.1.2, 4.2.1). Nodes are the unitigs of the double-stranded
k-mer graph (twin = reverse complement, length = k-mer count); every read is placed on the nodes it lies on; connections between unique nodes and the
nodes carrying their mates get distance `insert + position terms` and a variance-weighted merge (single-precision storage as in Velvet), unreliable ones are
dropped; from each unique node and its twin the nodes within insert distance are marked, the closest marked unique node is the opposite node, the priority path of
marked nodes (repeat nodes are copied, `maxRepeat` loop detection, mis-assembly test `extension_distance > distance`) is absorbed, and the final unique node is merged;
iterated to convergence, then 1-1 chains are concatenated.

- **Single-read connections** (R4-WP7b, F560): `projectFromSingleRead` runs for every marker of a unique node whose read lies on more than one node; the read's other occurrences give
  `createConnection(node, -occurrence node, direct = 1, ...)` with distance / variance from the marker positions and offsets and the six ordering branches of the source (internal `ProjectSingleRead`, oracle-checked on 160 random argument sets that reach every branch). `testConnection` counts `paired + direct >= -min_pair_count`, so a connection from reads alone survives only
  where the paired expectation is 0 (no library or a short expectation). ~~Port convention: a read marker that merely enters a node is the blurred marker~~ replaced by the sourced annotation below (R4-WP13, F640).
- **`-scaffolding` jumps** (R4-WP7d, F561): when `pathIsClear` finds no path and the opposite node has a smaller |id|, the node is joined to it through `max(distance - L/2 - L'/2, 10)` N (`appendGap` + `absorbExtension`; `pushNeighbours` returns false after a jump, as in the source; gaps shorter than 10 are written as 10 N, manual 4.2.1). The opposite node's first k-1 bases are not repeated (descriptor concatenation).
- **Libraries** (R4-WP7d, F562): `PebbleLibrary(pairs, insertLength, insertStdDev, matePair, orientation)`; the expected paired count of `testConnection` is summed over the libraries; mate-pair (shadow) libraries are projected in a separate pass per library (`doMatePairs`) and skipped where a `clean` connection of the opposite orientation with `paired + direct >= -min_pair_count` exists (`setAllConnectionsClean`); they join the rounds from their own round on (`PEBBLE_ROUND_NUM`; `testConnection` sees the round already incremented). Rounds = 1 + number of paired libraries. Orientation (manual 4.1.2): paired-end reads face each other (FR); circularised mate-pair reads come from the same strand and the first read of each pair is replaced by its reverse complement (`ReadPairOrientation.SameStrand`). The source has no further orientation handling (reverse-forward "outie" input is not a Velvet category).
- **Cleaning** (R4-WP7c, F563): `cleanGraph` / `coverageCutoff` run the unit's Velvet cleaning (tip clipping, Tour Bus = `correctGraph`, `clipTipsHard`, `-cov_cutoff`) before Pebble (`run2.c` order); the default is the raw unitig graph.

- **Read-start annotation** (R4-WP13, F640): `graphReConstruction.c` `fillUpGraph` / `graph.c` `addReadStart`, `blurLastShortReadMarker`: a node holds one `ShortReadMarker` per read that touches it, `position` = node coordinate of the read's FIRST k-mer on the node and `offset` = index of that k-mer in the read; a read that starts on the node is (p, 0), a read that ENTERS the node is (0, j) - it is not blurred (the earlier port treated it as blurred -1/-1, which was not from the source) - and only a read that meets the node in two separate runs keeps one marker with position -1 and the first run's offset. Offsets of short reads are never negative, so the `length^2/16` variance term of `projectFromSingleRead` never applies to them. Oracle: a read-by-read k-mer walk on the unitig graph (`pebble_ext_oracle.py annot`, 140 genomes, both strands, errors) equals the C# markers on 140/140; the older corpora changed in 19 of 396 rows.
- **`estimateLibraryInsertLength` / `-ins_length` unset** (R4-WP13, F641): a library with `InsertLength = null` is measured at the start of every Pebble round on the current graph (`estimateMissingInsertLengths`, `scaffold.c`) and forgotten at its end (`cleanScaffoldMemory`): for each pair (the read of the lower index) the first node X where the read lies with position > 0 and the mate on -X with position > 0 contributes `nodeLength + k - 1 - (pos - off) - (pos' - off')`; median of the sorted observations = insert length, deviation = `(long) sqrt` of the mean squared distance to the median over the observations in (0, 5 * median) (all observations when none), 1 for zero variance, integer arithmetic (`setInsertLengths` stores the deviation as a `Coordinate`). A library without any such pair keeps -1 (Velvet continues with the sentinel values; the port too). A given insert length without deviation gets `insert / 10` (`run2.c`).
- **`-exp_cov auto`** (R4-WP13, F641): `expectedCoverage = null` = `estimated_cov` (`graphStats.c`): nodes sorted by `getTotalCoverage / getNodeLength`, first node whose cumulative length reaches `(sum of lengths) / 2` (integer division) gives the value; a result <= 0 makes Velvet skip the pebble stage (the unitig graph is concatenated). Taken on the graph before `-cov_cutoff`; with `cleanGraph` after the full cleaning (Velvet measures before `clipTipsHard`, which `run2.c` runs after the coverage estimate - small difference). `-cov_cutoff auto` is not exposed.
- **Read starts on `VelvetGraph` (R8-WP1, F730-F731; not yet used by Pebble).** The explicit graph now keeps Velvet's `ShortReadMarker` arrays through the Tour Bus, concatenation and clipping (see "Read starts and node contigs" in §4.1), so the markers of a node after bubble merging are Velvet's own (positions mapped through the slow-to-fast alignment, saddle reads split at the breakpoint), not the re-scan of the final sequences that this Pebble port still uses (`Occurrences`). The two agree on a graph where no bubble was merged (oracle F640 / F643); on merged graphs only the Velvet-graph version is oracle-checked (`velvet_readstarts_oracle.jsonl`). `-exp_cov auto` / `-cov_cutoff auto` (checked against `run2.c` again in R8-WP1): `estimated_cov` is called right after `correctGraph` (whose last step is `clipTipsHard`) and before `removeLowCoverageNodesAndDenounceDubiousReads` and the second `clipTipsHard`, which is what `BuildUnitigNodes(..., cleanGraph, 0)` measures; `-cov_cutoff auto` = that value / 2 and is applied by `AssembleDeBruijn(autoCoverageCutoff)` / `VelvetNodeContigs`; Pebble itself takes only a numeric `coverageCutoff`.
- **`correctGraphLocally`** (R4-WP13, F642): `expandLongNode` runs it before every `findOppositeNode`. The port builds an explicit `VelvetGraph` snapshot of its working nodes (descriptor = sequence after the first k-1 bases, coverage, unique flags, arcs = (k-1)-overlaps in ascending signed order with the (k+1)-mer count of the reads on both strands as multiplicity, at least 1), sets the marked statuses, runs `VelvetLocalCorrection` over the marked list (newest first as Velvet's linked list) and copies the statuses back (nodes handicapped to +-10 are taken last by `pathIsClear`). Option `localCorrection` (default true = Velvet). Oracle: `pebble_ext_oracle.py local` (150 genomes with 0.2-0.6 % errors, the explicit Python `Local` of `tourbus_explicit_oracle.py` on the same snapshot): C# equals the oracle with correction on and with it off in 150/150 rows; the correction changes the contigs in about two thirds of them.

Oracles `tools/review/oracles/B10/pebble_oracle.py` (R1 baseline, pairs only) and `pebble_ext_oracle.py` (independent transcription of all of the above): 6 base genomes, 130 single-read genomes (repeat shorter than the read), 130 coverage-hole genomes (jumps), 130 two-library genomes (insert 200 and 600-700, mate flag, orientation, noise) and 160 `projectFromSingleRead` argument sets, all identical to the C# result. **Not modelled:** dubious-read denouncing (reads on removed nodes simply no longer map), `projectFromLongRead` (long reads in the Pebble scaffold; Rock Band is §5.3.3 and the two are not combined: the long-read passage markers of Rock Band live in its own data model) and the incremental `recenterNode` / `absorbExtensionInScaffold` bookkeeping
(the scaffold is rebuilt from the read mappings after every merge, so reads that start in the first k-1 bases of a node joined through a jump are lost to later rebuilds, and the handicap statuses of `correctGraphLocally` are recomputed at every step instead of persisting through the incremental updates of one `expandLongNode`; the read annotation after a merge is the sequence match of the reads on the merged node, not Velvet's `adjustShortReads`); connection/arc order is ascending signed node id. Velvet 1.2.10 has no `-max_gap` / `MAX_GAP` parameter (`-max_gap_count` belongs to Tour Bus). MCP `resolve_repeats_with_read_pairs`.

### 5.3.3 Long-read repeat resolution - Velvet Rock Band (R4-WP7a, F530)

`ResolveRepeatsWithLongReads(reads, longReads, k, expectedCoverage, longMultCutoff = 2, minContigLength = 0, longCoverageCutoff = -1, coverageCutoff = 0, cleanGraph = false)` is opt-in (`AssembleDeBruijn` is unchanged). Sources read as text (Velvet 1.2.10,
`dzerbino/velvet`): `readCoherentGraph.c` (`readCoherentGraph`, `identifyUniqueNodes`, `isUniqueSolexa`, `trimLongReadTips`, `uniqueNodesConnect`, `goesToNode`, `updateMembers`, `admitGroupies`,
`bypass`, `setMultiplicityCutoff`), `run2.c` (order `removeLowCoverageNodes...` -> `removeLowLongCoverageNodes...` (`-long_cov_cutoff`) -> `clipTipsHard` -> `readCoherentGraph` -> pairing ->
`concatenateGraph`; options `-exp_cov`, `-long_mult_cutoff` default 2), `passageMarker.c` (marker/twin semantics: `disconnectNextPassageMarker`, `concatenatePassageMarkers`,
`destroyPassageMarker`, `getStartOffset`, `getPassageMarkerLength`), `graph.c` (`insertPassageMarker` prepends, `appendSequence`/`appendDescriptors` concatenate k-mer nodes, `importGraph` marker layout:
node, start offset, start, finish, finish offset), `graphStats.c` (`removeLowLongCoverageNodesAndDenounceDubiousReads`, `getLongCoverage`), `correctedGraph.c` (`clipTipsHard`). Velvet 1.2.10 has no `pebble.c`, `roadmap.c` or
`readToNode.c` source file in the repository tree (the raw file requests return no content for them).

Semantics implemented: unitig nodes of the double-stranded k-mer graph of short + long reads (both feed coverage); unique = `isUniqueSolexa`; every long read is a chain of passage markers
(node, first/last k-mer, start/finish offset inside the node) with a reverse-complement twin; `trimLongReadTips` destroys the leading/trailing markers on non-unique nodes of every path;
`uniqueNodesConnect` (markers with finish offset <= 2k lead to the first unique node with start offset <= 2k; multiplicity >= `-long_mult_cutoff`; two such destinations demote the start node; destination
equal to the node or its twin ends the search; reciprocal check from the destination's twin demotes the destination); `bypass` (repeat nodes append the read's own bases, the unique destination its sequence and
coverage, the markers of the bypassed node are merged / advanced (`finishOffset += nextLength`) per `updateMembers`, the destination's markers move to the new node with `startOffset += length(bypass)` as `admitGroupies`
does, the destination is destroyed); passes over all nodes until the node count is stable; then 1-1 chain concatenation. The repeat nodes stay as separate contigs, as in Velvet's output.
Oracle `tools/review/oracles/B10/rockband_oracle.py` (independent transcription; long reads as lists of segments with the twin as orientation -1, node lists rebuilt from insertion stamps): 150 simulated genomes
(A-R-B-spacer-C-R-D with 40-90 bp repeats, triple repeats, inverted repeats, a single copy, k 13-21, `-long_mult_cutoff` 1/2/3, 1/6 of the cases with substitution errors in the long reads, 1/7 with the repeat-spanning
reads removed) identical to the C# result; invariant in the 66 resolvable cases: the longest contig is a genome substring within 12 bp of the genome length and longer than every unitig.
`-long_cov_cutoff` (R4-WP7c, F563) is `removeLowLongCoverageNodesAndDenounceDubiousReads`: node long coverage = sum of its passage-marker lengths = occurrences of its k-mers in the long reads (both strands); a node whose *integer* quotient (long coverage / length, C `Coordinate` division) is below the cut-off goes with its twin, the graph is re-concatenated (`concatenateGraph`) and the test repeated on the merged nodes; the markers of the removed nodes are spliced out (`deleteNextPassageMarker`: the read's chain continues across the gap); oracle `rockband_oracle.py longcov` 130 genomes (error-free and erroneous long reads, cut-offs 0.5/1/2/3) identical. `cleanGraph` / `coverageCutoff` run the unit's tip clipping, Tour Bus (`correctGraph`), `clipTipsHard` and `-cov_cutoff` first. **Not modelled:** `correctGraphLocally` (a Pebble step that needs the explicit node/arc graph, R4-WP8b), the reference category, short-read start annotations
(`adjustShortReads`, `concatenateReadStarts`), explicit arc objects (arcs are the (k-1)-overlaps of node sequences), the marker order of Velvet's roadmap annotation (here: reads in input order, newest first), and the
consensus of the aligned long reads (marked `TODO` in `readCoherentGraph.c`; the first supporting read's bases are used). The `+ getNodeLength(bypass)` start offset shift of `admitGroupies` is ported as written (it
includes the destination length); its effect was not compared with a real Velvet run. MCP `resolve_repeats_with_long_reads`.

### 5.3.4 SPAdes k iteration and graph simplification (R4-WP9c, A21-32; R5-WP2, F670-F673; R6-WP1, F680-F688; R7-WP1, F700-F708)

Opt-in `AssembleDeBruijnSpades(reads, kSizes, coverageBound = null, meanCoverage = null, careful = false, minContigLength = 0, options = null)` (`SequenceAssembler.Spades.cs`, `SequenceAssembler.SpadesCoverageModel.cs`; MCP `assemble_de_bruijn_spades`, `fit_spades_coverage_model`) after Bankevich et al. 2012 (J Comput Biol 19:455) and the SPAdes source read as text (ablab/spades tag v3.15.5 `assembler/src`; the current `main` copies were diffed and carry the same defaults): `common/stages/{simplification,genomic_info_filler,construction}.cpp`, `modules/coverage_model/kmer_coverage_model.cpp`, `math/smooth.hpp`, `simplification_pipeline/graph_simplification.hpp` + `simplification_settings.hpp`, `modules/simplification/{tip_clipper,bulge_remover,erroneous_connection_remover}.hpp`, `assembly_graph/paths/{path_processor,path_finders}.hpp`, `graph_support/{parallel_processing,graph_processing_algorithm,edge_removal}.hpp`, `core/{observable_graph,graph_iterators,coverage,debruijn_data}.hpp`, `adt/queue_iterator.hpp`, `assembly_graph/construction/early_simplification.hpp`, `configs/debruijn/{simplification,careful_mode,config}.info`, `spades_pipeline/stages/spades_iteration_stage.py`, NLopt `neldermead/nldrmd.c`.

- **k iteration.** Per odd k the compressed double-stranded graph of the (k+1)-mers of the reads (edge length = number of (k+1)-mers, coverage = sum of counts / length, conjugate edge pairs) plus, from the second k on, the (k+1)-mers of the previous iteration's contigs as *trusted contigs* that create graph structure but add no coverage (`construction.cpp`: "has to be separate stream for not counting it in coverage"; zero-coverage edges are why `RelativeCoverageTipCondition` uses `max competitor coverage + 1`). The result is the edge set of the simplified graph of the last k (SPAdes `simplified_contigs`).
- **K-mer coverage model** (R5-WP2, F670; `GenomicInfoFiller::run`, `KMerCoverageModel::Fit`). Per k the histogram `PHMCoverageFiller` builds (element `c - 1` = 2 x the number of canonical (k+1)-mers of read coverage `c`) is smoothed by `math::Smooth3RS3R` (Tukey 3RS3R, unsigned arithmetic), the valley and the first maximum after it (refined by the median of the right side, MAD start deviation) start an EM loop (`EStep` posterior error probability, `CovModelLogLikeEM` maximised by NLopt `LN_NELDERMEAD`, `ftol_rel = xtol_rel = 1e-8`, `maxeval = 5*6*it` except in the last iteration; `nldrmd.c` ported with its simplex construction, pointer tie-break and stopping rules) of a mixture of a Pareto-type error component and `MaxCopy = 10` copy-number skew-normal components with zeta weights (`boost::math::zeta` / `skew_normal` replaced by an Euler-Maclaurin zeta and `erfc`). `ec_bound` = the error threshold (the `cb auto` / `icb auto` bound), `estimated_mean` = the fitted mean when converged (0 otherwise), `trusted_bound` only with `use_coverage_threshold` (then the final `PostSimplification` removes all edges of coverage <= `trusted_bound`). `coverageBound` / `meanCoverage` = null use the model per k; a number overrides it (0 = "did not converge"). A histogram of at most 10 coverage values makes SPAdes stop (`CHECK_FATAL_ERROR`); here the fit is "not fitted" (bounds 0).
- **Simplification** (`GraphSimplifier::SimplifyGraph`): `cycle_iter_count` = 10 iterations with `iter_run_progress` `(i+1)/10`, then a looped run (min 1, max 10 passes while anything triggers) of the composite {tip clipper, bulge remover} + ec remover. The persistent algorithms keep SPAdes' queue semantics exactly (`SmartSetIterator` over `DynamicQueueIteratorKey`: primary gather of interesting edges, order `(priority at insertion, id)`, **new edges of merges/glues are inserted at once, so a new edge of a lower priority is the next one handled**, `Proceed` break, deleted edges leave the queue; the events of `MergePath`/`GlueEdges`/`SplitEdge` fire with the new edge already in the graph). Defaults (`simplification.info`): tip clipper `{ tc_lb 3.5, cb 1000000, rctc 2.0 } { tc_lb 10, cb auto }` (bound `max(round(min(k, RL/2)·coeff), RL)` edge lengths, `TipCondition`, relative coverage `cov ≤ 2·(max competitor + 1)`); bulge remover (`max_bulge_length_coefficient` 3, `max_additive_length_coefficient` 100 → length ≤ max(3k, k+100), `max_coverage` 1000, `max_relative_coverage` 1.1, `max_delta` 3, `max_relative_delta` 0.1, `max_number_edges` 1000, `dijkstra_vertex_limit` 3000; `PathProcessor` bounded Dijkstra + reverse DFS with the 3000-call and per-vertex usage limits, most covered simple path, `BulgeGluer` splits the bulge by `EnsureEndsPositionAligner` and adds its coverage to the path edges); ec remover `{ to_ec_lb 5, icb auto }` (length ≤ 2·MaxTipLength(5) − 1, coverage ≤ bound·progress, `HasAlternatives`). `careful` applies `careful_mode.info` (bulge relative coverage 0.5, init cleaning only before the main iteration).
- **Parallel bulge remover** (R5-WP2, F671; `br.parallel true`, the default; `omnigraph::ParallelBulgeRemover`). Candidates come from the persistent coverage-ordered queue (insertion condition `NecessaryBulgeCondition` = alternatives ∧ length ∧ coverage bound) in buffers: `FillEdgeBuffer` takes edges while the buffer holds < `buff_size` (10000) and the coverage is within `[c₀, c₀ + max(buff_cov_diff 2.0, buff_cov_rel_diff 0.2·c₀)]` of the first one. A buffer of fewer than `SMALL_BUFFER_THR` (1000) edges is processed edge by edge in a coverage-ordered `SmartSetIterator` (analysis + glue; new edges are not inserted); a larger buffer is analysed completely first (`FindBulges`, ordered by buffer index), `RetainIndependentBulges` keeps the bulges that share no edge or conjugate with an earlier kept bulge, `ProcessBulges` glues those in order (without re-analysis) and the interacting ones are re-analysed and glued one by one. The loop repeats while the queue is not exhausted or something triggered. `parallelBulgeRemover = false` keeps the sequential `BulgeRemover` (`PersistentProcessingAlgorithm`).
- **Init cleaning and post simplification.** `InitialCleaning` (self-conjugate `{ ec_lb 100, cb 1.0 }`, tip `{ tc_lb 3.5, cb auto }`, ec `{ ec_lb 10, cb 2.0 }`, isolated edges) runs when the mean coverage ≥ `init_clean.activation_cov` (10). `PostSimplification` (R5-WP2, F672) = fresh tip clipper + bulge remover instances in `LoopedRunPrimaryOpening(2, 10)` (a no-op when the cycle converged), the optional relative-coverage EC remover (`rcec`: `cov ≤ rcec_cb·(average competitor coverage + 1)`, alternatives, length ≤ `rcec_lb`; off by default) in front of them and the optional `final_br` / `subspecies_br` bulge removers (default `br` parameters even under `careful`) and `lcer` (all edges of coverage ≤ `lcer_coverage_threshold·(RL − k)/RL`) behind them, the optional **`HiddenECRemover`** (`RemoveHiddenEC`, `her`: a vertex with one incoming edge that passes `MultiplicityCounter` / `uniqueness_length` and two conjugate outgoing edges; the edge of the lower *flanking coverage* is disconnected with `EdgeDisconnector(trim k + 1)` when it is below `relative_threshold` times the other and below the coverage bound, both when the larger one is below `unreliability_threshold` times the bound; the `FlankingCoverage` handler - sum of the first 55 (k+1)-mer counts of every edge, `HandleMerge`/`HandleGlue`/`HandleSplit` - is maintained through merges, glues and splits; vertex order = ordinal vertex string), the **`SelfConjugateDisruptor`** (always on in SPAdes: a self-conjugate edge whose backward unique path gives an induced repeat length (cumulative length − length/2) above `max_repeat_length` 8000, or whose end has no outgoing edge, is split at `length/2` - `SplitData` with `is_self_conj`, `HandleSplit` coverage - and the self-conjugate middle part is deleted), the isolated-edge remover (length ≤ max(RL, 150) or coverage ≤ 2) and the `trusted_bound` coverage cleaner.
- **Early tip clipper** (R5-WP2, F673; opt-in `EarlyTipClipper`, SPAdes runs it only with `gap_closer_enable false`): `EarlyTipClipperProcessor` on the (k+1)-mer extension index - for every k-mer (both strands) with ≥ 2 outgoing links the dead-end paths of at most `length_bound` (default RL − k) k-mers that are shorter than the longest/non-tip branch are isolated vertex by vertex, then the phantom links of the tipped junctions are removed. SPAdes visits the k-mers in hash order with OpenMP; the port visits sorted canonical k-mers (forward strand first).
- **Oracles.** `tools/review/oracles/B10/spades_oracle.py` (independent edge-object transcription over k-mer-string vertices): 130 R4-WP9c rows (`spades_oracle.jsonl`, 130/130 identical, also with the R5 defaults), 120 + 4 R5 rows (`spades_r5_oracle.jsonl`, `spades_r5_parallel_big_oracle.jsonl`: 6-9 kb genomes whose first coverage window exceeds the 1000-edge threshold), 460 option rows (`spades_r5_extras_oracle.jsonl`: palindromes, `max_repeat_length`, `rcec`, early tip clipper, `min_identity`, `final_br`/`subspecies_br`, `lcer`, trusted bound) and 185 hidden-EC rows (`spades_r5_hec_oracle.jsonl`, inverted-repeat genomes); `spades_covmodel_oracle.py` (real NLopt + scipy) and the compiled SPAdes `kmer_coverage_model.cpp` (`spades_covmodel_real.sh`) on 126 histograms (see Evidence R5-WP2).
- **Mismatch correction** (R6-WP1, F680-F682; default on, `SpadesSimplificationOptions.CorrectMismatches`; `config.info` `correct_mismatches true`; `projects/spades/mismatch_correction.cpp`, `pipeline.cpp`: stage after `SimplificationCleanup` of **every** k iteration). (1) `KmerMapper` (`kmer_mapper.hpp`): a map literal (k+1)-mer → (k+1)-mer written **only** by `HandleGlue(new, edge1, edge2)` (`BulgeGluer`: each glued part of the bulge edge, then - the paired applier - the conjugate glue, not for a self-conjugate `edge1`): for every k-mer of `edge1` (skipped if already a key) the target is the k-mer of `edge2` at `UniformPositionAligner(len1, len2).GetPosition(i)` (the middle k-mer of an odd-length `edge1` mapped onto an even-length `edge2` is mirrored when its (k)-mer core is lexicographically smaller than its reverse complement), identical pairs are skipped, a map entry for the target that maps back is erased; `Normalize` replaces every value by its chain root. (2) `EnsureBasicMapping`: the edge index = every (k+1)-mer of every edge (both strands) of the final graph (a k-mer on two edges, i.e. a palindromic (k+1)-mer, resolves to the lowest edge id - SPAdes: canonical-slot writer). (3) `MismatchStatistics::CollectPotentialMismatches`: for each (from, root) whose root is in the index: ignore when more than ⌊(k+1)/3⌋ positions differ or more than ⌊(k+1)/6⌋ differ in the first or in the last quarter, otherwise the positions `offset(root) + i` of the differing `i` are candidates of the edge. (4) every read and its reverse complement (`followed_by_rc`; only graph-constructable libraries, not the trusted contigs) is mapped by `BasicSequenceMapper::MapSequence` (first k-mer: substitution if it is a map key else direct lookup; following k-mers: `TryThread` along the edge/into the outgoing edge with the same last nucleotide while the previous k-mer was found directly, otherwise lookup of the substituted k-mer; ranges break on other edge, read gap or backward jump); a read that maps as a single range with equal read/edge extent and at most ⌊k/3⌋ differences adds its nucleotide at each candidate position it covers. (5) `MismatchShallNotPass(gp, 2).ParallelStopAllMismatches(1)`: per edge (one of each conjugate pair; skipped when start and end are conjugate-related, which includes the self-conjugate edges) positions `i` in `[k, length)` from the left: with `best` = the nucleotide of the largest count (ties: A < C < G < T) the position is corrected when `count(best) > 2 × count(edge nucleotide) + 1` and the scan resumes at `i + k + 1`; `CorrectNucl` splits the edge, glues a corrected piece and the chain is compressed again, i.e. the net effect is the nucleotide substitution of the edge (and, by the paired graph, of its conjugate). Differences to the reference: the conjugate pair member is the lower edge id (SPAdes: first in vertex order of `ConstEdgeBegin`), reads are the ACGT-folded reads of this API (non-ACGT read as A; the handling of N by SPAdes' `ReadConversion` was not read), the mapping is sequential. `AssembleDeBruijnSpades(..., options: new SpadesSimplificationOptions { CorrectMismatches = false })` switches the stage off.
- **Topology family, string conditions and `red`** (R6-WP1, F683-F688; opt-in; `topology_simplif_enabled false`, `final_tc.condition ""`, `dead_end.enabled false` in `simplification.info`). `SpadesSimplificationOptions.Topology` (`SpadesTopologyOptions`, defaults = the `tec`/`trec`/`isec`/`ttc` blocks) adds, only in the last k iteration and at the head of every pass of the post-simplification cycle, `FinalRemoveErroneousEdges` = `TopologyRemoveErroneousEdges` (tec: `EdgeRemovingAlgorithm` over all edges in length order, bound `k + max_ec_length_coefficient`, `AlternativesPresenceCondition` and `DefaultUniquenessPlausabilityCondition`: in one direction the start vertex has a single incoming edge whose `UniquePathFinder` path is ≥ `uniqueness_length` (forward or backward) and another outgoing edge whose `PlausiblePathFinder` path (DFS to a length of `2 × plausibility_length` through unique-incoming junctions) is ≥ `plausibility_length`), `TopologyReliabilityRemoveErroneousEdges` (trec: coverage ≤ `unreliable_coverage`, unique, any plausibility), `RemoveThorns` (isec: coverage order, length ≤ `k + max_ec_length_coefficient`, `AdditionalMDAThornCondition` = unique long incoming edge at the start or the conjugate end, or no short competing edge of coverage ratio < 15 around, and `TopologicalThornCondition` = a path of length ≤ `span_distance` from the edge start to the conjugate of its end: `PathProcessor` bounded Dijkstra with 3000 settled vertices), `MultiplicityCountingRemoveErroneousEdges` (`MultiplicityCounter`, depth 8; uniqueness = count ≤ 1) and then the topology tip clipper `ttc` (tip condition ∧ length ≤ `MaxTipLength(RL, k, ttc.length_coeff)` ∧ uniqueness/plausibility, no change tracking). `FinalTipClipperCondition` runs `TipClipperInstance(final_tc)` after the tip clipper of the post loop and `DeadEndCondition` the dead-end clipper (`DeadEndCondition` ∧ parsed condition, length order) between the tip clipper and the bulge remover of the simplification cycle; both use the `ConditionParser` (`loop N`, `{…}` conjunctions combined by OR, tokens `tc_lb rlmk rl to_ec_lb ec_lb lb cb icb rctc disabled`; `nbr`, `rcec_cb`, `mmm` are reported as unsupported). `RelativeEdgeDisconnector` (`red`, F687) = `DisconnectionAlgorithm` (persistent iterator over **both** strands in id order, `EdgeDisconnector` with `trim_len` 1) over `RelativeCovDisconnectionCondition`: `AnyHighlyCoveredOnBothSides(start, cov(e))` (incoming and outgoing edges of the start vertex, including `e`, covered more than `diff_mult × cov(e)`, `diff_mult` > 1) and `HighCoverageComponentFinder::CumulativeEdgeLength` (`CoverageBoundedDFS::Fill`: edges of coverage ≥ `diff_mult × cov(e)` reachable through incident edges, at most 500 edges) ≥ `edge_sum`; with `unconditional_diff_mult` > 0 the same test with that multiplier and size 0 is OR-ed in front. It runs after `rcec` in the post-simplification pass. `ComplexTipClipper` (`complex_tc`, F688; opt-in `ComplexTipClipper`, `ComplexTipMaxRelativeCoverage` -1, `ComplexTipMaxEdgeLength` 100, `ComplexTipCondition` `{ tc_lb 3.5 }` whose largest length bound is the longest path): vertex-based algorithm without change tracking (each pass collects the vertices that have a complex tip, in vertex order, and re-checks each when reached). `ComplexTipFinder(v)` for a source `v`: `DominatedSetFinder` (breadth-first: a vertex is processed when all its predecessors are dominated; its distance range = min/max over the incoming edges of the predecessor range + edge length; > longest path → no tip; vertices with an edge back to `v` are not dominated), the induced component extended by all outgoing edges of the exit vertices (path length ≤ bound), then `ComponentCheck` (more than two vertices, all edges ≤ `max_edge_len`, minimal edge coverage / maximal outside coverage < `max_relative_coverage` when ≥ 0); `ComponentRemover::DeleteComponent` deletes one edge of each conjugate pair and compresses/isolates the end vertices. It follows `red` in the pass (`ctc` precedes `tc`).
- **Oracles (R6-WP1).** `spades_oracle.py gen 701..703 45 OUT 0 red` → `spades_r6_red_oracle.jsonl` (135 rows, `red` in every row mixed with the topology family; `red` alone changes 17); `gen 501..504 34 OUT 0 mm` → `spades_r6_mismatch_oracle.jsonl` (136 rows: low-coverage, 5-12 % error reads, k series `[13]`…`[13,19,25]`, stage on and, per row, the stage-off result); `gen 601..603 45 OUT 0 topo` → `spades_r6_topology_oracle.jsonl` (135 rows: repeats, inverted repeats, topology block parameters scaled to genome size, `final_tc` and `dead_end` strings; rows where SPAdes would abort with the `PathLengthLowerBound` `VERIFY` are skipped by the generator). The oracle is an independent transcription (topology removers iterate a `SmartEdgeIterator` over both strands, `PlausiblePathFinder` restores its path, `ProcessPaths` is the literal Dijkstra + reverse DFS with the call/usage limits).
- **Max-flow EC remover, relative-coverage component remover, complex bulge remover** (R7-WP1, F700-F708; opt-in, all `enabled false` in `simplification.info`; `ablab/spades` v3.15.5 `mf_ec_remover.hpp`, `relative_coverage_remover.hpp`, `complex_bulge_remover.hpp`, `dominated_set_finder.hpp`, `simplification.cpp`). **`mfec`** (`SpadesTopologyOptions.MaxFlowEcRemover`, `mfec.max_ec_length_coefficient` 30, `uniqueness_length` 1500, `plausibility_length` 200): the last member of `FinalRemoveErroneousEdges` (last k, head of every post-simplification pass; its `Process()` returns `false`, so it never counts as triggered). `LongEdgesExclusiveSplitter(uniqueness_length)` visits the vertices in vertex order and takes for each unrelaxed vertex the component of the vertices connected by edges of length ≤ `uniqueness_length` (a Dijkstra in which such edges cost 0 and only distance-0 vertices are processed), relaxes the whole component, builds the `FlowGraph` (source 0, sink 1, one flow vertex per component vertex; an inner edge of length < `uniqueness_length` adds capacity 10000, a plausible (`length ≥ plausibility_length`, not a tip) or unique outgoing edge adds a unit sink at its start vertex, such an incoming edge a unit source at its end vertex), saturates it with BFS augmenting paths (the sink is recognised when first seen as a neighbour), and **only if every source and sink edge is saturated** colours the residual graph's strongly connected components (Kosaraju: DFS post-order, reverse DFS on incoming residual arcs); the edges inside the component of length ≤ `k + max_ec_length_coefficient` that are not tips (an end vertex of degree 1) and whose ends lie in different components are deleted with `ComponentRemover(…, alter_vertices = false)`; after all components `CompressAllVertices`. The constructor `VERIFY`s `uniqueness_length ≥ plausibility_length` and `plausibility_length > k + max_ec_length_coefficient` (reported as `ArgumentOutOfRangeException` for the last k). **`rcc`** (`RelativeCoverageComponentRemover`, `rcc.coverage_gap` 5 (> 1), `max_length_coeff` 2.0, `max_length_with_tips_coeff` 3.0, `max_vertex_cnt` 30, `max_ec_length_coefficient` 30, `max_coverage_coeff` 2.0; after `rcec`, before `red`, every k): a `PersistentProcessingAlgorithm` over both strands in coverage order without change tracking; for an edge whose start vertex has an incoming edge, ≥ 2 outgoing edges and highly covered edges on both sides (`RelativeCoverageHelper` on the **flanking** coverage: `LocalCoverage(e, v)` = flanking coverage of the start of `e` or of the start of its conjugate), `InnerComponentSearcher` grows the component from the border vertex of smallest id: a border vertex whose outer edges (not in the component) are highly covered on both sides relative to the component's own highest local coverage there **terminates** the component, any other becomes inner (adds all its incident edges; a terminating vertex re-opened as inner fails the search); `ComponentChecker::FullCheck` accepts the component when its `LongestPathFinder` path between terminating vertices is shorter than `k + max_ec_length_coefficient` (no path / a cycle do not reject), its length is ≤ `(size_t)(RL × max_length_coeff)` (≤ `(size_t)(RL × max_length_with_tips_coeff)` when it has a dead end), it has ≤ `max_vertex_cnt` inner vertices and no edge is covered more than `ec bound × max_coverage_coeff` (negative = unbounded); `DeleteComponent` removes it. **`cbr`** (`ComplexBulgeRemover`, `cbr.max_relative_length` 5, `max_length_difference` 5; after the complex tip clipper, before the tip clipper, every k): a vertex-based persistent algorithm without change tracking; a vertex is a candidate when `LocalizedComponentFinder` (the `DominatedSetFinder` of the vertex up to `(size_t)(k × max_relative_length)` kept even when the length limit stopped it, the closest undominated vertex added together with its backward paths and the interfering dominated neighbours until `NeedsProjection`, then ≤ `max_length_difference` range spread at every exit, positive height differences along all edges, no conjugate vertices, ≤ 32 exits) yields a component for which `SkeletonTreeFinder` succeeds (`ComponentColoring`: exit `i` has colour bit `i`, a vertex the union of its out-neighbours' colours; the levels are the distinct start distances from the deepest level up; an edge is good when its end is good and its colour is a whole set of the colour-partition DSU, a vertex is good when its colour is consistent and the union of its good out-edge colours is its colour; per colour the out-edge maximising `subtree coverage + (size_t)(coverage × length)` (ties: the later edge) is kept). `ComponentProjector` splits every edge of the component at the level heights between its ends (the new vertex gets the start's range shifted), then glues every edge (in edge-id order, edges deleted by an earlier glue are skipped) onto the tree edge of the first non-exit vertex at its start height whose colour contains its own (`GlueEdges`: the glued edge's coverage and flanking coverage are added to the target, `KmerMapper::HandleGlue` fires); vertices left without edges are deleted; the surviving component vertices are compressed (and their neighbours queued again) one by one. Oracles `spades_oracle.py gen7 7010 150|160|150 … cbr|rcc|mfec` → `spades_r7_{cbr,rcc,mfec}_oracle.jsonl` (150 / 160 / 150 rows; `cbr`: 81 rows fire, 63 change the final contigs; `rcc`: 42 / 25; `mfec`: 92 / 85; 64 / 65 / 71 multi-k rows; each row also with its feature off and the other options on). The oracle is an independent edge-object transcription with real handler dispatch (split / glue / vertex deletion) for the projection and a literal Dijkstra for the short-edge components. **Declared deviations:** vertex ids (`std::set`/`std::map` order, iteration order of `graph.begin()`, tie of the closest neighbour) are the ordinal vertex strings, edge ids as elsewhere; `ObservableGraph::CompressVertex` merges the two adjacent edges only (the `Compressor`'s longest-path merge is used by the reference only for the revert of a failed split, which cannot happen because `SplitComponent` cannot fail: every end distance is the minimum over its incoming edges); a `cbr` component with exactly 32 exits uses colour bit 31 (`1 << 31` of the reference sign-extends); the `a-domain` restricted edge set (`SmartEdgeSet` of the graph pack, metagenomic only) is not present; `VERIFY`s inside the projection are reported as `InvalidOperationException`.
- **Not modelled** (exact reference pieces): `GapClosing` (skipped by SPAdes without paired libraries - identical for the unpaired API), paired-end `PairInfoCount`/`DistanceEstimation`/`RepeatResolution`, the bounded-Dijkstra / `std::sort` tie order (fixed to distance, coverage, edge id; edge ids are the port's own), the SPAdes read pre-processing is the separate stage of section 5.3.5 (BayesHammer, `CorrectReadsBayesHammer`; `AssembleDeBruijnSpades` itself is `spades-core`, the `spades.py --only-assembler` mode) (`min_identity` > 0 is implemented: `IdentityCondition` with the `sequence/levenshtein.hpp` distance incl. its transposition step).

### 5.3.5 SPAdes BayesHammer read error correction (R8-WP3, F750-F754)

`CorrectReadsBayesHammer(reads, qualities, options)` (single reads) and `CorrectReadsBayesHammer(left, leftQ, right, rightQ, singles, singleQ, options)` (paired library) in `SequenceAssembler.BayesHammer.cs`; `AssembleDeBruijnSpadesCorrected` = BayesHammer then `AssembleDeBruijnSpades`; MCP `correct_reads_bayes_hammer` and the `bayesHammer` parameter of `assemble_de_bruijn_spades`. Source: Nikolenko, Korobeynikov, Alekseyev 2013 (BMC Genomics 14 Suppl 1:S7) and ablab/spades tag v3.15.5 `assembler/src/projects/hammer/{main,kmer_data,hamcluster,kmer_cluster,expander,read_corrector,hammer_tools,config_struct_hammer}.cpp`, `kmer_stat.hpp`, `valid_kmer_generator.hpp`, `common/adt/concurrent_dsu.{hpp,cpp}`, `common/io/reads/{read,ireadstream,read_processor}.hpp`, `common/pipeline/library.hpp`, `configs/hammer/config.info`, `src/spades_pipeline/{stages/error_correction_stage.py,options_parser.py}` (read as text, nothing compiled).

- **Default in the pipeline.** `spades.py` adds the stage `error_correction` (`spades-hammer`, `general_max_iterations = options_storage.ITERATIONS = 1`) to every run except `--only-assembler`, `--isolate`, `--rna`/`--rnaviral`, `--truseq` (`options_parser.py`: `args.only_assembler = True` for isolate/rna), and sets `count_filter_singletons 1` for `--meta`/`--large-genome`. `AssembleDeBruijnSpades` models `spades-core` (the `--only-assembler` run that every earlier oracle transcribes), so the correction is a separate stage: library `CorrectReadsBayesHammer` / `AssembleDeBruijnSpadesCorrected` (SPAdes order), MCP `bayesHammer` (default `false`: flipping it would change every existing assembly row, and hammer needs qualities; one parameter default to change if the lead wants the `spades.py` default).
- **k-mer statistics** (`kmer_data.cpp`, `valid_kmer_generator.hpp`, `kmer_stat.hpp`). k = 21. Reads are trimmed of `N` and Phred ≤ `input_trim_quality` (4) ends (`Read::trimNsAndBadQuality`), reads < 21 skipped. `ValidKMerGenerator` multiplies the base-correct probabilities incrementally (product, then `/=` the leaving base: the double rounding is reproduced); per occurrence of a k-mer **and of its reverse complement** the stat gets count + 1, `total_qual *= (float)(1 − P(correct))` (float product in read order: dataset order = left files, right files, singles) and the 6-bit saturating sum of the Phred values per position (reverse qualities for the reverse strand). `quality_rprobs[q] = q < 3 ? 0.75 : 10^(−q/10)`. `count_filter_singletons`: k-mers with count (both strands) ≤ 1 are not indexed.
- **Hamming graph, tau 1** (`TauOneKMerHamClusterer`, `ConcurrentDSU`): for each canonical k-mer all 63 single substitutions present in the index are united (and their reverse complements), union by size with the larger index as root on ties; a component of ≥ 2500 k-mers is locked (`aux = 3`) at the end of a 65536-k-mer chunk and takes no further unions.
- **Bayesian subclustering** (`KMerClustering::SubClusterSingle`, `lMeansClustering`, `ClusterBIC`, `ProcessCluster`). Each component is sorted by count descending with libstdc++ `std::sort` (shared `IdbaStdSort`), `maxcls` = min(#k-mers above `max(10, count/10)`, #k-mers with quality > 0.995 or > 0.98) + 1; for l = 1… the l-means (initial refinement of the previous partition, likelihood assignment, consensus centres by quality-position counts) is scored by `logL − nparams·ln N/2` (nparams = (l−1) + 3·l·21), stopping at `maxcls` after the best score; centres that equal another cluster's centre are merged; the **last** iteration's `indices` are used for singleton clusters and the merge (a quirk of the reference, reproduced). A centre is solid when its quality > 0.995 and the cluster quality > 0.9 (or `hammer_mode`), or its quality > 0.98; a single k-mer when quality > 0.995 (or > 0.98). Centres that are not read k-mers are appended to the data and are never found by a lookup (the reference hash finds only indexed k-mers), so they do not affect the correction.
- **Expansion and correction** (`Expander`, `ReadCorrector`). A read fully covered by solid k-mers makes all its indexed k-mers solid, ≤ 25 rounds until fewer than 10 change. `CorrectOneRead` takes the longest solid stretch, extends it to the right and (on the reverse complement) to the left by best-first search over `std::priority_queue<state>` (libstdc++ heap, shared `StlHeap`): extension by a non-solid indexed k-mer costs 1 (quality ≥ 20) or 2, by an absent k-mer 2 or 3, a substitution to a solid k-mer 5 (quality ≥ 20) or 1, the queue is capped at `100·log2(len) + 1` states (best candidate only beyond it), paths below `−0.15·len` die, substitutions are ≥ 8 bases apart (`cpos` of the extension candidates is the function-level all-`0xFFFF` array, as in the source). Reads without a solid k-mer, or with a non-solid read after correction, return false and are dropped from the dataset; of a pair the surviving mate goes to the single reads (`CorrectPairedReadFiles`). The reference writes the trimmed ends back as `N`; the result holds the trimmed corrected reads (no k-mer of the next stage differs).
- **Deviations (single thread, no files).** The k-mer index order is ascending 2-bit order (reference: minimal perfect hash order: only ties of equal-count k-mers and the order of independent components), reads are processed in dataset order on one thread (reference OpenMP; racy expansion), the strand of a Hamming pair is chosen by 2-bit value, non-ACGT characters are `N` and lower case is upper-cased, reads without quality get Phred 40 (hammer requires FASTQ), quality characters outside Phred 0..93 are rejected, `tau > 1` (`KMerHamClusterer`) and the debug/statistics outputs are not ported (the pipeline never sets tau; SPAdes `bayes_hammer_mode`, `correct_discard_bad`, `bayes_discard_only_singletons` are read but unused or supported as listed in `BayesHammerOptions`).
- **Oracle.** `tools/review/oracles/B10/bayeshammer_oracle.py` (independent transcription; k-mers as strings, `numpy.float32` for the float products, libstdc++ sort/heap ported from the earlier oracles): 143 rows in `bayeshammer_oracle.jsonl` (single, paired and mixed libraries; Phred+33/+64, auto offset, no qualities, every option, two iterations, an offset error row, reads shorter than 21, N/lower case/IUPAC) identical for reads, pair indices and counters.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Empty/null reads → empty result | Assumption | no exception on empty input | accepted | ASSUMPTION-2 |
| 2 | Case-insensitive k-mers, upper-case contigs | Convention | soft-masked bases join | accepted | canonical counter; Velvet stores 2-bit bases |
| 3 | Double-stranded by default (A2-4, 2026-11-25) | Default flip | reads of both strands join | resolved | Velvet always builds the double-strand graph [5]; `includeReverseComplement: false` is the BA3M single-strand model |
| 4 | Non-ACGT symbol -> A (A2-5, 2026-11-25) | Sourced rule | k-mers with N/IUPAC/U are the A-substituted k-mer; contigs never contain N | resolved | Velvet `velvetifySequence` + `writeNucleotide` [7] (an N is not a break: Velvet reads it as A) |
| 5 | Tip clipping on by default (A2-2) | Default flip | isolated unitigs and dead ends shorter than 2k k-mers are dropped; small textbook inputs need `clipTips: false` | resolved | Velvet runs `clipTips_pg` / `clipTipsHard` unless `-conserve_long` (`run2.c`) [5][7] |
| 6 | Coverage cut-off optional, off by default (A2-1) | Sourced rule | node coverage = total k-mer multiplicity / length, integer quotient (C `Coordinate` division) | resolved | Velvet `-cov_cutoff` is unset by default (a warning is logged) [7] |
| 7 | Arcs between unitigs are Velvet's read-consecutive arcs (default `arcsFromReadAdjacencyOnly: true`, R3-WP2 A20-1 flip of R2-WP4 A19-14); `false` / `AssembleDeBruijnFromKmerComposition` = the (k-1)-overlaps, multiplicity the (k+1)-mer count (0 if none) | Option | Velvet creates an arc only between k-mers consecutive in one read (`preGraphConstruction.c` `connectPreNodes` → `createPreArc_pg`), i.e. the arcs are exactly the (k+1)-mers of the reads; the option restricts every arc query (unitig walk, tip clipping, Tour Bus, cut-off) to them | resolved (default since R3-WP2, A20-1: Velvet `connectPreNodes` always joins only read-consecutive k-mers; the textbook k-mer-composition model is the explicit `false` mode / `AssembleDeBruijnFromKmerComposition`) | `ACGT`,`CGTT` (k = 4): overlap graph `ACGTT`, Velvet arcs `ACGT` + `CGTT`; oracle `dbg_read_arcs_oracle.py` 400/400; the Rosalind/Compeau–Pevzner k-mer-composition inputs (reads of length k) have no read-consecutive arcs, so they use the explicit mode |
| 8 | Tour Bus on by default (A2-3) | Default flip | bubbles of at most 100 bp with LCS ≥ length - 3 and divergence ≤ 0.2 lose the lower-multiplicity branch | resolved | `run2.c` always calls `correctGraph` (no switch); `removeBubbles: false` is the textbook opt-out [5][7] |
| 9 | Unequal aligned lengths of the bubble nodes (`remapBackOfNodeOntoNeighbour`) | Modelled (R4-WP8, A21-29; completed R4-WP8b, F545) | the halfway point, marker split, virtual-coverage share and node lengths of Velvet are ported (see §4.1); the arc moves (`remapBackOfNodeArcsOntoNeighbour`) and the Dijkstra identity swap (`remapBackOfNodeTimesOntoNeighbour`) are ported on the explicit node / arc graph (`VelvetGraph`, default `explicitTourBus: true`) | resolved; the unitig-graph model (`explicitTourBus: false`, single-strand model) still lacks the arc moves | oracle `tourbus_oracle.py` 260/260 (unitig model); `tourbus_explicit_oracle.py` 300/300 on nodes, arcs, markers-driven merge order (178 slow-to-fast, 149 fast-to-slow splits, 214 identity swaps); Evidence R4-WP8 / R4-WP8b |
| 10 | Palindromic bubble (slow node = twin of a fast node, Velvet `foldSymmetricalNode`) | Modelled (R4-WP8, A21-29; completed R4-WP8b, F546) | the loop advances both paths with the length constraints of the equal-node case and the Dijkstra state (times, predecessors, active and starting node) of the pair is folded exactly as Velvet does; the marker halving, the arc re-pointing (twin's arcs become the node's) and the hairpin arc twin -> node of the summed multiplicity are ported on the explicit graph | resolved (explicit graph); read-start halving (`foldSymmetricalNodeReads`) has no read starts to act on | 81 folds in the 300-case explicit corpus |
| 11 | Heap tie order (starting points of equal multiplicity, equal arrival times) | Modelled (R4-WP8, A21-29) | `VelvetFibHeap` is a statement-by-statement port of `dfib.c` / `fib.c`; the order of equal keys is that of Velvet's heap for the same insertion sequence | resolved; residual: the *numbering* of Velvet's nodes (read order) is not reproducible, the unitig graph numbers pairs by ordinal spelling (deterministic, independent of read order) | `dfib_heap_oracle.jsonl` 150 operation logs identical; Tour Bus corpus identical |
| 12 | Single-strand model (`includeReverseComplement: false`) | Explained (R4-WP8, A21-29) | no twin nodes: ids 1..n, only +n is a starting point, no fold; see "Node / twin model" in §4.1 | accepted | Velvet has no single-strand mode (its graph is bidirected) |
| 13 | Node numbering decides which strand starts the Tour Bus (R4-WP8b, F545) | Modelled (R7-WP2, F710-F714; `readOrderNodeNumbering`, default true) - was: open residual | `determineEligibleStartingPoints` inserts +n then -n with key -(highest outgoing multiplicity); an arc and its twin arc have the same multiplicity, so the two strands of the heaviest bubble entry tie and Velvet's heap order (the node numbering) decides which starts; `updateNodeStatus` (`setNodeStatus`) then marks the twin as done, and a bubble entered from its downstream side finds its join node visited and stays (the unitig model marked only the start node and found the bubble from the other strand). Velvet numbers nodes in read order (`preGraphConstruction.c`); the unitig numbering (`readOrderNodeNumbering: false`) uses the ordinal spelling | closed by R7-WP2 (F710-F714): `readOrderNodeNumbering` (default) builds Velvet's graph of the reads | planted single-bubble genomes (fuzz `PlantedBubbles_RemovalRecoversTheErrorFreeGenome`, seed 143009, 240 trials): read-order numbering recovers 240 of 240; the unitig numbering 123 of 240 (the others keep exactly the raw bubble) |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty / null reads | empty `AssemblyResult`; empty graph | ASSUMPTION-2 |
| Read length < k | contributes no k-mers | chop bound is empty (INV-03) [1] |
| `k < 2` | `ArgumentOutOfRangeException` | (k-1)-mer nodes must be non-empty [1] |
| Duplicate reads / overlapping reads | shared k-mers counted once | Velvet [5] |
| Isolated cycle | emitted as one contig starting at its smallest node | BA3M [4] |
| Disconnected graph (coverage gap) | separate contigs | [1][4] |

### 6.2 Limitations

Contigs stop at every branch node, so repeats ≥ k-1, sequencing errors (tips, bubbles) and
heterozygosity fragment the assembly; tips, low-coverage unitigs and bubbles are cleaned (see 4.1), but
a bubble of a different shape than a two-branch bubble is not, and unresolved tangles stay.

## 7. Examples and Related Material

### 7.1 Worked Example

```csharp
var result = SequenceAssembler.AssembleDeBruijn(
    new[] { "AAACCCA" },
    new SequenceAssembler.AssemblyParameters(KmerSize: 3, MinContigLength: 1),
    includeReverseComplement: false);          // single-strand textbook model (BA3M)
// result.Contigs == ["AAA", "AACC", "CCA", "CCC"]
```

`AAACCCA` (Langmead's text example `AAABBBA` with B -> C, because the assembler reads every non-ACGT symbol as A), k = 3. Edges: `AA→AA, AA→AC, AC→CC, CC→CC, CC→CA`. AA (in 2, out 2) and CC
(in 2, out 2) are not 1-in-1-out, AC is. Paths: `AA→AA` (AAA), `AA→AC→CC` (AACC),
`CC→CA` (CCA), `CC→CC` (CCC). Overlapping reads `ATGGCGT`, `GGCGTGCA` (k = 4, single strand) give the single
contig `ATGGCGTGCA`; with the default double-stranded graph `GATTACAGGT` + `TAAGGACCTG` (k = 5) join into `GATTACAGGTCCTTA`, and a read with an `N` (`ACGTNGGTCA`, k = 4) is read as `ACGTAGGTCA`. Rosalind BA3K sample (k-mer multiset `ATG ATG TGT TGG CAT GGA GAT AGA`)
through `FindMaximalNonBranchingPaths(BuildDeBruijnGraph(...))` gives
`AGA ATG ATG CAT GAT TGGA TGT`.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [SequenceAssembler_AssembleDeBruijn_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Alignment/SequenceAssembler_AssembleDeBruijn_Tests.cs)
- Evidence: [ASSEMBLY-DBG-001-Evidence.md](../../../docs/Evidence/ASSEMBLY-DBG-001-Evidence.md)
- Related algorithms: [Overlap_Layout_Consensus](../Assembly/Overlap_Layout_Consensus.md)

## 8. References

1. Langmead B. De Bruijn Graph assembly (lecture notes, Johns Hopkins University). https://www.cs.jhu.edu/~langmea/resources/lecture_notes/assembly_dbg.pdf
2. Jones NC, Pevzner PA. 2004. *An Introduction to Bioinformatics Algorithms*. MIT Press. ISBN 0-262-10106-8 (Theorems 8.1, 8.2).
3. Compeau PEC, Pevzner PA, Tesler G. 2011. How to apply de Bruijn graphs to genome assembly. *Nature Biotechnology* 29(11):987-991. https://doi.org/10.1038/nbt.2023
4. Compeau P, Pevzner P. *Bioinformatics Algorithms: An Active Learning Approach*, ch.3; Rosalind BA3K (Generate Contigs from a Collection of Reads) https://rosalind.info/problems/ba3k/ and BA3M (Generate All Maximal Non-Branching Paths in a Graph) https://rosalind.info/problems/ba3m/
5. Zerbino DR, Birney E. 2008. Velvet: algorithms for de novo short read assembly using de Bruijn graphs. *Genome Research* 18:821-829. https://doi.org/10.1101/gr.074492.107
6. Chikhi R, Limasset A, Medvedev P. 2016. Compacting de Bruijn graphs from sequencing data quickly and in low memory. *Bioinformatics* 32(12):i201-i208 (unitigs = maximal non-branching paths).
7. Velvet 1.2.10 source (dzerbino/velvet): `src/readSet.c` `velvetifySequence` (non-ACGT -> N), `src/tightString.c` `writeNucleotide` (N -> Adenine), `src/kmer.c`. https://github.com/dzerbino/velvet
