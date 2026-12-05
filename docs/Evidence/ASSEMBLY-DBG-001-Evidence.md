# Evidence Artifact: ASSEMBLY-DBG-001

**Test Unit ID:** ASSEMBLY-DBG-001
**Algorithm:** De Bruijn graph genome assembly — graph construction (`BuildDeBruijnGraph`), maximal non-branching paths (`FindMaximalNonBranchingPaths`) and unitig contigs (`AssembleDeBruijn`)
**Date Collected:** 2026-06-13

---

## Online Sources

### Langmead (JHU) — "De Bruijn Graph assembly" lecture notes

**URL:** https://www.cs.jhu.edu/~langmea/resources/lecture_notes/assembly_dbg.pdf
**Accessed:** 2026-06-13
**Authority rank:** 3 (teaching notes by an established author; the notes themselves cite the Jones & Pevzner textbook for the Euler theorems)

**Retrieved by:** WebSearch query `Langmead de Bruijn graph assembly lecture notes k-1-mer node edge Eulerian path ZABCDABEFABY example`, then WebFetch of the PDF; binary PDF extracted locally page-by-page with `pypdf` (`PdfReader(...).pages[i].extract_text()`).

**Key Extracted Points:**

1. **k-mer / (k-1)-mer (p.4-5):** "'k-mer' is a substring of length k." "AAB is a k-mer (k = 3). AA is its left k-1-mer, and AB is its right k-1-mer." The "k-1-mer" refers to a substring of length k-1.
2. **Nodes and edges (p.6-7):** "Take each length-3 input string and split it into two overlapping substrings of length 2. … Let 2-mers be nodes in a new graph. Draw a directed edge from each left 2-mer to corresponding right 2-mer." "An edge corresponds to an overlap (of length k-2) between two k-1 mers. More precisely, it corresponds to a k-mer from the input." Each edge corresponds to exactly one length-k input string.
3. **Multigraph (p.8-9):** Adding "one more B to our input string: AAABBBBA" produces a **multiedge**. "De Bruijn graph is a directed multigraph G(V, E)". "Node's indegree = # incoming edges. Node's outdegree = # outgoing edges."
4. **Eulerian walk definitions (p.10):** "Eulerian walk visits each edge exactly once." "Node is balanced if indegree equals outdegree." "Node is semi-balanced if indegree differs from outdegree by 1." "A directed, connected graph is Eulerian if and only if it has at most 2 semi-balanced nodes and all other nodes are balanced." (Cites "Jones and Pevzner section 8.8".)
5. **Perfect-sequencing graph is Eulerian (p.15):** "With perfect sequencing, this procedure always yields an Eulerian graph." The left-end k-1-mer is semi-balanced with one more outgoing than incoming edge; the right-end k-1-mer is semi-balanced with one more incoming than outgoing; all other nodes are balanced (unless the genome is circular).
6. **Reconstruction by spelling the walk (p.18-19):** the Eulerian walk is a node sequence; the genome is recovered as `superstring = path[0] + ''.join(x[-1] for x in path[1:])` — i.e. emit the first (k-1)-mer in full, then append the **last character** of every subsequent node. Worked example: `DeBruijnGraph(["a_long_long_long_time"], 5)` → walk `['a_lo','_lon','long','ong_','ng_l','g_lo','_lon','long','ong_','ng_l','g_lo','_lon','long','ong_','ng_t','g_ti','_tim','time']`, spelling `a_long_long_long_time`.
7. **`to_every…` example (p.19, p.22):** `DeBruijnGraph(["to_every_thing_turn_turn_turn_there_is_a_season"], 4)` → superstring `to_every_thing_turn_turn_turn_there_is_a_season` (k = 4 reconstructs exactly); at k = 3 it does NOT ("to_every_turn_turn_thing_turn_there_is_a_season") "Due to repeats that are unresolvable at k = 3".
8. **Multiple Eulerian walks (p.21):** graph for `ZABCDABEFABY`, k = 3, has two alternative Eulerian walks; "graph can have multiple Eulerian walks, only one of which corresponds to original superstring"; AB is a repeat joining two edge-disjoint cycles.
9. **Construction implementation (p.16):** `chop(st,k)` yields `st[i:i+k]` for `i in range(0, len(st)-(k-1))`; for each k-mer `km1L, km1R = kmer[:-1], kmer[1:]`; nodes are created on demand and the edge `(nodeL → nodeR)` is appended to a multimap. (Confirms iteration bound and prefix/suffix split.)
10. **Eulerian-walk complexity (p.17):** "For Eulerian graph, Eulerian walk can be found in O(|E|) time. |E| is # edges" (Hierholzer-style recursive procedure).

### Jones & Pevzner (2004) — *An Introduction to Bioinformatics Algorithms*, MIT Press

**URL:** https://eclass.uoa.gr/modules/document/file.php/NURS565/BioinformaticsAlgsBook.pdf (full-text PDF; ISBN 0-262-10106-8)
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed textbook; the primary cited by the Langmead notes for the Euler theorems)

**Retrieved by:** WebSearch query `Jones Pevzner "Introduction to Bioinformatics Algorithms" Eulerian path theorem balanced semi-balanced node de Bruijn section 8.8`, then WebFetch of the PDF; text extracted locally with `pypdf` and grepped for "Theorem", "balanced", "semibalanced".

**Key Extracted Points:**

1. **Euler's theorem — Eulerian cycle (Theorem 8.1):** "A connected graph is Eulerian if and only if each of its vertices is balanced." (A vertex is *balanced* when indegree = outdegree.) The construction proof is implementable "in time linear in the number of edges in the graph."
2. **Eulerian path (Theorem 8.2):** "A connected graph has an Eulerian path if and only if it contains at most two semibalanced vertices and all other vertices are balanced." A vertex v is *semibalanced* if `|indegree(v) − outdegree(v)| = 1`.
3. **Eulerian path → Eulerian cycle reduction (§8.9):** "If a graph has an Eulerian path starting at vertex s and ending at vertex t, then all its vertices are balanced, with the possible exception of s and t, which may be semibalanced." The Eulerian-path problem reduces to the Eulerian-cycle problem; fragment assembly (SBH) reduces to finding an Eulerian path.

### Compeau, Pevzner & Tesler (2011) — "How to apply de Bruijn graphs to genome assembly", Nature Biotechnology

**URL:** https://doi.org/10.1038/nbt.2023 (abstract page https://www.nature.com/articles/nbt.2023; scanned/open-access mirror https://www.cs.umb.edu/~rvetro/vetroBioComp/CancerGenome/Assembly/Compeau2011%20How%20to%20apply%20de%20Bruijn%20graphs%20to%20genome%20assembly.pdf)
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed paper)

**Retrieved by:** WebSearch query `Compeau Pevzner Tesler "How to apply de Bruijn graphs to genome assembly" Nature Biotechnology de Bruijn graph k-mer node edge Eulerian path`; the Nature page and two PDF mirrors were fetched. **Note:** both PDF mirrors are image/scanned (no extractable text layer; `pypdf` returned zero readable characters), so only the publication metadata and abstract obtained via WebSearch/Nature are cited here, not page-level quotes. The de Bruijn / Eulerian-path theory used for behavior is taken from the two text-extractable sources above (Langmead notes and Jones & Pevzner textbook).

**Key Extracted Points:**

1. **Publication identity:** Compeau PEC, Pevzner PA, Tesler G. 2011. "How to apply de Bruijn graphs to genome assembly." *Nature Biotechnology* 29(11):987-991. DOI 10.1038/nbt.2023. (Confirmed via the Nature article page and Semantic Scholar / ResearchGate listings returned by the search.)
2. **Thesis (abstract):** representing reads as a de Bruijn graph (k-mers as edges between (k-1)-mer nodes) "turns the formidable challenge of assembling a contiguous genome from billions of short sequencing reads into a tractable computational problem" — i.e. assembly becomes an Eulerian-path problem (solvable in polynomial time), versus the NP-complete Hamiltonian-path overlap formulation. The paper cites Pevzner, Tang & Waterman (2001) "An Eulerian path approach to DNA fragment assembly", *PNAS*.

---

## Documented Corner Cases and Failure Modes

### From Langmead DBG notes

1. **Multiple Eulerian walks at a repeat (p.21):** a (k-1)-mer that occurs more than once (a repeat ≥ k-1) becomes a shared node joining edge-disjoint cycles; several Eulerian walks exist, only one of which is the true genome. The reconstruction is therefore not guaranteed unique when a repeat is unresolvable at the chosen k.
2. **Repeat unresolvable at small k (p.22):** the same input reconstructs correctly at k = 4 but incorrectly at k = 3. Increasing k can resolve repeats shorter than k-1.
3. **Gaps in coverage → disconnected graph (p.24-25):** omitting a k-mer (`ong_t`) splits the graph; "Connected components are individually Eulerian, overall graph is not." Assembly then yields multiple contigs.
4. **Coverage differences → non-Eulerian (p.26):** an extra copy of a k-mer creates 4 semi-balanced nodes, so the graph is no longer Eulerian (Theorem 8.2 violated).
5. **Sequencing errors → non-Eulerian / disconnected (p.27):** an error turning `long_` into `lxng_` makes the largest component non-Eulerian.
6. **Eulerian framing is appealing but not practical at scale (p.28):** uneven coverage, errors and repeats make real graphs non-Eulerian; the De Bruijn Superwalk Problem is NP-hard (cites Medvedev et al. 2007; Kingsford et al. 2010).

### From Jones & Pevzner

1. **Existence preconditions (Theorems 8.1/8.2):** an Eulerian walk exists only if the graph is connected and has at most two semibalanced vertices, all others balanced. Disconnected or unbalanced graphs have no single Eulerian walk.

---

## Test Datasets

### Dataset: AAABBBA de Bruijn graph, k = 3 (Langmead DBG p.5-11)

**Source:** Langmead, "De Bruijn Graph assembly", p.5-11; node/edge set re-derived from the prefix/suffix split and confirmed computationally (`pypdf`-extracted procedure on p.16 reimplemented in Python).

The 3-mers of `AAABBBA` are `AAA, AAB, ABB, BBB, BBA`. Splitting each into left/right 2-mers gives nodes `{AA, AB, BB, BA}` and directed multigraph edges:

| Edge (k-mer) | Left node (prefix) | Right node (suffix) |
|--------------|--------------------|---------------------|
| AAA | AA | AA |
| AAB | AA | AB |
| ABB | AB | BB |
| BBB | BB | BB |
| BBA | BB | BA |

Degrees: AA in 1 / out 2 (semi-balanced, source), BA in 1 / out 0 (semi-balanced, sink), AB in 1 / out 1 (balanced), BB in 2 / out 2 (balanced). Exactly two semi-balanced nodes ⇒ Eulerian (Theorem 8.2). Eulerian walk `AA → AA → AB → BB → BB → BA` (Langmead p.11). Spelling the walk recovers `AAABBBA` (length 7).

### Dataset: a_long_long_long_time, k = 5 (Langmead DBG p.12-18)

**Source:** Langmead DBG p.18 — printed Eulerian-walk output of `DeBruijnGraph(["a_long_long_long_time"], 5)`.

| Input | k | Reconstructed superstring |
|-------|---|---------------------------|
| `a_long_long_long_time` | 5 | `a_long_long_long_time` (verbatim) |

The walk is 18 nodes long; spelling it (`path[0]` then last char of each subsequent node) reproduces the 21-character input. Verified computationally with a Hierholzer Eulerian-walk reimplementation (matches the published output exactly).

### Dataset: to_every_thing_turn_turn_turn_there_is_a_season, k = 4 vs k = 3 (Langmead DBG p.19, p.22)

**Source:** Langmead DBG p.19, p.22 — printed outputs.

| k | Reconstruction |
|---|----------------|
| 4 | `to_every_thing_turn_turn_turn_there_is_a_season` (correct) |
| 3 | `to_every_turn_turn_thing_turn_there_is_a_season` (mis-ordered by the `turn` repeat) |

Demonstrates that increasing k resolves a repeat unresolvable at smaller k. Verified computationally for k = 4.

### Dataset: ATGGCGTGCA, k = 4 (DNA exact-reconstruction smoke case)

**Source:** derived directly from the construction + spelling rule (Langmead p.6-7, p.18); a repeat-free DNA string whose unique Eulerian path reconstructs it.

| Input | k | Reconstruction |
|-------|---|----------------|
| `ATGGCGTGCA` | 4 | `ATGGCGTGCA` |

All 7 of its 4-mers are distinct and no 3-mer repeats, so the Eulerian path is unique. Verified computationally.

---

## Assumptions

1. **ASSUMPTION: single-read tie-break / walk selection among multiple Eulerian walks.** When the graph admits more than one Eulerian walk (repeat ≥ k-1, Langmead p.21), the sources do not prescribe which walk a deterministic implementation must emit — they only state the true genome is one of them. Tests therefore assert exact reconstruction ONLY on inputs whose Eulerian walk is unique (no (k-1)-mer repeats: `AAABBBA`, `a_long_long_long_time` at k=5, `to_every…` at k=4, `ATGGCGTGCA` at k=4). Non-unique inputs are asserted only on source-guaranteed invariants (e.g. each input k-mer is spelled by some contig; total reconstructed length over all contigs equals the sum over edges), not on a specific walk.
2. **ASSUMPTION: empty / null read set → empty result.** No source specifies behavior for an empty read collection; the repository returns an empty `AssemblyResult`. Treated as the trivial identity edge case (mirrors `AssembleOLC`).
3. **ASSUMPTION: reads shorter than k contribute no k-mers.** Per the `chop` bound `range(0, len(st)-(k-1))` (Langmead p.16), a read of length < k yields zero k-mers and is silently skipped; this follows directly from the construction rule and is not a separate modelling choice.

---

## Recommendations for Test Coverage

1. **MUST Test:** `BuildDeBruijnGraph(["AAABBBA"], 3)` yields nodes `{AA,AB,BB,BA}` and exactly the 5 directed edges `AA→AA, AA→AB, AB→BB, BB→BB, BB→BA` (multigraph; BB→BB present once) — Evidence: Langmead DBG p.5-11.
2. **MUST Test:** `AssembleDeBruijn` on the 3-mers of `AAABBBA` (k=3) reconstructs a single contig `AAABBBA` — Evidence: Langmead DBG p.11 Eulerian walk.
3. **MUST Test:** `AssembleDeBruijn` on the 5-mers of `a_long_long_long_time` (k=5) reconstructs `a_long_long_long_time` — Evidence: Langmead DBG p.18.
4. **MUST Test:** `AssembleDeBruijn` on the 4-mers of `to_every_thing_turn_turn_turn_there_is_a_season` (k=4) reconstructs the input exactly — Evidence: Langmead DBG p.19/p.22.
5. **MUST Test:** `BuildDeBruijnGraph` produces a multiedge for `AAABBBBA` (k=3): node BB has two outgoing edges to BB and BA, and an extra BB→BB self-loop appears once more than in `AAABBBA` — Evidence: Langmead DBG p.8.
6. **SHOULD Test:** a read shorter than k yields no k-mers / empty graph — Rationale: `chop` bound (Langmead p.16); ASSUMPTION-3.
7. **SHOULD Test:** empty and null read sets return an empty `AssemblyResult` — Rationale: ASSUMPTION-2 (mirrors OLC).
8. **SHOULD Test (invariant):** each distinct input k-mer corresponds to exactly one graph edge; |edges| over all nodes equals the total number of k-mers chopped from the reads — Evidence: Langmead p.7 ("each edge corresponds to a length-k input string").
9. **COULD Test (property, O(n·k)):** for a unique-walk DNA input, every input read is a substring of the single reconstructed contig and the contig length equals (#distinct (k-1)-nodes on the path) — Rationale: spelling rule (Langmead p.18).
10. **COULD Test:** the graph for an input with a repeated (k-1)-mer (`to_every…`, k=3) contains a branch node (out-degree ≥ 2), the structural cause of multiple Eulerian walks and unresolvable repeats — Evidence: Langmead DBG p.21-22. (Note: the *specific* mis-reconstruction printed by Langmead's `eulerianWalkOrCycle` depends on an arbitrary walk choice; under this library's deterministic Hierholzer walk the k=3 input may still be recovered, so the test asserts the documented branching structure, not a specific wrong string — see ASSUMPTION-1.)

---

## References

1. Langmead B. De Bruijn Graph assembly (lecture notes, Johns Hopkins University). https://www.cs.jhu.edu/~langmea/resources/lecture_notes/assembly_dbg.pdf
2. Jones NC, Pevzner PA. 2004. *An Introduction to Bioinformatics Algorithms*. MIT Press. ISBN 0-262-10106-8. (Theorems 8.1, 8.2; §8.8-8.9.) Full text: https://eclass.uoa.gr/modules/document/file.php/NURS565/BioinformaticsAlgsBook.pdf
3. Compeau PEC, Pevzner PA, Tesler G. 2011. How to apply de Bruijn graphs to genome assembly. *Nature Biotechnology* 29(11):987-991. https://doi.org/10.1038/nbt.2023
4. Pevzner PA, Tang H, Waterman MS. 2001. An Eulerian path approach to DNA fragment assembly. *PNAS* 98(17):9748-9753. https://doi.org/10.1073/pnas.171285098 (cited by [3]; identified via the search of [3]).

---

## Re-validation 2026-11-25 (review campaign B10) — contig definition

The 2026-06 version spelled ONE Eulerian walk per weakly-connected component of the k-mer
multigraph built from every read occurrence. That is the String Reconstruction model for a
perfect single-copy k-mer composition; on read data it is wrong (findings F-DBG-1/2 in the
B10 report). Sources opened in this session:

### Compeau & Pevzner, *Bioinformatics Algorithms* ch.3 — Rosalind BA3K / BA3M (rank 1, textbook problem set)

**URLs:** https://rosalind.info/problems/ba3k/ , https://rosalind.info/problems/ba3m/ (fetched with a
neutral User-Agent, HTML text extracted locally).

1. BA3K: "most assemblies still have gaps in k-mer coverage, causing the de Bruijn graph to have
   missing edges, and so the search for an Eulerian path fails. In this case, biologists often settle
   on assembling contigs ... A path in a graph is called non-branching if in(v) = out(v) = 1 for each
   intermediate node v ... A maximal non-branching path is a non-branching path that cannot be extended
   ... contigs correspond to strings spelled by maximal non-branching paths in the de Bruijn graph."
   Sample: k-mers `ATG ATG TGT TGG CAT GGA GAT AGA` → `AGA ATG CAT GAT TGGA TGT`.
2. BA3M: "the definition from the main text does not handle the special case when Graph has a
   connected component that is an isolated cycle"; pseudocode MaximalNonBranchingPaths (iterate all
   non-1-in-1-out nodes with out(v) > 0, extend each out-edge through 1-in-1-out nodes, then add every
   isolated cycle). Sample `1->2, 2->3, 3->4,5, 6->7, 7->6` → `1->2->3`, `3->4`, `3->5`, `7->6->7`.

### Zerbino & Birney (2008), Velvet, Genome Res 18:821-829 (rank 1, primary paper)

**URL:** https://www.cs.utexas.edu/~tandy/velvet.pdf (PDF, text extracted with pypdf). DOI 10.1101/gr.074492.107.

1. Introduction: "The fundamental data structure in the de Bruijn graph is based on k-mers, not reads,
   thus high redundancy is naturally handled by the graph without affecting the number of nodes."
2. Construction: "For each k-mer observed in the set of reads, the hash table records the ID of the
   first read encountered containing that k-mer ... Each k-mer is recorded simultaneously to its
   reverse complement. To ensure that each k-mer cannot be its own reverse complement, k must be odd."
   Reads traversing an existing arc increment it ("creating a new directed arc or incrementing an
   existing one") — coverage is a weight, not a parallel edge.
3. Structure: each node has a twin node of reverse-complement k-mers, "This ensures that overlaps
   between reads from opposite strands are taken into account."
4. Simplification: "Whenever a node A has only one outgoing arc that points to another node B that has
   only one ingoing arc, the two nodes (and their twins) are merged. Iteratively, chains of blocks are
   collapsed into single blocks." (= maximal non-branching paths.)

### Unitig definition (BCALM 2) — via WebSearch snippets only

Chikhi, Limasset & Medvedev (2016), Bioinformatics 32(12):i201 — "BCALM 2 outputs the set of unitigs of
the de Bruijn graph"; a unitig is a path whose inner nodes have in/out-degree 1, maximal when it cannot
be extended; the set of maximal unitigs is unique and forms a node decomposition. (Snippets from the
BCALM README / Cuttlefish 2 paper; full text not opened.)

### Reference implementations (oracles) and numbers

`dbg_oracle.py` (listed below): (A) the BA3M pseudocode verbatim over `DeBruijn(sorted distinct
k-mers)`; (B) Velvet's node-centric merge rule over the k-mer node graph — independent code paths.
A reproduces both Rosalind samples exactly; A and B agree on every case (cycles up to rotation):

| Reads | k | Contigs (A = B) |
|---|---|---|
| `AAABBBA` | 3 | `AAA, AABB, BBA, BBB` |
| `a_long_long_long_time` | 5 | `A_LON, ONG_LON, ONG_TIME, _LONG_` |
| `to_every_thing_turn_turn_turn_there_is_a_season` | 4 | `N_TH, N_TU, TO_EVERY_TH, _THERE_IS_A_SEASON, _THING_TU, _TURN_T` |
| `ATGGCGTGCA` | 4 | `ATGGCGTGCA` |
| `ATGGCGT, GGCGTGCA` | 4 | `ATGGCGTGCA` (pre-fix code: `ATGGCGGTTGCA`) |
| `ACGT, ACGT` | 3 | `ACGT` (pre-fix: `ACGGTT`) |
| `AAABBB, AABBBC` | 3 | `AAA, AABB, BBB, BBC` (pre-fix: `AAABBBBBBC`) |
| `ACGTACGTACGT, ACGTACGTTTTT` | 5 | `ACGTACGT, ACGTTTT, TTTTT` |
| `ACGTTACG` | 4 | `ACGTTACG` (isolated cycle) |
| `ACACACACACACAC` ×30 | 4 | `ACACA` (isolated 2-cycle) |
| `ATGGCGTGCA, GATTACAGGTC` | 4 | `ATGGCGTGCA, GATTACAGGTC` |
| `GATTACAGGT, TAAGGACCTG` | 5 | forward `GATTACAGGT, TAAGGACCTG`; with reverse complements `GATTACAGGTCCTTA` |
| 120-bp genome reads [0,80) + [50,120) | 31 | the genome (default parameters) |

Pre-fix values from a Python emulation of the removed Hierholzer-per-component code.

Oracle source (Python 3, stdlib only; the reverse-complement mode adds `revc(x)` for every k-mer
and keeps one contig per {U, revc(U)} pair):

```python
"""Independent oracles for ASSEMBLY-DBG-001.
A: Compeau & Pevzner BA3M MaximalNonBranchingPaths pseudocode, verbatim, over DeBruijn(Patterns).
B: Velvet-style node-centric compaction (Zerbino & Birney 2008 'Simplification': merge A->B when
   A has one outgoing arc and B one ingoing arc), over the distinct k-mer set.
"""
import sys
from collections import defaultdict

def debruijn(patterns):
    g = defaultdict(list)
    for p in patterns:
        g[p[:-1]].append(p[1:])
    return g

def mnbp(g):
    indeg = defaultdict(int); outdeg = defaultdict(int); nodes = set(g)
    for v, ws in g.items():
        outdeg[v] += len(ws)
        for w in ws:
            indeg[w] += 1; nodes.add(w)
    one = lambda v: indeg[v] == 1 and outdeg[v] == 1
    paths = []; used = set()
    for v in sorted(nodes):
        if not one(v) and outdeg[v] > 0:
            for i, w in enumerate(g[v]):
                path = [v, w]; used.add((v, i))
                while one(w):
                    used.add((w, 0)); u = g[w][0]; path.append(u); w = u
                paths.append(path)
    # isolated cycles
    for v in sorted(nodes):
        if one(v) and (v, 0) not in used:
            cyc = [v]; w = v
            while True:
                used.add((w, 0)); w = g[w][0]; cyc.append(w)
                if w == v: break
            paths.append(cyc)
    return paths

def spell(path):
    return path[0] + ''.join(n[-1] for n in path[1:])

def kmer_set(reads, k, rc=False):
    s = set()
    for r in reads:
        r = r.upper()
        for i in range(len(r) - k + 1):
            s.add(r[i:i+k])
    if rc:
        s |= {revc(x) for x in s}
    return s

COMP = str.maketrans('ACGT', 'TGCA')
def revc(x): return x.translate(COMP)[::-1]

def contigs_A(reads, k, rc=False):
    ks = sorted(kmer_set(reads, k, rc))
    return [spell(p) for p in mnbp(debruijn(ks))]

def contigs_B(reads, k, rc=False):
    """Velvet node-centric: nodes = k-mers; arc x->y iff x[1:]==y[:-1]. Merge chains."""
    ks = kmer_set(reads, k, rc)
    succ = {x: [x[1:] + c for c in sorted({y[-1] for y in ks if y[:-1] == x[1:]})] for x in ks}
    pred = defaultdict(list)
    for x, ys in succ.items():
        for y in ys: pred[y].append(x)
    def mergeable(a, b):  # a has one outgoing arc to b, b has one ingoing arc
        return len(succ[a]) == 1 and succ[a][0] == b and len(pred[b]) == 1
    seen = set(); out = []
    for x in sorted(ks):
        if x in seen: continue
        # walk back to chain start
        s = x; guard = set([s])
        while len(pred[s]) == 1 and mergeable(pred[s][0], s) and pred[s][0] not in guard:
            s = pred[s][0]; guard.add(s)
        chain = [s]; seen.add(s); c = s
        while mergeable(c, succ[c][0] if len(succ[c]) == 1 else None) if len(succ[c]) == 1 else False:
            n = succ[c][0]
            if n in seen: break
            chain.append(n); seen.add(n); c = n
        out.append(chain[0] + ''.join(y[-1] for y in chain[1:]))
    return out
```

**Multiplicity decision:** `BuildDeBruijnGraph` / `FindMaximalNonBranchingPaths` keep the textbook
multigraph (BA3K sample reproduced with ATG twice); `AssembleDeBruijn` uses distinct k-mers (Velvet 1-2),
since read redundancy is not genomic multiplicity.

## Change History

- **2026-06-13**: Initial documentation.
- **2026-11-25**: B10 re-validation — contigs = maximal non-branching paths over distinct k-mers (Rosalind BA3K/BA3M, Velvet); reverse-complement option; Python oracles.

## R1-WP1 addendum (2026-11-25): ASCII fold (A15-7)

Sources opened: `docs/Evidence/ASSEMBLY-CONSENSUS-001-Evidence.md` (Biopython 1.85 `dumb_consensus`, EMBOSS `cons`/`merger`, ABySS `createConsensus` already cited), B01 F21 / B02 `Infrastructure/SequenceCase.ToUpperAscii` XML remarks (U+017F must stay invalid; EMBOSS pepstats skips it). Reference numbers: the expected values in `SequenceAssembler_AsciiFold_Tests` are hand-derived from those rules (quality 2/11 vs 3/11 for the merger case; 2/3 vs threshold 0.7 for the consensus case); the refactor itself was checked by a differential test (old vs new, 20,000 random alignments for `GenerateDumbConsensus`; bit-identical outputs).

## R1-WP4 addendum (2026-11-25): double-strand default (A2-4) and non-ACGT rule (A2-5)

Sources opened in this session (fetched from raw.githubusercontent.com with a neutral User-Agent):

- Velvet (dzerbino/velvet, master = 1.2.10) `src/readSet.c` `velvetifySequence`: `A/a -> 'A'`, `C/c -> 'C'`, `G/g -> 'G'`, `T/t -> 'T'`, `default: str[i] = 'N'`; `reverseComplementSequence` comment: "As in velvetifySequence(), anything unusual ends up as 'A'".
- Velvet `src/tightString.c` `writeNucleotide`: `case 'N': nucleotideNum = Adenine;` (and the `default:` branch is Adenine as well). So every non-ACGT symbol, either case, is stored as A and k-mers are taken on the stored 2-bit bases.
- Zerbino & Birney 2008 (already cited above): "Each k-mer is recorded simultaneously to its reverse complement" — Velvet has no single-strand mode.

Decisions: `AssembleDeBruijn(reads, parameters)` and the MCP `assemble_de_bruijn` default to `includeReverseComplement = true`; `false` stays reachable and is what the Rosalind BA3K/BA3M tests use. Reads are folded (upper-case, non-ACGT -> A) before k-mers are taken; `AssembledReads` is counted on the folded reads (Velvet `usedReads`, either strand when double-stranded). `BuildDeBruijnGraph` / `FindMaximalNonBranchingPaths` stay alphabet-agnostic (textbook primitives; the Langmead/Rosalind text examples are asserted through them).

Reference numbers (`wp4_oracle.py`, Velvet-rule oracle = fold, distinct k-mers, closure under reverse complement, unitigs by BA3M and by Velvet's node-centric merge, pair reported once as the ordinally smaller string):

| Reads | k | strand | Contigs |
|---|---|---|---|
| `GATTACAGGT, TAAGGACCTG` | 5 | both | `GATTACAGGTCCTTA` |
| `ATGGCGTGCA` | 5 | both | `ATGGCGTGCACGCCAT` (palindromic TGCA joins the strand with its reverse complement; equals own revcomp) |
| `ATGGCGT, GGCGTGCA` | 5 | both | `ATGGCGTGCACGCCAT` |
| `ACGTACGTACGT, ACGTACGTTTTT` | 5 | both | `AAAAA, AAAACGT, ACGTACGT` |
| `ACGTNGGTCA` | 4 | single | `ACGTAGGTCA` (N -> A) |
| `ACGTRYGGTCAU` | 5 | single | `ACGTAAGGTCAA` |
| `AAGCTTCCGANNGGATC` | 5 | single | `AAGCTTCCGAAAGGATC` |
| `acgtnGGTCA, ACGTAGGTCA` | 5 | single | `ACGTAGGTCA` (2 reads assembled) |
| `GATTACAGGTC, ATGGCGTGCAATC` | 5 | both | `ATGGCGTGCA, GACCTGTAATC, GATTGCA` (2 reads assembled) |

Isolated cycles: BA3M spells a cycle from its smallest node while the reverse-complement cycle of a double-strand graph is spelled from another start, so cycles are compared as rotation classes of the word (and its reverse complement) in the harness (e.g. reads `TTCTTC`, k = 3: one cycle reported).

Harness: `tools/review/oracles/B10/wp4_oracle.py OUT.json 1500 SEED` writes cases with the expected values; a small console project (project references to Seqeron.Genomics.Alignment/Chromosome, scratch only) runs the C# side on the same JSON and `compare_wp4.py` compares. Seeds 20261125, 7, 8, 9, 10, 11, 12 (~7125 cases each: 1500 DBG, 375 CORRECT, 1500 STATS/GAPS, 1500 auN/auNG, 1500 BWA trim, 750 scaffold): all identical.

## R1-WP5 addendum (2026-12-02): Velvet tip clipping (A2-2) and coverage cut-off (A2-1)

### Sources actually opened
- Velvet 1.2.10 (github.com/dzerbino/velvet, fetched with a neutral User-Agent): `src/run2.c` (pipeline order: `concatenatePreGraph_pg` -> `clipTips_pg` unless `-conserve_long` -> `correctGraph` [Tour Bus, then `clipTipsHard`] -> `estimated_cov` -> `removeLowCoverageNodesAndDenounceDubiousReads` -> `clipTipsHard`; `-cov_cutoff <floating-point|auto>`, no default cut-off: the log warns "NO COVERAGE CUTOFF PROVIDED"; `auto` = `estimated_cov / 2`), `src/concatenatedPreGraph.c` (`isEligibleTip`, `clipTips_pg`: cut-off `2 * wordLength`, `totalLength >= cutoff` is not a tip, isolated snippet is a tip, joined tips are not, arc multiplicity 1 or a strict minority is a tip), `src/correctedGraph.c` (`getTipLength`, `clipTipsHard`), `src/graphStats.c` (`removeLowCoverageNodesAndDenounceDubiousReads`: two passes with `concatenateGraph` between; `getTotalCoverage(node) / getNodeLength(node)` is a division of two `Coordinate` (int64) values, i.e. an **integer quotient**, compared with the double cut-off; `estimated_cov`: length-weighted median of `total / (double) length`, `halfTotalLength` integer-halved).
- Zerbino & Birney 2008 (tip clipping "tips shorter than 2k", coverage cut-off on node coverage = total k-mer multiplicity / length).
- Not done: building the Velvet binaries for an end-to-end run was refused by the sandbox (auto-mode classifier), so the oracle below is a literal transcription of the five C functions, not a run of velvetg.

### Decisions
- Default: Velvet runs the tip clipping always (`clipTips_pg` + `clipTipsHard`), so `clipTips = true` is the default with `false` as the textbook opt-out; the coverage cut-off is unset by default in Velvet, so it is off by default here (`coverageCutoff = 0`, `autoCoverageCutoff = false`).
- Node = unitig (length = number of k-mers, coverage = number of k-mer occurrences in the reads, both strands for a twin), arc = (k-1)-overlap between unitigs with multiplicity = occurrences of its (k+1)-mer. Deviation: Velvet creates arcs only between read-consecutive k-mers (kept as Deviation 7 in the algorithm doc).
- A unitig that is its own reverse complement is split into twin nodes joined by a hairpin arc (Velvet `concatenatePreGraph_pg` never merges across one).

### Oracle and numbers
`tools/review/oracles/B10/wp5_oracle.py` (literal transcription; reuses `wp4_oracle.py` for the BA3M / Velvet unitig and canonical-pair rules). Random reads and planted-error genomes (k in {3,5,7,9}, both strand models, clip on/off, cut-off in {0,1.5,2,2.5,3,4.5}, auto on/off, minContig in {1,k,2k}); C# `AssembleDeBruijn` against the oracle (contigs, cycle classes, `AssembledReads`): seed 9091 400/400, seed 31 500/500, seed 20260525 500/500 identical. 15 oracle cases are frozen in `AssembleDeBruijn_Cleaning_MatchesVelvetOracle`. Hand-derived checks: integer quotient 7/2 = 3 (cut-off 3.5 removes, 3 keeps); weighted median (lengths 11/2/2, coverage 3/1/1 -> 3, cut-off 1.5) vs unweighted (1 -> 0.5); tip of exactly 2k k-mers is not clipped (`length >= cutoff`).
Ground truth (planted errors): a repeat-free genome tiled by duplicated error-free reads in random orientation plus one substitution read per tile creates one-k-mer tips of multiplicity 1; default clipping returns exactly the error-free genome in all generated trials (fuzz test, 300 trials, > 100 qualifying).

## R1-WP14 addendum (2026-12-03): Velvet Tour Bus bubble removal (A2-3)

### Sources actually opened
- Velvet 1.2.10 (github.com/dzerbino/velvet, raw.githubusercontent.com, neutral User-Agent): `src/correctedGraph.c` (`correctGraph`, `determineEligibleStartingPoints`, `nextStartingPoint`, `tourBus`, `tourBusNode`, `tourBusArc`, `isPreviousToNode`, `comparePaths`, `extractSequence`, `compareSequences`, `mapSlowOntoFast`, `cleanUpRedundancy`, `remapNodeOntoNeighbour`, `remapBackOfNodeOntoNeighbour`, `transferNodeData`, `updateNodeStatus`, `setMaxReadLength/MaxGaps/MaxDivergence`; globals `MAXREADLENGTH = 100`, `MAXNODELENGTH = 2 * MAXREADLENGTH`, `MAXDIVERGENCE = 0.2`, `MAXGAPS = 3`), `src/run2.c` (usage text `-max_branch_length` default 100, `-max_divergence` default 0.2, `-max_gap_count` default 3; `correctGraph` is called unconditionally after `clipTips_pg`, then `clipTipsHard`, the cut-off, `clipTipsHard`), `src/graph.c` (`appendNodeSequence`: a node contributes its first `length` bases; `reduceNode`), `src/fib.c`/`src/dfib.c` (Fibonacci heap, to decide whether the tie order is reproducible).
- Zerbino & Birney 2008, "Error removal" (bubbles merged by Tour Bus, "the path with the highest coverage is kept").
- Not done: building the Velvet binaries for an end-to-end run was refused by the sandbox in earlier work packages and is not retried; the oracle is a Python transcription of the cited functions, not a run of velvetg.

### Decisions
- Default: Velvet has no switch, `correctGraph` always runs, so `removeBubbles = true` is the default (`false` = textbook opt-out). Order: `clipTips_pg` -> Tour Bus -> `clipTipsHard` -> cut-off -> `clipTipsHard`.
- `compareSequences` is an LCS (match 1, mismatch 0, gap 0) with `maxScore < maxLength - MAXGAPS` and `1 - maxScore / maxLength > MAXDIVERGENCE` as the failure tests, `extractSequence` fails above `MAXREADLENGTH`: all literal. The fast path is the one of lower Dijkstra time (arc time = origin length / multiplicity), i.e. the higher-multiplicity path.
- Merge: slow nodes of equal aligned length are remapped onto the fast node (coverage and path-arc multiplicity added: `remapNodeArcsOntoNeighbour`, `incrementVirtualCoverage`); the Dijkstra state (times, predecessor, heap entry, active and starting node) moves with the node (`transferNodeData`, `remapNodeTimesOntoNeighbour`). Deviations 9-12 of the algorithm doc: unequal aligned lengths drop the slow node (Velvet splits it and keeps the slow tail; the fast sequence survives in Velvet in both branches), palindromic bubbles untouched, heap ties by spelling (Velvet's Fibonacci-heap order follows its node numbering = read order, not reproducible), single-strand model has forward starting points only.

### Oracle and numbers
`tools/review/oracles/B10/wp14_oracle.py` (transcription in the bidirected unitig model of `wp5_oracle.py`, which it reuses). Random cases: 65 % planted SNP bubbles (genome plus a variant haplotype with 1-3 substitutions at lower depth, k in {5,7,9,11}), 20 % planted tips, 15 % random reads; both strand models, clip on/off, cut-off, `maxBubbleLength` in {100, 30}, divergence in {0.2, 0.05, 0.5}, gaps in {3, 0, 5}. C# `AssembleDeBruijn` against the oracle (contigs, cycle classes, `AssembledReads`): seeds 1 (60 cases), 11, 22, 20260526 (400 each) 1260/1260 identical; control with `removeBubbles: false` against the oracle without tour bus 1200/1200; the tour bus changes the contigs in 103, 92 and 102 of the 400 cases of the three seeds. 8 oracle cases are frozen in `AssembleDeBruijn_BubbleRemoval_MatchesVelvetOracle`.
Hand-derived checks (k = 7, genome G of 60 nt, one SNP): the compared paths are 7 + 24 = 31 bp with LCS 30, so `maxBubbleLength` 30 keeps and 31 removes the bubble, divergence 1/31 = 0.0323 (0.03 keeps, 0.04 removes), `maxBubbleGaps` 0 keeps and 1 removes; three substitutions give LCS 28 of 31: removed with gaps 3, kept with 2.
Ground truth (error-free genome of 200-400 nt, 20x coverage in 60-nt reads of both orientations plus a variant haplotype at 1-5x with 1/2/3 substitutions, k in {15,17,21}, 200 genomes): genome recovered as the single contig with / without the tour bus: 40 / 29 of 68 (1 substitution), 39 / 21 of 68 (2), 36 / 15 of 64 (3); mean contigs 2.24 / 2.63, 2.15 / 2.59, 2.31 / 2.83. The remainder is variant reads that end inside the bubble (partial branches longer than 2k, not bubbles) and Velvet's start-order effect (a bubble is only compared when the walk reaches its destination unvisited). Fuzz test `AssembleDeBruijn_PlantedBubbles_RemovalRecoversTheErrorFreeGenome` (anchor read makes the arc into the bubble the heaviest, so the walk starts upstream; flanks >= 2k; precondition: the uncleaned graph is exactly flank, two branches, flank): exact recovery in every qualifying trial (> 100 of 300).

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

New wrappers `build_de_bruijn_graph` (`SequenceAssembler.BuildDeBruijnGraph`) and `find_maximal_non_branching_paths` (`FindMaximalNonBranchingPaths`) expose the textbook BA3K/BA3M graph layer that `assemble_de_bruijn` builds on. Values asserted through the wrappers are the sourced core values: Langmead DBG k = 3 graph of AAABBBA (AA->AA,AB; AB->BB; BB->BB,BA); Rosalind BA3M sample (1->2->3, 3->4, 3->5, 6->7->6); Rosalind BA3K sample (contigs AGA ATG CAT GAT TGGA TGT via build then find). The wrapper rejects a node listed twice (a dictionary key cannot repeat).

## R1-WP30 (A18-1) hand-derived exact values replacing weak assertions

No new external source was opened; values are derived by hand from already-recorded rules and match the library output.
- `AssembleDeBruijn(["ACGTACGTACGT","ACGTACGTTTTT"], k=5)`: Rosalind BA3M maximal non-branching paths on the 4-mer-node graph = {ACGTACGT, ACGTTTT, TTTTT}; strand-merged output {ACGTACGT, AAAACGT, AAAAA}.
- `CalculateCoverage("ACGTACGTACGT", {ACGTACGT, CGTACGTA}, 5)` (leftmost placement) = 1,2,2,2,2,2,2,2,1,0,0,0.
- QC (windows 500/step 250; DUST per Morgulis 2006): N^200 inside 1200 bp -> max N fraction 200/500 = 0.4; (CAG)^200 -> 199 copies of the first 6-mer frame; A^600 -> DUST C(598,2)/597 = 299; trailing window 100/350.

## R1-WP27b addendum (2026-12-04): iterative multi-k assembly (A2-6b)

Sources actually opened (text, `raw.githubusercontent.com/loneknightpy/idba/master`): `src/release/idba_ud.cpp` (main loop: `mink` -> `maxk` by `step`; first k `BuildHashGraph`, later `Iterate(old, new)`; defaults min_count 2 / min_support 1), `src/assembly/assembly_utility.cpp` (`IterateHashGraph`: contigs of the previous k re-assembled, `old_hash_graph` = k'-mers of the first and last `min(new_k, |c|)` bases, reads' k-mers inserted by `InsertIterativeKmers` when `count >= new_k - old_k + 1` consecutive k'-mers are in `old_hash_graph`, `RefreshVertices(min_support)`, then `InsertUncountKmers(old_contigs)`, `InsertExistKmers` (edges only)). Velvet `pebble.c` / `roadmap.c` were NOT opened, SPAdes' iteration was not opened (no source text read): neither is implemented.
Implementation `AssembleDeBruijnMultiK` (new `SequenceAssembler.MultiK.cs`): the k-mer-set rule above with the library's implicit-edge graph (edge = distinct k-mer), unitigs by `FindMaximalNonBranchingPaths`; k₁ = `AssembleDeBruijn` (its cleaning options only there). Single k = `AssembleDeBruijn` exactly.
Oracle `tools/review/oracles/B10/multik_oracle.py` (independent node-centric transcription of the same rules; cases with isolated cycles skipped): 60 cases (repeat 12-22 bases, reads 36-60, coverage 6-15x, 5 % substitutions, both strands, k series 2-4 sizes, min_support 1/2, min length 0/40, single/double strand) embedded (`TestData/Assembly/multik_dbg_oracle.jsonl`): C# identical in 60/60; 59/60 differ from the first-k assembly, so the iteration is exercised.
Not modelled, with the exact missing piece: IDBA's read alignment/correction (`CorrectReads`, needs `hash_aligner`), local assembly with insert-size paired reads (`LocalAssembler`, needs a read-pair library), the hash graph's read-adjacency edges (differs from implicit overlap edges only where a (k-1)-overlap is not read-supported), later-iteration coverage cleaning (`IterateLocalCoverage`, `RemoveTips`). Velvet Pebble/Rock Band read-pair resolution: remains DOABLE (open `pebble.c`, `roadmap.c`, `readSet`/`readToNode` structures of Velvet 1.2.10; not started for time).

## R1-WP31 addendum (2026-12-04): Velvet Pebble read-pair repeat resolution (A2-6c)

Sources actually opened (text, `raw.githubusercontent.com/dzerbino/velvet/master/src/`, neutral UA): `run2.c` (pipeline: `readCoherentGraph` -> `createReadPairingArray` -> `exploitShortReadPairs`; `-exp_cov`, `-min_pair_count`, `-paired_exp_fraction`, `-scaffolding` default yes), `readCoherentGraph.c` (`isUniqueSolexa`: `LONG_NODE_CUTOFF 50`, `PROBABILITY_CUTOFF 5`, `LN2 0.693147`, `probability = LN2/2 + L/(2E)*(E^2 - d^2/2)`), `scaffold.c` (`projectFromReadPair`: `distance = insert + (position - offset - L/2)` per mate with known position, else `variance += L^2/16`; drop when `distance - La/2 - Lb/2 < -6 sigma`, clamp to `La/2 + Lb/2`; `createConnection` unique-destination twin, `readjustConnection` variance-weighted mean with single-precision storage; `expectedNumberOfConnections` normal-integral model, `testConnection` / `removeUnreliableConnections`: `paired + direct >= 5` and `paired >= expected * 0.1`; `UNRELIABLE_CONNECTION_CUTOFF`), `shortReadPairs.c` (`markInterestingNodes`, `integrateDerivativeDistances`, `pathIsClear` incl. `maxRepeat` loop detection and mis-assembly test, `pushNeighbours`, `findOppositeNode`, `expandLongNode(s)`, `exploitShortReadPairs`), `readSet.c` (mate pairing). Note: the Makefile shows no `pebble.c`/`roadmap.c` sources: Pebble is `shortReadPairs.c` + `scaffold.c`, Rock Band is `readCoherentGraph.c`; `roadMap.c` is velveth's k-mer annotation file, unrelated to Rock Band.

Implementation `ResolveRepeatsWithReadPairs` (new `SequenceAssembler.Pebble.cs`): exact semantics as listed in De_Bruijn_Graph_Assembly.md §5.3.2; unitigs from `AssembleDeBruijn` (double-stranded, no cleaning), coverage from the doubled-read k-mer multiset, erf from `StatisticsHelper.ErfAccurate`. Mate convention: FR pairs, mate 2 placed as given (its node is the connection target, downstream node = twin, derived from `markInterestingNodes` taking `getTwinNode(destination)`); `insertLength` = fragment length.
Oracle `tools/review/oracles/B10/pebble_oracle.py` (independent transcription, libm erf): 6 simulated genomes (350/430 bp, repeat 40 bp, pairs 200 +- 15, reads 30 bp, k = 15) -> contigs identical to the C# port (e.g. genome 430 -> contig 429 + repeat 40; unitigs 94/218/40/93); invariant: the longest contig is a genome substring spanning A-R-B-spacer-C-R-D (within 1-7 bp of the genome length in all 6: the genome ends are not covered by a full k-mer); without pairs the unitigs are returned; `minPairCount` above the evidence leaves the repeat unresolved.
Not modelled, exact missing piece: `correctGraphLocally` (locallyCorrectedGraph.c, tip/bubble local correction; no-op on error-free graphs), `projectFromSingleRead` (direct connections from reads spanning nodes), the `-scaffolding` gap jumps in `pushNeighbours`, shadow (mate-pair) libraries (`doMatePairs`), long reads, Rock Band (`readCoherentGraph.c` beyond `isUniqueSolexa`), incremental `recenterNode`/`absorbExtensionInScaffold` bookkeeping (scaffold rebuilt from read mappings after each merge instead), splay-tree connection order (ascending id here), `dubious` reads, read-tracking offsets other than 0 / read index.


## R2-WP2 addendum (2026-12-04): duplication sweep A19-5..A19-11 (F270-F274)

Sources opened: scipy 1.18.1 (`special.gammaln`, `special.erfc`, `special.gammainc`, `special.gammaincc`, `stats.gamma.pdf`, run locally as the oracle), the previous private copies (moved unchanged: `QuakeLogGamma`, `LogGammaLanczos`, `BlastStatistics.ErfC`, `QuakePGamma`, `QuakeDGamma`), Core `SequenceExtensions.TryGetReverseComplement`/`CountKmersSpan`/`EnumerateKmers`, `Infrastructure/SequenceCase`. No behaviour change for ASCII input (every oracle-locked test stays green unchanged).
- F270 `StatisticsHelper.LogGamma` (Lanczos g = 7, n = 9; identical code). scipy `gammaln`: 0.1 -> 2.252712651734206; 0.5 -> 0.5723649429247; 2.5 -> 0.2846828704729192; 10 -> 12.801827480081469; 100 -> 359.1342053695754; 1000 -> 5905.220423209181; 1e6 -> 12815504.569147611; -0.5 -> 1.2655121234846454 (25 values in the test, tolerance 1e-12 relative, floor 1). Alignment references Infrastructure, so the Quake copy is gone as well as the Chromosome one.
- F271 `StatisticsHelper.Erfc` (series to 2.5, continued fraction beyond; identical to the old `ErfC`, so BLAST Spouge oracles are unchanged). scipy `erfc`: 0.1 -> 0.8875370839817152; 1 -> 0.15729920705028516; 2.5 -> 0.00040695201744495886; 5 -> 1.5374597944280347e-12; 10 -> 2.0884875837625446e-45 (22 values, relative 1e-11).
- F272 `StatisticsHelper.RegularizedGammaP/Q`, `GammaDensity` (Quake `pgamma`/`dgamma`). scipy `gammainc(a,x)`/`gammaincc`: (0.5,2) -> 0.9544997361036415 / 0.04550026389635857; (5,12) -> 0.992399609318933 / 0.007600390681066992; (100,150) -> 0.9999940754596646 / 5.924540335483916e-06; (2.5,40) Q -> 8.391825114831597e-16 (23 pairs); `gamma.pdf` 10 values. `PopulationGeneticsAnalyzer` copy not switched: its tolerances (1e-14, 200 iterations) differ from Quake's (1e-16, 10000), so outputs are not bit-identical (cross-batch).
- F273 one `SequenceAssembler.CanonicalKmer(span)` (palindromic k-mers: `<` and `<=` return the same string); Quake RC = Core RC (reads validated ACGTN); Pebble/MultiK/Quake k-mer loops use `CountKmersSpan`/`EnumerateKmers` (+ alternate lookups). Non-ASCII folds replaced by `SequenceCase.ToUpperAscii` and the new additive `ToLowerAscii` at OverlapAlignment (4 sites), ProteinAligner (2), GappedOverlapConsensus, Quake decode, AnchorExtension, Dnadiff (7).
- F274 `OverlapAlignment.IupacMask` public; Dnadiff `IupacMask` wraps it (n and u kept 0 = tigrinc.cc table); one `IupacComplementLower` for Dnadiff and the postnuc `Reverse_Complement`.

## R2-WP4 addendum (2026-12-04): Velvet read-consecutive arcs (A19-14, F290)

Sources actually opened (text, `raw.githubusercontent.com/dzerbino/velvet/master/src` + the cached Velvet 1.2.10 tree in the scratchpad, never built or run): `preGraphConstruction.c` `connectPreNodes` / `connectPreNodeToTheNext` (`createPreArc_pg(*currentPreNodeID, nextPreNodeID)` is called only along one read's consecutive pre-nodes, `isReference` reads excepted), `concatenatedPreGraph.c` (node merge: one outgoing arc to a node with one ingoing arc), `graphStats.c` (`-cov_cutoff`), `readSet.c`; there is no `readToNode.c` in 1.2.10 (the roadmap is `roadMap.c`, which is read afterwards for `connectNodes` of the final graph). Result: a (k-1)-overlap between two k-mers that is not consecutive in any read has NO arc in Velvet; the arcs are exactly the (k+1)-mers of the reads and their reverse complements.
Implementation (`SequenceAssembler.DeBruijnReadArcs.cs`, `AssembleDeBruijn(..., arcsFromReadAdjacencyOnly)`): the k-mer set keeps its (k-1)-overlap neighbour index but every arc query of the `UnitigGraph` (tip clipping, Tour Bus, coverage cut-off) and the final unitig walk are restricted to the read (k+1)-mer set (`FindReadArcPaths`: A and B merge when A has one out-arc, to B, and B one in-arc, from A; isolated cycles rotated to their smallest k-mer; hairpin cut kept). Default stays false: Velvet's behaviour is the default only for read input; the textbook model (Rosalind BA3K/BA3M, reads that are k-mers of a composition, e.g. `AssembleDeBruijn(["ACGT", "CGTT"])`) is the documented default of this unit and 66+ pre-existing tests (with `includeReverseComplement: false`, `clipTips: false`) lock it, so flipping it would redefine every k-mer-composition input; Velvet mode is one boolean away (and the MCP option).
Oracle `tools/review/oracles/B10/dbg_read_arcs_oracle.py` (node-centric, explicit in/out arc dictionaries, independent of the vertex-path C#; reads sampled from random genomes with a repeat, k in {5..13}, k-mer-length / short / mixed reads, 8% substitution errors, 50% reverse-complemented, duplicates, `-cov_cutoff` 0/2/3 with Velvet's two passes and hairpin rule): 400 rows embedded as `TestData/Assembly/dbg_read_arcs_oracle.jsonl`, 400/400 contig sets identical (first run: 395/400, the 5 differences were the oracle missing the existing hairpin node split of the cut-off, fixed in the oracle). Example: reads `ACGT`,`CGTT` (k = 4): overlap graph -> `ACGTT`; Velvet arcs -> `ACGT`, `CGTT`.
Cleaning interaction: tip clipping / Tour Bus / cut-off operate on unitigs of the arc-restricted graph (an arc's multiplicity is still its (k+1)-mer count); locked by the full-window equivalence test (all arcs read-consecutive -> identical contigs to the overlap graph with cleaning on). The cleaning stages themselves are not re-transcribed in the oracle (covered by the earlier WPs' oracles); only the cut-off is.


## R3-WP2 addendum — F340 (A20-1) — `AssembleDeBruijn` default arcs = Velvet read-consecutive arcs

Velvet 1.2.10 `preGraphConstruction.c` `connectPreNodes` / `connectPreNodeToTheNext` → `createPreArc_pg` joins only k-mers consecutive in one read (opened in R2-WP4, F290); oracle `tools/review/oracles/B10/dbg_read_arcs_oracle.py` (400 cases). Reference default: Velvet has no other arc rule, so `arcsFromReadAdjacencyOnly` default false -> true. The k-mer-composition problem (Rosalind BA3K/BA3M, Compeau & Pevzner; reads of length k) has no read-consecutive arcs: explicit `arcsFromReadAdjacencyOnly: false` / `AssembleDeBruijnFromKmerComposition`. Values changed: reads `ACGT`,`CGTT` (k=4) give `ACGT`,`CGTT` by default (oracle), `ACGTT` in k-mer-composition mode; the Rosalind BA3M sample (ATG,ATG,TGT,TGG,CAT,GGA,GAT,AGA) gives AGA ATG CAT GAT TGGA TGT in the explicit mode. Internal callers keeping the old behaviour via explicit `false`: `AssembleDeBruijnMultiK` (IDBA k-mer hash graph), Pebble unitig graph.

## R4-WP2 addendum (2026-12-05): de Bruijn default `MinContigLength` = Velvet 2k - 1 (F482)

`AssembleDeBruijn` with a null `MinContigLength` resolves to 2k - 1 (Velvet `run2.c:580-583`, `graphStats.c:983`: minimum k k-mers per node = 2k - 1 bases; help text "hash length * 2"); `AssembleDeBruijnMultiK` default `minContigLength` is IDBA-UD's 200 (`idba_ud.cpp:79`). Details and numbers: ASSEMBLY-OLC-001-Evidence.md (R4-WP2 addendum). Tests: `SequenceAssembler_ReferenceDefaults_Tests` (`ResolveDeBruijn_MinContigLength_IsVelvetTwoKMinusOne`, `AssembleDeBruijn_DefaultMinContigLength_FollowsK`, `AssembleDeBruijnMultiK_DefaultMinContigLength_IsIdba200`), `AssembleDeBruijn_NullParameters_UseDocumentedDefaults`.

## R4-WP7a addendum (2026-12-05): Velvet Rock Band long-read repeat resolution (F530)

Sources actually opened (text, `raw.githubusercontent.com/dzerbino/velvet/master/src/`, neutral UA `Seqeron-review/1.0`): `readCoherentGraph.c` (557 lines: `isUniqueSolexa` (`LONG_NODE_CUTOFF 50`, `PROBABILITY_CUTOFF 5`, `LN2 0.693147`), `identifyUniqueNodes`, `trimLongReadTips`, `uniqueNodesConnect` (`MULTIPLICITY_CUTOFF` default 2, `2 * getWordLength` offset bound, multiple-hit demotion of the start node, reciprocity demotion of the destination, `// Aligning long reads to each other: TODO`), `goesToNode`, `updateMembers`, `admitGroupies`, `adjustShortReads`, `bypass`, `readCoherentGraph` (loop to a stable node count with `renumberNodes`), `setMultiplicityCutoff`), `run2.c` (pipeline order, `-long_mult_cutoff`, `-long_cov_cutoff`, `-exp_cov`), `passageMarker.c` (`insertPassageMarker` order via `graph.c`, `extractPassageMarker`, `destroyPassageMarker`, `disconnectNextPassageMarker`, `concatenatePassageMarkers`, `getStartOffset` = twin finish offset, `getPassageMarkerLength`, `isInitial`/`isTerminal`), `graph.c` (`appendSequence`, `appendDescriptors`, `destroyNode`, `importGraph` SEQ layout, `getTotalCoverage`), `graphStats.c` (`getLongCoverage`, `removeLowLongCoverageNodesAndDenounceDubiousReads`), `correctedGraph.c` (`clipTipsHard`, `getTipLength`). In the 1.2.10 tree `pebble.c`, `roadmap.c`, `roadmap.h`, `readToNode.c` do not exist (the raw requests return nothing; the directory file list obtained from the opened sources contains none), so the "readToNode / roadmap" tracking of the original paper corresponds to the passage markers of `passageMarker.c`/`graph.c`. The Zerbino and Birney 2008 / Zerbino 2009 papers were not re-fetched; only the source text above is the authority for the ported behaviour.

Implementation (`SequenceAssembler.RockBand.cs`): a passage marker pair (marker, twin) with `Start`, `Twin.Start` (finish), `FinishOffset`, `Twin.FinishOffset` (= start offset), `Next` (sequence successor; predecessor = twin's successor) and node membership lists (newest first). Long reads are mapped on the unitig k-mer index; each maximal run of consecutive k-mers inside one node is one marker. All functions above are ported with the same control flow; the unitig graph, node coverage and unique flags are shared with Pebble (`BuildUnitigNodes`); 1-1 chain concatenation is the shared `ConcatenateOneToOneChains` (Velvet `concatenateGraph`, run after Rock Band in `run2.c`). Nodes are signed ids (twin = negative), arcs are the (k-1)-overlaps of the node sequences (`arcCount(node) == 0` becomes "no overlapping successor"; `bypass`'s arc destruction/copy is implied by the changed sequence).

Oracle `tools/review/oracles/B10/rockband_oracle.py` (independent transcription, different marker data model; unitigs from the Pebble oracle): 150/150 cases identical to the C# contigs (`TestData/Assembly/rockband_oracle.jsonl`, 2 MB). Reference numbers: in the 66 resolvable cases (error-free long reads spanning every repeat, `-long_mult_cutoff` <= 2) the longest contig is a genome substring of length genome-6 .. genome (e.g. case 1: genome 710 bp, unitigs 372/..., contigs 710 + repeat), i.e. the repeat-split genome is joined through the repeat; with the spanning reads removed or `-long_mult_cutoff` above the support the unitigs are returned unchanged.

Observed source quirks ported as written: (1) `admitGroupies` shifts a moved marker's start offset by `getNodeLength(bypass)` evaluated after the destination was appended (the destination length is counted twice); (2) `uniqueNodesConnect` does not test the uniqueness flag of its start node, so the twin direction is still tried after the start node was demoted; (3) the first read found with enough support decides the absorbed path (the consensus of long reads is a `TODO`). Not modelled (exact pieces): `removeLowLongCoverageNodesAndDenounceDubiousReads` (`-long_cov_cutoff`), `clipTipsHard`, `correctGraph`/`correctGraphLocally`, reference markers (`hasReferenceMarker`, `removeLowCoverageReferenceNodes`), `adjustShortReads` / `concatenateReadStarts` (short-read starts), explicit arcs, Velvet's roadmap-derived marker order. The long-read statistics of `getLongCoverage` are therefore unused.



## R4-WP8 addendum (2026-12-05): Tour Bus deviations 1-4 (A21-29, F540-F543)

**Sources opened (text, raw.githubusercontent.com, neutral User-Agent):** Velvet 1.2.10 `src/dfib.c` (`dfh_insertkey`, `dfh_insertel`, `dfh_replacekey`/`dfh_replacekeydata`, `dfh_extractmin`/`dfh_extractminel`, `dfh_consolidate`, `dfh_heaplink`, `dfh_cut`, `dfh_cascading_cut`, `dfhe_insertafter`/`dfhe_insertbefore`/`dfhe_remove`, `dfh_delete`), `src/dfibHeap.c` (`insertNodeIntoDHeap`, `replaceKeyInDHeap`, `removeNextNodeFromDHeap`, `destroyNodeInDHeap`), `src/fib.c` and `src/fibHeap.c` (identical algorithm, integer keys, used for the starting points), `src/globals.h` (`typedef double Time`), `src/correctedGraph.c` (`determineEligibleStartingPoints`, `nextStartingPoint`, `initializeTodoLists`, `tourBus`, `tourBusNode`, `tourBusArc`, `comparePaths`, `extractSequence`, `compareSequences`, `mapSlowOntoFast`, `mapDistancesOntoPaths`, `cleanUpRedundancy`, `remapNodeOntoNeighbour`, `remapNodeTimesOntoTargetNode`, `remapNodeInwardReferencesOntoNode`, `remapNodeFibHeapReferencesOntoNode`, `remapBackOfNodeOntoNeighbour`, `remapBackOfNodeMarkersOntoNeighbour`, `remapBackOfNodeArcsOntoNeighbour`, `remapBackOfNodeTimesOntoNeighbour`, `remapBackOfNodeDescriptorOntoNeighbour`, `foldSymmetricalNode`, `reduceSlowNodes`), `src/graph.c` (`splitNodeDescriptor`, `reduceNode`). The task named `tourBus.c`; it does not exist in 1.2.10 (404) - the Tour Bus lives in `correctedGraph.c`.

**A21-29(a) deviation 11 - heap tie order (F540).** `VelvetFibHeap` (`SequenceAssembler.VelvetFibHeap.cs`) is a statement-by-statement port of `dfib.c` / `fib.c`: circular doubly linked root and child lists, `dfh_insertel` keeps the old minimum on equal keys, `dfh_extractminel` pushes the children of the minimum onto the root list, `dfh_consolidate` links equal-degree trees (the later root becomes the parent for equal keys), `dfh_cut`/`dfh_cascading_cut` on a key decrease, `dfh_delete` = key INT_MIN + extract. `TourBusRun` now uses it for the Dijkstra queue `dheap` (insert, `replaceKeyInDHeap`, `destroyNodeInDHeap` in `remapNodeFibHeapReferencesOntoNode`) and for the starting points (`determineEligibleStartingPoints`: +n then -n inserted with key -(highest outgoing multiplicity); extraction order = starting order); the todo tickets of a node are sorted by the signed id of the destination (`initializeTodoLists`). Reference numbers: five equal keys leave in the order 0,4,3,2,1 (a FIFO or the old `SortedSet` order would give 0,1,2,3,4); delete of key-1 entry 3 among keys 0,1,0,1,0,1 leaves 2,0,4,1,5. Oracle `tools/review/oracles/B10/tourbus_oracle.py` (`DFibHeap`, an independent Python transcription of dfib.c) generated 150 operation logs (inserts with many equal keys, `replacekey` to smaller keys, `delete`, `extractmin`; > 500 equal-key inserts): C# `VelvetFibHeap` identical on 150/150 (`TestData/Assembly/dfib_heap_oracle.jsonl`). The numbering of Velvet's nodes (read order) is not reproducible; the unitig graph numbers node pairs by the ordinal spelling (deterministic, read-order independent) - recorded as the residual of deviation 11.

**A21-29(b) deviation 9 - unequal aligned lengths (F541).** `cleanUpRedundancy` is ported on passage markers (node, start, finish in path coordinates, `mapDistancesOntoPaths`) with `remapBackOfNodeMarkersOntoNeighbour`: `halfway = (targetToSource[targetFinish - 1] - sourceStart + 1) * realSourceLength / alignedSourceLength` (C integer division, clamped to [0, length]), the marker of the longer node splits at `breakpoint = start + halfway * markerLength / realLength`, the front becomes a marker on the shorter node, the virtual coverage is shared `coverage * halfway / alignedSourceLength`, and `splitNodeDescriptor` lengths follow (`source.length = offset`, a slow target of a fast-to-slow split takes the front `halfway` bases of the fast sequence). Both mappings of `mapSlowOntoFast` (fast-to-slow too) are traced. The coverage of every slow node ends on the fast pair that holds its sequence (`owner`), exactly as Velvet's split / remap conserves it; before, the slow node was dropped with its coverage. Oracle: 77 slow-to-fast and 59 fast-to-slow splits in the corpus. Not modelled (the unitig graph derives its arcs from the k-mer set, a node cannot change identity): `remapBackOfNodeArcsOntoNeighbour` (arcs into the split node move to the target, an arc target -> source is created), `remapBackOfNodeTimesOntoNeighbour` (the Dijkstra state of the fast node is handed to the slow node that now holds its front), `remapEmptyPathOntoMiddlePath`, the ticket-list merging `concatenateTodoLists`, and the leftover slow nodes of a loop that ends early (Velvet keeps them; they cannot occur while both paths end at the shared destination marker).

**A21-29(c) deviation 10 - palindromic fold (F542).** A slow node equal to the twin of the current fast node no longer aborts the clean-up: the loop advances both markers with the constraints of the equal-node case and `foldSymmetricalNode` runs on the Dijkstra state (the node with fewer arcs gives its time / predecessor to the other by the seven-way rule, `previous[node] = twin`, inward references of the twin move to the node, active and starting node swap). The arc re-pointing (the twin's arcs become the node's, a hairpin arc twin -> node of the summed multiplicity), the marker halving and `foldSymmetricalNodeReads` have no k-mer-set equivalent. 12 folds occur in the corpus (palindromic genomes: arm + revcomp(arm) with a planted variant).

**A21-29(d) deviation 12 - single-strand model (F543).** Velvet has no single-strand mode: `graph.c` nodes always come with `getTwinNode`. The unitig graph maps onto it as node = unitig, twin = reverse-complement unitig (a self-complementary unitig = two twins joined by a hairpin arc), pair numbering by ordinal spelling with +j = the smaller spelling; every routine that tries +n then -n does so on these ids. `includeReverseComplement: false` is the same machinery without twins (ids 1..n, only +n tried, no fold). Documented in De_Bruijn_Graph_Assembly.md section 4.1.

**Differential result.** Corpus `TestData/Assembly/tourbus_oracle.jsonl`: 260 simulated read sets without isolated cycles (25 % indel bubbles of 1-3 bases with 25 % equal coverage, 20 % palindromic genomes, 20 % equal-depth SNP ties, 35 % the WP14 mix of SNP / planted / random reads; strand model, clip, cut-off, bubble length {100,30}, divergence {0.2,0.05,0.5}, gaps {3,0,5} varied): C# = oracle on **260/260** (contigs and assembled-read counts); the Tour Bus changes the contigs in 82; the exact heap / split / fold logic differs from the previous unitig approximation (`wp14_oracle.py`) in 24 of the 260 (`changedVsPreviousModel`).

**Existing corpus expectations changed (1):** `BubbleOracleCases` fifth case (k = 5, 29 reads; reads and flags unchanged, expected contigs 48 -> 43). Reason: both bubbles join branches of equal multiplicity, so which branch is "fast" is decided by the order of the starting points / arrival times; the previous expectation used the ordinal spelling (documented deviation 11), the new one Velvet's Fibonacci heaps (`dfib.c` `dfh_consolidate` / `dfh_heaplink`; `correctedGraph.c` `determineEligibleStartingPoints`: `insertNodeIntoHeap(heap, -maxmult, node)` for +n then its twin) and the unequal-length splits (`remapBackOfNodeOntoNeighbour`: 1 slow-to-fast and 2 fast-to-slow splits in that case). The other 7 frozen cases and every other bubble test pass unchanged.

## R4-WP7b/c/d addendum (2026-12-05): Velvet Pebble single-read connections, `-scaffolding` jumps, libraries, orientation, pre-resolution cleaning (F560-F563)

Sources actually opened (text, `raw.githubusercontent.com/dzerbino/velvet/master/src/`, neutral UA `Seqeron-review/1.0`; the Velvet manual `Manual.pdf` from the same repository converted with `pdftotext`): `scaffold.c` (1876 lines: `projectFromSingleRead`, `projectFromReadPair` incl. the `doMatePairs` / `clean` conflict test, `projectFromShortRead`, `projectFromLongRead`, `projectFromNode`, `computeNodeToNodeMappings` (`PEBBLE_ROUND_NUM++`, the shadow pass, `setAllConnectionsClean`), `computeReadToNodeCounts`, `computePartialReadToNodeMappingShort/Long`, `createConnection`, `readjustConnection(InTree)`, `createTwinConnectionInTree`, `expectedNumberOfConnections`, `testConnection`, `removeUnreliableConnections`, `countShortReads`, `buildScaffold`), `shortReadPairs.c` (`pathIsClear`, `pushNeighbours` incl. the `force_jumps` branch, `findOppositeNode`, `expandLongNode(s)`, `exploitShortReadPairs`), `run2.c` (`-scaffolding` -> `force_jumps`, `-shortMatePaired[N]` -> `shadows`, `pebbleRounds = 1 + pairedCategories`, `-long_cov_cutoff`, `-cov_cutoff`, `-min_pair_count`, `-conserveLong`; pipeline order), `readSet.c` (`pairedCategories`, category numbering `-shortPaired[N]` = odd category, `getSequenceLengths` = read length - k + 1), `graph.c` (`appendGap`, `appendNodeGaps`, `addReadStart`, `extractFront/BackOfNodeReads` marker semantics, `importGraph` NR layout), `graphStats.c` (`exportLongNodeSequence` prints `N` for gap positions; `removeLowCoverageNodesAndDenounceDubiousReads`, `removeLowLongCoverageNodesAndDenounceDubiousReads`, `getLongCoverage`, `removeNodeAndDenounceDubiousReads`), `correctedGraph.c` (`clipTipsHard`, `getTipLength`, end of `correctGraph`), `passageMarker.c` (`deleteNextPassageMarker`: the chain is spliced), `globals.h`. Manual: 3.2.3 (insert length is the fragment length; `-shortMatePaired yes` "use any available paired-end library to filter out paired-end contamination within the mate-pair library"), 3.2.3 "Scaffolding" (default yes; N runs), 3.2.4 (two categories, shorter inserts first), 4.1.2 (paired-end reads face each other; circularised reads come from the same strand: replace the first read by its reverse complement before `velveth`), 4.2.1 (gaps shorter than 10 bp are written as 10 N). `grep -i "max_gap"` over all fetched sources finds only `-max_gap_count` (Tour Bus bubbles): Velvet 1.2.10 has no scaffolding `MAX_GAP` parameter.

Semantics (all ported as written): (b) `ProjectSingleRead` = `projectFromSingleRead` with Coordinate integer divisions, six ordering branches (including the source quirk that the third branch is `if ... if ... else`, so the else also fires when only the first test succeeds); the target of a read occurrence on node `n` is `-n`; reads on a single node project nothing; `testConnection` sums `paired + direct`. Port convention (not a Velvet fact): a marker for a node a read merely enters is the blurred marker (position and offset -1), a marker for the node where the read starts is (position, 0); Velvet's `-1/-1` blur and `0/offset` saddle markers both exist in `graph.c`, and which one the read-start annotation produces for a freshly built graph was not traceable in the opened files. (d1) `pushNeighbours`: no clear path, `force_jumps`, an opposite node with `|id| < |node id|`: `gap = distance - L/2 - L'/2` (integer divisions), `max(gap, 10)` N, `appendGap` + `absorbExtension` (the node's sequence, the N run, the opposite node's sequence without its first k-1 bases), the call returns false. (d2) libraries: per-category insert length / standard deviation, per-library read counts for `expectedNumberOfConnections`, `testConnection` over categories with `!shadows[cat] || cat <= PEBBLE_ROUND_NUM`, shadow libraries projected in their own pass with the `clean` conflict test (`findConnection(-node, -node2)`, `paired + direct >= UNRELIABLE_CONNECTION_CUTOFF`), rounds = 1 + number of paired libraries, `PEBBLE_ROUND_NUM` = round index while projecting and index + 1 in `testConnection`. (c) `-long_cov_cutoff`: integer quotient `getLongCoverage / getNodeLength` (marker lengths = long-read k-mer occurrences on the node, both strands) below the cut-off, two passes with `concatenateGraph`, markers of removed nodes spliced; `cleanGraph` / `coverageCutoff` = the unit's own `correctGraph` pieces and `-cov_cutoff` in front of Pebble / Rock Band.

Oracles (`tools/review/oracles/B10/pebble_ext_oracle.py`, independent Python transcription with different data structures (dicts keyed by signed ids, plain functions, module-level `project_single_c`); `rockband_oracle.py longcov`): `pebble_unit_oracle.jsonl` 160 `projectFromSingleRead` argument sets (every branch; 2-connection outputs in 60+ rows) equal; `pebble_single_oracle.jsonl` 130 genomes (repeat 14-26 bp shorter than the 60-80 bp reads, k 13-17, error-free and 0.2 % substitutions, 40 % with an extra 220 bp FR library, jumps on/off) equal; `pebble_jumps_oracle.jsonl` 130 genomes with a 12-70 bp coverage hole bridged only by 260-300 bp pairs: equal, 73 N runs, all >= 10 N and <= the insert length; `pebble_libs_oracle.jsonl` 130 genomes with two libraries (200 bp and 600-700 bp inserts, 40 and 150 bp repeats, mate flag, same-strand input labelled correctly or wrongly, noise) equal; `pebble_oracle.jsonl` 6 base genomes regenerated with the new defaults equal; `rockband_longcov_oracle.jsonl` 130 genomes (30 % erroneous long reads, half of the long reads dropped in 30 %, cut-offs 0.5/1/2/3; the cut-off changes the result in 100 of 130) equal. The cleaning pass-through is locked against the unit's own `AssembleDeBruijn` cleaning (no second oracle: those functions have theirs, F83-F84, F104). Residuals: `correctGraphLocally` (explicit arcs with multiplicities and per-arc marker lists, R4-WP8b), dubious-read denouncing (reads on removed nodes no longer map), `-exp_cov auto` / `estimateLibraryInsertLength`, long reads in the Pebble scaffold (`projectFromLongRead`), the incremental scaffold recentering (`recenterNode`, `absorbExtensionInScaffold`: the scaffold is rebuilt after each merge, so reads that start in the first k-1 bases of a node joined through a jump are lost to later rebuilds), exact Velvet read-start markers; the mate and orientation conventions are Velvet manual 4.1.2 plus the shadow code, not validated against a real `velvetg` run (no binary may be built here).



## R4-WP9a addendum (2026-12-05): IDBA-UD hash-graph read-adjacency edges, HashAligner + CorrectReads (F580-F582)

Sources actually opened (text, `raw.githubusercontent.com/loneknightpy/idba/master/src/`, User-Agent `Seqeron-review/1.0`): `release/idba_ud.cpp` (IDBAOption defaults: min_count 2, min_support 1, min_contig 200, similar 0.95, max_mismatch 3, seed_kmer_size 30; main loop `BuildHashGraph` -> `Assemble` -> per k < maxk `AlignReads` + `CorrectReads` + `LocalAssembly` -> `Iterate`; `Iterate` inserts contigs + local contigs + graph-k contigs), `assembly/assembly_utility.cpp` / `.h` (`BuildKmerFile`, `InsertInternalKmers`, `IterateHashGraph`, `InsertExistKmers`, `InsertIterativeKmers`, `AlignReads` (`AlignRead(seq, records, seq.size() * similar, 1)`), `CorrectReads` (`Score` = 4 vote counters + best, `min_match = 4`, `aux[3] > aux[2] * 4`, `overlap >= 1` with `min(j, size - j) >= read_length / 3`), `EstimateDistance`), `graph/hash_graph.cpp` / `.h` / `hash_graph_vertex.h` (`InsertKmersWithPrefix`, `InsertUncountKmers`, `InsertInternalKmers`, `InsertExistKmers`, `RefreshVertices`, `RefreshEdges`, `RestoreAndMergeEdges`, `AddAllEdges`, `ClearCount`, `AssembleFunc`, `GetNextVertexAdaptor`, `IsLoop`, vertex adaptor in/out swap on the reverse strand), `misc/hash_aligner.h` / `.cpp` (`InsertSequence` seed index with step 2 and min_length, `AlignRead`, `Match`, `HashAlignerRecord::ReverseComplement`), `basic/histgram.h` (`median` = sorted element `size/2`), `sequence/sequence.cpp` / `short_sequence.cpp` / `sequence_io.cpp` (N = 4, ShortSequence read). `local_assembler.cpp` was opened (see below), `graph/contig_graph.cpp` (1479 lines) was fetched but not ported. The paper (Peng et al. 2012) was not re-read for this WP (algorithm text taken from the code).

**F580 (hash-graph edges).** idba_ud's `HashGraph` keeps per-k-mer in/out edge bits set from read/contig adjacency (`InsertIterativeKmers`, `InsertExistKmers`, `InsertUncountKmers`), `RefreshEdges` removes an edge whose other k-mer is not a vertex, and the contigs are unitigs under `GetNextVertexAdaptor` (out-degree 1, next in-degree 1, no palindromes). Earlier `AssembleDeBruijnMultiK` used every (k-1)-overlap of the k-mer set (implicit edges) and the end k'-mers of the previous contigs themselves, whereas `IterateHashGraph` first re-assembles the previous contigs' k'-mers with `AddAllEdges` + `Assemble` and takes the ends of those unitigs. Now (default `readAdjacencyEdges: true`) the vertices are the iterative k-mers (count >= min_support) + all contig k-mers, the edges the (k+1)-mers of reads and previous contigs, the end k'-mers those of the re-assembled contigs. Opt-in `firstIterationHashGraph` (+ `minCount`) ports `BuildHashGraph` for the first k: `BuildKmerFile` (count >= min_count), `RefreshEdges`, `InsertInternalKmers` (shadow edge bits 4..7, gap flags only when `from.out & 15 == 0 && to.in & 15 == 0`, dead-end extension at the read ends; single thread = read order because the `found.front().in_edges() == 0` test reads shadow bits written by other reads), `RestoreAndMergeEdges`, `RefreshEdges`, unitigs. The first-iteration default stays `AssembleDeBruijn` because idba_ud's first iteration then runs `ContigGraph` cleaning that is not ported (default flip impossible without it).

**F581 (read correction).** `CorrectReadsIdba` / `correctReads` (default true, `--no_correct` = false): HashAligner exactly as `hash_aligner.cpp` (seed k-mers of contigs >= min_contig at every 2nd end position, canonical key, forward/reverse by comparing with the stored k-mer, candidate placement must lie inside the contig, dedup by (contig, strand, start), `match >= (int)(len * similar)`, a second accepted placement returns "no record"), then `CorrectReads` (votes, confirmed positions, contig base replaced by the winner, reads with all bases confirmed and <= max_mismatch differences replaced, written back in the original orientation). Applied after every iteration but the last (`kmer_size < option.maxk`).

**F582 (cleanup of the shared k-mer helpers).** `CollectEndKmers` / `CollectIterativeKmers` factored out of the legacy `IterateKmerSize` (no duplicate between the legacy and the IDBA path); `IdbaUnitigs` is the single unitig walk of the IDBA graph.

Oracle `tools/review/oracles/B10/idba_oracle.py` (independent transcription with the C++ data structures: canonical vertex table `{k-mer: [count, in, out]}`, edge bit masks with +4 shadow bits, strand adaptors, `AssembleFunc` with `IsLoop`/lock, `Aligner` with the seed hash map and `(id, is_reverse, offset)` positions flipped as `hash_aligner.cpp`, `correct_reads`): 150 cases embedded as `TestData/Assembly/idba_hashgraph_oracle.jsonl` (genome 300-700 bp with an exact repeat of 12-24 bases, reads 50-80 bases from both strands, coverage 20-45x with a depleted and an amplified stretch, per-base error rate 0.2/1/2 %, k series of 2-4 odd sizes from 11-15 up to < read length, min_support 1/2, min_contig 20-60, seed 12-25, similar 0.9/0.95, max_mismatch 2/3, 113 with correction, 51 with the hash-graph first iteration with min_count 2/3; cases whose graph has an isolated cycle or a self-reverse-complement path are not emitted because the reference contig is then implementation-defined): C# identical in 150/150 and the result differs from the no-correction / plain-first-k run in 51. The ported unit-level equivalence "edge bits = read (k+1)-mers whose k-mers are vertices" was proven by the oracle (the oracle uses bit masks, the C# the arc set). Numbers: with the data above the earlier defaults (implicit edges, no correction) differ from the oracle in a number of cases (`AssembleDeBruijnMultiK_ReadAdjacencyEdges_DifferFromImplicitOverlapEdges_InSomeOracleCases`).

**Defaults flipped (campaign rule):** `readAdjacencyEdges` false -> true, `correctReads` (new) true; the 60 F221 rows (`multik_dbg_oracle.jsonl`, `multik_oracle.py`, implicit-edge model) now pass `readAdjacencyEdges: false, correctReads: false` explicitly, their expectations are unchanged. Single-strand calls keep the legacy rule (IDBA is double-stranded only).

**F583 (insert-size estimate).** `EstimateIdbaInsertDistance` ports `EstimateDistance` (reads = consecutive mates, both mates uniquely aligned by the same HashAligner, mate 2 reverse-complemented on the same contig and strand, distance `ref_to2' - ref_from1`, `Histgram::Trim(0.01)` with whole-value trimming and its `size_` bookkeeping, mean and `sqrt(sum2/n - (sum/n)^2)`, validity `!(mean < 0 || NaN || sd > 2 * mean)` as `LocalAssembly`/`AddPairs`). Oracles `idba_oracle.py genpairs` (130 cases, 123 with counted pairs) and `gencorrect` (140 `CorrectReadsIdba` cases with 1-3 contigs, wrong contig bases, 0-3 % read errors, both strands, min_contig 0-120, seed 10-30, similar 0.85-0.95, max_mismatch 1-5, min_match 2/4; 113 change a read or a contig): C# identical in 130/130 and 140/140.

**Not ported at the time of R4-WP9a (closed by the R4-WP9b addendum, F584-F589):** (1) `idba_ud.cpp::Assemble`'s `ContigGraph` stages `RemoveDeadEnd(min_contig)`, `RemoveBubble`, `MergeSimilarPath`, `RemoveLocalLowCoverage(min_cover, min_contig, 0.1)`, `IterateLocalCoverage(min_contig, ratio, min_cover, 1e100, 1.1)` (`graph/contig_graph.cpp`, 1479 lines, `contig_graph_branch_group.cpp`); the multi-set `old_contigs` of `Iterate` (contigs-k + local contigs + graph-k contigs, the last written before `IterateLocalCoverage`); (2) `LocalAssembler` (the insert-size estimate is F583; `assembly/local_assembler.cpp`: `AddReadByHashAlignerRecord` collecting reads within `local_range = insert median` of a contig end whose mate is unaligned, `LocalAssemble` -> `IterativeAssemble` which per k in `[inner_mink, min(maxk, read_length)]` builds a `HashGraph`, `ContigGraph::RemoveDeadEnd(2k)`, `RemoveBubble`, `IterateCoverage(2k, 1, threshold)` -> local contigs, extension by the suffix match >= 95 %) (requires `|sd| <= 2 * median`): every local contig is produced by the unported `ContigGraph` cleaning, so the local assembly needs part (1) first; `--min_pairs` belongs to `Scaffold`. Neither needs data that is unavailable (all sources fetched); both are a port of `contig_graph.cpp`.

## R4-WP9b addendum (2026-12-05): IDBA-UD ContigGraph stages + LocalAssembler (A21-33 remainder, F584-F589)

**Sources opened (text, UA `Seqeron-review/1.0`, loneknightpy/idba master):** `release/idba_ud.cpp` (`Assemble(HashGraph&)`, `LocalAssembly`, `Iterate`, main loop, option defaults), `graph/contig_graph.cpp` (1479 lines) + `.h`, `graph/contig_graph_vertex.h`, `contig_graph_path.h`, `contig_graph_branch_group.cpp/.h`, `contig_builder.h`, `contig_info.h`, `bit_edges.h`, `vertex_status.h`, `graph/hash_graph.cpp/.h` (`Assemble`, `InsertExistKmers`, `ClearCount`, `coverage_histgram`), `assembly/local_assembler.cpp/.h`, `assembly/assembly_utility.cpp` (`IterateHashGraph`, `CorrectReads`, `AlignReads`), `basic/histgram.h` (`mean`, `percentile`), `sequence/sequence.cpp`; libstdc++ `std::sort` behaviour measured with g++ (see F586).

**F584 (ContigGraph).** `IdbaContigGraph` (`SequenceAssembler.IdbaContigGraph.cs`) ports `Initialize`, `RefreshEdges` (begin-k-mer map, dangling-edge removal, palindromic single-k-mer contig `in = out | out`), `RefreshVertices`, `MergeSimplePaths`/`Assemble` (palindromic k-mer contigs first, then simple paths started at the lowest unlocked vertex, `GetNextVertexAdaptor`, `IsLoop`, `Lock`/`LockPreempt`, `ContigBuilder` count/edge bookkeeping incl. the `kmer_size = 0` of palindromic contigs), `Trim`/`RemoveDeadEnd` (lengths 2, 4, ... min_length, then once more), `RemoveBubble` with `ContigGraphBranchGroup::Search/Merge` (max 4 branches, max length k + 2, `internal_size`, convergence on equal internal size, best = largest k-mer count, `AddEdge` on both strands), `MergeSimilarPath` + `GetSimilarity` (edit similarity > 0.98, same edges and (k-1)-mer ends, sibling sort by coverage), `RemoveLowCoverage`/`IterateCoverage`, `RemoveLocalLowCoverage`/`IterateLocalCoverage` with `LocalCoverage(Single)` (BFS over <= 32 contigs, region 1000, integer arithmetic of the reference, the persistent `in_kmer_count_table_`), `SortVertices`, `GetContigs`. Oracle `tools/review/oracles/B10/idba_contig_graph_oracle.py` (independent transcription, tuple adaptors, written from the C++ before the C#): 80 stage cases (`idba_contig_graph_ops_oracle.jsonl`; 8 operation sequences over hash-graph unitigs of simulated reads with errors, a repeat, a low-depth stretch, k 13-21, min_length 20-80, min_count 1-3): C# identical in 80/80 on contig, k-mer count sum, in/out masks, per-k-mer counts and k size of every vertex in vertex order; the test also requires the stages to remove vertices in > 50 cases and bubble removal to act in > 5.

**F585 (counts, `Assemble(HashGraph&)`).** The unitigs now carry the `ContigInfo` of `ContigBuilder` (`IdbaUnitigRecord`: per-k-mer counts, in edges of the first and out edges of the last k-mer; each contig in the ordinal-smaller orientation, sorted - the reference's order and orientation follow its hash table and are not reproducible). First k: counts of `BuildKmerFile`/`InsertInternalKmers`; later k: `ClearCount` + `InsertExistKmers` = occurrences of the vertices in the (corrected) reads. `IdbaAssembleStage` ports `Assemble`: `min_cover = max(1, k == mink ? min_count : min_support)`, `RemoveDeadEnd(min_contig)`, [`RemoveBubble`, `MergeSimilarPath`], [`RemoveLocalLowCoverage(min_cover, min_contig, 0.1)`], `SortVertices` = `graph-k.fa`, [`IterateLocalCoverage(min_contig, max(k < maxk ? 0.5 : 0.2, 2 / mean count), min_cover, 1e100, 1.1)`, `MergeSimilarPath`], `SortVertices` = `contig-k.fa`.

**F586 (`std::sort`).** The contig graph orders vertices (`SortVertices`, length descending) and sibling contigs (`MergeSimilarPath`, coverage descending) with `std::sort`, whose order of ties is implementation-defined; `IdbaStdSort` ports libstdc++'s introsort (median-of-three pivot, heap-sort fallback, final insertion sort). Verified against the real g++ `std::sort` (`idba_std_sort_ref.cpp`, key-descending pairs, 48 inputs of 5-1500 elements with 3, 10 or 1000 distinct keys, `idba_std_sort_gcc.jsonl` records the g++ output): identical in 48/48 (and the Python port in 60/60).

**F587 (LocalAssembler).** `IdbaLocalAssembly` ports `AddReadByHashAlignerRecord` (reads whose alignment starts within `local_range = min(2 * median, median + 3 * sd)` of a contig end give their mate, id xor 1, to the out end (forward alignment) or the in end (reverse), key `(ref_length - ref_from) << 4 | mismatches`), `LocalAssemble` (more than `(int)(median / read_length)` mates; sorted; at most 3 per key; the contig's first `(int)local_range` bases as the long read), `IterativeAssemble` (hash graph of the mates with `InsertKmers`, threshold = `percentile(1 - local_range / #vertices)` of the counts, tail counted, previous round's contigs uncounted, `RemoveDeadEnd(2k)`, `RemoveBubble`, `IterateCoverage(2k, 1, threshold)`, k = inner_mink, + inner_step, <= min(next k, read length), stop at one contig, keep contigs > min_contig) and the 95 % suffix match with its in-place reverse complement of the tried pieces. `Histgram::percentile` converts `size * p` to `unsigned`: gcc/x86-64 wraps a negative value (few vertices, `p < -1/size`) so the answer is 0; ported and tested (`ContigGraph_Percentile_NegativeProbabilityWrapsToZero`). `extended_contigs`/`extensions` are computed in the reference but not an output of idba_ud, so they are not built (only the reverse complement that the matching loop applies to the pieces is reproduced). Mate ids beyond the read list (odd last read) are skipped (undefined in C++).

**F588 (iteration).** `Iterate`'s `old_contigs` = corrected contigs-k + local contigs + graph-k contigs (the last written before `IterateLocalCoverage`, uncorrected); a local contig (pieces separated by the code 4) is split into pieces (no k-mer or edge spans a separator). The alignment file is produced once per iteration from the pre-correction reads/contigs and feeds `EstimateDistance`, `CorrectReads` and the local assembler (`CorrectReadsIdbaCore`, `IdbaInsertDistanceFromAlignments`, `MatchLength` added to the alignment record).  Oracle `idba_contig_graph_oracle.py pipe`: 80 paired-read cases (genomes 500-1100 bp with 0-2 repeats and 1-3 low-depth stretches, read length 50-80, fragment 180-300, errors 0.3-2 %, 2-4 k sizes from 15-21, min_contig 30-80, correction on/off, bubble/coverage/local flags, inner_mink 10-13, inner_step 4-6): per k the graph-k and contig-k contigs, their counts, the corrected contigs, the insert-size validity, every per-(contig, strand) local-contig piece list and the final contigs identical in 80/80 (> 20 iterations with local contigs, > 10 where the coverage iteration changes graph-k into contig-k).

**F589 (API/MCP).** `AssembleDeBruijnMultiK(..., contigGraph: IdbaContigGraphOptions?)` (null = unchanged default behaviour), `IdbaContigGraphOptions(Bubble, Coverage, LocalAssembly, InnerMinK = 10, InnerStep = 5)`; MCP `assemble_de_bruijn_multik` + `idbaContigGraph`, `idbaBubble`, `idbaCoverage`, `idbaLocalAssembly`, `idbaInnerMinK`, `idbaInnerStep`.

**Deviations kept (reference not reproducible, not environment-blocked):** single thread; hash-table iteration order of `HashGraph::Assemble` replaced by sorted order with each unitig in its ordinal-smaller orientation (a different order only changes tie decisions such as the first-bubble-wins/`MergeSimilarPath` order, never the set of unitigs); an isolated cycle or an abandoned lock in the hash graph is implementation-defined (oracle cases skipped). **Not ported, exact remainder:** `--pre_correction` (BuildHashGraph at (mink + maxk) / 2 + AlignReads + CorrectReads before the main loop; needs only the pieces above, not done in this WP), the `Scaffold`/`AddPairs`/`ScaffoldGraph` stage (`graph/scaffold_graph.cpp`, not fetched; scaffolds are not part of `contig-k.fa`), long reads (`-l`), the reference option (`ref_contigs`, commented out in the released CLI), and the `ContigGraph` methods that idba_ud and `LocalAssembler` never call (`Prune`, `RemoveStandAlone`, `Trim(min_length, min_cover)`, `RemoveDeadEnd(min_length, min_cover)`, `IterateComponentCoverage*`, `RemoveComponentLowCoverage*`, `SplitBranches`/`Decomposite`, `GetConsensus`, `LocalAssemblerWithReference`).

## R4-WP9c addendum (2026-12-05): SPAdes k iteration + graph simplification (A21-32, F600-F602)

**Sources opened (text).** Bankevich et al. 2012, J Comput Biol 19:455 (the K-iteration and simplification description; PMC full text was not needed for defaults, which are fixed by the source). SPAdes source, `raw.githubusercontent.com/ablab/spades/v3.15.5/assembler/src/...` (the repository default branch `main` uses the layout `src/...`; its copies of `simplification.info`, `tip_clipper.hpp`, `bulge_remover.hpp`, `simplification.cpp`, `graph_simplification.hpp`, `construction.cpp`, `spades_iteration_stage.py` were fetched and diffed: `simplification.info` identical, the others differ only in refactoring that does not change the defaults used here): `projects/spades/main.cpp` (`VERIFY(K % 2 != 0)`), `projects/spades/gap_closer.cpp`, `mismatch_correction.cpp`, `pair_info_count.cpp`, `second_phase_setup.cpp`, `distance_estimation.cpp`, `repeat_resolving.cpp`, `chromosome_removal.cpp`, `contig_output_stage.cpp`, `series_analysis.hpp` (opened; not modelled, see below), `common/stages/{simplification,construction}.cpp`, `common/stages/simplification_pipeline/{graph_simplification,simplification_settings}.hpp`, `common/modules/graph_construction.hpp`, `common/assembly_graph/construction/{early_simplification,graph_constructor}.hpp`, `common/modules/simplification/{tip_clipper,bulge_remover,erroneous_connection_remover,ec_threshold_finder,cleaner,compressor,relative_coverage_remover,topological_edge_conditions,mf_ec_remover,complex_bulge_remover}.hpp`, `common/assembly_graph/graph_support/{parallel_processing,graph_processing_algorithm,edge_removal,basic_edge_conditions,detail_coverage,genomic_quality}.hpp`, `common/assembly_graph/paths/path_processor.hpp`, `common/assembly_graph/core/{graph,graph_core,observable_graph,coverage}.hpp`, `common/sequence/sequence_tools.hpp` (`EnsureEndsPositionAligner`), `common/math/xmath.h` (eps 1e-10, `round` = floor(t + 0.5)), `configs/debruijn/{simplification,config,construction,careful_mode,mda_mode,large_genome_mode}.info`; `src/projects/spades/pipeline.cpp` (stage order) and `src/projects/spades/pipeline/spades_pipeline/stages/spades_iteration_stage.py` (current main).

**Exact defaults (`simplification.info`).** `cycle_iter_count 10`; `tc.condition "{ tc_lb 3.5, cb 1000000, rctc 2.0 } { tc_lb 10., cb auto }"` (the brief's "tip length 2k" is not the SPAdes rule: bound = `max(round(min(k, RL/2) * tc_lb), RL)`, edge length counted in (k+1)-mers); `br`: `max_bulge_length_coefficient 3`, `max_additive_length_coefficient 100`, `max_coverage 1000`, `max_relative_coverage 1.1`, `max_delta 3`, `max_relative_delta 0.1`, `max_number_edges 1000`, `dijkstra_vertex_limit 3000`, `parallel true`; `ec.condition "{ to_ec_lb 5, icb auto }"`; `init_clean`: `activation_cov 10`, `tip_condition "{ tc_lb 3.5, cb auto }"`, `ec_condition "{ ec_lb 10, cb 2.0 }"`, `self_conj_condition "{ ec_lb 100, cb 1.0 }"`, `ier` all-coverage length RL; post `ier`: `max_coverage 2`, `max_length_any_cov 150`, `use_rl_for_max_length_any_cov true`; `rcc`, `rcec`, `red`, `her`, `cbr`, `complex_tc`, topology removers: `enabled false` (the brief's relative-coverage remover `rcc` is off by default, so it is not part of the default pipeline); `careful_mode.info`: bulge `max_relative_coverage 0.5`, `init_clean.early_it_only true`, `activation_cov -1`, `ier` off, empty tip/ec conditions.

**K iteration.** `spades_iteration_stage.py`: the contigs of the previous K (`K<prev>/simplified_contigs`) become `additional_contigs`, `main_iteration` only for the last K, `rr_enable` only for the last K; `construction.cpp::add_additional_contigs_to_lib` adds them as a `TrustedContigs` stream "separate ... for not counting it in coverage", so their (k+1)-mers are in the k+1-mer index (graph structure) with no coverage (zero-coverage edges; hence `RelativeCoverageTipCondition` adds +1 to the competitor coverage). `simplified_contigs` = the edges of the graph after `SimplificationCleanup` (`pipeline.cpp::GetNonFinalStageOutput`).

**Oracle numbers.** `spades_oracle.py gen 20260905 130`: 130 rows, C# `AssembleDeBruijnSpades` identical in 130/130 (contigs, N50); algorithms that triggered: tip clipper 116 cases, bulge remover 73, erroneous-connection remover 52, one-shot removers (self-conjugate, isolated, ec) 60; contigs are genome substrings in 99/130 (31 rows keep errors that the SPAdes defaults without a detected coverage bound do not remove, `coverageBound` 0 = "model did not converge"); N50 of the k iteration is not below the first-k N50 in 128/130 (the two exceptions are recorded in the rows). The oracle is an independent transcription by the same author from the same text (edge objects over k-mer-string vertices, dictionary adjacency); it is not a run of the SPAdes binary (no binary may be built/run in this session).

**Findings.** F600: `AssembleDeBruijnSpades` k iteration with coverage-free trusted contigs (construction.cpp, spades_iteration_stage.py). F601: SPAdes simplification pipeline with the defaults above (tip clipper length rule + relative coverage, bulge remover with `PathProcessor` + coverage gluing, ec remover with iterative coverage bound, init cleaning, post isolated edges, persistent-set iteration semantics). F602: MCP `assemble_de_bruijn_spades`; algorithm doc §5.3.4; the "SPAdes iteration not opened / not computed" statements of F221 are replaced.

**Not modelled, exact remainder (F603 open).** (1) `GenomicInfoFiller` / `utils/coverage_model/kmer_coverage_model.cpp` `KMerCoverageModel::Fit` (EM mixture on the k-mer coverage histogram that yields `ec_bound`, `trusted_bound` and `estimated_mean`) - replaced by the parameters `coverageBound`, `meanCoverage`; (2) `omnigraph::ParallelBulgeRemover` (`br.parallel true`: buffered `FindBulges`/`RetainIndependentBulges`/`ProcessBulges`) - the sequential `BulgeRemover` is used, identical unless two bulges of a buffer interact; (3) `projects/spades/gap_closer.cpp` `GapCloser` (needs read mapping to the graph ends); (4) `mismatch_correction.cpp` (needs read mapping; it is not a k-mer-only stage); (5) `pair_info_count.cpp`, `distance_estimation.cpp`, `repeat_resolving.cpp` (paired libraries, path extension); (6) `SelfConjugateDisruptor`, `RemoveHiddenEC`, `rcc` `RelativeCoverageComponentRemover`, topology/`mfec` removers (disabled by default); (7) `EarlyTipClipperProcessor` (opened; only added to the construction stages when `gap_closer_enable` is false); (8) tie orders of `std::sort`/hash iteration (fixed to key then edge id), palindromic isolated cycles; (9) BayesHammer read correction of `spades.py`.

## R4-WP8b addendum (2026-12-05): explicit node / arc Tour Bus, Dijkstra identity swap, empty paths, ticket lists, fold arcs, `correctGraphLocally` (F545-F549)

**Sources opened (text, Velvet 1.2.10 `dzerbino/velvet` `src/`, fetched earlier in the campaign and re-read in full for this WP):** `correctedGraph.c` (all of it: `tourBus`, `tourBusNode`, `tourBusArc`, `comparePaths`, `extractSequence`, `compareSequences`, `mapSlowOntoFast`, `mapDistancesOntoPaths`, `cleanUpRedundancy`, `remapNodeOntoNeighbour`, `remapNodeArcsOntoTarget`, `remapNodeMarkersOntoNeighbour`, `remapNodeTimesOntoTargetNode`, `remapNodeInwardReferencesOntoNode`, `remapNodeFibHeapReferencesOntoNode`, `remapBackOfNodeOntoNeighbour` with `remapBackOfNodeMarkersOntoNeighbour` / `remapBackOfNodeDescriptorOntoNeighbour` / `remapBackOfNodeTimesOntoNeighbour` / `remapBackOfNodeArcsOntoNeighbour`, `remapEmptyPathOntoMiddlePath` with the simple and the devious marker variants, `remapNodeTimesOntoForwardMiddlePath` / `...TwinMiddlePath`, `foldSymmetricalNode`, `transferNodeData`, `concatenateNodesAndVaccinate`, `simplifyNode`, `concatenatePathNodes`, `concatenateCommonTodoLists`, `concatenateTodoListIntoActive`, `nextTodoTicket`, `initializeTodoLists`, `determineEligibleStartingPoints`, `updateNodeStatus`, `getTipLength`, `clipTipsHard`, `correctGraph`); `graph.c` (`createArc`, `createAnalogousArc`, `getArcBetweenNodes`, `destroyArc`, `destroyNode`, `splitNodeDescriptor`, `appendDescriptors`, `directlyAppendDescriptors`, `reallocateNodeDescriptor`, `reduceNode`, `setMultiplicity`, `incrementVirtualCoverage`, `setMarker`, `setNodeStatus` / `setSingleNodeStatus`, `renumberNodes`, `getDestination(NULL) = NULL`); `passageMarker.c` (the marker / twin-marker pair, `setNextInNode`, `extractPassageMarker`, `destroyPassageMarker`, `addPassageMarker`, `addUncertainPassageMarker`, `transposePassageMarker`, `disconnectNextPassageMarker`, `concatenatePassageMarkers`, `isInitial` / `isTerminal`, start / finish / offsets stored on the twin); `concatenatedGraph.c` (`concatenateStringOfNodes`, `concatenateGraph`: loop bound `nodeIndex < nodeCount`); `locallyCorrectedGraph.c` (all 557 lines) and its call site `shortReadPairs.c` (`expandLongNode`, `markInterestingNodes`, `handicapNode`, `unmarkNode`, `getMarkedNodeList`). Files are in the session scratchpad (`velvet_full/src/src`).

**F545 (a, deviations 9 / 11 completed): explicit node / arc graph, arc moves of `remapBackOfNodeArcsOntoNeighbour`, the Dijkstra identity swap of `remapBackOfNodeTimesOntoNeighbour`, `extractSequence`.** New `SequenceAssembler.VelvetGraph.cs` (nodes with twin, one descriptor string per strand, virtual coverage, doubly linked arc lists with twin arcs, two-orientation passage markers with mirrored node lists, `concatenateGraph`), `SequenceAssembler.VelvetTourBus.cs` (`VelvetCorrectedGraph` = `correctedGraph.c` function by function: ticket lists as real linked lists, `Time` as `double`, C integer division for every coordinate), `SequenceAssembler.VelvetTourBusAdapter.cs` (unitig graph -> explicit graph: pair j = ordinal rank of the smaller spelling, descriptor = last nucleotide of every k-mer, arcs in signed-id order with their (k+1)-mer multiplicity; explicit graph -> strand-closed k-mer set restricted to the k-mers that existed before the Tour Bus + coverage written back to the k-mer counts; even k and self-twin unitigs have no Velvet twin node and keep the unitig model). For a slow-to-fast split `remapBackOfNodeArcsOntoNeighbour(source = slow, target = fast)` moves the arcs into the twin of the slow node onto the twin of the fast node (`remapNodeArcsOntoTarget`, which also merges the ticket lists) and creates one arc fast -> slow whose multiplicity is the sum of the slow node's outgoing multiplicities (`createAnalogousArc` adds into the existing arc); the fast-to-slow split is the same with the roles of the nodes swapped and the front of the fast descriptor given to the slow node (`splitNodeDescriptor(source, target, offset)`). `remapBackOfNodeTimesOntoNeighbour` copies the source's time and predecessor onto the target and then sets `previous[source] = target` (the identity swap: from now on the Dijkstra tree reaches the remainder of the source *through* the target). **Two deviations of the earlier unitig model found while porting:** (i) `updateNodeStatus` / `setNodeStatus` mark a node *and its twin* as done (the unitig model marked the start node only), so a bubble entered from its downstream strand finds its join node visited and stays: with the heap order of equal-multiplicity strands decided by the node numbering, the explicit port merges 123 of 240 planted single bubbles (fuzz seed 143009), the rest keep exactly the raw bubble (algorithm doc section 5.4 row 13); (ii) `extractSequence` loops `for (marker = next(path); !isTerminal(marker); ...)`, i.e. it stops before the terminal marker, so the join node is **not** part of the compared sequences (and not of the `MAXREADLENGTH` test); the unitig model compared branch + join node (Example 1f: 7 + 24 = 31 characters, LCS 30, divergence 1/31 instead of 1/7). Hand check: 60-nt genome at 3x with one SNP copy, k = 7, `maxBubbleDivergence` 0.14 keeps the bubble (4 contigs), 0.15 merges (1 contig); the unitig model merges at 0.14.

**F546 (b, deviation 10 completed): `foldSymmetricalNode` markers, arcs, hairpin arc.** The marker list of the node (captured *before* the node / twin swap by arc count, as in C) is re-inserted on the twin with the halved marker coordinates; the Dijkstra block as before; `remapNodeInwardReferencesOntoNode(twin, node)`; `concatenateTodoLists(node, twin)`; the twin's arcs are re-created on the node (`createAnalogousArc`, skipping the arc to the node itself), their multiplicities summed, destroyed, and `createArc(twin, node)` is given the sum (hairpin arc). 81 folds in the corpus.

**F547 (c): `remapEmptyPathOntoMiddlePath`, `concatenateTodoLists`, in-run concatenation.** Slow nodes that bypass fast nodes (or vice versa) are `reduceNode`d (descriptor emptied), the arc start -> finish is replaced by the arcs through the target path (`remapEmptyPathArcsOntoMiddlePathSimple`; `createAnalogousArc` + `destroyArc`) and the markers re-threaded; the devious variant (the target path already contains the arc) only re-threads markers and keeps the file-scope `untouchable` flag that C never resets; times are re-mapped forward and on the twin path. The two merge routines of the ticket lists (`concatenateCommonTodoLists`, `concatenateTodoListIntoActive`: merge of two id-sorted lists dropping tickets whose destination is reached from the active node, is in progress or is the node itself) are literal; `cleanUpRedundancy` ends with `concatenatePathNodes` -> `simplifyNode` -> `transferNodeData` + `concatenateNodesAndVaccinate` (Dijkstra state, heap references, starting / active node, ticket lists and the two path markers move before two nodes become one), then `correctGraph` runs `concatenateGraph` and `clipTipsHard`. The earlier model approximated the tickets by a sorted set.

**F548 (d): default and option.** `AssembleDeBruijn(..., bool explicitTourBus = true)` (MCP `assemble_de_bruijn.explicitTourBus`, `docs/mcp/tools/alignment/assemble_de_bruijn.{md,mcp.json}`): the oracle shows the unitig model differs from Velvet (pipeline contigs differ in 203 of the 300 corpus read sets: `extractSequence`, arc moves, identity swap, ticket merging, in-run concatenation), so the explicit port is the default; `false` keeps the previous unitig-graph model (also the single-strand model, which has no twin nodes). The pipeline continues from the strand-closed k-mer set of the surviving nodes, so an arc that Velvet re-points onto a node whose last k - 1 characters differ from the next node's first k - 1 is not an arc of the next stage (documented in the algorithm doc section 4.1).

**F549 (e): `correctGraphLocally`.** `VelvetLocalCorrection` (`SequenceAssembler.VelvetLocalCorrection.cs`) is `locallyCorrectedGraph.c`: `clipTipsVeryHardLocally` (marked nodes that are dead ends of the marked area on either strand, unique nodes excepted, are handicapped: status 10 / -10), the local Tour Bus with `tourBusNode_local` (no tickets, destinations of status other than 1 skipped, break when the node itself was handicapped), `tourBusArc_local` (no visited test), `comparePaths_local` (as `comparePaths`), `compareSequences` (without the `WORDLENGTH - length` test) and `cleanUpRedundancy_local` (the slow branch is handicapped, nothing is merged). The marked-area bookkeeping (`markInterestingNodes`, scaffold connections) belongs to the Pebble module and is the caller's; the Pebble port of this repository works on its own unitig node set, so the routine is not yet called from it (remainder).

**Oracle.** `tools/review/oracles/B10/tourbus_explicit_oracle.py` is an independent transcription of the C text above on node / arc / marker objects (it shares only the Fibonacci heap of `tourbus_oracle.py`, itself a transcription of `dfib.c`, and the unitig-graph builder of `wp5_oracle.py` for the initial graph). `corpus OUT 300 20261208 12000`: 300 stratified read sets drawn from a pool of 12000 (SNP / indel (1-9 bases) / multi-variant / repeat / palindromic genomes with and without indels, equal-depth ties, strand-mixed reads, clip on / off, `maxLen` {100, 30}, divergence {0.2, 0.05, 0.5}, gaps {3, 0, 5}; isolated cycles excluded - the two unitig builders rotate a cycle differently - and 2 pool cases excluded because C reads a dangling heap handle, undefined behaviour). **C# = oracle on 300/300** for the graph after the Tour Bus loop, after `concatenateGraph`, after `clipTipsHard` (every node: length, both descriptors, coverage, every arc with multiplicity), the merge order (fast / slow path node ids), the operation counts and the exported k-mer set. Operations reached (cases): equal-length remap 230, slow-to-fast split 178, fast-to-slow split 149, Dijkstra identity swap 214, ticket-list merge into the active node 266 / of two other nodes 264, `foldSymmetricalNode` 81, empty path simple 31 / devious 1, `simplifyNode` 266. Stress: 4000 random read sets 3996/4000 identical (the 4 differences are isolated cycles, i.e. initial graphs). One divergence found and fixed while building the oracle: `0 / 0` multiplicity quotient (a reduced node of length 0 and an arc of multiplicity 0) is NaN in C and C# but was +inf in the first Python version. `local 160 20261209`: 160 `correctGraphLocally` runs on random marked areas (random subset, order, unique nodes; 110 clip a tip, 63 handicap a bubble branch): statuses of all nodes identical **160/160**, graph unchanged.

**Tests.** `SequenceAssembler_VelvetExplicitTourBus_Tests` (new): `ExplicitTourBus_NodesArcsMergesAndKmers_MatchTheCTranscription_300Cases`, `CorrectGraphLocally_Statuses_MatchTheCTranscription_160Cases`, `CorrectGraphLocally_HandCase_TipAndSlowBranchAreHandicapped_NothingElse` (hand derivation in the test), `SplitNodeDescriptor_SourceKeepsTheBack_TargetTakesTheFront_AndTheTwinsFollow` (ACGTAC / GTACGT offset 4 -> GTAC / GTAC and AC / GT), `CreateArc_Hairpin_HasMultiplicityTwoAndIsItsOwnTwin_AnalogousArcDoublesAForwardReference`, `ConcatenateGraph_ChainOfSimpleNodes_AppendsDescriptorsAndSumsCoverage`, `ExplicitTourBus_ComparesTheBranchesAlone_WhileTheUnitigModelAlsoCountedTheJoinNode` (0.15 / 0.14 / unitig), `ExplicitTourBus_Pipeline_KeepsTheInputKmers_IsStrandClosed_AndDiffersFromTheUnitigModel`; MCP `AssembleDeBruijn_ExplicitTourBus_DelegatesVelvetExplicitNodeArcGraph`. `SequenceAssembler_TourBusVelvetOrder_Tests` keeps its unitig-model oracle rows (`tourbus_oracle.jsonl`, 260 cases) and now passes `explicitTourBus: false`: it is the regression test of the retained model, not of Velvet.

**Existing expectations changed by the default flip (all from the C text, none weakened).** `SequenceAssembler_AssembleDeBruijn_Tests`: `MaxBubbleLength_BoundsTheSumOfTheNodeLengthsAfterTheOrigin` 29 / 30 / 31 / 100 -> 6 / 7 / 31 / 100 (the compared path is the 7-character branch, `extractSequence` stops before the join node, `seqLength > MAXREADLENGTH` fails below 7); `MaxBubbleDivergence_IsOneMinusLcsOverTheLongerBranch` 0.03 / 0.04 -> 0.14 / 0.15 (1 - 6/7 = 0.1429 instead of 1 - 30/31); `MaxBubbleGaps_...` same values (LCS 6 of 7 instead of 30 of 31); `ThreeSubstitutionsPassAtThreeGapsAndFailAtTwo`: the 11-character branches differ in 3 (3/11 = 0.27 > 0.2), so the pass needs `maxBubbleDivergence` 0.28 and the default keeps the bubble; `RemovesASingleBaseDeletionBranch` became `SingleBaseDeletionBranch_IsComparedOnlyWhenWithinTheGapAllowanceOfK` (branches CGGC / GGC of 4 and 3 characters: `WORDLENGTH - length = 4 > MAXGAPS` -> not compared, 4 contigs; `maxBubbleGaps` 4 admits them at divergence 0.25, merged only above it; the independent oracle also gives 0 merges); the 7 pinned `BubbleRemoval_MatchesVelvetOracle` rows are the oracle of the unitig-graph model and now run with `explicitTourBus: false`. Fuzz `PlantedBubbles_RemovalRecoversTheErrorFreeGenome` runs with `maxBubbleDivergence` 0.3 (three adjacent substitutions: 3 of k + 2 >= 11 characters). `SequenceAssembler_TourBusVelvetOrder_Tests` (260 unitig-model oracle rows) passes `explicitTourBus: false`. The two MultiK fuzz tests and the `AssembleDeBruijn_*OnlyRemovesKmers` fuzz tests failed during development on the first export (even k has self-complementary k-mers, which have no twin node: even k and self-twin graphs now throw `InvalidOperationException` in `ToVelvetGraph` and fall back to the unitig model; the spelling can invent k-mers where re-pointed arcs joined nodes of different overlap: the exported set is intersected with the k-mers before the Tour Bus), they pass unchanged.

**Exact remainder (R4-WP8b, not blocked, time).** (1) Velvet's node *numbering* (read order of `preGraphConstruction.c` splay-table node creation, `concatenatedPreGraph.c`, `renumberNodes`) and with it the exact roadmap / marker order and the tie order of the two strands of the heaviest arc (which decides whether a planted bubble is entered from upstream, row 13 of the deviation table): needs a port of `preGraphConstruction.c` + `graphReConstruction.c` (read threading); pairs are numbered by ordinal spelling. (2) Real read passage markers and read starts (`-read_trkg`): `remapNodeMarkersOntoNeighbour` / `remapBackOfNodeMarkersOntoNeighbour` / `foldSymmetricalNodeReads` / `commonNodeReads` act on them; the graph has none, so only the two path markers exist. (3) Reference sequences (`pathContainsReference`). (4) `correctGraphLocally` is not called from the repository's Pebble port (`expandLongNode`'s marked area needs the Pebble scaffold connections on `VelvetGraph`). (5) The pipeline continues from the k-mer set (arcs between nodes with mismatching overlaps are dropped). (6) Single-strand model without twins keeps the unitig-graph Tour Bus.

## R4-WP13 addendum (F640-F643): Velvet Pebble residuals

Velvet 1.2.10 sources read as text (neutral User-Agent, already fetched in R4-WP7/8): `graphReConstruction.c` (`fillUpGraph`, the read walk with `addReadStart` / `blurLastShortReadMarker`), `graph.c` (`addReadStart`, `blurLastShortReadMarker`, `getInsertLength`, `setInsertLengths`), `scaffold.c` (`computePartialReadToNodeMappingShort`, `projectFromSingleRead`, `projectFromReadPair`, `countCoOccurences`, `measureCoOccurences`, `estimateLibraryInsertLength(s)`, `estimateMissingInsertLengths`, `cleanScaffoldMemory`, `buildScaffold`), `graphStats.c` (`estimated_cov`, `compareNodeCovs`), `run2.c` (order of `estimated_cov`, `-ins_length_sd` default `insertLength / 10`, `exploitShortReadPairs` rounds), `shortReadPairs.c` (`expandLongNode`: `correctGraphLocally` before every `findOppositeNode`; `markInterestingNodes`, `handicapNode`, `pathIsClear`), `locallyCorrectedGraph.c` (`prepareGraphForLocalCorrections`: `MAXREADLENGTH` 100, `MAXDIVERGENCE` 0.2, `MAXGAPS` 3 - never changed by `run2.c`).

- **F640 read-start annotation.** Defect: the port treated a read that merely enters a node as blurred (position and offset -1 into `projectFromSingleRead` / `projectFromReadPair`), a convention recorded in R4-WP7b because the code that creates Velvet's read-start annotation was not traced. It is `fillUpGraph`: one marker per (read, node) with `position` = coordinate of the read's first k-mer on the node and `offset` = its index in the read; a read that enters a node is (0, j); only a second, separate run blurs `position` to -1 and keeps the first run's offset; short-read offsets are never negative (the `length^2/16` variance term of `projectFromSingleRead` never applies). Oracle `pebble_ext_oracle.py annot` (a literal k-mer-walk transcription of `fillUpGraph` on the unitig graph, independent of the C# sequence matching): 140 genomes (k 11-15, reads of both strands, 0-1 % errors): C# markers identical in 140/140 (more than 5000 markers, over 100 entering (0, j) markers, blurred ones present). The four older corpora were regenerated with the new default: 19 of 396 rows changed contigs.
- **F641 `estimateLibraryInsertLength` and `-exp_cov auto`.** Defect: an insert length and an expected coverage were mandatory. A library with `InsertLength = null` is estimated at the start of every Pebble round on the current graph and forgotten at its end (`cleanScaffoldMemory`); the observations, median, interval-censored variance (observations in (0, 5 median), integer arithmetic) and the integer deviation `(long) sqrt(variance)` are `estimateLibraryInsertLength`; `InsertStdDev = null` = `insert / 10` (`run2.c`). `expectedCoverage = null` = `estimated_cov`. Oracle `est` (140 genomes, one or two libraries, estimated / given inserts, mate flag, 60 % `-exp_cov auto`, 0-0.2 % errors; rows without any on-node pair are not generated because Velvet would divide by a zero variance sum): C# contigs equal in 140/140 (119 rows with an estimated library, 96 with auto coverage, 134 rows where Pebble joins nodes), and `estCov` equals `EstimateExpectedCoverage` on all 96 auto rows (1e-12). Hand checks: `AutoCoverage_IsTheLengthWeightedMedianOfTheNodeCoverages` (20.0 and the integer half).
- **F642 `correctGraphLocally` in the Pebble stage.** Defect: Velvet calls it before every `findOppositeNode`; the port did not. The working nodes are turned into a `VelvetGraph` snapshot (F545), the marked statuses are set, `VelvetLocalCorrection` (F549, oracle-validated on 160 status vectors) runs over the marked list in Velvet's linked-list order and the statuses (+-10 = handicapped) are copied back; the arc multiplicity of the snapshot is the (k+1)-mer count of the reads on both strands (at least 1; the unitig graph has overlap arcs without read support). Option `localCorrection` (default true). Oracle `local` (150 genomes with 0.2-0.6 % read errors, mixture of rows where the correction changes the result and where it does not; the oracle builds the same snapshot in Python and runs the explicit Python `Local` of `tourbus_explicit_oracle.py`): C# equals the oracle with the correction on and off in 150/150 rows; it changes the contigs in 100 of them.
- **Changed old-behaviour expectations (sourced, no invariant weakened):** the four Pebble corpora (`pebble_oracle`, `_single_`, `_jumps_`, `_libs_`) regenerated with the new defaults (annotation + `correctGraphLocally`); the MCP test that expected an exception for a second library without insert length now expects the estimate (an explicit 0 still throws).
- **F643 not done / exact remainder (R4-WP13).** (1) `recenterNode` / `absorbExtensionInScaffold` / `adjustShortReads`: the port rebuilds the scaffold from the sequence match of the reads after every merge instead of updating Velvet's persistent connection lists and read markers incrementally; an exact port needs the explicit graph with per-node `ShortReadMarker` arrays (`VelvetGraph` has passage markers, not read starts) and a persistent scaffold, i.e. a rewrite of the Pebble stage on `VelvetGraph` (not blocked, not done in the 140 minutes: roughly 1500 lines of `shortReadPairs.c` / `scaffold.c`). The visible consequences are listed in the algorithm doc (handicap statuses are recomputed at every step; reads starting in the first k - 1 bases of a node joined through a jump). (2) `projectFromLongRead` needs long-read passage markers in the Pebble scaffold, i.e. Rock Band and Pebble on one graph (Rock Band here has its own marker model). (3) Velvet's node numbering by read order (heap tie order, R4-WP8b open item) and `-cov_cutoff auto`.
