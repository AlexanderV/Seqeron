# Evidence Artifact: ASSEMBLY-OLC-001

**Test Unit ID:** ASSEMBLY-OLC-001
**Algorithm:** Overlap-Layout-Consensus (OLC) genome assembly — overlap detection (`FindAllOverlaps`) and OLC assembly (`AssembleOLC`)
**Date Collected:** 2026-06-13

---

## Online Sources

### Compeau, Pevzner & Tesler (2011) — "How to apply de Bruijn graphs to genome assembly", Nature Biotechnology

**URL:** https://www.cs.umb.edu/~rvetro/vetroBioComp/CancerGenome/Assembly/Compeau2011%20How%20to%20apply%20de%20Bruijn%20graphs%20to%20genome%20assembly.pdf (open-access mirror of Nat Biotechnol 29:987–991, DOI 10.1038/nbt.2023)
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed paper)

**Retrieved by:** WebSearch query `Compeau Pevzner Tesler "How to apply de Bruijn graphs to genome assembly" Nature Biotechnology 2011 overlap graph Hamiltonian path reads`, then WebFetch of the PDF mirror above.

**Key Extracted Points:**

1. **Overlap graph:** Each sequencing read becomes a node in a directed graph; an edge from read A to read B indicates "the suffix of A matches the prefix of B, with the overlap length exceeding a minimum threshold."
2. **Layout = Hamiltonian path:** "The genome assembly problem via overlap graphs reduces to finding a Hamiltonian path — a path visiting each node exactly once. If such a path exists, traversing it and merging overlapping reads in order reconstructs the original genomic sequence."
3. **Computational difficulty:** "finding a Hamiltonian path is NP-complete"; no known polynomial-time algorithm exists for the general case. This motivates heuristic layout and the shift to de Bruijn / Eulerian formulations.

### Langmead (JHU) — "Overlap Layout Consensus assembly" lecture notes

**URL:** https://www.cs.jhu.edu/~langmea/resources/lecture_notes/assembly_olc.pdf
**Accessed:** 2026-06-13
**Authority rank:** 3 (teaching notes by an established author; cite the primaries they reflect)

**Retrieved by:** WebSearch query `Ben Langmead overlap layout consensus shortest common superstring greedy assembly example reads GTACGTACGTA`, then WebFetch of the PDF; binary PDF extracted locally with `pypdf` (page-by-page `extract_text`).

**Key Extracted Points:**

1. **Three stages (p.4):** "**Overlap** — Build overlap graph. **Layout** — Bundle stretches of the overlap graph into contigs. **Consensus** — Pick most likely nucleotide sequence for each contig."
2. **Overlap definition (p.5):** for strings X, Y and minimum length `l`, find the length-`l` substring at the start of Y in X "going right-to-left", then "extend to left; … we confirm that a length-6 prefix of Y matches a suffix of X." I.e. the overlap is the longest suffix of X equal to a prefix of Y, length ≥ `l`.
3. **Longest match only (p.10):** "Assume for given string pair we report only the longest suffix/prefix match."
4. **Overlap-graph edge weight (p.20–25):** edges are labeled with the overlap length; the `to_every_thing_turn_turn_turn_there_is_a_season` example (`l = 4, k = 7`) shows edge weights 4, 5 and 6.
5. **Layout — transitive reduction (p.21–24):** "Remove transitively-inferrible edges, starting with edges that skip one node" (then two nodes); "Some edges can be inferred (transitively) from other edges."
6. **Layout — contig emission (p.25):** "Emit contigs corresponding to the non-branching stretches"; branching at an unresolvable repeat splits the layout into multiple contigs (`Contig 1` / `Contig 2`).
7. **Consensus (p.28):** "At each position, ask: what nucleotide (and/or gap) is here? … Take consensus, i.e. majority vote."
8. **Complexity (p.10, p.16):** suffix-tree overlap is `O(N + a)`; all-pairs dynamic-programming overlap is `O(d²n²) = O(N²)` where `d` = #reads of length `n`, `N = dn`, `a` = #overlapping pairs (worst case `a = O(d²)`).

### Langmead (JHU) — "Assembly & Shortest Common Superstring" lecture notes

**URL:** https://www.cs.jhu.edu/~langmea/resources/lecture_notes/16_assembly_scs_v2.pdf
**Accessed:** 2026-06-13
**Authority rank:** 3 (teaching notes by an established author)

**Retrieved by:** same WebSearch as above; WebFetch of the PDF; binary PDF extracted locally with `pypdf`.

**Key Extracted Points:**

1. **First law of assembly (p.16):** "If a suffix of read A is similar to a prefix of read B … then A and B might overlap in the genome."
2. **Overlap graph (p.23–25):** "Each node is a read. Draw edge A → B when suffix of A overlaps prefix of B." Worked example: "Nodes: all 6-mers from `GTACGTACGAT`. Edges: overlaps of length ≥ 4" — the displayed edge weights are 4 and 5 (verified by re-derivation, see Test Datasets).
3. **Greedy-SCS (p.45):** "Greedy-SCS: in each round, merge pair of strings with maximal overlap. Stop when there's 1 string left. `l` = minimum overlap." Worked trace (`l = 1`) on input `AAA AAB ABB BBB BBA` → `AAABBBA` (length 7).
4. **Greedy is not optimal (p.57):** a different merge order on the same input gives `AAABBABBB` (length 9); "Greedy answer isn't necessarily optimal."
5. **Repeats foil assembly (p.58–62):** assembling length-6 substrings of `a_long_long_long_time` is "Foiled by repeat!"; using length-8 substrings (one substring `g_long_l` spans all three `long`s) recovers the whole string. Repeats longer than the read length cannot be resolved.

---

## Documented Corner Cases and Failure Modes

### From Compeau, Pevzner & Tesler (2011)

1. **NP-completeness of exact layout:** finding a Hamiltonian path through the overlap graph is NP-complete, so an exact polynomial OLC layout does not exist in general; practical assemblers use heuristics.

### From Langmead OLC notes

1. **Unresolvable repeats split contigs:** a repeat longer than the read length creates branching in the overlap graph; the layout breaks into multiple contigs rather than one (p.25).
2. **Spurious subgraphs from sequencing error:** error-induced mismatches create dead-end branches that should be pruned (p.26).
3. **Report only the longest overlap per ordered pair (p.10).**

### From Langmead SCS notes

1. **Greedy layout is suboptimal (p.57):** greedy maximal-overlap merging can yield a longer-than-minimal superstring; it is a heuristic, not an exact SCS solver.
2. **Repeats below resolution length collapse (p.58–60):** k-mers/reads shorter than the repeat period cannot distinguish repeat copies.

---

## Test Datasets

### Dataset: GTACGTACGAT 6-mer overlap graph (Langmead SCS notes p.24–25)

**Source:** Langmead, "Assembly & Shortest Common Superstring", p.24–25; edge weights re-derived from the suffix-prefix definition (longest suffix of A equal to a prefix of B, length ≥ 4).

The 6 distinct 6-mers of `GTACGTACGAT` are `GTACGT, TACGTA, ACGTAC, CGTACG, GTACGA, TACGAT`. With minimum overlap 4, the directed overlap graph has the following 12 edges (A → B : overlap length):

| A | B | Overlap |
|---|---|---------|
| GTACGT | TACGTA | 5 |
| GTACGT | ACGTAC | 4 |
| TACGTA | ACGTAC | 5 |
| TACGTA | CGTACG | 4 |
| ACGTAC | GTACGT | 4 |
| ACGTAC | CGTACG | 5 |
| ACGTAC | GTACGA | 4 |
| CGTACG | GTACGT | 5 |
| CGTACG | TACGTA | 4 |
| CGTACG | GTACGA | 5 |
| CGTACG | TACGAT | 4 |
| GTACGA | TACGAT | 5 |

The source slide displays exactly these edge weights (4 and 5). The graph is symmetric in count: 12 directed edges total.

### Dataset: Greedy chain merge (consensus of an unambiguous tiling)

**Source:** Langmead OLC p.5 (longest suffix-prefix overlap) + consensus by concatenation along the chain.

| Reads (5-base overlaps) | Expected single contig |
|-------------------------|------------------------|
| `AAAAACCCCC`, `CCCCCGGGGG`, `GGGGGTTTTT` | `AAAAACCCCCGGGGGTTTTT` (length 20) |

Each adjacent pair shares a length-5 suffix-prefix overlap; merging along the chain (`A + B[overlap:]`) yields a 20-base superstring of all three reads.

### Dataset: Single suffix-prefix overlap (Langmead OLC p.5)

**Source:** Langmead OLC p.5.

| X | Y | l | Longest overlap (suffix X = prefix Y) |
|---|---|---|----------------------------------------|
| `CTCTAGGCC` | `TAGGCCCTC` | 3 | 6 (`TAGGCC`) |

---

## Assumptions

1. **ASSUMPTION: exact-match (identity = 1.0) overlap for canonical numeric cases.** The numeric datasets above assume error-free reads (identity 1.0). The sources also discuss approximate overlaps (mismatch/gap via dynamic programming, OLC p.11–15), but the published numeric examples (GTACGTACGAT graph, greedy traces) are stated for exact matches. The repository `minIdentity` parameter generalizes this; canonical tests use identity 1.0 where exact integer overlaps are published, and a separate case exercises the identity threshold.
2. **ASSUMPTION: empty-input → empty result.** No source explicitly specifies the behavior for an empty read set; the repository returns an empty `AssemblyResult`. This is the natural identity case and is treated as a trivially-correct edge, not a source-derived value.

---

## Recommendations for Test Coverage

1. **MUST Test:** `FindAllOverlaps` on the `GTACGTACGAT` 6-mers (minOverlap 4) returns exactly the 12 directed edges with the overlap lengths in the table — Evidence: Langmead SCS p.24–25 (re-derived).
2. **MUST Test:** `FindAllOverlaps` never emits self-overlaps (`ReadIndex1 != ReadIndex2`) and the reported `OverlapLength` is the longest suffix-prefix match ≥ minOverlap — Evidence: Langmead OLC p.5, p.10.
3. **MUST Test:** `AssembleOLC` on an unambiguous 5-overlap tiling (`AAAAACCCCC`,`CCCCCGGGGG`,`GGGGGTTTTT`) reconstructs the single contig `AAAAACCCCCGGGGGTTTTT` — Evidence: Langmead OLC p.5 + consensus by chain merge.
4. **MUST Test:** `AssembleOLC` on three non-overlapping reads returns 3 singleton contigs (no edges in the overlap graph) — Evidence: Compeau/Pevzner overlap-graph definition (no edge below threshold) + Langmead OLC layout.
5. **SHOULD Test:** identity threshold gates overlap acceptance (7/8 = 0.875 accepted at 0.85, rejected at 0.95) — Rationale: `minIdentity` is a correctness-affecting parameter of overlap detection (OLC p.11–15 generalization).
6. **SHOULD Test:** `MinOverlap` boundary — an overlap exactly equal to `minOverlap` is accepted, one below is rejected — Rationale: threshold semantics (OLC p.5 `l`).
7. **SHOULD Test:** invariant — every contig length ≤ sum of read lengths and ≥ longest single read; total result length is recomputed consistently — Rationale: a merged superstring cannot exceed the concatenation length and cannot be shorter than its longest constituent.
8. **COULD Test:** repeat limitation — assembling reads with an internal repeat does not falsely collapse into one contig shorter than the source genome — Rationale: documented repeat-foils-assembly behavior (SCS p.58–62).

---

## References

1. Compeau PEC, Pevzner PA, Tesler G. 2011. How to apply de Bruijn graphs to genome assembly. *Nature Biotechnology* 29(11):987–991. https://doi.org/10.1038/nbt.2023 (open-access mirror: https://www.cs.umb.edu/~rvetro/vetroBioComp/CancerGenome/Assembly/Compeau2011%20How%20to%20apply%20de%20Bruijn%20graphs%20to%20genome%20assembly.pdf)
2. Langmead B. Overlap Layout Consensus assembly (lecture notes, Johns Hopkins University). https://www.cs.jhu.edu/~langmea/resources/lecture_notes/assembly_olc.pdf
3. Langmead B. Assembly & Shortest Common Superstring (lecture notes, Johns Hopkins University). https://www.cs.jhu.edu/~langmea/resources/lecture_notes/16_assembly_scs_v2.pdf

---

## 2026-09 review

**Sources actually opened / consulted:** Langmead `overlap`/`pick_maximal_overlap`/`greedy_scs`
Python (Coursera "Algorithms for DNA Sequencing"), opened at
`https://raw.githubusercontent.com/kywertheim/Greedy_shortest_common_superstring/main/main.py`;
Biopython 1.79 `dumb_consensus` source
(`https://raw.githubusercontent.com/biopython/biopython/biopython-179/Bio/Align/AlignInfo.py`);
WebSearch snippets for Blum et al. 1994 (J ACM 41:630, GREEDY merges max-overlap pairs), for
the overlap-graph form of GREEDY ("order edges non-increasingly … pick e if it shares no head or
tail with a previously picked edge and is not cycle-closing", arXiv 2111.03968 / 1707.07727),
and Myers 2005 (Bioinformatics 21 Suppl 2:ii79: contained reads deleted from the graph).
Primary PDFs (jhu.edu, oup.com, arxiv.org, cwi.nl) were blocked by the egress proxy.

**Reference values** (scratch `ref_olc.py`: Langmead greedy_scs list-of-contigs variant + an
independent edge-GREEDY/containment/dumb_consensus(0.5, 'N') implementation; both agree):

| Reads | l | id | Reference contigs | Pre-fix code |
|---|---|---|---|---|
| 6-mers of GTACGTACGAT | 4 | 1.0 | `GTACGTACGAT` | 5 contigs (cycle → 4 unmerged singletons + `GTACGAT`) |
| AAAAACCCCC ×2, CCCCCGGGGG | 5 | 1.0 | `AAAAACCCCCGGGGG` | 2-cycle → reads left unmerged |
| TTTTCATGCA, GGGGGATGCA, CATGCAAAAA, TGCACCCCCC | 4 | 1.0 | `TTTTCATGCAAAAA`, `GGGGGATGCACCCCCC` | 3 contigs |
| AAAAACCCCC, CCCCCGGGGG, GGGGGTTTTT, CCCGG | 3 | 1.0 | `AAAAACCCCCGGGGGTTTTT` | + spurious `CCCGG` |
| ACGTTGCTAC, TGCAACGGAT, GCAACGGATT | 5 | 0.8 | `ACGTTGCAACGGATT` (majority A) | `ACGTTGCTACGGATT` |
| ACGTTGCTAC, TGCAACGGAT | 5 | 0.8 | `ACGTTGCNACGGAT` (tie → N) | `ACGTTGCTACGGAT` |

## R1-WP17 (2026-12): strand model and seed prefilter

**Sources consulted:** WebSearch (snippets only; PDFs not opened): Myers 2005 *The fragment assembly string graph* (cbcb.umd.edu
Myers-string-graphs.pdf, publications.mpi-cbg.de Myers_2005_5447.pdf, PMC2881401, PMC3154397): reads from either strand,
only non-contained reads become vertices, bidirected edges, a walk spells a double-stranded molecule. Kececioglu & Myers 1995
(bidirected overlap graph) and Blum et al. 1994 (GREEDY) are cited from the algorithm doc, not re-opened. The pigeonhole bound is elementary.

**Strand decision:** default stays single-strand (`includeReverseComplement: false`): the documented model of `AssembleOLC` is the GREEDY
shortest-common-superstring of Blum 1994 / Langmead `greedy_scs` (no strand concept; F1 oracles are single-strand). Double-stranded
assembly (the model of real OLC assemblers) is the opt-in `true`.

**Oracle** `tools/review/oracles/B10/ASSEMBLY-OLC-001-strand.py`: whole-string greedy SCS over reads and reverse complements (contained reads
dropped on either strand, then repeatedly merge the pair of orientations with maximal exact overlap >= l); genomes have no repeated 10-mer on
either strand so the result is tie-free. 300 cases (seed 20261203) + 2000 cases (seed 7), l = 12, identity 1.0: C# `AssembleOLC(..., true)` equals the
oracle in all 2,300 (contig sets as min(contig, rc), `AssembledReads` = read count). Five cases are embedded in the unit tests.

**Seed prefilter numbers:** N = 2000 reads, length 100, 20 kb genome, 2 % substitutions, minOverlap 30, identity 0.9 (seed length 7): prefilter 1.08 s,
all-pairs scan 250.9 s (Debug), both give the same 13,935 edges. 5000 random read sets (alphabets ACGT / AC / ACGTNacgtn, lowercase, mutated, minOverlap 1-13,
identity 0..1) are identical to a private brute force reference.

## Change History

- **2026-12**: R1-WP17 — `AssembleOLC(reads, parameters, includeReverseComplement)` (bidirected GREEDY), seed-prefiltered `FindAllOverlaps` (identical output).


- **2026-09-28**: 2026-09 review — GREEDY layout (degree + no-cycle), containment removal,
  majority-vote consensus, threshold validation, documented default parameters.

- **2026-06-13**: Initial documentation.

## R1-WP18 (2026-12-04): gapped overlaps — OverlapAlignment, FindOverlapGapped, gapped OLC, MergeSequences, Scaffold fallback

**Aligner inventory (STEP 1).** `Alignment/SequenceAligner.cs` offers only *fitting* semi-global alignment (`SemiGlobalAlign`, `SemiGlobalAlignAffine`: query inside
reference, free reference ends) — no suffix/prefix (dovetail) overlap and no all-ends-free mode (B09.md "scope choice"). No suitable public API exists, so the single DP lives
in the new B10-owned file `Alignment/OverlapAlignment.cs` (Gotoh three-state, affine `open + (n-1)·extend`, traceback; `OverlapMode.SuffixPrefix` = ABySS, `AllEndsFree` = EMBOSS);
`SequenceAligner.cs` is untouched. Cross-batch request for B09: fold `OverlapAlignment` into `SequenceAligner` (overlap / all-ends-free modes) later; `MotifFinder.AlignmentConsensus.cs`
(Analysis) keeps a private copy of the EDNAFULL table that could call `OverlapAlignment`'s (internal) table instead (Analysis references Alignment).

**Sources opened (raw.githubusercontent.com, neutral User-Agent, text only, nothing built or run):**
- ABySS `MergePaths/MergeContigs.cpp` (661 lines): `createConsensus` (exact agreement, IUPAC subset, `N`, case mask), `mergeContigs` (chomp trailing `n`, `alignOverlap` on the two −d windows,
  accept `matches >= minOverlap(20) && matches/consensus.size() >= minIdentity(0.9)`, cut tail at `overlap_t_pos`, append consensus and `s[overlap_h_pos+1..]`, else `n` + contig).
- ABySS `Align/smith_waterman.cpp` + `.h`: `alignOverlap` — H(i,0) = 0 for all i (free A start), H(0,j) invalid, end = best H(N_a, j) (free B end), match 5, mismatch −4, gap open −12, extend −4 (extension decided from the back-pointer),
  `isMatch` (equal ignoring case / `N` / IUPAC subset), `Backtrack` (consensus: union code for mismatch, lower-case base for gap column).
- EMBOSS `emboss/merger.c` (552 lines; `merger_Merge` flank + column rule, `embAlignPathCalc`, `embAlignWalkNWMatrix` call) and `nucleus/embaln.c` (3518 lines; `embAlignPathCalc`: border row/column = substitution score only, i.e. free end gaps,
  gap = `maxa/maxb` running maxima with `gapopen` for the first and `gapextend` for further columns, compass diagonal unless a gap is strictly better, LEFT before DOWN; `embAlignWalkNWMatrix`: best last-row cell `>=`, last-column cell `>`, gap length recovered by `errbounds` 0.01).
  Observation: the right-flank branch of `merger_Merge` (`alen>blen` followed by `else if (alen && blen)` re-appending `a`) is unreachable because the walk always ends in the last row or column.

**Oracle** `tools/review/oracles/B10/gapped_overlap_oracle.py` (+ `gapped_overlap_harness.cs.txt`): line-by-line ports of `embAlignPathCalc`/`embAlignWalkNWMatrix`/`merger_Merge` (EDNAFULL 50/5), of ABySS `alignOverlap`/`Backtrack`/`createConsensus` and of the `mergeContigs` join rule, plus Biopython 1.88 `PairwiseAligner` scores.
Random read pairs (genome 30–90 bp; suffix/prefix 60 %, containment 20 %, unrelated 20 %; per-base substitution/deletion/insertion rate 0, 3 or 8 %; 15 % with an `N`), seeds 20261204 and 7, 3000 each:

| Check | Result |
|---|---|
| `Align(AllEndsFree, EDNAFULL, 50/5)` vs EMBOSS port: score / aligned strings + start offsets / `MergeSequences` output | 6000/6000 / 6000/6000 / 6000/6000 |
| same score vs Biopython `PairwiseAligner` (all end gaps 0, match 5, mismatch −4), `N`-free pairs | 5076/5079 (3 where EMBOSS charges a terminal gap that Biopython gives free) |
| `Align(SuffixPrefix, ABySS)`: exact optimum vs ABySS-port score | ≥ in 6000/6000; equal 5677, strictly better 323 (ABySS decides gap extension from the back-pointer — not an exact Gotoh optimum) |
| `Align(SuffixPrefix, requireTerminalPair)` vs Biopython (left overhang of A and right overhang of B free, other ends −∞; Biopython also admits the empty overlap, score 0), `N`-free | 5079/5079 |
| `Scaffold` two contigs, overlap 18–47 with substitutions/indels, gap estimate −ov+{0,0,0,1,−1,2} (seeds 11, 12, 3000 each) vs Python port of `mergeContigs` | 5959/6000 (the 41 others: the ABySS port merges a lower-score alignment, see above) |

Hand cases embedded in the unit tests come from the same ports (e.g. `TTGACCGATTACAGGTCCAATG` + `GATTACAGGTTCCAATGAAAC`: 50/5 → score 44, no gap; 10/2 → score 70 with the gap column `GATTACAGG-TCCAATG`, both equal Biopython; ABySS `ATCAGGTCGCATCTCACTCTCCCTCTAGGGGAT` / `GGTCGCATCTCATCTCCTCTAGGGGA`: 94 with a terminal gap column vs 85 with `requireTerminalPair`, Biopython strict 85).
Gapped OLC layout: random tilings (genome 240, reads of 80 every 20 bp, 1 % indels, MinOverlap 25, MinIdentity 0.9) 40/40 within edit distance 6 of the genome; three-read hand layouts reproduce the genome exactly (deletion kept, insertion out-voted).

**Decisions:** gapped overlaps are opt-in (`allowIndels`, `FindOverlapGapped`); `Scaffold`'s ABySS fallback is on by default because ABySS does it by default (it only fires for non-exact negative-gap overlaps with ≥ 20 matches and identity ≥ 0.9 — every earlier test with a short mismatching overlap still yields the 100-N gap).
Documented approximations: layout consensus is a progressive glue of neighbour alignments (not a true MSA); containment stays Hamming; no seed prefilter for gapped overlaps (O(N²L²)).

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

A16-2: the gapped overlap alignment scoring (`OverlapAlignment.Scoring`: substitution score for compatible / incompatible columns, gap open / extend scores, ABySS defaults 5/-4/-12/-4) is exposed as the optional `matchScore`, `mismatchScore`, `gapOpen`, `gapExtend` of `find_overlap_gapped`, `find_all_overlaps_gapped` and `assemble_olc` (`allowIndels`; the options are rejected without it). Hand-computed check through the wrapper: G[..40] vs G[20..] minus one base has 19 matching columns and one gap column, so the score is 19*5 - 12 = 83 (default and explicit ABySS values), 19*10 - 12 = 178 with matchScore 10, and no overlap qualifies when a gap costs -1000 (only 10 columns precede the deletion, minOverlap 15).

## R3-WP4b addendum (2026-12-04): EMBOSS merger -datafile matrices (A20-15d, F382)
Sources opened as text (raw.githubusercontent.com/kimrutherford/EMBOSS/master/emboss/data/, neutral User-Agent): `EDNAFULL` (Todd Lowe 12/10/92, 16 labels A T G C S W R Y K M B V H D N U; identical to the table already in `OverlapAlignment`), `EDNAMAT` (17 labels incl. X; +5 identical, -4 otherwise, T = U = 5), `EDNASIMPLE` (same pattern with +1 / -1). The data-file directory listing could not be read (GitHub API listing refused), so only these three nucleotide matrices were verified; other EMBOSS matrices (protein EBLOSUM*, EPAM*) are not nucleotide matrices. Oracle `emboss_matrices_oracle.py`: parser of the three data files + independent Gotoh all-ends-free DP (a gap of n costs open + (n-1)*extend): optimal scores equal C# on 90/90 rows (30 per matrix, penalties 50/5, 10/2, 5/5, with N and R symbols); every matrix cell equals the data file. The merged output for exact overlaps is matrix independent (test).


## R3-WP5 addendum (2026-12-04): generalized-suffix-array overlap and containment (F421); spurious-branch pruning (F422)

Sources: Gusfield, *Algorithms on Strings, Trees and Sequences* (1997) §7.10 (all-pairs suffix-prefix on the generalized suffix tree, each read closed by its own terminator), Ohlebusch & Gog (2010) Inf. Process. Lett. 110(3):123-128 (same problem on suffix array + LCP array / lcp-interval tree), Manber & Myers (1993) (suffix array, prefix doubling, pattern search by binary search), Kasai et al. (2001) (LCP in O(N)) — the paper/book texts were NOT opened in this session (books/paywalled; no reference code exists to read here): the implementation follows the published problem formulation and is validated exclusively by the differential tests against the existing exact scan; no third-party code was run. `SequenceAssembler.OverlapIndex.cs`: `ReadSuffixArray` over `S0$0 S1$1 …` (distinct terminators below every base), `AllPairsSuffixPrefix` (ancestors of the leaf of Sj enumerated deepest first with previous/next-smaller-value arrays of the LCP array; the suffixes of an lcp-interval of depth d that are followed by a terminator sort first, so the first ancestor that lists read i gives the longest overlap), `FindContainersExact` (substring occurrences by binary search; container = longest dominating host, lowest index on ties; offset = leftmost forward occurrence else leftmost reverse-strand occurrence), used by `FindAllOverlaps` / `RemoveContainedReads` when `MinIdentity` >= 1.0. The existing `src/SuffixTree` library was not edited or used (it indexes one text and exposes no leaf-to-read mapping for Gusfield's per-read terminators).

Reference numbers: the oracle is the existing all-pairs code (`FindAllOverlapsCore(useSeedFilter: false)` = `FindOverlap` per ordered pair; `FindContainer` per read), kept internal for the differential tests. 2,500 random read sets (2-8-letter alphabets, N, mixed case, periodic genomes, duplicates, reverse-complement reads, minOverlap 1-8): identical edges and order; 2,500 sets x {single, double strand} identical containers and offsets. Speed (Debug): 4,000 reads x 100 bp from a 60 kb genome, minOverlap 30 → 18,837 edges in 0.78 s; the all-pairs scan needs 176.5 s for 1,500 of them.

Spurious-branch pruning (Langmead OLC p.26): the notes only state that error-induced dead-end branches should be pruned and give no rule (re-read: Evidence "From Langmead OLC notes" 2); therefore nothing was implemented. What is missing, precisely: a sourced definition of a "spurious branch" for the greedy `AssembleOLC` layout (length threshold, coverage criterion, order relative to containment removal). The precise tip / bubble procedures (Myers 2005; SGA `trimLengthThreshold = 300`) exist in `AssembleStringGraph`.


## R3-WP9 addendum (2026-12-04): approximate-identity containment on the suffix array (F440) and what OLC leaves unsourced (F444)

Method (no new external source needed beyond F421's Manber & Myers substring search): the pigeonhole principle already proved and used for the overlaps in `FindAllOverlapsCore` (an overlap of length L with <= h mismatches contains an exact segment of length floor(L/(h+1))) applied to containment: a read of m bases with identity (m-h)/m >= `MinIdentity` in a host window has <= h = `MaxAllowedMismatches(m)` mismatches (the same double expression as `WindowIdentity`), so one of its h+1 disjoint segments of floor(m/(h+1)) bases matches exactly; all segments are looked up in the generalized suffix array, each hit gives one candidate (host, strand, start), candidates are verified by `WindowIdentity` >= `MinIdentity`, and the result is selected by `FindContainer`'s rules (longest dominating host, lowest index on ties; best identity, forward strand, leftmost start). Because every qualifying window is among the candidates the output cannot differ from the window search.

Reference numbers: oracle = `FindContainer` (internal, unchanged). 1,200 random read sets x 2 strand models at MinIdentity 0.8 / 0.9 / 0.95 (2-5 letter alphabets, N, mixed case, periodic genomes, substitutions, duplicates, reverse-complement reads) and 1,200 sets at identities {0, 0.5, 0.7, 0.8, 0.85, 0.9, 0.95, 0.99} on `FindContainersApproximate` directly: identical `(Container, Offset, Reversed)` for every read; boundary check `MaxAllowedMismatches` (100 bp: 10 @0.9, 5 @0.95, 20 @0.8; 20 bp: 2 @0.9). Speed (Debug, 4,400 reads x 100 bp, 2 % substitutions, MinOverlap 20, MinIdentity 0.9): seed filter 0.74 s for all reads vs the window search 2.0 s for 291 reads (~31 s extrapolated, ~40x). Approximate overlaps at the same identity use the existing pigeonhole prefilter (timing recorded in the test output).

Remaining unsourced in OLC (F444, precise): (1) greedy-`AssembleOLC` spurious-branch pruning - Langmead OLC p.26 says only that error-induced dead-end branches "should be pruned": no length threshold, no coverage rule, no bubble definition, no order relative to transitive reduction/containment; the sourced procedures (Myers 2005 tip/bubble, SGA `trimLengthThreshold` = 300) exist in `AssembleStringGraph` and would be a different algorithm on the greedy layout; (2) the greedy edge selection tie-break order (no source defines the order among equal-weight edges); (3) the default MinIdentity 0.9 / MinOverlap 20 / MinContigLength 100 (library defaults, not taken from a published assembler).

## R3-WP10 addendum (2026-12-05): approximate-identity overlaps on the suffix array (F450)

Method (no new external source; same pigeonhole argument as F440/the earlier prefilter, now per overlap length): an overlap of length L with identity >= `MinIdentity` has <= h_L = `MaxAllowedMismatches(L)` mismatches (same double expression as `WindowIdentity`), so one of the h_L+1 disjoint segments of seg_L = floor(L/(h_L+1)) bases of read j's prefix equals the aligned bases of read i exactly; as the overlap is a suffix of read i the segment at offset s = t*seg_L in read j sits at offset |S_i| - L + s in read i ("lines up with the end of read i"). Because occurrences do not depend on L, each distinct (segment length, offset) of read j is looked up once on the generalized suffix array (`ReadSuffixArray.Occurrences`); an occurrence (i, q) implies L = |S_i| - q + s and is kept only when seg_L == segment length, s/seg <= h_L and minOverlap <= L <= min(|S_i|, |S_j|); survivors are verified with the unchanged `WindowIdentity` test, the longest L per (i, j) wins, edges are sorted by (i, j) like the scan. No qualifying (i, j, L) can be lost. Single-global-seed prefilter retained as reference (`useSuffixArray: false`); all-pairs scan = `useSeedFilter: false`.

Reference numbers: 2,700 random read sets (identities 0.8/0.9/0.95 x 900; alphabets AC / ACGT / ACGTN / ACGTacgt; substitutions, N, lower case, periodic genomes, duplicates, reverse-complement reads; minOverlap 5-40; 2,044 sets with edges, 34,322 edges) identical (index, index, length, positions, order) to BOTH the old prefilter and the all-pairs scan; 200 sets x {reads, reads + reverse complements} (the two strand models' overlap inputs) identical. Speed (Debug, 4,400 reads x 100 bp, 2 % substitutions, MinOverlap 20, MinIdentity 0.9): 2.1 s, 23,650 edges (old: 59 s under load, F440); 1,500 reads: 0.23 s vs 2.47 s for the old global-seed prefilter (~10x; the gain grows with N because the seed is 8-9 bp instead of 6 bp for L >= 40). The new path is the default for MinIdentity < 1 (identical on every differential case); it falls back to the scan when no seed is guaranteed (seed < 1, e.g. MinIdentity 0).

Gapped overlaps (`allowIndels`): unchanged all-pairs alignment - no sourced exact-seed prefilter (an indel shifts the diagonal, so the pigeonhole diagonal argument does not hold; a gapped seed filter would be a different, unsourced algorithm).

## R4-WP2 addendum (2026-12-05): per-assembler `AssemblyParameters` defaults (F482)

Sources opened as text (raw.githubusercontent.com, neutral User-Agent): SGA `jts/sga` master `src/SGA/overlap.cpp` (usage line 64 `-e ... default: exact matches only`, line 65 `-m ... (default: 45)`, lines 94-95 `errorRate = 0.0f`, `minOverlap = DEFAULT_MIN_OVERLAP`), `src/SGA/SGACommon.h:31` (`#define DEFAULT_MIN_OVERLAP 45`), `src/SGA/assemble.cpp` (usage lists only `-m` [default 0 = all overlaps], bubble, trimming, small-repeat options: no minimum contig length); Velvet `dzerbino/velvet` `src/run2.c` (line 43 usage "`-min_contig_lgth` ... (default: hash length * 2)", line 92 `minContigLength = -1`, lines 580-583 `if (minContigLength < 2 * getWordLength(graph)) minContigKmerLength = getWordLength(graph); else minContigKmerLength = minContigLength - getWordLength(graph) + 1;`) and `src/graphStats.c:983` (`getNodeLength(node) < minLength` skips the node; node length counts k-mers, so a contig has at least k + k - 1 = **2k - 1** bases: the help text says 2k, the code is authoritative); IDBA `loneknightpy/idba` `src/release/idba_ud.cpp:79` (`min_contig = 200`); ABySS `MergeContigs.cpp:97,100` (`minOverlap = 20`, `minIdentity = 0.9`). Langmead's OLC notes / `greedy_scs` give no minimum overlap, identity or contig length (GREEDY merges the maximum overlap whatever its size).

Decision: `AssemblyParameters` members are nullable (`null` = the called assembler's own default; `new AssemblyParameters()` is now the all-default value instead of the zero-initialised trap). String graph: MinOverlap 45, MinIdentity 1.0 (SGA `-e 0`), MinContigLength 0. De Bruijn: MinContigLength 2k - 1 (k default 31 stays a Seqeron convenience: `velveth` has no default hash length). `AssembleDeBruijnMultiK` `minContigLength` 100 -> 200 (IDBA-UD). OLC keeps 20 / 0.9 / 100, documented as conveniences (20 / 0.9 are the ABySS `MergeContigs` acceptance values; no OLC reference value exists). `FindOverlapGapped` / `FindAllOverlapsGapped` keep 20 / 0.9: their documented source is the ABySS `MergeContigs` acceptance test (opened: lines 97, 100, 253-254), not SGA. An explicit `MinContigLength` below 2k - 1 is honoured (Velvet would raise it to 2k - 1). The old 20 / 0.9 / 100 / 31 remain reachable as explicit values. Callers adapted: `AlignmentTools.AssembleStringGraph` / `AssembleDeBruijn` / `AssembleDeBruijnMultiK` (MCP; `assemble_olc` forwards the OLC constants), internal `RemoveContainedReads` overload, `AssembleOLC_Tests` lock test (now locks `ResolveOlc() == (20, 0.9, 100)`), `AssembleDeBruijn_Tests.AssembleDeBruijn_NullParameters_UseDocumentedDefaults` (60-bp contig dropped, 61 kept). Consumers in other batches: none (grep of `src/`: `AssemblyParameters` is used only by `SequenceAssembler*` and `AlignmentTools`; the MolTools `PrimerDesigner` hits are a different type).

Reference numbers (tests `SequenceAssembler_ReferenceDefaults_Tests`): string graph, 120-base reads of a 220-base random genome: 30-base overlap -> 2 contigs by default, 1 with explicit (20, 0.9); 60-base overlap -> 1 contig; 60-base overlap with one mismatch -> 2 contigs (`-e 0`), 1 with MinIdentity 0.9; 30-base read kept (no filter). DBG k = 11: 20-base read dropped, 21-base kept (2k - 1 = 21). MultiK: 150-base contig dropped by default (200), kept with 100.

## R4-WP11b (A21-42): opt-in OLC tip pruning (F592)

**Sources actually opened:** Langmead "Overlap Layout Consensus assembly" notes p.26 (already cited: "error-induced dead-end branches should be pruned", no length); SGA `src/SGA/assemble.cpp` (`trimLengthThreshold = 300`, `-l`; `-x` trim rounds default 10) and `src/StringGraph/SGVisitors.cpp` `SGTrimVisitor` / `SGTransitiveReductionVisitor` (read in earlier WPs for `AssembleStringGraph`, F150-F152, F280-F283; Myers 2005 Algorithm 1); Velvet `clipTips` (2k) is the de Bruijn analogue already implemented in `AssembleDeBruijn` (F83) and does not apply to an overlap graph (no k). Neither Langmead nor `greedy_scs` defines a threshold or a default-on pruning, so **the default stays off** (campaign rule: default = reference's default); the opt-in value 300 / 10 rounds is SGA's.

**Implementation:** `AssembleOLC(..., pruneTips, minTipLength = 300, tipRounds = 10)`: after containment removal and overlap detection the dovetail edges (`DovetailEdges`, shared with `AssembleStringGraph`) are transitively reduced (fuzz 10) and `CleanStringGraph` runs with edge cap off, small-repeat resolution off and bubble rounds 0 (tip trimming only: compaction, dead-end units shorter than `minTipLength`, `tipRounds` rounds). Pruned reads (and reads contained in them) lose all edges and layout; the greedy edge selection and consensus of the rest are unchanged. Documented consequence: SGA's rule cannot tell an error tip from a short chain cut off at a true read-set end (an isolated read shorter than `minTipLength` is removed).

**Oracle:** `tools/review/oracles/B10/olc_tip_oracle.py`: reduction and `SGTrimVisitor` from `string_graph_oracle.py` (literal SGA transcription), everything else written from scratch (containment test, longest suffix-prefix overlap per ordered pair, GREEDY with twin edges and union-find, Biopython majority consensus). 160 simulated read sets (repeat-free genomes 150-420 bases, tiled reads 25-40 bases with 12-20 base overlaps, 1-5 error-induced dead-end reads with an error within 8 bases of an end, single- and double-stranded, tip lengths 40/80/150/300): contigs and assembled-read counts of the pruned run equal the oracle in 160/160; pruning removed reads in 158 cases and changed the contig set in 158; without `pruneTips` the contigs equal the oracle's unpruned greedy result in 160/160 (default unchanged).

## F6106 - `sga overlap -f/--target-file` (B10 P32)

Missing before: `SgaOverlapAsqg` overlapped a read set with itself only. `overlap.cpp` searches READSFILE in the index of the target file; `parseHitsString` then applies no query / target order and no containment de-duplication (`bCheckIDs` false), so a record can appear twice; `VT` records are the queries.
Differential run against apt sga 0.10.15 (2000 generated query / target sets, exact and `-e 0.05/0.1`, `-x`): ASQG byte-equal on all 1960 completed runs (22752 `ED` records); the 40 others abort with "Please run sga rmdup before sga overlap" and the port throws on all 40.
Oracle script `tools/review/oracles/B10/sga_overlap_target_file_real_oracle.py` (39 frozen rows).
