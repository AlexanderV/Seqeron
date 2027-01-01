# Coverage (Depth) Calculation

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-COVER-001 |
| Related Projects | Seqeron.Genomics.Alignment |
| Implementation Status | Production |
| Last Reviewed | 2026-12-02 |

## 1. Overview

Coverage (sequencing depth) calculation reports, for every position of a reference sequence, how many reads cover that position. It is the per-base depth array that underlies downstream summaries such as average depth and breadth of coverage. NGS coverage "describes the average number of reads that align to, or 'cover,' known reference bases" [1]; the per-position form retains the full distribution so that uneven coverage is visible rather than collapsed into a single mean. The computation is exact arithmetic over read placements: it is not heuristic or probabilistic once the read positions are fixed.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

In shotgun sequencing a genome is read as many short fragments (reads). After reads are aligned to a reference, the depth at a position is the number of reads spanning it [3]. Depth quantifies how much evidence supports each base and is the foundation for variant calling and assembly quality assessment. Two summary statistics are derived from the per-base depth: **average depth** = sum of per-base depths / genome size [2], and **breadth of coverage** = fraction of reference bases covered by at least one read [2][3].

### 2.2 Core Model

For a reference of length G and a set of placed reads, let each placed read r start at position pᵣ and have length Lᵣ. The per-base depth is

> depth[i] = #{ r : pᵣ ≤ i < pᵣ + Lᵣ }, for 0 ≤ i < G

i.e. the number of reads whose span (half-open interval) contains position i [3]. Summary forms [1][2][3]:

- Average depth (coverage) C = Σᵢ depth[i] / G, equivalently the Lander-Waterman C = LN/G with L = read length, N = number of reads, G = genome length [1].
- Breadth = #{ i : depth[i] ≥ 1 } / G [2][3].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Each read is placed once. Default (`placement` = null, R3-WP2 A20-5; R21b F1520): the Bowtie 2 gapped end-to-end model (`ReadPlacementOptions.EndToEnd`, `--rdg 5,3 --rfg 5,3`, as `PlaceReadPairs`) with Bowtie 2's own seed-extension heuristic search (`Bowtie2SearchOptions` defaults: exact / 1-mismatch end-to-end hits, `-L 22 -i S,1,1.15 -N 0` seeds, `-D 15 -R 2`, deterministic per-read random stream), which equals the real bowtie2 2.5.2 on every compared axis. `ReadPlacementOptions.Exhaustive` / `ExhaustiveLocal` = the explicit exhaustive model that was the default before R21b (best score-model alignment inside the pigeonhole seed windows; it aligns reads real bowtie2 leaves unaligned, F864); `ReadPlacementOptions.Ungapped` = explicit ungapped placement at the minimum-Hamming window (highest Bowtie 2 score when `minMapq` > 0); `ReadPlacementOptions.Local` = `--local` with soft clipping (heuristic). Optionally on the reverse strand too; optionally skipped when multi-mapped or below `minMapq`; bases below `minBaseQuality` are not counted. | In the explicit ungapped mode, reads that need gaps or clipping may be placed elsewhere or not at all; the counting arithmetic is unchanged. |

Under the Lander-Waterman uniform-random placement model the per-base depth is Poisson with rate C, so P(position uncovered) = e^−C and breadth ≈ 1 − e^−C [4][5]. This is a statistical expectation about the *inputs*, not a rule the depth array obeys — the returned array is exact for whatever placements occur.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Output length = reference length. | One depth value per reference position [3]. |
| INV-02 | depth[i] ≥ 0 for all i. | Depth is a count of reads [2][3]. |
| INV-03 | Σ depth[i] = Σ over placed reads of overlap length with reference. | Sum of per-base depths = total bases mapped [2]. |
| INV-04 | A read placed at p of length L increments exactly [p, p+L) ⊆ [0, G). | Per-base depth = reads whose aligned span covers the position [3][6]; end-to-end placement never overhangs the reference. |
| INV-05 | A read that fails to place (best match < minOverlap) adds 0 everywhere. | An unaligned read contributes no depth [2][3]. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| reference | string | required | Reference sequence; depth reported per position. | Non-null; 0-based positions. |
| reads | IReadOnlyList&lt;string&gt; | required | Reads to map. | Non-null; a null element throws `ArgumentException`. |
| minOverlap | int | 20 | Minimum matching characters (length − Hamming distance) to place a read. | ≥ 1, else `ArgumentOutOfRangeException`. Usability default, not a biological constant. |
| includeReverseComplement | bool | true | Also align each read's reverse complement (both strands; Bowtie 2/BWA default) [7]; `false` = forward strand only (Bowtie 2 `--norc`). | 3-argument overload = `true`; 5-argument overload `(reference, reads, minOverlap, includeReverseComplement, excludeMultiMapped = false)` takes it explicitly. |
| excludeMultiMapped | bool | false | Skip reads whose best score is reached at > 1 distinct locus (equal best/second best ⇒ Bowtie 2 MAPQ ≤ 1 ⇒ dropped by `samtools depth -Q 2`) [6][8]. | The tie part of `minMapq: 2`. |
| minMapq | int | 0 | Count a read only when its Bowtie 2 `BowtieMapq2` mapping quality is ≥ this value (`samtools depth -Q`) [6][8]. 0 = no filter. | ≥ 0, else `ArgumentOutOfRangeException`. > 0 switches placement to the Bowtie 2 score model (§4.2). |
| qualities | IReadOnlyList&lt;string&gt;? | null | Per-read FASTQ quality strings (one per read, same length), decoded by Core `QualitySequence`. Set the mismatch penalty for `minMapq` and feed `minBaseQuality`. | Count/length mismatch or invalid character → `ArgumentException`. |
| minBaseQuality | int | 0 | A base is counted only if its Phred quality is ≥ this value (`samtools depth -q`: "base quality greater than or equal to INT") [6]. | ≥ 0; > 0 requires `qualities`. |
| phredOffset | int | 33 | ASCII offset of `qualities` (33 Sanger/Illumina 1.8+, 64 Illumina 1.3+). | [33, 126]. |
| placement | `ReadPlacementOptions`? | null = `EndToEnd` | Bowtie 2 gapped placement (default end-to-end; `Ungapped` = explicit Hamming placement): `Mode` (`EndToEnd`/`Local`), `ReadGapOpen/Extend` (`--rdg 5,3`), `RefGapOpen/Extend` (`--rfg 5,3`), `Max/MinMismatchPenalty` (`--mp 6,2`), `NPenalty` (`--np 1`), `NCeilFraction` (`--n-ceil L,0,0.15`), `GapBarrier` (`--gbar 4`), `MatchBonus` (`--ma`, local 2), `ScoreMin` (`--score-min`, default `L,-0.6,-0.6` / local `G,20,8`), `IncludeDeletions` (`samtools depth -J`). Null = the ungapped model. | Penalties/bounds validated (`ArgumentException`). |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (return) | int[] | Array of length `reference.Length`; element i = number of placed reads covering reference position i (0-based). |

### 3.3 Preconditions and Validation

Null `reference` or `reads` throws `ArgumentNullException`; a null read throws `ArgumentException`; `minOverlap < 1` throws `ArgumentOutOfRangeException` (a placement with zero matching bases is not an alignment). An empty reference yields an empty array; an empty reads list yields an all-zero array of length `reference.Length`. Matching is case-insensitive (both sides upper-cased). In the ungapped model a read longer than the reference cannot be placed and contributes 0 (a gapped end-to-end alignment can use reference gaps, so it is only limited by `--score-min`). Reads are not normalized for alphabet (T↔U); characters are compared literally after case folding.

## 4. Algorithm

### 4.1 High-Level Steps

1. Allocate a depth array of length `reference.Length` (all zeros).
2. For each read, find its minimum-Hamming end-to-end window with the canonical `ApproximateMatcher.FindBestMatch` (and, if requested, that of its reverse complement); keep it if it has ≥ `minOverlap` matching characters; if `excludeMultiMapped`, drop the read when `ApproximateMatcher.FindWithMismatches` finds the best distance at more than one distinct start (both strands pooled). With `minMapq` > 0 the placement uses the Bowtie 2 score model of §4.2 instead and the read is dropped when its `BowtieMapq2` is < `minMapq`.
3. If placed at position p, increment depth[i] for i in [p, p + read.Length) — skipping positions whose base quality (reversed for a reverse-strand placement, as SAM stores it) is < `minBaseQuality`.
4. Return the depth array.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

Placement = minimum Hamming distance over windows [p, p+L), p ∈ 0 … G − L (`ApproximateMatcher.FindBestMatch`: case-insensitive, leftmost on ties). With both strands the reverse-complement placement (Core `TryGetReverseComplement`) replaces the forward one only when its distance is strictly smaller (Bowtie 2 picks pseudo-randomly among equal hits; the forward-first, leftmost choice makes the result deterministic). The read is placed iff L − distance ≥ `minOverlap`. Loci for the multi-mapping test are distinct start positions, so a reverse-palindromic read hitting both strands at the same span is unique. Ungapped placements have no deletions, so `samtools depth` with or without `-J` gives the same depth.

**Gapped placement (`placement` given; Bowtie 2, A6-3).** Per strand a Gotoh DP over rows = read positions and columns = reference positions [7] (`scoring.h`, `bt2_search.cpp`, `aligner_swsse_ee_u8.cpp`): M(r,c) = s(r,c) + H(r−1,c−1); E(r,c) = max(E(r,c−1) − ext, H(r,c−1) − (open + ext)) (read gap = reference base the read lacks, CIGAR `D`, `--rdg`); F(r,c) = max(F(r−1,c) − ext, H(r−1,c) − (open + ext)) (reference gap = extra read base, CIGAR `I`, `--rfg`), so a gap of n columns costs open + n·ext (5 + 3n by default); E and F are disabled in the rows r < `GapBarrier` or r > L − 1 − `GapBarrier` (`--gbar`: the first/last rows are entered only diagonally); s = match bonus (0 end-to-end, `--ma 2` local), −(2 + ⌊4·min(Q,40)/40⌋) for a mismatch (`--mp 6,2`; Q40 without `qualities`), −`NPenalty` when either base is not A/C/G/T. End-to-end: the alignment starts in the first row (free reference start) and ends in the last row; local: it may start and end in any cell (H floored at 0), the unaligned read ends are soft-clipped (CIGAR `S`). Valid iff score ≥ `--score-min` (`(long)f(L)`; clamped to ≤ 0 end-to-end, ≥ 0 local as `setupMinScores` does) and ≤ ⌊`NCeilFraction`·L⌋ N columns. Best = highest score (forward strand first, leftmost end on ties; diagonal ≻ read gap ≻ reference gap in the traceback). **Second best** = the best valid alignment (either strand) sharing no diagonal cell (read position, reference position) with the best one — Bowtie 2's redundancy rule (an alignment is redundant when it shares a cell with an already reported one); the DP is re-run with those cells removed. MAPQ = `BowtieMapq2(best, secondBest, L, options)`: perfect score = L·`--ma` (0 end-to-end), minimum = the unclamped `--score-min` value, and for `Local` the separate local table of `unique.h` (44/42/41/36/28/24/22 without second best; 40/39/38/37 for bestdiff ≥ 0.9/0.8/0.7/0.6·diff, then tiers 35/25/20 … 31/14/9, 11/2, 1/0). Depth contribution as `samtools depth`: M columns (those with base quality ≥ `minBaseQuality`), D columns only with `IncludeDeletions` (`-J`; under `-q` a deleted column carries the quality of the following read base — htslib pileup, probed with pysam), never I columns and soft clips.

**Search of the exhaustive model (A6-5; explicit `ReadPlacementOptions.Exhaustive` since R21b, the default being the Bowtie 2 heuristic, see below).** Exhaustive gapped end-to-end placement is exact within pigeonhole seed windows: an alignment within the score budget (−minScore) breaks at most B of its read positions (mismatch, N column, read-gap event, inserted-base run — B from an unbounded knapsack over the budget, `MaxBrokenSegments`), so one of B + 1 disjoint read segments of length k (the largest k with (B + 1)·k ≤ L, k ≤ 32) occurs exactly in the reference; a k-mer index of the reference gives the candidate diagonals and the DP is run in the merged windows [diagonal − G, diagonal + L + G] (G = total gap columns the budget affords). The same bound prunes the minimum-Hamming scan (B = L − `minOverlap`) and the ungapped score scan (second best needs *all* valid windows, so B comes from the budget). When no useful seed exists (budget too large, local mode, IUPAC codes in the read, non-ASCII text) the whole reference is scanned (tiles of ≥ 2048 columns overlapping by L + G). The seed index returns results identical to the exhaustive scan (differential tests, 10 000+ random cases); depth is accumulated in a difference array and prefix-summed once (identical output, O(n + r·m) instead of O(r·m) increments with O(n) memory unchanged).

**Mapping quality (`minMapq` > 0).** Bowtie 2 end-to-end scores [7] (`scoring.h`): match 0; mismatch penalty `2 + ⌊4·min(Q,40)/40⌋` (`--mp 6,2`, float arithmetic) with Q the read base's Phred quality, or the constant Q40 (penalty 6) when no `qualities` are given — Bowtie 2 assigns `I` to FASTA reads; an N on either side costs 1 (`--np 1`). An alignment is valid iff score ≥ `BowtieMinScore(L)` = `(int)(−0.6f + −0.6f·L)` (`--score-min L,-0.6,-0.6`) and it has ≤ `(int)(0.15f·L)` N positions (`--n-ceil L,0,0.15`). The best placement is the highest-scoring valid window (forward strand first, leftmost on ties) with ≥ `minOverlap` matches; the second-best score is the best valid score at any other start. `SequenceAssembler.BowtieMapq2(best, secondBest, L)` is `BowtieMapq2::mapq` of `unique.h` [8] (the `--mapq-v 2` default calculator) for an unpaired end-to-end read: `diff = max(1, −scMin)`, `bestOver = best − scMin`; with no second best MAPQ is 42/40/24/23/8/3/0 at `bestOver ≥ 0.8/0.7/0.6/0.5/0.4/0.3·diff`; with one, `bestdiff = |best − secondBest|` selects the row (≥ 0.9·diff → 39/33, … , > 0 → 6/2, 0 → 1/0) and `bestOver` the value in it (thresholds are the C `float` literals widened to double). Equal best/second best (`bestdiff = 0`) gives MAPQ ≤ 1, so `excludeMultiMapped` is the equal-best part of `minMapq: 2`; `minMapq: 2` also drops unique reads with MAPQ 0/1 (score at the bottom of the valid range).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| CalculateCoverage (ungapped, exhaustive scan) | O(r · n · m) | O(n) | r = #reads, n = reference length, m = read length (placement is the dominant cost). |
| CalculateCoverage (seed index) | O(n) index per seed length + O(candidates · m) per read | O(n) | Candidates = windows holding an exact seed; falls back to the full scan when the score budget allows too many broken positions. Measured: 50 kb reference, 30 reads of 100 bases, `minOverlap` 95: 21 ms indexed vs 4152 ms scan; Bowtie score path `minMapq` 2: 23 ms vs 5576 ms. |
| Gapped placement (explicit `Exhaustive`) | O(windows · m · (m + 2G)) per strand and pass | O(m · (m + 2G)) per window | Exhaustive affine DP inside the seed windows (the whole reference in local mode: O(n · m)). |
| Gapped placement (default, Bowtie 2 heuristic) | O(n log n) index per reference (once, cached) + O(extends · m · (m + 2·dpad)) per read | O(n) | Suffix-array exact / seed hits, at most `-D`·`-R` bounded extension DPs per read; a reference's index is built once per `CalculateCoverage` call. |
| Depth accumulation | O(n + Σ runs) | O(n) | Difference array + one prefix sum. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [SequenceAssembler.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs)

- `SequenceAssembler.CalculateCoverage(string, IReadOnlyList<string>, int)`: returns the per-base depth array.
- `SequenceAssembler.CalculateCoverage(string, IReadOnlyList<string>, int, bool, bool, int, IReadOnlyList<string>?, int, int)`: both strands, multi-mapping, `minMapq` (`-Q`), `qualities`/`minBaseQuality`/`phredOffset` (`-q`).
- `SequenceAssembler.BowtieMapq2(int, int?, int)` / `BowtieMinScore(int)`: the Bowtie 2 mapping-quality calculator and minimum valid score.
- Placement delegates to `ApproximateMatcher.FindBestMatch` / `FindWithMismatches` (PAT-APPROX-001); the former private `FindBestAlignment` scan was removed.

### 5.2 Current Behavior

Returns the exact per-base depth array; average depth and breadth are left to the caller to derive from it (sum / length, and covered-count / length respectively), preserving the full coverage distribution. The repository suffix tree (`SuffixTree.FindAllOccurrences`) was evaluated for read placement: it finds *exact* occurrences only, whereas `CalculateCoverage` places each read at its single *best* (most-matching, possibly imperfect) position with a `minOverlap` floor — a scoring-based placement the suffix tree does not provide. The canonical approximate matcher in the same project is therefore used.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Per-base depth[i] = number of placed reads covering position i [3].
- Average depth and breadth are recoverable as Σ depth / G and (covered count) / G [2][3].

**Intentionally simplified:**

- Read placement default: Bowtie 2 gapped end-to-end (R3-WP2, A20-5; formerly ungapped min-Hamming placement, still available as `ReadPlacementOptions.Ungapped`); the counting rule is unchanged.
- The explicit exhaustive gapped placement (`ReadPlacementOptions.Exhaustive`, the default before R21b) is an exhaustive DP within pigeonhole seed windows, not Bowtie 2's seed-extension heuristic; second-best alignments are the best alignment sharing no diagonal cell with the best (Bowtie 2 redundancy rule); the N ceiling is checked on the traceback (a candidate with too many N columns is discarded and its cells excluded). The Bowtie 2 heuristic itself (R4-WP10, `ReadPlacementOptions.Heuristic`, end-to-end and, since R5-WP1, local for single reads) is the DEFAULT since R21b (F1520: `Heuristic = null` = the `--sensitive` defaults; set `Heuristic` to change `-L`/`-i`/`-D`/`-R`/`-N`/`-k`/presets; `ExhaustiveSearch = true` selects the exhaustive model and is exclusive with `Heuristic`; `Ungapped` and `Bowtie1Exact` (SSPACE's Bowtie 1 `-v 0` model) are exhaustive by construction), see **Bowtie 2 heuristic search** below; R4-WP14 (F654-F656) closed three deviations of that mode: `SwAligner::nextAlignment` is transcribed for the end-to-end case (candidates = last-row cells with score >= minsc sorted by score, row and column all descending; start-cell `reportedThrough` skip; one RNG draw per attempt, `reseed = nextU32() + 1` then `init(reseed + 1)` for the 8-bit DP (`minsc >= -254`) or `init(reseed)`, including failed and core-diagonal-rejected attempts; a single deterministic path per attempt with the priority diagonal, H-up open, F-up extend, H-left open, E-left extend and open before extend inside the gap states, failing at any cell passed before; `overlappedCoreDiag`; results produced lazily so a policy-fulfilled return stops the draws where Bowtie 2's does), and the 1-mismatch up-front hits are produced in `oneMmSearch` order (forward index: far-half positions `ceil(len/2)-1 ... 0` descending, mirror index: `ceil(len/2) ... len-1` ascending, bases A, C, G, T; a read with exactly one N has the N as its mismatch) before `sort1mmEe`'s stable sort and tie shuffle. R5-WP1 (F660-F668) closed the local-mode deviation and two more: **`--local` in the heuristic** (`ReadPlacementOptions { Mode = Local, Heuristic = ... }`, single reads): the seed policy of `--sensitive-local` (`-L 20 -i S,1,0.75`, chosen when `Bowtie2SearchOptions.SeedLength` / `IntervalCoefficient` are null), `--ma 2`, `--score-min G,20,8` (negative clamped to 0), `Perfect = ma·len` through the tightening code and the exact-hit rule (`exactSweep` score `len·ma`), `Scoring::scoreFilter` (`len·ma >= minsc`), the gap bound of `maxReadGaps` / `maxRefGaps` with the match bonus (a reference gap also gives up the bonus of the replaced base), the local up-front 1-mismatch hits (`score = (len-1)·ma + penalty`, legal only when both flanks stay above 0: `pos·ma + pen > 0` and `(len-1-pos)·ma + pen > 0`), and `SwAligner::align` / `nextAlignment` for the local SSE kernels (`BowtieLocalDp`: floor-0 fill with the gap barrier, the early stop of the column loop (`colstop`, `lastsolcol`), the 8-bit bias and saturation (`score + bias >= 255` -> 16-bit kernel, whose backtrace ends with `init(reseed)` instead of `init(reseed + 1)`), `gatherCellsNucleotidesLocalSseU8/I16` (cells with `H >= minsc`, `row >= ceil(minsc/ma) - 1`, a matching cell whose diagonal successor does not match, the extra reference character beyond the rectangle, sorted score / row / column descending), domination of a candidate within `dpRows/16` rows and columns of any earlier attempt, and `backtraceNucleotidesLocalSseU8/I16` as one deterministic path (diagonal needs the up-left cell > 0, H-up open, F-up extend, H-left open, E-left extend; the walk stops at a fresh start or row 0 = soft trim; reported-through, core diagonal and N ceiling rejections)); **`SwAligner::ungappedAlign`** (`doUngapped = true` is the Bowtie 2 default, `--no-ungapped` = `Bowtie2SearchOptions.Ungapped = false`): a seed hit whose read cannot afford one gap at the current minimum score (`maxReadGaps == 0 && maxRefGaps == 0`, typically after `--tighten`) is scored on its diagonal without the DP (end-to-end: running score >= minsc; local: best floored stretch, -1 = two distinct stretches -> DP), with its own failure streak and the `maxUg` hard limit (R4-WP10 always ran the DP, which draws from the random stream per backtrace); **redundancy cells** are those of `RedundantAlns::makeRuns` (gap cells included, soft-trimmed rows excluded, per strand); and in the paired end-to-end search `prm.nEeFail` / `mateStreaks_` and the check order of `extendSeedsPaired` (perfect score, hard limits, streak limits, per-range mate streak). **Paired-end `--local`** (`AlignReadPair` with `Mode = Local`): mate rescue runs the local DP in the `-I/-X` window (`frameFindMateAnchor*Rect`, `maxReadGaps` with the bonus), concordance is decided on the aligned extents (`refExtent`), TLEN and the sign rule use the soft-clipped coordinates (`AlnRes::getExtendedCoords`, `--soft-clipped-unmapped-tlen` off), the pair MAPQ uses the local table with the perfect and minimum scores summed over both mates, and the tightening uses the summed perfect score (`bestPairScore`); `extendSeedsPaired` also raises the anchor's minimum score at entry (`nc = ps - operfectScore` once a second-best pair is known; R4-WP10 did it only at the first anchor). **Checkpointed backtrace of reads with `rdlen >= 2000`** (R9-WP2, F770-F779; `Bowtie2SearchOptions.CheckpointMinLength` = `cminlen` 2000, `CheckpointPow2` = `cpow2` 4, `CheckpointTriangles` = `--tri`; single reads and pairs, end-to-end and `--local`): `SwAligner::align` / `nextAlignment` take the checkpoint branches (`alignGatherEE8` while `minsc >= -254`, else `alignGatherEE16`; `alignGatherLoc8`, `alignGatherLoc16` after 8-bit saturation) and the candidate cell is traced by `BtBranchTracer::initBt` as a chain of mini-fills (`squareFill`, or `triangleFill` with `--tri`) over the checkpoints (`Checkpointer`: stored rows and columns every `2^cpow2`, or two diagonals per `2^cpow2`) instead of one walk over the full matrix; the mask-based move choice of the mini-fill (diagonal, H-up, F-up, H-left, E-left; `int16_t` arithmetic; `sawcell_` abort on any cell an earlier trace visited, including the zero-score cell a local trace enters), `trySolution` (N ceiling over the mismatch edits, a branch cell on a core diagonal) and the unchanged per-attempt RNG reseed. End-to-end candidates are the last-row cells with score >= minsc; local candidates are the matching cells of the columns up to the early stop with `H >= minsc`, at most two per diagonal and the two LOWEST-scoring (`NBest::add` inserts when `DpBtCandidate::operator>` holds, which means "sorts later"), without the `row >= ceil(minsc/ma) - 1` and the diagonal-successor rules of the non-checkpointed gather and without the reported-through start skip. The tracer never draws from the random source (`best(rnd)`, `addOffshoots`, `examineBranch` and `flushUnsorted` serve the `fill == false` backtracking search, which `SwAligner::backtrace` never selects: every call passes `true, true`), so the checkpointed path changes later draws only through the number of attempts. Remaining deviations of the heuristic: the striped SSE kernel is not re-implemented (the checkpoint cells are read from the full matrices through the conversions of the gather fills; int16 wrap-around of end-to-end 16-bit scores below -32768 is reproduced), reference non-ACGT characters sort after T in the suffix array instead of being excluded from the joined text, `--ignore-quals`, spliced alignment and `--n-ceil` constants other than `0 + fraction·L` are not modelled.
- **Real-binary check (R10-WP7, F860-F864; bowtie2 2.5.2 from the distro package).** Reported gap runs are left-normalised as the real binary does (a gap moves left through match columns, one aligned column stays in front, also past the `--gbar` barrier: `NormalizeGapsLeft`, heuristic and exhaustive placement and both mates of `AlignReadPair`). The F775 truncation of 2000+ base local alignments is real Bowtie 2 behaviour and the heuristic search reproduces it on 26/26 reads. Against the real binary the heuristic search is identical on 882 of 890 generated rows (all fields); the remainder is the choice between equal-scoring repeat copies for 1-mismatch hits (open, F862). The exhaustive default reports the real alignment score for every read the binary aligns but also aligns reads the real heuristic leaves unaligned (23 of 52 end-to-end and 13 of 22 local such reads in the corpus): flipping the default to the heuristic remains an owner decision.

**Implemented (R1-WP20):** gapped end-to-end and local placement (A6-3) verified against an independent Python Bowtie 2 DP, a transcription of `unique.h` (end-to-end part checked on 10 584 verbatim-harness points), Biopython `PairwiseAligner` (328 fitting-score cases) and pysam `samtools depth` over the C# CIGAR (1000 cases, 423 with gaps, 433 local); seed index and difference array (A6-5).

**Implemented (R1-WP6):** graded MAPQ (`BowtieMapq2`, `minMapq` = `samtools depth -Q`, verified against the verbatim `unique.h` harness and pysam) and base-quality filtering (`qualities` + `minBaseQuality` = `samtools depth -q`).

**`--n-ceil` forms and `--ignore-quals` (R7-WP3, F724-F726).** `ReadPlacementOptions.NCeil` (`BowtieFunction.ParseNCeil`) is the `SimpleFunc` of `--n-ceil`: type C/L/S/G (names Constant/Linear/Sqrt/Log), one to three tokens (`bt2_search.cpp` ARG_N_CEIL always prepends `L,` to a one- or two-token argument, so `C,5` is `L,C,5` = constant 0 (a non-numeric token reads as 0 in `PARSE_FUNC`), coefficient 5 - corrected in R16-WP4, F1350; `PARSE_FUNC` keeps the defaults constant 0, coefficient 0.15 for unspecified parts), value `(int) max(0, c + k·g(x))` (`simple_func.h`, minimum 0 of `nCeil.init`), then `min(nceil, rdlen)` (`bt2_search.cpp`); used by the exhaustive, heuristic and paired searches through `NCeilFor`. `ReadPlacementOptions.IgnoreQualities` is `--ignore-quals`: `penMmcType = COST_MODEL_CONSTANT` makes every mismatch cost `--mp` maximum (`scoring.h` `initPens`), the qualities still seed the read's random generator (`genRandSeed` runs at read parse time). MCP `align_read` `nCeil`, `ignoreQuals`. Oracle `bowtie2_heuristic_oracle.py gen_nceil`: 150 reads with 0-9 N columns, 16 function forms, 60 `--ignore-quals` cases, 44 aligned: equal. The oracle's default `n_ceil` was the stale `bt2_search.cpp` static (2 + 0.1·L, overwritten by `parseString`); corrected to 0 + 0.15·L (the frozen cases are unchanged).
**Pair with one filtered mate (R8-WP2, F740-F742).** A mate that fails the N filter (more Ns than `--n-ceil`), the score filter (`Scoring::scoreFilter`: a `--local` mate whose perfect score `2·len` is below the minimum `20 + 8·ln(len)`, i.e. up to 11 bases) or the length filter (1 base) is `done` from the start (`filt[mate] == false` in `multiseedSearchWorker`); `AlignReadPair` no longer returns null for it. The other mate is searched with the single-read parameters because `filt[0] && filt[1]` is false: no 1.2 interval boost, no `-D` / `-R` halving, the random source seeded with `read_a` only (the seed of mate 1 even when mate 1 is the filtered one), exact-hit and 1-mismatch passes for the passing mate only (the mate order by `nelt` needs both). The passing mate runs `extendSeedsPaired` with `oppFilt = true`: `foundMate = !oppFilt`, so no mate rescue happens and the anchor is reported as an unpaired alignment (`kind = unpaired`, the filtered mate null, SAM flag `0x8` on the other). Both mates filtered: null. `AlnSinkWrap::report` returns `ReportingState::done()`, which needs the concordant, discordant and both unpaired stages done: the new `ReportingState` port (`doneConcord_`, `doneDiscord_`, `doneUnpair1/2_`, `doneWithMate`) replaces the former `count > -M` shortcuts, the anchor-only branches (`else if(found)`, `else if((mixed || discord) && !didAnchor)`) honour `doneUnpaired` and end with `doneWithMate`, and a tightening `break` leaves the mate loop before the `donePaired || doneUnpaired` check (all frozen pair oracles regenerate byte-identical). Oracle `bowtie2_heuristic_oracle.py genpairs_filt` (140 pairs: 96 end-to-end, 44 `--local`; 104 unpaired, 25 unaligned, 11 concordant controls): C# equal. **`AlnSinkWrap::sameRead` (F742)** is never called in bowtie2 v2.5.4 (`nextRead` returns 0 and both callers drop the value), so no result of the previous read is reused with or without `--ignore-quals`; nothing to model, the library keeps no state between reads (`bowtie2_samread_oracle.py`, 130 pairs; test `SequenceAssembler_Bowtie2SameRead_R8WP2_Tests`).

**Real-binary round 2 (R16-WP4, F1350-F1359).** Reads with real FASTQ quality strings, the option matrix and read pairs were run through the real `bowtie2` 2.5.2 (apt `bowtie2 2.5.2-1`, `-p 1`) and compared field by field with the heuristic search (`tools/review/oracles/B10/bowtie2_real_round2_oracle.py`, corpus `bowtie2_real_round2_oracle.jsonl.gz`, test `SequenceAssembler_Bowtie2RealRound2_R16WP4_Tests`): 5,100 single-end rows (FASTQ qualities: quality-aware `--mp`, `--ignore-quals`, `--np`, `--n-ceil` forms, `--rdg/--rfg/--gbar`, `--score-min`, `--ma`, `-L`, `-i` with the C/L/S/G types, `-D/-R`, `--seed`, `--norc`, `--nofw`, `--trim5/--trim3`, `--phred64`, the eight presets `--very-fast` ... `--very-sensitive-local`; end-to-end and local) and 2,112 pairs (22 option sets: `-I/-X`, `--fr/--rf/--ff`, `--no-mixed`, `--no-discordant`, `--dovetail`, `--no-contain`, `--no-overlap`, `--local`, presets) are equal in position, CIGAR, `AS`, `XS`, MAPQ, strand, FLAG and TLEN. `Bowtie2SearchOptions.Preset(name)` implements `presets.cpp`; `IntervalFunction` / `ParseInterval` implement `-i` as a `SimpleFunc` (C/L/S/G); `NoForward` is `--nofw`. Defects fixed by the comparison: `--n-ceil` one/two-token parsing (F1350); the unpaired mates of a pair carry the mate-reverse flag bit and no `XS:i` (F1351, F1352); when the mate listed first has no seed hit in a round the real search leaves the mate loop (`done[mate] = true; break;`) so the second mate gets no seeds in that round - the port continued (F1353; 6 of the 11 corpus pairs whose mate 1 does not align alone but mate 2 does lose mate 2 in the real paired run). `-k N` / `-a`, `-N 1` and the two up-front flags, listed here as open after round 2, are implemented in R19b (next paragraph).

**Multi-alignment reporting, seed mismatches and up-front flags (R19b, F1356-F1358, F1600-F1604).** `Bowtie2SearchOptions.ReportLimit` (`-k N`) and `ReportAll` (`-a`) switch the single-end heuristic search to the real `-k`/`-a` mode (`mhits = 0`: the search stops at the k-th alignment, `--tighten` is off, `-D` streak / extend / DP / ungapped limits grow by `(k-1) x 10` / `(k-1) x 20`, `-a` removes them and draws without replacement with a deterministic `rankSeedHits`); `SequenceAssembler.AlignReadMulti` returns every reported record (`ReportedAlignment`: flag 0 / 16 for the primary and +256 for the others, MAPQ 255 for secondary records and for a primary record of a read with a single alignment, `XS:i` = the second-ranked score on every record, `XM/XO/XG/NM`, `MD:Z`, `ZS:i`); the order is `selectByScore` (descending score, equal-score streaks shuffled by the read's random stream). `SeedMismatches` = 1 (`-N 1`) is the half-and-half `Seed::oneMmSeeds` search (left-to-right: first `ceil(L/2)` bases exact, at most one mismatch in the rest; right-to-left: last `floor(L/2)` exact, exactly one mismatch in the rest; an `N` consumes the mismatch); `ExactUpFront` / `OneMismatchUpFront` are `--no-exact-upfront` / `--no-1mm-upfront` (the latter, with `-N 0`, also removes the right-hand seed extension because the real binary then does not load the mirror index); `MaxHalf` is `--dpad`. Compared field by field with the real `bowtie2` 2.5.2 (`tools/review/oracles/B10/bowtie2_real_r19b_oracle.py`, corpus `bowtie2_real_r19b_oracle.jsonl.gz`, test `SequenceAssembler_Bowtie2RealR19b_Tests`): 17,000 single-end rows (8,100 `-k/-a`, 4,490 `-N 1`, 1,320 `--dpad`, 880 `--gbar`, 1,110 up-front flags, 1,100 base options; 19,196 records) and 768 pairs are equal. Defects fixed by the comparison: `SwDriver::extend` passes an `N` of the read when the SA range does not split (F1600); a DP counts as successful when `swa.align()` finds a candidate cell, also when the backtraces are then rejected (F1601, `DpProbe`). **Not implemented:** paired `-k` / `-a` (`AlignReadPair` throws), `XN:i` other than 0, bowtie2 2.5.5 `-d`.

**Paired-end `-k` / `-a`, `--nofw` / `--norc` for pairs, XN:i (R20c, F1900-F1913).** `SequenceAssembler.AlignReadPairMulti` runs the same paired search as `AlignReadPair` and returns every SAM record (`PairReportedAlignment`: FLAG, POS, MAPQ, CIGAR, PNEXT, TLEN, AS, XS, YS, XN, XM, XO, XG, NM, MD, ZS, YT). `ReportingState` follows `aln_sink.cpp`: with `-k` / `-a` (`khits`, `mhits = 0`) the concordant stage ends at the k-th pair (`areDone`: `cnt >= khits`, `EXIT_SHORT_CIRCUIT_k`), which also ends both unpaired stages (`EXIT_SHORT_CIRCUIT_TRUMPED`); an unpaired stage ends at its k-th alignment; `--tighten` is off (`msink->Mmode()`), the `-D` streak (halved for pairs), the extend / DP / ungapped limits and the per-range mate streak (`maxMateStreak`) grow by `(k-1) x 10` / `(k-1) x 20` / `(k-1) x 10`, `-a` removes them. `AlnSinkWrap::finishRead` / `selectByScore`: concordant pairs are sorted by summed score (descending, then descending index) and equal streaks shuffled with the shared random source; records are the first `min(n, k)` pairs, mate 1 then mate 2 per pair, flag +256 and MAPQ 255 on every non-primary record and on a primary without a second-best pair; XS is the best unchosen alignment of the mate (coordinate different from the primary pair's), identical on every record; YS is the opposite mate's score of the record's own pair. Without a concordant pair: one unique alignment per mate = discordant pair, otherwise all unpaired records of mate 1 followed by those of mate 2 (`YT:Z:UP`, no XS / YS, PNEXT = the opposite primary's POS or the record's own POS when that mate did not align, flag 0x20 / 0x8 from the opposite primary). `Bowtie2SearchOptions.NoForward` / `NoReverse` (`--nofw` / `--norc`) for pairs are applied through the mate orientation (`nofw[0] = gMate1fw ? gNofw : gNorc`, ... of `bt2_search.cpp`), in the exact end-to-end sweep, the one-mismatch search and the seeds; mate rescue is not restricted. `XN:i` = number of ambiguous reference characters under the alignment (`BtBranchTracer::trySolution` counts the edits whose reference base is N; `SwAligner` counts the reference cells > 15 between the first and last aligned column). Real `bowtie2` 2.5.2 on 21,528 rows (42,733 records): paired `-k` / `-a` 7,560 pair rows, pair options on the full record 8,208, `--nofw` / `--norc` 2,160, pairs over N-bearing references 960, single end over N-bearing references 2,640: all equal except 2 single-end rows (`--local -N 1`, F1913).

**Paired-end MAPQ** is implemented outside `CalculateCoverage`: `AlignReadPair` / `PlaceReadPairs` return the pair's `BowtieMapq2` on the summed pair scores (`AlnSetSumm::paired()`, F573 and R8-WP2 F740-F742); `CalculateCoverage` itself places single reads.

**Not implemented:**

- Bowtie 2 2.5.5 `-d` (deterministic `-k` / `-a`; the installed oracle is 2.5.2 and has no `-d`), (`--local -N 1` over reference Ns, F1913, is closed in R22c: the seed index is the joined text of the N-free fragments, as in `bowtie2-build`; 5,000 + 440 real rows equal).
- Duplicate/secondary/QC-fail flags (`samtools depth` default read filters); **users should rely on:** dedicated aligners/`samtools depth` for production BAM-derived depth.
- The explicit exhaustive placement does not use Bowtie 2's checkpointed backtrace; it is part of the heuristic search (the default since R21b; `Bowtie2SearchOptions.CheckpointMinLength`, default 2000, see above).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Read placement model (default Bowtie 2 gapped end-to-end; explicit ungapped best-Hamming and local modes) | Assumption | Determines where reads map; depth arithmetic is unaffected | accepted | ASM-01; cross-checked against `samtools depth` on 2014 + 1000 gapped/local cases (Evidence). |
| 3 | Mapping quality and base quality (A6-2, A6-4) | Resolved | `minMapq` = `samtools depth -Q` over Bowtie 2 `BowtieMapq2`; `qualities`/`minBaseQuality` = `-q` | resolved | 636 pysam cases + 10 584-point `unique.h` grid (Evidence 2026-12) |
| 2 | 3-argument overload searches both strands (default flipped from forward-only, audit A6-1) | Resolved | Matches Bowtie 2/BWA defaults; forward-only via `includeReverseComplement: false` | resolved | `cover_oracle.py` (pysam `samtools depth -a`) |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Null reference or reads | `ArgumentNullException` | Input validation (sibling convention). |
| Empty reads list | All-zero array of length `reference.Length` | No aligned reads → 0 depth everywhere [2][3]. |
| Read below minOverlap | Contributes 0 | Unaligned read adds no depth [2][3] (INV-05). |
| Read longer than reference | Contributes 0 (cannot be placed) | End-to-end alignment requires the whole read to align (Bowtie 2 `--end-to-end`) (INV-04). |
| minOverlap < 1 | `ArgumentOutOfRangeException` | Zero matching bases is not an alignment. |
| Reverse-strand read | Placed by default; unplaced with `includeReverseComplement: false` | Bowtie 2 `--nofw/--norc`: both strands by default [7]. |
| minMapq > 0 and `BowtieMapq2` below it | Read not counted | `samtools depth -Q`: MAPQ ≥ INT counted [6][8] |
| Base quality below `minBaseQuality` | That base not counted (Q = q is counted) | `samtools depth -q` [6] |
| Equal-best hits at several loci | Counted once (forward-first, leftmost); skipped with `excludeMultiMapped` | Bowtie 2 one reported alignment; MAPQ ≤ 1 filtered by `samtools depth -Q 2` [6][8]. |
| Lowercase read vs uppercase reference | Maps; depth counted | Case-insensitive comparison. |

### 6.2 Limitations

By default the depth array reflects Bowtie 2's gapped end-to-end placement with Bowtie 2's heuristic search (R21b; `placement: ReadPlacementOptions.Ungapped` gives the earlier ungapped best-match placement; soft clipping needs `ReadPlacementOptions.Local`; `ReadPlacementOptions.Exhaustive` / `ExhaustiveLocal` the exhaustive model of earlier releases, which scans the whole reference with a full DP in local mode). A read the real tool leaves unaligned (for example a 31-base read with a deletion in the middle: no 22-base seed fits either half) contributes no depth; reads that tie between several loci are placed on a random one drawn from the read's own random stream, as bowtie2 does (use `excludeMultiMapped` or the exhaustive model for the leftmost rule). Multi-mapping reads: one placement, or excluded on request / below `minMapq`. It is suited to deriving average depth and breadth of short reads against a reference, rather than replacing BAM-based depth tools.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var reference = "ACGTTGCAAT";              // length 10
var reads = new[] { "ACGTT", "TTGCA", "GCAAT" }; // unique 5-mers placed at 0, 3, 5
int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: 5);
// depth == [1,1,1,2,2,2,2,2,1,1]
double avg = depth.Average();              // 1.5  (sum 15 / 10)
double breadth = depth.Count(d => d >= 1) / (double)depth.Length; // 1.0
```

**Numerical walk-through:** reads cover [0,5), [3,8), [5,10). Overlaps: positions 3,4 covered by reads 1&2; positions 5,6,7 by reads 2&3; the rest once. Σ depth = 5+5+5 = 15, average = 15/10 = 1.5, breadth = 10/10 = 1.0 [2][3].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [SequenceAssembler_CalculateCoverage_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Alignment/SequenceAssembler_CalculateCoverage_Tests.cs) — covers `INV-01`–`INV-05`.
- Evidence: [ASSEMBLY-COVER-001-Evidence.md](../../../docs/Evidence/ASSEMBLY-COVER-001-Evidence.md)
- Related algorithms: [Overlap-Layout-Consensus](../Assembly/Overlap_Layout_Consensus.md)

## 8. References

1. Illumina, Inc. (n.d.). Sequencing Coverage for NGS Experiments. https://sapac.illumina.com/science/technology/next-generation-sequencing/plan-experiments/coverage.html
2. Cook, D.E. (n.d.). Calculate Depth and Breadth of Coverage From a bam File. https://www.danielecook.com/calculate-depth-and-breadth-of-coverage-from-a-bam-file/
3. Metagenomics Wiki. (n.d.). SAMtools: get breadth of coverage. https://www.metagenomics.wiki/tools/samtools/breadth-of-coverage
4. Daley, T. et al. (2020). Predicting the Number of Bases to Attain Sufficient Coverage in High-Throughput Sequencing Experiments. PMC7398442. https://pmc.ncbi.nlm.nih.gov/articles/PMC7398442/
5. Lander, E.S., Waterman, M.S. (1988). Genomic mapping by fingerprinting random clones: a mathematical analysis. Genomics 3(2):231-239. https://doi.org/10.1016/0888-7543(88)90007-9
6. samtools-depth(1) manual. https://raw.githubusercontent.com/samtools/samtools/develop/doc/samtools-depth.1
7. Bowtie 2 manual (`--end-to-end`, `--nofw/--norc`, default reporting, MAPQ). https://raw.githubusercontent.com/BenLangmead/bowtie2/master/MANUAL.markdown
8. Bowtie 2 `unique.h` (`BowtieMapq2`). https://raw.githubusercontent.com/BenLangmead/bowtie2/master/unique.h

**`--score-min` with one to three tokens (R33b).** `BowtieFunction.ParseScoreMin(text, local)` reads the argument as `bowtie2-align` 2.5.2 does (`ARG_SCORE_MIN`, `PARSE_FUNC`): tokens are type, constant, coefficient; missing parts keep the mode defaults (`L,-0.6,-0.6`, local `G,20,8`); repeated and trailing commas collapse; a non-number reads as 0; more than three tokens, a leading comma or a missing type are errors. With a match bonus (`--local`, `--ma` > 0) `ParseScoreMin` also rejects a function that is not positive at length 1 or has a negative coefficient (`SimpleFunc::alwaysPositive`); `ReadPlacementOptions` objects built directly are not restricted. MCP `bowtie_min_score` takes `local`.

**Read names and the per-read seed.** The read name is part of Bowtie 2's per-read random seed, which breaks ties between equal loci. A read without a name (null or empty) is named by
its 0-based ordinal, as bowtie2 does: `"0"` for a single `AlignRead` / `AlignReadMulti` / `AlignReadPair` call, the read index in `AlignReads` and `CalculateCoverage`, the pair
index for both mates in `PlaceReadPairs`.
