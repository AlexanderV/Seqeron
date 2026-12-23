# Somatic Complex Rearrangement Classification (Chromothripsis and Chromoplexy)

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology / Somatic Structural Variation |
| Test Unit ID | ONCO-SV-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production (published rules; see §5.3 for what is not covered) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

- `DetectChromothripsis` calls **chromothripsis** from somatic SV and total copy-number calls with the ShatterSeek method of
  Cortés-Ciriano et al. (2020) [2]: interleaved SV clusters, three statistical tests, high / low confidence, multi-chromosome events.
- `FindRearrangementChains` finds **chromoplexy** chains with the statistical method of ChainFinder (Baca et al. 2013) [6].
- `DetectChromoplexy` finds chromoplexy chains with the distance rules of gGnome `chromoplexy()` [5].
- `DetectTemplatedInsertions` finds **templated insertion chains and cycles** with the rules of gGnome `tic()` [5].
- `ClassifyAmplicons` finds high-level amplicons and classifies them as **breakage–fusion–bridge, tyfonas, double minute or complex double
  minute** with the rules of gGnome `amp()` [5].
- `DetectSimpleRearrangements` finds simple **inversions, inverted duplications and translocations** with the rules of gGnome `simple()` [5].
- `ClassifyDeletions` and `ClassifyDuplications` find simple deletions / tandem duplications and the clusters **rigma** (deletions) and
  **pyrgo** (duplications) with the method of gGnome `del()` and `dup()` [5, 7].
- `FindReciprocalPairs` finds **reciprocal pairs** (rDup, rDel, rDelDup), described for BRCA1/2-deficient tumours, with the rules of gGnome `qrp()` [8].
- `ClassifyComplexRearrangement` and `TestBreakpointClustering` are first-pass screens for callers that only have a copy-number
  profile, an SV count or breakpoint positions.

Generic DEL/DUP/INV/translocation detection from reads belongs to `StructuralVariantAnalyzer`.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Korbel & Campbell (2013) [1] list six criteria for chromothripsis: (A) clustering of breakpoints; (B) regularity of oscillating
copy-number states; (C) interspersed loss and retention of heterozygosity; (D) rearrangements on one haplotype; (E) randomness of
fragment joins and fragment order; (F) the ability to walk the derivative chromosome. Chromoplexy is a chain of balanced
rearrangements between distant loci [6].

### 2.2 Chromothripsis (ShatterSeek) [2]

"SN" is the Supplementary Note of [2].

1. **Clusters.** Two intrachromosomal SVs are *interleaved* when their spans overlap and neither contains the other. The connected
   component with most SVs is the candidate region of a chromosome (SN §1.1). Components tied for the largest size are pooled.
2. **Interchromosomal SVs** of the region are those with a breakend inside it.
3. **Copy number.** Adjacent segments of equal copy number are merged. The oscillation length is the longest run of contiguous
   segments with x[i] = x[i+2].
4. **Tests**, each corrected by Benjamini–Hochberg, level q ≤ 0.2 (SN §1.1):
   - *fragment joins*: χ² fit of the DEL-like, DUP-like, head-to-head and tail-to-tail counts to equal proportions. Passes when
     q > 0.2 (equal proportions not rejected);
   - *chromosomal enrichment*: two-sided binomial test of the SVs that touch the chromosome, expected share = mappable length. Passes
     when q ≤ 0.2 and there are more SVs than expected;
   - *exponential distribution of breakpoints*: one-sample Kolmogorov–Smirnov test of the distances between neighbouring breakpoints
     against an exponential distribution with the same mean. Passes when q ≤ 0.2.
5. **Confidence** (SN §1.2):

| Level | Interleaved SVs | Interchromosomal SVs | Oscillating segments | Tests |
|---|---|---|---|---|
| High (i) | ≥ 6 | – | ≥ 7 | joins, and enrichment or exponential |
| High (ii) | ≥ 3 | ≥ 4 | ≥ 7 | joins |
| High (iii), three sarcoma types only | ≥ 40 intra- + interchromosomal | | – | joins |
| Low | ≥ 6 | – | 4–6 | joins, and enrichment or exponential |

6. **Events.** Regions joined by ≥ 2 interchromosomal SVs within ±10 kb belong together, transitively (SN §1.6).
7. **Canonical**: ≥ 60 % of the segments oscillate between two states. **Timing** (SN §1.7): two states of {0,1,2,3} → without
   polyploidization; states ≥ 3 → after; in polyploid tumours multiples of two → before.

### 2.3 Chromoplexy (gGnome) [5]

Junctions whose breakends of opposite strand are < 10 kb apart form a chain (small DEL/DUP-like junctions ≤ 50 kb and junctions with
copy number > 3 are left out). A chain is reported when it has ≥ 3 junctions and its long junctions (≥ 10 Mb or interchromosomal)
leave ≥ 3 footprints after padding every breakend by 10 Mb. `ChainFraction` compares the chain with other junctions within 1 Mb.

### 2.3a Rearrangement chains (ChainFinder) [6]

Source: Extended Experimental Procedures (EEP) of [6], "Detection of Chained Rearrangements and Deletions".

1. **Graph.** Nodes are breakpoints. Edges are fusions, neighbouring breakpoints of different rearrangements within 1 Mb, and deletion bridges.
2. **Independent model.** For neighbours at distance L: `P = 1 − (1 − 2·μ_local)^L`, `μ_local = μ_global·ρ`. μ_global is the number of
   breakpoints per base of the tumour, ρ the number of cohort tumours with a breakpoint in the 1 Mb window, scaled.
3. **Direct links.** P is rejected at FDR 10⁻² (Benjamini–Hochberg over all neighbour pairs).
4. **Deletion bridges.** A deletion whose left boundary has a '+' breakpoint and whose right boundary has a '-' breakpoint, each within 8 SNP
   probes, from two different fusions. Competing bridges: two are compatible when they share no breakpoint and, if they overlap, the
   overlap is lower than the rest. Kept are the bridges that belong to every compatible combination with the most breakpoints.
5. **Cycles.** Two independent events need two neighbour pairs of the cycle to arise by chance: every product P_i·P_j is tested with Holm's
   procedure at a family-wise error rate of 10⁻². If all are rejected, the rearrangements of the cycle belong to one chain.
6. **Finalization.** Bridges between two chains combine them; other bridges and neighbour pairs without a rejected model are dropped.
   A chain has ≥ 3 rearrangements; ≥ 5 is the size [6] counts as "chromoplectic" (`IsChromoplectic`).
7. **Disrupted genes** (`GetGenesDisruptedByChain`): overlap with a deletion bridge, or ≤ 10 kb from another breakpoint of the chain.

### 2.3b Templated insertion chains and cycles (gGnome) [5]

1. Deletion- and duplication-like junctions ≤ 10 kb are ignored. Breakends are clustered per chromosome (spacing < 1 Mb).
2. A cluster of two breakends of different junctions ≤ 500 kb apart, the left one '-' and the right one '+', delimits an inserted segment.
   Two breakends facing outwards are simply not an insertion.
3. Junctions that share insertions form a chain or a cycle. The whole event is discarded when one of its junctions has a breakend in a
   cluster of > 2, in a pair > 500 kb apart, or in a pair with a junction that spans < 1 Mb.

### 2.3c Complex amplicons (gGnome) [5]

1. Ploidy = width-weighted mean copy number. Segments with copy number / ploidy > 2 are amplified.
2. Amplified segments that touch, or that a junction joins, form a cluster. It must be wider than 100 kb.
3. Junctions of a cluster: at least one breakend in it, without deletion- and duplication-like ones that span < 10 kb.
   The highest junction copy number (JCN) must be ≥ 8.
4. Fold-backs are inversion-like junctions that span < 100 kb; `F = 2·Σ JCN(fold-backs) / max copy number`; `H` = junctions with JCN > 3.

| F | H | Class |
|---|---|-------|
| ≥ 0.5 | < 26 | breakage–fusion–bridge |
| ≥ 0.5 | ≥ 26 | tyfonas |
| < 0.5 | < 31 | double minute |
| < 0.5 | ≥ 31 | complex double minute ("cpxdm") |

Clusters below JCN 8 with ≥ 3 segments and ≥ 2 junctions are reported as `Unclassified` when `IncludeUnclassified` is set.

### 2.3d Simple inversions, inverted duplications and translocations (gGnome) [5]

1. Two inversion-like junctions of opposite orientation (+/+ and -/-) whose spans overlap form a pair when they have the same junction
   copy number, all four joined segments have the same copy number, and no other junction spans or ends in the region of the two.
   The pair is an **inversion** when the junction that starts further left is +/+, an **inverted duplication** when it is -/-.
2. A **translocation** is a single interchromosomal junction or a reciprocal pair (opposite strands on both chromosomes, breakends at most
   20,001 bp apart, i.e. their ±10 kb windows touch). Neither chromosome may have another interchromosomal breakend, and no
   intrachromosomal junction may span or end within 1 Mb of the breakends.

### 2.3e Deletions and rigma, duplications and pyrgo (gGnome, fishHook) [5, 7]

The two methods differ only in the junction type and in the segment copy-number rule.

1. **Low-copy junctions:** deletion-like (or duplication-like), junction copy number ≤ 1 × ploidy; a deletion also joins segments of at most
   2 × ploidy. Ploidy is the width-weighted mean copy number, rounded up.
2. **Other junctions:** all inversion-like and interchromosomal ones, and those of the opposite type longer than 10 kb.
3. **Candidates:** low-copy junctions of 10 kb – 10 Mb that overlap no other junction. Where at least two overlap at one base, all
   candidates within 1 Mb form a cluster; clusters merge when their 1 Mb margins touch.
4. **Background:** 1 Mb windows over the genome, and the same windows shifted by 0.5 Mb. Poisson regression of the number of candidates per
   window, `ln E[n] = β₀ + β₁·x + ln(width)`, where x is the window mean of ln(1 + depth of other junctions). The p-value is drawn uniformly between
   P(X > n) and P(X ≥ n), then Benjamini–Hochberg. A window is enriched when its FDR is < 0.5.
5. A cluster that overlaps an enriched window is a **rigma / pyrgo**. A low-copy junction of any length is a **simple** event when no breakend
   lies in an enriched window with two or more candidates or within 1 Mb of another junction.

### 2.3f Reciprocal pairs (gGnome) [8]

1. A **gap segment** lies between two breakends of different junctions with opposite orientation and fewer than 1 Mb between them. It is gained (+)
   when the junctions attach to the segment itself and lost (−) when they attach to its two neighbours.
2. The two breakends must be nearest to each other. `Strict` (default) also counts breakends of the wrong orientation, `OneToOne` does not;
   `Loose` asks for "nearest" in one direction only.
3. Left out first: deletions and duplications up to 100 kb, inversion-like junctions below 100 kb without a foreign breakend inside, and
   duplications that hold nothing, or only complete smaller duplications.
4. A **reciprocal pair** is a cluster of exactly two junctions whose four breakends all delimit a gap segment. Two gained gaps: **rDup**; two lost:
   **rDel**; one of each: **rDelDup**.

### 2.4 First-pass screens

- `ClassifyComplexRearrangement`: chromothripsis pattern when the profile has ≥ 10 copy-number changes [4] over 2–3 states [1], a
  two-state run of ≥ 4 segments [2] and ≥ 6 clustered SVs [2]. Confidence is the tier of that run (≥ 7 High, 4–6 Low) [2]. Ten is the
  lowest of the examples in review [4] ("say, 10, 20, or 50"), not a calibrated cutoff; the study it cites [3] states no threshold.
- `TestBreakpointClustering`: criterion A. Clustered when the Kolmogorov–Smirnov test rejects the exponential null (p < 0.05) **and**
  the distances are over-dispersed (CV > 1; regular spacing also rejects the null, with CV < 1).

### 2.5 Properties and Invariants

| ID | Invariant |
|----|-----------|
| INV-01 | Copy-number change count ∈ [0, n−1] for n segments. |
| INV-02 | Screen = Chromothripsis ⇔ 2–3 states, ≥ 10 changes, ≥ 6 SVs and confidence other than None. |
| INV-03 | Screen confidence: High iff the longest two-state run ≥ 7; Low iff 4–6; else None. |
| INV-04 | A profile with > 3 states never passes the screen. |
| INV-05 | IsClustered ⇔ CV > 1 and p < 0.05; equal gaps are never clustered. |
| INV-06 | Results of `DetectChromothripsis` do not depend on the order of SVs, breakends or segments, nor on split segments. |
| INV-07 | A region is called only when its fragment joins test passes. |
| INV-08 | Chains of `FindRearrangementChains` are disjoint and do not depend on the order of SVs or breakends. |
| INV-09 | Adding neighbour pairs to a cycle never makes a cycle pass that failed (the search relies on it). |

## 3. Contract

### 3.1 Inputs

| Type / parameter | Meaning |
|------|-------------|
| `SomaticRearrangement` | Two breakends (chromosome, position, strand) and an optional junction copy number. '+' = the sequence left of the breakpoint is joined, '-' = the sequence right of it; a deletion is +/−. |
| `TotalCopyNumberSegment` | Chromosome, start, end, integer total copy number, optional minor copy number. |
| `ChromothripsisOptions` | FDR 0.2, link margin 10 kb, lengths (hg19 mappable by default, `ChromosomeLengthsHg38` available), excluded chromosomes (Y, M), sarcoma flag, ploidy. |
| `ChromoplexyOptions` | gGnome defaults; `MinChromosomes` = 3 gives the rule used in [2]. |
| `CopyNumberLevelSegment` | Segment with a level on any monotone scale (log2 ratio or copies); only comparisons are used. |
| `ChainFinderOptions` | Published thresholds; `ProbePositions` or `BoundaryToleranceBp` is required with a copy-number profile; lengths GRCh37 by default. |
| `otherTumors` | The rest of the cohort, for ρ. Without it ρ is uniform. |
| `TemplatedInsertionOptions`, `AmpliconOptions`, `SimpleRearrangementOptions`, `JunctionClusterOptions`, `ReciprocalPairOptions` | gGnome function defaults. `ClassifyAmplicons`, `ClassifyDeletions` and `ClassifyDuplications` need a profile of the whole genome; they and `DetectSimpleRearrangements` need a copy number for every junction. |
| `ComplexRearrangementInput` | Copy numbers in genomic order and the number of clustered SVs. |

### 3.2 Outputs

`ChromothripsisRegion` holds the region, the SV indices, join counts, oscillation lengths, p- and q-values, confidence, canonical flag,
timing, linked regions and event number. All candidate regions are returned; **calls are those with `Confidence` other than `None`**.
q-values are NaN for clusters of fewer than 3 SVs, which no criterion accepts. `ChromoplexyEvent` holds the junction indices, footprint
counts and `ChainFraction`.

### 3.3 Validation

Null lists → `ArgumentNullException`. Empty chromosome names, negative positions, strands other than '+' / '-', overlapping segments,
negative copy numbers or a minor copy number above half of the total → `ArgumentException`. Options out of range →
`ArgumentOutOfRangeException`. SVs that touch a chromosome that is not analysed are ignored.

## 4. Complexity

`DetectChromothripsis`: O(n²) in the SVs of one chromosome in the worst case (heavily overlapping spans).
`DetectChromoplexy`: near-linear for sparse breakends, O(n²) worst case.
`FindRearrangementChains`: deciding whether an accepted cycle passes through an edge, and choosing between competing bridges, are exact
searches with exponential worst case. `MaxSearchSteps` limits each; `IsSearchComplete` is false when a limit was reached (the undecided link is
then not made). 1,000 SVs: about 0.1 s spread over the genome, about 1.5 s in three 40 Mb regions. `TestBreakpointClustering`: O(m log m).

## 5. Implementation Notes

### 5.1 Location

- [OncologyAnalyzer.ComplexRearrangements.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ComplexRearrangements.cs): `DetectChromothripsis`, `DetectChromoplexy`, `ClassifyFragmentJoin`
- [OncologyAnalyzer.RearrangementChains.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.RearrangementChains.cs): `FindRearrangementChains`, `GetGenesDisruptedByChain`
- [OncologyAnalyzer.TemplatedInsertions.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TemplatedInsertions.cs): `DetectTemplatedInsertions`
- [OncologyAnalyzer.Amplicons.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Amplicons.cs): `ClassifyAmplicons`
- [OncologyAnalyzer.SimpleRearrangements.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SimpleRearrangements.cs): `DetectSimpleRearrangements`
- [OncologyAnalyzer.DeletionDuplicationClusters.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DeletionDuplicationClusters.cs): `ClassifyDeletions`, `ClassifyDuplications`; regression in [StatisticsHelper.PoissonGlm.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/StatisticsHelper.PoissonGlm.cs)
- [OncologyAnalyzer.ReciprocalPairs.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ReciprocalPairs.cs): `FindReciprocalPairs`
- [OncologyAnalyzer.ClinicalMisc.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs): `ClassifyComplexRearrangement`, `TestBreakpointClustering`, `CountCopyNumberStateOscillations`
- [StatisticsHelper.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/StatisticsHelper.cs): the three tests and the FDR correction

### 5.2 Licence note

ShatterSeek (parklab/ShatterSeek) declares GPL-3 in its DESCRIPTION and "free for academic use only" in its README; gGnome is GPL-3.
The C# was written from the Supplementary Note after reading both programs. No code or data of either is stored in this repository; the
mappable hg19 chromosome lengths are the values ShatterSeek ships.

### 5.3 Not covered

- **The original ChainFinder program** (MATLAB) could not be obtained, so `FindRearrangementChains` was checked against an independent
  transcription of the published text, not against the program. The simulations of [6] (scrambled and matched genomes) are not included.
- **Chromoanasynthesis**: the authors of [2] state that separating it from chromothripsis systematically is challenging and did it by hand.
- **Criterion D** needs haplotype-phased SVs; **fragment order** (part of E) and **F** have no implemented procedure in ShatterSeek, and
  SN §2 says the walk "is not used in practice". Criterion C is reported (`AlternatingLohBlocks`) but, as in [2], not used for calling.
- **Visual review**: the authors reviewed all calls and removed 8.5 % of the high- and 10.4 % of the low-confidence ones (SN §1.3).

### 5.4 Where the published ShatterSeek code departs from the published method

The Supplementary Note is followed. These points of the code (commit 3b3f4cd) were **not** reproduced:

| # | ShatterSeek code | Here |
|---|------------------|------|
| 1 | Exponential test compares breakpoint *positions* with a rate estimated from the *distances* (and re-estimated from random draws) | distances, fixed rate 1/mean |
| 2 | Enrichment and chromosome-level tests run on a table already filtered by the main loop | all SVs of the tumour |
| 3 | Translocations are selected with `pos1` where the second breakend (`pos2`) is meant | the breakend on the chromosome |
| 4 | Breakends are swapped by position without their strands, also for translocations | strands move with their breakends |

Because of 1 and 2 the p-values of the exponential and enrichment tests differ from those ShatterSeek prints.

Declared choices, not stated in the sources: FDR correction runs over the candidate regions with ≥ 3 interleaved SVs of the tumour;
the exponential test needs ≥ 6 breakpoints; a junction with both breakends at one base is a one-base duplication; states 4-6 in a
polyploid tumour satisfy two timing rules and stay undetermined. The Kolmogorov–Smirnov test takes its rate from the same data, as the
published method does; this makes it conservative.

### 5.5 ChainFinder: choices where the text is open

| # | Text of [6] | Here |
|---|-------------|------|
| 1 | ρ is scaled "such that the sum of μ_local across all windows is equal to μ_global" | the *average* over the genome equals μ_global. A literal sum would make every rate about 3,000 times too small; Figure S2C shows P of simulated tumours starting at 1 |
| 2 | which breakpoint's window gives μ_local for a pair is not said | the higher of the two rates (larger P) |
| 3 | neighbours of one fusion | not tested: the edge needs "two distinct rearrangements" |
| 4 | "deletion segment" is not defined | any interval between a drop and a later rise that stays below its higher flank; `MaxDeletedLevel` can demand an absolute level |
| 5 | "within 8 SNP probes (typically … several thousand base-pairs)" | probe count when positions are given, otherwise a distance the caller states |
| 6 | cycles with fewer than two neighbour pairs | no scenario of the independent model exists, so the cycle is accepted |
| 7 | a bridge parallel to a neighbour pair | the bridge replaces the pair in cycles and does not vouch for itself |
| 8 | bridges "link distinct chains" but are kept only when the ends "arose non-independently" | they join two chains of ≥ 3 rearrangements; a bridge to a rearrangement outside every chain is dropped unless a cycle supports it |
| 9 | "copy-neutral rearrangement" (genes) | every breakpoint of the chain that is not the end of a retained bridge |

### 5.6 Templated insertions: differences from gGnome `tic()`

- gGnome walks a genome graph and needs a path along the inserted segment. The input here is a junction list; the reference between the two
  breakends is taken as intact. Loose ends are no input (gGnome ignores them by default).
- Two breakends at one base ('-' and '+') are a one-base insertion here; gGnome accepts them only when the '-' end comes first in its input.
- An ignored small deletion inside an inserted segment: gGnome routes its path through the deletion and marks two shorter segments; here the
  whole segment is reported. The event is the same.
- When no walk reaches the minimum length gGnome stops with an error; here the result is empty.

### 5.7 Amplicons: notes

- The classes describe the pattern in the genome graph. "Double minute" is the class of every cluster that is neither fold-back-rich nor
  rich in high-copy junctions; it does not show that the DNA is circular or extrachromosomal.
- gGnome set its thresholds on junction-balanced graphs (JaBbA). With copy numbers from separate callers the result is an approximation.
- The input is a segment list and a junction list instead of a graph: touching segments are connected (all 15 graphs shipped with gGnome have
  a reference edge there), and a breakend belongs to the segment that contains it.

### 5.8 Simple rearrangements: differences from gGnome `simple()`

- **Reciprocal translocations.** The paper defines "single or reciprocal pairs of TRA-like junctions connecting two different reference
  chromosomes that are not connected by any other junctions" (bioRxiv 836296v2, methods). The program misses the pairs: it
  requires one step of breakend coverage per chromosome, and two overlapping windows give three; at a distance of exactly 20,001 bp it
  reports two separate translocations. The text is followed. The strand condition is ours (it is what "reciprocal" means).
- **Two junctions that start at the same base** (+/+ and -/-): the program reports the pair twice, as inversion and as inverted
  duplication. That base is then present twice, so only the inverted duplication is reported here.
- The paper also excludes pairs with a loose end in the region. The program does not check it, and loose ends are no input here.

### 5.9 Rigma and pyrgo: notes and differences from gGnome `del()` and `dup()`

- **An FDR of 0.5 is loose.** It is the default of the program. Half of the enriched windows may be chance; a cluster also needs overlapping
  junctions, but it stays a candidate.
- **The p-values are randomised.** fishHook does this so that discrete counts give uniform p-values, always with seed 42. `Seed` = 42
  reproduces the program, including its order of chromosomes. Windows near the threshold can change with another seed.
- **Poisson, not negative binomial.** The main text says "gamma-Poisson"; the methods ("fishHook as a Poisson model") and the code
  (`nb = FALSE`) say Poisson.
- **No junction of 10 kb – 10 Mb left:** the program returns before it looks for simple events. The paper has no such condition, so they are
  reported here.
- `ChromosomeLengths` should be given when the profile does not reach the chromosome ends: it sets the number of windows.
- From 100,000 windows on, the program fits a random sample of them. This is ported from its code and not compared with it (a human genome has about 6,200).

### 5.10 Reciprocal pairs: notes and differences from gGnome `qrp()`

- **Duplication around a deletion.** By the paper this is an rDup (two + gaps). The program drops it: a step meant for "dups that have only
  other nested dups" compares the duplication with its own class, so any nested junction counts. The stated rule is followed.
- **Strict mode without any strict link.** When a genome has no link that passes the strict test, the program silently uses all
  links. A result would then depend on unrelated junctions elsewhere, so this is not copied.
- The program also requires that the two breakends are connected in the reference part of the graph. There is no graph here; a complete reference
  is assumed.
- rDup and rDelDup do not tell a translocation or inversion from a templated insertion; the paper needed long reads for that.
- The events overlap with other classes (a balanced translocation is also reported by `DetectSimpleRearrangements`).

## 6. Edge Cases

| Case | Behaviour |
|------|-----------|
| Empty / single segment | 0 changes, no oscillation |
| Staircase 1,2,3,1,2,3,… | oscillation length 2, confidence None, not called |
| Equal neighbouring segments | merged |
| < 3 breakpoints, or all at one position | not clustered, p = NaN |
| Two breakpoints at one position | P = 0, linked |
| SV on a contig without a length | ignored by `FindRearrangementChains` |
| No copy-number segments | regions reported, not called (except sarcoma rule iii) |

## 7. Examples

```csharp
var regions = OncologyAnalyzer.DetectChromothripsis(svs, segments,
    new OncologyAnalyzer.ChromothripsisOptions { MappableChromosomeLengths = OncologyAnalyzer.ChromosomeLengthsHg38 });
var calls = regions.Where(r => r.Confidence != OncologyAnalyzer.ChromothripsisConfidence.None);

var chains = OncologyAnalyzer.DetectChromoplexy(svs);

var chainFinder = OncologyAnalyzer.FindRearrangementChains(svs, log2Profile, otherTumors,
    new OncologyAnalyzer.ChainFinderOptions { BoundaryToleranceBp = 5_000 });

var screen = OncologyAnalyzer.ClassifyComplexRearrangement(
    new OncologyAnalyzer.ComplexRearrangementInput(new[] { 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2 }, StructuralVariantCount: 12));
// Chromothripsis, High, 10 changes, 11 oscillating segments, 2 states
```

- Tests: [FindReciprocalPairs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_FindReciprocalPairs_Tests.cs), [ClassifyDeletions, ClassifyDuplications](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ClassifyJunctionClusters_Tests.cs), [Poisson regression](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Core/StatisticsHelper_PoissonGlm_Tests.cs), [DetectSimpleRearrangements](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_DetectSimpleRearrangements_Tests.cs), [ClassifyAmplicons](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ClassifyAmplicons_Tests.cs), [DetectTemplatedInsertions](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_DetectTemplatedInsertions_Tests.cs), [FindRearrangementChains](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_FindRearrangementChains_Tests.cs), [DetectChromothripsis](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_DetectChromothripsis_Tests.cs), [ClassifyComplexRearrangement](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ClassifyComplexRearrangement_Tests.cs), [StatisticsHelper](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Core/StatisticsHelper_GoodnessOfFit_Tests.cs)
- Evidence: [ONCO-SV-001-Evidence.md](../../Evidence/ONCO-SV-001-Evidence.md); TestSpec: [ONCO-SV-001.md](../../../tests/TestSpecs/ONCO-SV-001.md)
- Oracles: `tools/review/oracles/B25/sv_shatterseek_oracle.R`, `sv_gGnome_chromoplexy_oracle.R`, `sv_gGnome_tic_oracle.R`, `sv_gGnome_amp_oracle.R`, `sv_gGnome_simple_oracle.R`, `sv_chainfinder_oracle.py`

## 8. References

1. Korbel JO, Campbell PJ. 2013. Criteria for Inference of Chromothripsis in Cancer Genomes. Cell 152(6):1226–1236. https://doi.org/10.1016/j.cell.2013.02.023
2. Cortés-Ciriano I, Lee JJ-K, Xi R, et al. 2020. Comprehensive analysis of chromothripsis in 2,658 human cancers using whole-genome sequencing. Nature Genetics 52:331–341, with Supplementary Note. https://doi.org/10.1038/s41588-019-0576-7 ; code https://github.com/parklab/ShatterSeek
3. Magrangeas F, Avet-Loiseau H, Munshi NC, Minvielle S. 2011. Chromothripsis identifies a rare and aggressive entity among newly diagnosed multiple myeloma patients. Blood 118(3):675–678. https://doi.org/10.1182/blood-2011-03-344069
4. Zhang C-Z et al. 2013. Chromothripsis and beyond: rapid genome evolution from complex chromosomal rearrangements. Genes & Development 27:2513–2530. https://pmc.ncbi.nlm.nih.gov/articles/PMC3861665/ (review stating the Korbel & Campbell criteria)
5. Hadi K, et al. 2020. Distinct Classes of Complex Structural Variation Uncovered across Thousands of Cancer Genome Graphs. Cell 183:197–210 (PMC7912537); detailed methods in the preprint, bioRxiv 836296v2. Code: https://github.com/mskilab-org/gGnome
6. Baca SC, et al. 2013. Punctuated Evolution of Prostate Cancer Genomes. Cell 153:666–677, with Extended Experimental Procedures. https://doi.org/10.1016/j.cell.2013.03.021
7. Imielinski M, Guo G, Meyerson M. 2017. Insertions and Deletions Target Lineage-Defining Genes in Human Cancers. Cell 168:460–472. https://doi.org/10.1016/j.cell.2016.12.025 (PMC5564321, opened via NCBI BioC: Gamma-Poisson regression of counts per interval, eligible width as territory, p = P(Y ≥ y), shape θ; gGnome instead calls fishHook with `nb = FALSE` and randomised p-values — the two differences declared in §5.9. The code was read from fishHook: https://github.com/mskilab-org/fishHook)
8. Setton J, Hadi K, Choo Z-N, et al. 2023. Long-molecule scars of backup DNA repair in BRCA1- and BRCA2-deficient cancers. Nature 621:129–137. https://pmc.ncbi.nlm.nih.gov/articles/PMC10482687/
