# Breakpoint Detection from Split Reads

| Field | Value |
|-------|-------|
| Algorithm Group | StructuralVar |
| Test Unit ID | SV-BREAKPOINT-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Implemented (DELLY split-read stage, consensus assembly and re-alignment) |
| Last Reviewed | 2026-12-26 |

## 1. Overview

A *split read* crosses a structural-variant breakpoint, so only part of it aligns at one place; the rest is clipped or aligned elsewhere [2]. The class offers two levels:

- **One-sided junctions** from soft clips (`FindSplitReads` -> `FindBreakpoints` / `ClusterSplitReads` / `RefineBreakpoint`): where clipped reads accumulate [3][4].
- **Two-sided typed breakpoints** from all alignment records of the reads (`FindSplitReadBreakpoints`): the split-read stage of DELLY 2.8.5 [5].
- **Assembled, base-exact breakpoints** (`AssembleSplitReadBreakpoints`): the same stage followed by DELLY's consensus assembly and re-alignment to the reference [5].

`AssembleBreakpointSequence` assembles the clipped sequences of one junction [6]; `FindMicrohomology` reports the bases both junction flanks can claim.

## 2. Scientific / Formal Basis

### 2.1 CIGAR and junction coordinates

`M I S = X` consume the read, `M D N = X` consume the reference; `S` bases are in `SEQ`, `H` bases are not [1]. For a soft clip the junction coordinate is the first reference base right of the cut: POS for a left (leading) clip, POS + aligned reference length for a right (trailing) clip.

### 2.2 One-sided clustering

- Reads are combined only when their left/right clip orientation agrees [4] (ClipCrop likewise separates L- and R-breakpoints [3]).
- Junctions of one chromosome and side are split where the gap exceeds the tolerance, default 5 b [3].
- A cluster needs `minSupport` reads [4].
- Position is the mean junction rounded half up, as ClipCrop 0.1.7 reports a cluster (ASM-01); quality is the number of supporting reads. No source defines a probability for clip counts.
- Clipped reads alone do not locate the partner breakend: `Position2 = Position1`.

### 2.3 Two-sided split-read method (DELLY 2.8.5) [5]

1. Skip unmapped, QC-failed, duplicate and low-MAPQ (< 1) records.
2. Junctions per record: clips longer than 25 and both ends of CIGAR `D`/`I` longer than 25, with the offset in the original read (reverse-strand offsets mirrored).
3. Junctions of one read (per mate) are sorted by read offset and paired: same strand with opposing clips gives deletion, duplication or insertion; opposite strands with agreeing clips gives inversion; different chromosomes give translocation (3to3, 5to5, 3to5, 5to3).
4. Each class is clustered: compatible records (start within `max(40, 10 % of size)`, at most 1000 bp; 80 bp for translocations) form a graph; one clique is grown per connected component from its lightest edge.
5. A call needs 2 different templates; intra-chromosomal events below 15 bp are dropped. Positions are integer means over the clique; quality is the mean MAPQ.

Coordinates are DELLY/VCF: a breakend is the base to its left (POS = last base before a deletion, END = last deleted base). One deliberate difference: a leading `H` followed by `S` is treated as leading (DELLY classifies that `S` as trailing).

### 2.4 Consensus assembly and re-alignment (DELLY 2.8.5) [5]

For every cluster of 2.3 (`shortpe.h` `assembleSplitReads`, `msa.h`, `split.h`):

1. The primary records of the cluster's reads give their full `SEQ`; reads on the second breakend of an inversion or translocation are reverse-complemented. Distinct sequences only, at most 20; fewer than 2 drops the call.
2. Similarity of two sequences is `LCS x 100 / shorter length`; a UPGMA tree of these similarities guides a progressive profile alignment (Gotoh, match 5, mismatch -4, gap open -10, extension -1, end gaps free in both profiles). The consensus is the majority base of the columns covered by at least 2 sequences.
3. The consensus must be at least `26 + insert length` long. The reference around both breakends (window = consensus length; a third of the non-inserted length, at least 13, for insertions) is joined according to the class (reverse-complemented for inversions and 3to3 / 5to5 translocations).
4. Split alignment: match 1, mismatch and gap -1, reference overhangs free, best join of a forward and a reverse-complement matrix (`needle.h` `longNeedle`); insertions use the infix / prefix edit-distance construction of `splitAlign`.
5. The longest internal gap must exceed 15 bases with fewer than 5 unaligned bases on the other side, the flanks need identity >= 0.95 and at least 13 bases beyond the homology on both sides.
6. The gap gives `Position1` / `Position2` (DELLY `svStart` / `svEnd`; for a deletion `Position2` is the first base after the deleted segment), INSLEN, SRQ, CIPOS (the longer one-sided homology) and, for deletions and insertions of at most 1000 bp, exact REF / ALT. HOMLEN of intrachromosomal calls is the reference homology of the two breakends (identity >= 0.9, `svanno.h`) when positive, else that of the split alignment.
7. Calls of one type within 10 bp and inside each other's confidence interval are reduced to the best supported one (`mergeSort`).

SR is the number of assembled sequences and `Quality` the median MAPQ. Differences from DELLY: sequences are assembled in input order (DELLY iterates a hash set); reverse complementing follows IUPAC codes; DELLY prunes the split matrices, this code fills them (same result). Not ported: merging with paired-end calls and the genotyping step (`coverage.h`), which also drops discovery calls with fewer than 2 reads re-aligning to the alleles.

### 2.5 Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every reported breakpoint has `SupportingReads >= minSupport`. | Smaller clusters are not emitted. |
| INV-02 | One-sided clusters share chromosome and clip side, adjacent junction gap <= tolerance. | Linear scan over sorted junctions. |
| INV-03 | A one-sided position lies within [min, max] member junction. | Rounded mean. With single linkage a cluster may be wider than the tolerance. |
| INV-04 | One-sided `SupportingReads` and `Quality` equal the cluster size. | Definition. |
| INV-05 | Number of one-sided breakpoints <= number of split reads. | Clusters partition the reads. |
| INV-06 | Two-sided calls are invariant to record order and shift with the alignments. | Records are sorted before pairing and clustering. |

### 2.6 Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | The one-sided cluster coordinate is the mean of member junctions rounded half up (ClipCrop 0.1.7 `cluster_breaks.js`; DELLY also averages; SoftSearch defines a breakpoint by the position where clipped reads begin, which `RefineBreakpoint` follows with the mode). | The coordinate differs from the mode within the cluster span. |

## 3. Contract

### 3.1 Inputs and Parameters

| Method | Parameters (defaults) |
|--------|-----------------------|
| `FindSplitReads` | `(ReadId, Chromosome, Position, Cigar, Sequence)`, `minClipLength` 20 |
| `FindBreakpoints` | split reads, `clusterTolerance` 5, `minSupport` 2 |
| `ClusterSplitReads` | split reads, `clusterDistance` 5, `minSupport` 2 (delegates to `FindBreakpoints`) |
| `RefineBreakpoint` | chromosome, inclusive region, split reads, `clusterTolerance` 5 |
| `FindSplitReadBreakpoints` | `SequenceIO.SamRecord`s; `minClipLength` 25, `minReferenceSeparation` 25, `maxReadSeparation` 40, `minSupport` 2 (floor), `minMappingQuality` 1, `chromosomeOrder` |
| `AssembleSplitReadBreakpoints` | records with `SEQ`, reference per chromosome, the thresholds above, `maxReadsPerBreakpoint` 20 |
| `AssembleBreakpointSequence` | split reads of one junction, `minOverlap` 10 |
| `FindMicrohomology` | left flank, right flank, `maxLength` unbounded |

Origin of the defaults:

| Default | Origin |
|---------|--------|
| `minClipLength` 20 (inclusive) | samblaster 0.1.26 `--minClipSize` (`samblaster.cpp`); LUMPY 0.3.1 `lumpyexpress` split-read `min_clip:20` |
| junction tolerance 5 (`FindBreakpoints`, `ClusterSplitReads`, `RefineBreakpoint`) | ClipCrop paper (Suzuki 2011, "clustered within 5-base differences", seen via web search). The ClipCrop 0.1.7 program defaults to `max_diff` 2, so tools differ |
| `minSupport` 2 | BreakDancer `-r` |
| `minOverlap` 10 | library choice, not published: a 10-base chance match has probability about 1e-6, and short-read clips are often shorter than general assembler cutoffs (CAP3 `-o`, tens of bases) |
| `maxLength` unbounded | a cap below the true homology length gives a shorter chance overlap or none |

### 3.2 Output

`SplitRead.SupplementaryPosition` is the junction, `ClipSide` the clipped end. `Breakpoint` carries chromosomes, positions, strands (`+`: the joined segment lies left of the breakend), support, quality and, for two-sided calls, `Type` and `InsertionLength`. `RefineBreakpoint` returns the modal junction of the best-supported cluster in the region (ties: leftmost cluster; equally frequent junctions: rounded mean) or `null`.

### 3.3 Validation

Null collections throw `ArgumentNullException`. A malformed CIGAR (unknown operation, missing length, clip inside the alignment) or a CIGAR/SEQ length mismatch throws `ArgumentException`; `*` yields nothing. `minOverlap < 1` and negative DELLY thresholds throw `ArgumentOutOfRangeException`.

## 4. Algorithm Notes

### 4.3 Complexity

| Operation | Time | Space |
|-----------|------|-------|
| `FindBreakpoints`, `RefineBreakpoint` | O(n log n) | O(n) |
| `FindSplitReadBreakpoints` | O(n log n) plus candidate-pair comparisons inside each cluster (edges capped at 1000 per component) | O(n) |
| `AssembleBreakpointSequence` | O(n^2 L^2) worst case | O(n L) |
| `AssembleSplitReadBreakpoints` (per breakpoint, `r` <= 20 reads of length L, window W about 2 to 4 L) | O(r^2 L^2 + L W) | O(r L + L W) |

## 5. Implementation Notes

**Location:** [StructuralVariantAnalyzer.SplitReads.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.SplitReads.cs). Consensus assembly: [StructuralVariantAnalyzer.SplitReadAssembly.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.SplitReadAssembly.cs) with the alignment kernels in [SplitReadConsensusAlignment.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SplitReadConsensusAlignment.cs) (LCS via `SequenceAligner.GlobalAlign`). `AssembleBreakpointSequence` calls `SequenceAssembler.AssembleOLC`; microhomology calls `SequenceAssembler.FindOverlap` with identity 1.0.

**Verification (2026-12-25):** `ClusterSplitReads` and ClipCrop 0.1.7 `cluster_breaks.js` (difference 5, cluster size 2) gave the same 1516 clusters from 6000 random junctions.

**Verification (2026-12-23):** the DELLY junction-selection and clustering C++ functions, compiled unchanged from 2.8.5 headers, and `FindSplitReadBreakpoints` agreed on 9000 random scenarios (12,679 calls, all 9 classes; leading `5H`+`S` excluded, see 2.3). `FindSplitReads` agreed with pysam 0.24.1 on 20,000 random CIGARs; `FindMicrohomology` with a brute-force search on 20,000 random cases.

**Verification (2026-12-26):** DELLY 2.8.5 built from the v2.8.5 sources (`delly sr`) and `AssembleSplitReadBreakpoints` gave identical results on 4095 precise calls from 300 simulated data sets (deletions, duplications, both inversions, insertions, four translocation types, microhomology, sequencing errors): positions, orientation, SR, SRMAPQ, INSLEN, HOMLEN, CIPOS, CONSBP, REF / ALT and consensus exactly, SRQ within printed precision. The compared binary had one change: the genotyping-support filter of `vcfOutput` disabled.

**Not implemented in this method:** paired-end evidence and genotyping (see 5.1); the long-read assembly of `assemble.h`.

### 5.1 DELLY short-read calling and genotyping (`CallStructuralVariants`)

[StructuralVariantAnalyzer.DellyCall.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.DellyCall.cs) ports `delly sr` of DELLY 2.8.5 with default options for one sample (MCP `call_structural_variants`):

1. **Library** (`util.h`): median read length, median and MAD of the insert size from at least 1000 pairs on one chromosome. Without a usable FR library only split reads are used.
2. **Paired ends** (`shortpe.h`, `cluster.h`): pairs abnormal in chromosome, orientation or insert size (deletion: above max(median + 9 MAD, 2 read lengths, 500)) are clustered into cliques of at least two pairs.
3. **Merge**: an assembled split-read call inside both confidence intervals of a paired-end call of its class replaces its coordinates (PRECISE, PE and SR both reported); other split-read calls are added.
4. **Genotyping** (`coverage.h`, `bolog.h`): reads (MAPQ >= 5) crossing the breakpoints are matched by edit distance to reference and variant probes, spanning pairs are counted (at most 250 observations), every second reference observation is dropped, and PL / GQ come from the junction reads (precise) or pairs (imprecise). RC / RCL / RCR give the copy number RDCN.
5. **Output** (`modvcf.h`): calls with fewer than 2 variant-supporting reads or pairs are dropped; FILTER and FT `LowQual`.

The genotype model is DELLY's, not the SVTyper model of `GenotypeSV` ([SV_Detection](SV_Detection.md)). **Not ported:** several samples, sex-aware ploidy (every locus diploid, `--sex none`), exclude regions, genotyping of given sites (`-v`), the SUBTYPE annotation; non-default options are not exposed.

**Verification (2026-12-26):** the unmodified DELLY 2.8.5 binary and `CallStructuralVariants` gave identical records on every compared VCF field (POS, REF, ALT, QUAL, FILTER, PRECISE, END, CHR2, POS2, PE, MAPQ, CT, CIPOS, CIEND, SR, SRMAPQ, INSLEN, HOMLEN, SRQ, CONSBP, CONSENSUS, GT, PL, GQ, FT, DR, DV, RR, RV, RCL, RC, RCR, RDCN) for 2012 calls of 328 simulated paired-end data sets (coverage up to 3500, all SV classes).

## 6. Edge Cases and Limitations

| Case | Expected Behavior |
|------|-------------------|
| Empty input | Empty result / `null` |
| Junctions > tolerance apart or opposite clip sides | Separate clusters |
| Same junction, different chromosomes | Separate breakpoints |
| SEQ `*` | Split read with empty clipped sequence |
| Both mates of one template support the same event | Counted once (two-sided) |

`FindSplitReads` reports soft clips only; the two-sided method also uses hard clips of supplementary records.

## 7. Examples and Related Material

```csharp
var reads = new[]
{
    new StructuralVariantAnalyzer.SplitRead("r1", "chr1", 4500, 5000, 40, "ACGT..."),
    new StructuralVariantAnalyzer.SplitRead("r2", "chr1", 4502, 5002, 38, "ACGT..."),
    new StructuralVariantAnalyzer.SplitRead("r3", "chr1", 4504, 5004, 42, "ACGT..."),
};

// Junctions {5000, 5002, 5004} agree within tolerance 5: one breakpoint at 5002, support 3.
var breakpoints = StructuralVariantAnalyzer.FindBreakpoints(reads, clusterTolerance: 5, minSupport: 2);
```

- Tests: [StructuralVariantAnalyzer_FindBreakpoints_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/StructuralVariantAnalyzer_FindBreakpoints_Tests.cs), [StructuralVariantAnalyzer_SplitReads_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/StructuralVariantAnalyzer_SplitReads_Tests.cs)
- Evidence: [SV-BREAKPOINT-001-Evidence.md](../../../docs/Evidence/SV-BREAKPOINT-001-Evidence.md)

## 8. References

1. SAMv1 specification, CIGAR operations and POS. https://samtools.github.io/hts-specs/SAMv1.pdf
2. Tattini L, D'Aurizio R, Magi A. 2015. Front Bioeng Biotechnol 3:92. https://doi.org/10.3389/fbioe.2015.00092
3. Suzuki S et al. 2011. ClipCrop. BMC Bioinformatics 12(Suppl 14):S7. https://doi.org/10.1186/1471-2105-12-S14-S7
4. Hart SN et al. 2013. SoftSearch. PLoS ONE 8(12):e83356. https://doi.org/10.1371/journal.pone.0083356
5. Rausch T et al. 2012. DELLY. Bioinformatics 28(18):i333-i339. Source: https://github.com/dellytools/delly (2.8.5, BSD-3-Clause: `src/shortpe.h`, `junction.h`, `cluster.h`, `msa.h`, `gotoh.h`, `needle.h`, `split.h`, `svanno.h`)
6. Wang J et al. 2011. CREST. Nat Methods 8:652-654. https://doi.org/10.1038/nmeth.1628
