# Evidence: CHROM-SYNT-001 - Synteny Analysis

**Test Unit ID:** CHROM-SYNT-001  
**Area:** Chromosome Analysis  
**Date:** 2026-12-23  
**Status:** Complete

---

## 1. Authoritative Sources

### 1.1 Primary Sources

| Source | Type | URL / Reference | Key Information |
|--------|------|-----------------|-----------------|
| Wikipedia - Synteny | Encyclopedia | https://en.wikipedia.org/wiki/Synteny | Definition, concepts, computational detection |
| Wikipedia - Comparative genomics | Encyclopedia | https://en.wikipedia.org/wiki/Comparative_genomics | Synteny blocks, rearrangement detection |
| Wikipedia - Chromosomal rearrangement | Encyclopedia | https://en.wikipedia.org/wiki/Chromosomal_rearrangement | Inversion, translocation, deletion, duplication |
| Wang et al. (2012) | Primary Literature | MCScanX: Nucleic Acids Res. 40(7):e49 | Algorithm for synteny detection |
| Goel et al. (2019) | Primary Literature | SyRI: Genome Biology 20:277 | Synteny and rearrangement identification |
| Liu et al. (2018) | Primary Literature | BMC Bioinformatics 19(1):26 | Systematic evaluation of synteny inference |

### 1.2 Tool References

| Tool | Description | Reference |
|------|-------------|-----------|
| MCScanX | Detection and evolutionary analysis of gene synteny and collinearity | Wang et al. (2012) |
| SyRI | Synteny and Rearrangement Identifier for whole-genome assemblies | Goel et al. (2019) |
| MUMmer | Whole-genome alignment suite | Marçais et al. (2018) |

---

## 2. Core Concepts

### 2.1 Synteny Definition

**From Wikipedia (Synteny):**
> In genomics, synteny more commonly refers to colinearity, i.e. conservation of blocks of order within two sets of chromosomes that are being compared with each other. These blocks are referred to as syntenic blocks.

**From Wikipedia (Comparative genomics):**
> Synteny blocks are more formally defined as regions of chromosomes between genomes that share a common order of homologous genes derived from a common ancestor.

### 2.2 Synteny Block Properties

Based on literature:
- **Collinearity:** Genes maintain relative order between species
- **Strand orientation:** '+' (forward/same) or '-' (inverted/opposite)
- **Gene count:** Minimum number of genes required to define a block
- **Gap tolerance:** Maximum allowed gap between consecutive ortholog pairs
- **Sequence identity:** Conservation level within the block

### 2.3 Chromosomal Rearrangement Types

**From Wikipedia (Chromosomal rearrangement):**
- **Inversion:** Segment is reversed in orientation (detected by strand change within same chromosome)
- **Translocation:** Segment moves to a different chromosome
- **Deletion:** Segment is removed
- **Duplication:** Segment is copied

---

## 3. Algorithm Characteristics

Described in `docs/algorithms/Chromosome_Analysis/Synteny_Analysis.md`, sections 2 and 4; sources in section 9 below.

---

## 4. Edge Cases and Corner Cases

### 4.1 FindSyntenyBlocks

| Case | Expected Behavior | Source |
|------|-------------------|--------|
| Empty input | Return empty | Implementation |
| Fewer genes than minGenes | Return empty | Definition |
| All genes collinear (forward) | Single block with '+' strand | Definition |
| All genes collinear (reverse) | Single block with '-' strand | Definition |
| Gap exceeds maxGap | Break into separate blocks | Definition |
| Multiple chromosome pairs | Separate blocks per pair | Definition |
| Single gene | Return empty (below minGenes default) | Definition |
| Two genes (minGenes=3) | Return empty | Definition |

### 4.2 DetectRearrangements

| Case | Expected Behavior | Source |
|------|-------------------|--------|
| Empty input | Return empty | Implementation |
| Single block | Return empty (no adjacent pairs) | Definition |
| All same chromosome, same strand | Return empty (no rearrangements) | Definition |
| '-' block in place | Inversion of that block | SyRI |
| Block at another place or chromosome | Translocation of that block | SyRI |
| Gap asymmetry between neighbours in place | Deletion or insertion | Repository rule (factor 2 by default, section 11); SyRI: HDR |
| Overlapping source coords, different targets | Duplication detected | SyRI |

---

## 5. Test Data Sets

### 5.1 Collinear Forward Block

```
Ortholog pairs (all on chr1 → chrA, forward order):
Gene1: (chr1, 1000-2000) → (chrA, 1000-2000)
Gene2: (chr1, 3000-4000) → (chrA, 3000-4000)
Gene3: (chr1, 5000-6000) → (chrA, 5000-6000)
Gene4: (chr1, 7000-8000) → (chrA, 7000-8000)

Expected: 1 block, strand '+', GeneCount=4, Species1: 1000-8000, Species2: 1000-8000
```

### 5.2 Inverted Block

```
Ortholog pairs (reverse order in target):
Gene1: (chr1, 1000-2000) → (chrA, 8000-9000)
Gene2: (chr1, 3000-4000) → (chrA, 6000-7000)
Gene3: (chr1, 5000-6000) → (chrA, 4000-5000)
Gene4: (chr1, 7000-8000) → (chrA, 2000-3000)

Expected: 1 block, strand '-', GeneCount=4, Species2: 2000-9000
```

### 5.3 Translocation Detection

```
Synteny blocks:
Block1: chr1:1000-50000 → chrA:1000-50000, strand '+'
Block2: chr1:60000-100000 → chrB:1000-40000, strand '+'

Expected: Translocation of Block2, Position1=60000, Chromosome2="chrB", Position2=1000, Size=40000
```

### 5.4 Inversion Detection

```
Synteny blocks:
Block1: chr1:1000-50000 → chrA:1000-50000, strand '+'
Block2: chr1:60000-100000 → chrA:60000-100000, strand '-'

Expected: Inversion of Block2, Position1=60000, Position2=100000, Size=40000
```

---

## 7. Coverage Classification Changes (2026-03-08)

| Action | Count | Details |
|--------|-------|---------|
| ⚠ Weak → Strengthened | 8 | M1, M2, M5, M6, M9, M10, M14, M15: replaced range/permissive assertions with exact hand-calculated values |
| 🔁 Duplicate → Removed | 2 | M7 (GeneCountMatchesInput), M8 (CoordinatesSpanAllGenes): subsumed by strengthened M1 |
| ❌ Missing → Implemented | 1 | M16 (GapExceedsMaxGap_SplitsIntoSeparateBlocks): maxGap parameter was untested |

---

## 6. Invariants

### 6.1 FindSyntenyBlocks Invariants

- **I1:** All returned blocks have GeneCount ≥ minGenes
- **I2:** Block coordinates are valid (Start ≤ End) for both species
- **I3:** Strand is either '+' or '-'
- **I4:** SequenceIdentity is NaN (not computable from coordinate-only input per MCScanX)
- **I5:** All genes in a block belong to the same chromosome pair

### 6.2 DetectRearrangements Invariants

- **I1:** Rearrangement Type is a recognized value ("Inversion", "Translocation", "Deletion", "Insertion", "Duplication")
- **I2:** Position1 is always set (non-null)
- **I3:** One event per rearranged region

---

## 8. References

1. Wang Y, Tang H, et al. (2012). MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. Nucleic Acids Research. 40(7):e49. doi:10.1093/nar/gkr1293

2. Goel M, Sun H, et al. (2019). SyRI: Finding genomic rearrangements and local sequence differences from whole-genome assemblies. Genome Biology. 20:277. doi:10.1186/s13059-019-1911-0

3. Liu D, Hunt M, Tsai IJ (2018). Inferring synteny between genome assemblies: a systematic evaluation. BMC Bioinformatics. 19(1):26. doi:10.1186/s12859-018-2026-4

4. Wikipedia contributors. Synteny. Wikipedia, The Free Encyclopedia. Accessed 2026-02-01.

5. Wikipedia contributors. Comparative genomics. Wikipedia, The Free Encyclopedia. Accessed 2026-02-01.

6. Wikipedia contributors. Chromosomal rearrangement. Wikipedia, The Free Encyclopedia. Accessed 2026-02-01.

---

## 9. Re-validation 2026-12-23 (review batch B19)

### 9.1 Sources opened

| Source | Read | Used for |
|--------|------|----------|
| MCScanX, github.com/wyp1125/MCScanX | `read_data.cc`, `dagchainer.cc`, `permutation.cc`; compiled and run | `CollinearityChainer`, `FindCollinearBlocks`; `msa.cc` for `AlignCollinearBlocks` |
| SyRI (Goel et al. 2019), github.com/schneebergerlab/syri | `synsearchFunctions.pyx`, `inversions.pyx`, `tdfunc.pyx`, `findsv.pyx`, `function.pxd`; **read only, not run** | `DetectRearrangements` |

### 9.2 Cross-checks

| Check | Result |
|-------|--------|
| `FindCollinearBlocks` vs MCScanX `-a -b 2`, sample data `at_vv` | 857 of 857 blocks identical, in the same order |
| Same, `os_sb` | 384 of 384 |
| Python port vs MCScanX, 300 random inputs, 4 parameter sets | 1381 blocks; 296 inputs identical, 4 with another chain of equal score |
| `FindSyntenyBlocks` vs Python port, 150 random inputs × 3 settings | 3859 blocks, no difference |
| `DetectRearrangements` vs exhaustive Python implementation of the model, 1200 random block sets | 4883 events, no difference |

The last two compare two implementations of this repository. They show that the code does what the documentation says, not that a published tool gives the same result.

The published SyRI results are in section 10.

Scripts: `tools/review/oracles/B19/synt_mcscanx_oracle.py`, `tools/review/oracles/B19/synt_rearrangement_oracle.py`, `tools/review/oracles/B19/synt_syri_published.py`.

### 9.3 Observations on MCScanX

- `filter_matches_x/y` are meant to keep the best BLAST hit of a tandem array, but compare a constant, so the first hit in gene order is kept. The port does the same.
- The inverted search starts from the matches available in the last forward round, so a pair can end a forward and an inverted block.
- Blocks with an E-value of at least the cutoff are dropped: five evenly spaced pairs reach 0.0037 and do not pass 1e-5.
- With `-b 1` the overlap test of inverted chains on one chromosome compares mirrored gene numbers, so it drops blocks whose segments do not overlap: 196 of 1534 blocks on 300 random genomes, none on the sample data. `FindCollinearBlocksWithinGenome` keeps them.

### 9.4 One genome and multiple alignment (MCScanX run)

| Check | `at` | `at_vv` |
|-------|------|---------|
| Blocks, `-b 0` and `-b 1`: scores, E-values, pairs, order | 201 of 201, both | 1205 of 1205; 348 of 348 |
| Tandem pairs | 2079 of 2079 | 4188 of 4188 |
| Depth of every gene (HTML files) | 27169 of 27169 | 51452 of 51452 |
| Rows of the multiple alignment identical, `-b 0` / `-b 1` | 26606 / 26606 | 43770 / 48803 |

The other rows differ in the order of columns, for blocks that start at the same position; MCScanX leaves that order to `std::sort`. When MCScanX is built with a stable sort and with the gene name as last criterion, all rows are identical.

---

## 10. Comparison with published SyRI output

SyRI was not run. plotsr (github.com/schneebergerlab/plotsr, MIT, Copyright (c) 2019 Manish Goel) ships SyRI results of Arabidopsis assemblies as examples: `example/col_lersyri.filtered.out` and `example/ler_cvisyri.filtered.out`. The alignments in them were given to `DetectRearrangements` with an infinite ratio and diverged regions, and the events compared with SyRI's, by label and both regions.

| Label | Col-0/Ler: published, here, equal | Ler/Cvi: published, here, equal |
|-------|------|------|
| Inversion | 27, 27, 27 | 32, 33, 31 |
| Translocation | 161, 160, 157 | 213, 211, 204 |
| Inverted translocation | 141, 140, 139 | 166, 167, 162 |
| Duplication, copy gained | 311, 308, 306 | 318, 310, 305 |
| Duplication, copy lost | 47, 43, 41 | 54, 44, 31 |
| Inverted duplication, copy gained | 239, 238, 233 | 197, 191, 190 |
| Inverted duplication, copy lost | 35, 24, 17 | 46, 37, 30 |
| **All rearrangements** | **961, 940, 920** | **1026, 993, 953** |
| of these from several alignments | 162, –, 148 | 155, –, 128 |
| Highly diverged regions | 4352, 4355, 4350 | 6151, 6154, 6140 |
| Copy number (CPG, CPL, TDM) | 148, 148, 148 | 172, 172, 172 |

Reasons for the differences:

- The files contain neither the identities of the alignments, which SyRI uses in its scores, nor the alignments it rejected.
- SyRI samples large groups of overlapping candidates at random. The differing events are in repetitive sequence with many copies, mostly around the centromeres, where groups are split, merged or labelled differently.
- The remaining diverged regions follow from alignments merged differently.
- Insertions and deletions cannot be compared, because they were filtered out of the files.

`tests/Seqeron/Seqeron.Genomics.Tests/TestData/Syri/plotsr_col_ler_chr5.tsv` is an excerpt with the licence notice: Chr5, 10.0–14.5 Mb, 39 rearrangements of all labels but one, all reproduced.

---

## 11. Ratio for deletions and insertions

`gapAsymmetryRatio` separates a gap of similar length in both genomes from one that lost or gained sequence. The numbers of genes in the
gaps between neighbouring MCScanX blocks tell the two apart independently of base pairs. `tools/review/oracles/B19/synt_gap_ratio.py` took the
block files of the two MCScanX sample datasets and called a gap equal when the gene numbers differ by at most 10 %, unequal when one is at least twice the other;
k is the smallest number of genes in the gap.

| Dataset | k | Equal, unequal gaps | Length ratio above 2: equal, unequal | Best cutoff |
|---|---|---|---|---|
| Rice/sorghum | 1 | 8777, 11028 | 34 %, 61 % | 2.4 |
| Rice/sorghum | 2 | 2654, 5351 | 20 %, 51 % | 2.05 |
| Rice/sorghum | 5 | 640, 781 | 12 %, 63 % | 1.75 |
| Rice/sorghum | 10 | 434, 149 | 8 %, 72 % | 1.85 |
| Arabidopsis/grape | 1 | 2780, 8253 | 74 %, 88 % | 6.65 |
| Arabidopsis/grape | 2 | 516, 4186 | 79 %, 93 % | 6.6 |
| Arabidopsis/grape | 5 | 70, 1414 | 83 %, 99 % | 5.1 |

The default of 2 is near the best cutoff for the pair with similar gene density. In Arabidopsis/grape even gaps with equal gene numbers have a
median length ratio of 3.2 to 3.3, because the genomes differ in size, so the ratio has to be raised. In the SyRI files of
section 10, where both sides are aligned at base level, 19-20 % of the highly diverged regions exceed a ratio of 2 (median 1.15).
