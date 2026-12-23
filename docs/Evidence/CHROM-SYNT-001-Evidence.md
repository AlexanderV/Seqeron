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
| Gap asymmetry between neighbours in place | Deletion or insertion | Repository rule (factor 2) |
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
| MCScanX, github.com/wyp1125/MCScanX | `read_data.cc`, `dagchainer.cc`, `permutation.cc`; compiled and run | `CollinearityChainer`, `FindCollinearBlocks` |
| SyRI (Goel et al. 2019), github.com/schneebergerlab/syri | `synsearchFunctions.pyx`, `inversions.pyx`, `tdfunc.pyx`, `findsv.pyx`, `function.pxd`; **read only, not run** | `DetectRearrangements` |

### 9.2 Cross-checks

| Check | Result |
|-------|--------|
| `FindCollinearBlocks` vs MCScanX `-a -b 2`, sample data `at_vv` | 857 of 857 blocks identical, in the same order |
| Same, `os_sb` | 384 of 384 |
| Python port vs MCScanX, 300 random inputs, 4 parameter sets | 1381 blocks; 296 inputs identical, 4 with another chain of equal score |
| `FindSyntenyBlocks` vs Python port, 150 random inputs × 3 settings | 3859 blocks, no difference |
| `DetectRearrangements` vs exhaustive Python implementation of the model, 1500 random block sets | 6312 events, no difference |

The last two compare two implementations of this repository. They show that the code does what the documentation says, not that a published tool gives the same result.

Scripts: `tools/review/oracles/B19/synt_mcscanx_oracle.py`, `tools/review/oracles/B19/synt_rearrangement_oracle.py`.

### 9.3 Observations on MCScanX

- `filter_matches_x/y` are meant to keep the best BLAST hit of a tandem array, but compare a constant, so the first hit in gene order is kept. The port does the same.
- The inverted search starts from the matches available in the last forward round, so a pair can end a forward and an inverted block.
- Blocks with an E-value of at least the cutoff are dropped: five evenly spaced pairs reach 0.0037 and do not pass 1e-5.
