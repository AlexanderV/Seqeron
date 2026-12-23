# Synteny Analysis

| Field | Value |
|-------|-------|
| Algorithm Group | Chromosome Analysis |
| Test Unit ID | CHROM-SYNT-001 |
| Related Projects | Seqeron.Genomics.Infrastructure (`CollinearityChainer`) |
| Implementation Status | MCScanX pairwise collinearity (without the self-comparison tandem check); block-level adaptation of SyRI |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Synteny analysis finds blocks of conserved gene order between two genomes and derives chromosomal rearrangements from them.

| Method | Use |
|--------|-----|
| `FindSyntenyBlocks` | Blocks from ortholog coordinates with simple cutoffs: number of genes and distance in Mb. Input for `DetectRearrangements`. |
| `FindCollinearBlocks` | MCScanX with its own cutoffs (score, 25 intervening genes, E-value 1e-5), score and E-value per block. C# only. |
| `DetectRearrangements` | Inversions, translocations, duplications, deletions and insertions from blocks, after SyRI. |

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Synteny originally referred to loci on the same chromosome; in comparative genomics it commonly means conserved gene order, or collinearity.[4][5]

### 2.2 Collinear chaining (MCScanX)[1]

Genes are ranked by position on their chromosome. For the ortholog pairs of two chromosomes, in order of the first genome:

```
S(v) = max( 50, max over u before v of S(u) + 50 − max(genes between on chr 1, genes between on chr 2) )
```

with at most 25 genes between two pairs. Matches of one gene to partners at most 5 genes apart are first collapsed to one. Chains are taken by decreasing score (cutoff 250) and may not share pairs within an orientation; after a conflict the search is repeated on the remaining pairs. Inverted chains are found the same way with the second genome mirrored. A block with `m` of the `N` matches in its region has the expectation (Wang et al. 2006, as implemented in MCScanX)

```
E = 2 · N!/(N−m)! · Π (l1ᵢ·l2ᵢ) / (L1·L2)^(m−1)
```

where `l` are the distances between neighbouring pairs and `L` the extents of the block. Five evenly spaced pairs reach E = 0.0037 and seven 4.6e-6, so short blocks do not pass the default cutoff.

### 2.3 Rearrangements (SyRI)[2]

1. Chromosomes with the same names in both genomes are homologous; otherwise the pairs with the greatest length in common.
2. The highest-scoring collinear chain of `+` blocks of homologous chromosomes is syntenic. Score: (length 1 + length 2) × identity. Homologous chromosomes without any `+` block are compared in reverse orientation (SyRI asks the user to reverse such an assembly).
3. Chains of `-` blocks are inversions when they score more than 1.1 times the syntenic blocks they displace; the most profitable compatible set is used.
4. All other blocks are out of place: *Translocation* when both regions are free, *Duplication* when one is, ignored when none is. Free means more than 1000 bp or more than half of the region is not covered by blocks in place, and no larger out-of-place block contains it or overlaps more than 80 % of it.
5. Neighbouring blocks in place, with no rearranged block between them, are compared as described in 4.2.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `SyntenyBlock.Strand` is `'+'` or `'-'`. | A chain has one of two orientations. |
| INV-02 | `Species1Start <= Species1End`, `Species2Start <= Species2End`, `GeneCount >= max(minGenes, 2)`. | Extents are minimum and maximum over all genes; genes that end before they start are rejected. |
| INV-03 | `SequenceIdentity` is `NaN` for blocks found from coordinates. | No sequences are given. |
| INV-04 | `Type` is `Inversion`, `Translocation`, `Duplication`, `Deletion` or `Insertion`. | Only these are emitted. |
| INV-05 | One event per rearranged region; a single block gives none. | Events describe regions, not changes between neighbouring blocks. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `orthologPairs` | tuples `(Chr1, Start1, End1, Gene1, Chr2, Start2, End2, Gene2)` | required | Ortholog pairs with coordinates in both genomes. | Not null; `End >= Start`. |
| `[FindSyntenyBlocks] minGenes` | `int` | `3` | Smallest number of pairs in a block. | ≥ 1; 1 acts as 2, because one pair has no order. |
| `[FindSyntenyBlocks] maxGap` | `int` | `10` | Largest distance between neighbouring genes, in Mb, in either genome. | ≥ 0 |
| `[FindCollinearBlocks] species1Genes`, `species2Genes` | `(Chromosome, Start, Gene)` | none | All genes, to count intervening genes as MCScanX does. Without them only genes with an ortholog count. | |
| `[FindCollinearBlocks] options` | `CollinearityChainer.Options` | MCScanX defaults | Scores and cutoffs. | |
| `[DetectRearrangements] syntenyBlocks` | `IEnumerable<SyntenyBlock>` | required | Blocks of all chromosomes. | `End >= Start`; strand `+`/`-`; identity ≥ 0 and finite, or `NaN` (counts as 1). |

Invalid input throws `ArgumentNullException`, `ArgumentOutOfRangeException` or `ArgumentException` when the method is called.

### 3.2 Output / Return Value

`SyntenyBlock`: chromosomes and extents in both genomes, `Strand`, `GeneCount`, `SequenceIdentity`. `CollinearBlock` adds `Score`, `EValue` and the gene pairs.

`ChromosomalRearrangement`:

| Type | `Position1` | `Chromosome2` / `Position2` | `Size` |
|------|-------------|-----------------------------|--------|
| Inversion | Start of the inverted region | null / its end on `Chromosome1` | Length |
| Translocation, Duplication | Start of the region | Start of its counterpart in genome 2 | Length; for a tandem duplication the overlap |
| Deletion | End of the block before | null / start of the block after | Net length |
| Insertion | End of the block before | Start of the extra sequence in genome 2 | Net length |

Genome 1 is the reference: a deletion is missing from genome 2.

## 4. Algorithm

### 4.1 `FindSyntenyBlocks`

1. Chain the pairs of each chromosome pair as in 2.2, limited by `maxGap` instead of 25 genes, keeping chains of at least `minGenes` pairs whatever their score. Inverted chains are searched among all pairs.
2. A pair that belongs to a forward and an inverted chain stays where its nearest neighbour is closer.
3. Cut a chain between two neighbours when another chain has at least `minGenes` pairs between them, in either genome. MCScanX chains span such segments; `DetectRearrangements` needs them separate.
4. Drop pieces with fewer than `minGenes` pairs.

### 4.2 Neighbouring blocks in place

| Situation | Event |
|-----------|-------|
| Blocks overlap by more than 5 bp in genome 1 only | Duplication (tandem) |
| … in genome 2 only | Deletion (copy lost) |
| … in both | The one with the larger overlap; none if they differ by less than 10 % |
| Distance in genome 1 > 2 × distance in genome 2 | Deletion of the difference |
| Distance in genome 2 > 2 × distance in genome 1 | Insertion of the difference |

### 4.3 Complexity

`k` pairs per chromosome pair, `b` blocks: chaining is O(k²) per round in the worst case, limited by the gap cutoffs. `DetectRearrangements` is O(b³) in the number of inverted blocks of one chromosome pair (0.9 s for 800) and O(b²) otherwise.

## 5. Implementation Notes

### 5.1 Location

- [ChromosomeAnalyzer.Synteny.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Synteny.cs)
- [ChromosomeAnalyzer.Rearrangements.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Rearrangements.cs)
- [CollinearityChainer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/CollinearityChainer.cs)

`ComparativeGenomics.DetectRearrangements` answers another question: which breakpoints separate two signed gene orders of one chromosome.

### 5.2 Conformance

| Item | Status |
|------|--------|
| `FindCollinearBlocks` | Same blocks as MCScanX `-b 2` on its two sample datasets (Arabidopsis/grape 857, rice/sorghum 384 blocks): scores, orientation, gene pairs, order, E-values to the printed precision. MCScanX leaves the order of equal-scoring chains to `std::sort`; here it is the input order. |
| MCScanX within one genome (`-b 1`), multiple alignment of blocks | Not implemented |
| `DetectRearrangements` | Model and constants of SyRI, on blocks instead of alignments. Not compared with SyRI output. |

### 5.3 Deviations from SyRI

| # | Item | Reason / Impact |
|---|------|-----------------|
| 1 | Overlapping out-of-place blocks are chosen by decreasing length. | SyRI tries all sets for small groups and samples at random for large ones. The choice is deterministic here, but can differ. |
| 2 | Neighbouring translocated or duplicated blocks are not merged. | One event per block. |
| 3 | The factor 2 for deletions and insertions is not from SyRI. | SyRI labels a distance on both sides as highly diverged. Blocks do not show whether the sequence between them is conserved, so only clearly unequal distances are called. |

## 6. Edge Cases and Limitations

| Case | Behavior |
|------|----------|
| Empty input, or fewer pairs than `minGenes` | Empty result |
| One pair out of order inside a run | The run stays one block |
| Overlapping or abutting genes | Orientation follows the order of the starts |
| All blocks of a chromosome pair inverted | No events (assembly in the other orientation) |

Not detected: sequence without blocks, and rearrangements inside a block. In particular a deletion shorter than `maxGap` does not split a block. For base-level events use a whole-genome aligner with SyRI.

## 7. Examples and Related Material

```csharp
var pairs = new List<(string, int, int, string, string, int, int, string)>
{
    ("chr1", 1000, 2000, "gene1", "chrA", 1000, 2000, "geneA"),
    ("chr1", 3000, 4000, "gene2", "chrA", 3000, 4000, "geneB"),
    ("chr1", 5000, 6000, "gene3", "chrA", 5000, 6000, "geneC"),
};

var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(pairs, minGenes: 3, maxGap: 10);
var rearrangements = ChromosomeAnalyzer.DetectRearrangements(blocks);
```

- Tests: [ChromosomeAnalyzer_Synteny_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_Synteny_Tests.cs)
- Test specification: [CHROM-SYNT-001.md](../../../tests/TestSpecs/CHROM-SYNT-001.md)

## 8. References

1. Wang Y, Tang H, Debarry JD, Tan X, Li J, Wang X, Lee TH, Jin H, Marler B, Guo H, Kissinger JC, Paterson AH. 2012. MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. Nucleic Acids Research. N/A
2. Goel M, Sun H, Jiao WB, Schneeberger K. 2019. SyRI: finding genomic rearrangements and local sequence differences from whole-genome assemblies. Genome Biology. N/A
3. Liu D, Hunt M, Tsai IJ. 2018. Inferring synteny between genome assemblies: a systematic evaluation. BMC Bioinformatics. N/A
4. Wikipedia contributors. 2026. Synteny. Wikipedia. N/A
5. Wikipedia contributors. 2026. Comparative genomics. Wikipedia. N/A
6. Wikipedia contributors. 2026. Chromosomal rearrangement. Wikipedia. N/A
