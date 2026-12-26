# Synteny Analysis

| Field | Value |
|-------|-------|
| Algorithm Group | Chromosome Analysis |
| Test Unit ID | CHROM-SYNT-001 |
| Related Projects | Seqeron.Genomics.Infrastructure (`CollinearityChainer`) |
| Implementation Status | MCScanX (between and within genomes, multiple alignment of blocks, tandem pairs); SyRI model on blocks |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Synteny analysis finds blocks of conserved gene order between two genomes and derives chromosomal rearrangements from them.

| Method | Use |
|--------|-----|
| `FindSyntenyBlocks` | Blocks from ortholog coordinates with simple cutoffs: number of genes and distance in Mb. Input for `DetectRearrangements`. |
| `FindCollinearBlocks` | MCScanX with its own cutoffs (score, 25 intervening genes, E-value 1e-5), score and E-value per block. MCP `find_collinear_blocks`. |
| `FindCollinearBlocksWithinGenome` | The same inside one genome (MCScanX `-b 1`): duplicated segments. MCP `find_collinear_blocks_within_genome`. |
| `AlignCollinearBlocks` | All blocks beside the genes of every chromosome (the MCScanX HTML files), with the duplication depth. MCP `align_collinear_blocks`. |
| `FindTandemPairs` | Homologous neighbours (the MCScanX `.tandem` file). MCP `find_tandem_pairs`. |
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

Within one genome every pair is taken once, with the gene that comes first as `x`. A forward chain on one chromosome whose two segments overlap (`last x ≥ first y`) is a tandem array and is dropped.

For the multiple alignment both segments of every block are taken by their first gene. Each gets the first column that is empty at that gene, and fills it up to its last gene with the partner genes, or with a mark where the block has no pair.

### 2.3 Rearrangements (SyRI)[2]

1. Chromosomes with the same names in both genomes are homologous; otherwise the pairs with the greatest length in common.
2. The highest-scoring collinear chain of `+` blocks of homologous chromosomes is syntenic. Score: (length 1 + length 2) × identity. Homologous chromosomes without any `+` block are compared in reverse orientation (SyRI asks the user to reverse such an assembly).
3. Chains of `-` blocks are inversions when they score more than 1.1 times the syntenic blocks they displace; the most profitable compatible set is used.
4. All other blocks are out of place. Collinear ones of the same orientation, less than 500 kb apart and in the same space between blocks in place, form chains. Every chain with more aligned sequence than gaps in both genomes is a candidate, also each part of a longer chain.
5. A region is free when more than 1000 bp or more than half of it is not covered by blocks in place. Candidates whose regions overlap compete. A valid set gives every member a free region that no other member contains or covers by more than 80 %. The set covering most free sequence is reported, but every additional event has to add more than 1000 bp. Up to 49 candidates are tried exhaustively; larger groups are sampled 100 times, starting from long candidates.
6. A member with both regions of its own is a *Translocation*, the others are *Duplications*: a copy gained in genome 2 when the region of genome 1 is the shared one, otherwise a copy lost.
7. Neighbouring blocks in place, with no rearranged block between them, are compared as described in 4.2.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `SyntenyBlock.Strand` is `'+'` or `'-'`. | A chain has one of two orientations. |
| INV-02 | `Species1Start <= Species1End`, `Species2Start <= Species2End`, `GeneCount >= max(minGenes, 2)`. | Extents are minimum and maximum over all genes; genes that end before they start are rejected. |
| INV-03 | `SequenceIdentity` is `NaN` for blocks found from coordinates. | No sequences are given. |
| INV-04 | `Type` is `Inversion`, `Translocation`, `Duplication`, `Deletion`, `Insertion` or, when asked for, `DivergedRegion`. | Only these are emitted. |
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
| `[DetectRearrangements] gapAsymmetryRatio` | `double` | `2` | Smallest ratio of distances for a deletion or insertion (4.2). | ≥ 1; may be infinite |
| `[DetectRearrangements] reportDivergedRegions` | `bool` | `false` | Report other distances on both sides. | |
| `[DetectRearrangements] maxMergeDistance` | `int` | `500000` | Distance from which out-of-place blocks are not merged. | ≥ 0 |
| `[FindCollinearBlocksWithinGenome] paralogPairs`, `genes`, `options` | as for `FindCollinearBlocks` | | Order within a pair and repeated pairs do not matter. | |
| `[AlignCollinearBlocks, FindTandemPairs] genes` | `(Chromosome, Start, Gene)` | required | All genes. | Unique names; must contain the genes of the blocks or pairs. |

Invalid input throws `ArgumentNullException`, `ArgumentOutOfRangeException` or `ArgumentException` when the method is called.

### 3.2 Output / Return Value

`SyntenyBlock`: chromosomes and extents in both genomes, `Strand`, `GeneCount`, `SequenceIdentity`. `CollinearBlock` adds `Score`, `EValue` and the gene pairs.

`ChromosomalRearrangement`:

| Type | `Position1` | `Chromosome2` / `Position2` | `Size` |
|------|-------------|-----------------------------|--------|
| Inversion | Start of the inverted region | null / its end on `Chromosome1` | Length |
| Translocation, Duplication | Start of the region | Start of its counterpart in genome 2 | Length; for a tandem duplication the shared bases |
| Deletion | End of the block before | null / start of the block after | Net length |
| Insertion | End of the block before | Start of the extra sequence in genome 2 | Net length |
| DivergedRegion | End of the block before | End of the block before in genome 2 (lower coordinate) | Bases between the blocks in genome 1 |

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
| Distance in genome 1 > `gapAsymmetryRatio` × distance in genome 2, or none in genome 2 | Deletion of the difference |
| Distance in genome 2 > `gapAsymmetryRatio` × distance in genome 1, or none in genome 1 | Insertion of the difference |
| Any other distance on both sides | DivergedRegion with `reportDivergedRegions` |

Distances count the bases between the blocks. Merged translocations are treated the same way. SyRI's own rule is an infinite ratio with `reportDivergedRegions`.

### 4.3 Complexity

`k` pairs per chromosome pair, `b` blocks: chaining is O(k²) per round in the worst case, limited by the gap cutoffs. `DetectRearrangements` is O(b³) in the number of inverted blocks of one chromosome pair (0.9 s for 800) and O(b²) otherwise. The choice between overlapping candidates is limited to 65536 sets, then 100 samples; above 1000 candidates in one group the longest are taken first. The 6321 alignments of two Arabidopsis genomes take 0.8 s.

## 5. Implementation Notes

### 5.1 Location

- [ChromosomeAnalyzer.Synteny.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Synteny.cs)
- [ChromosomeAnalyzer.Rearrangements.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Rearrangements.cs)
- [ChromosomeAnalyzer.OutOfPlaceBlocks.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.OutOfPlaceBlocks.cs)
- [ChromosomeAnalyzer.MultipleCollinearity.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.MultipleCollinearity.cs)
- [CollinearityChainer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/CollinearityChainer.cs)

`ComparativeGenomics.DetectRearrangements` answers another question: which breakpoints separate two signed gene orders of one chromosome.

### 5.2 Conformance

| Item | Status |
|------|--------|
| `FindCollinearBlocks` | Same blocks as MCScanX `-b 2` on its two sample datasets (Arabidopsis/grape 857, rice/sorghum 384 blocks): scores, orientation, gene pairs, order, E-values to the printed precision. MCScanX leaves the order of equal-scoring chains to `std::sort`; here it is the input order. |
| `FindCollinearBlocksWithinGenome` | Same blocks as MCScanX `-b 1` on both sample datasets (201 and 348). MCScanX also drops some inverted blocks on one chromosome although their segments do not overlap, because it tests mirrored gene numbers; here they are kept. |
| `AlignCollinearBlocks`, `FindTandemPairs` | Same depth for every gene and same tandem pairs as MCScanX on both datasets. MCScanX leaves the column order of blocks with the same first gene to `std::sort`; here it is the order of the blocks. Random inputs against MCScanX compiled with `std::stable_sort` there, gene starts distinct per chromosome (5,000 cases): identical rows and tandem pairs. Where genes share a start `msa.cc` (which orders segments by start only) can overwrite one block's column with another's, so the block is lost beside some genes; here segments are ordered by first gene and no block is lost (12 of 3,000 random inputs with about 3 % shared starts differ through this).
| `DetectRearrangements` | On the published SyRI results for Arabidopsis Col-0/Ler and Ler/Cvi, 920 of 961 and 953 of 1026 rearrangements are the same, and 4498 of 4500 and 6312 of 6323 differences between neighbouring alignments. Details in the [evidence file](../../Evidence/CHROM-SYNT-001-Evidence.md), section 10. |

### 5.3 Deviations from SyRI

| # | Item | Reason / Impact |
|---|------|-----------------|
| 1 | Large groups of overlapping candidates are sampled with a fixed seed. | SyRI's samples differ from run to run, so such groups can be resolved differently. |
| 2 | The default ratio of 2 for deletions and insertions is measured, not from SyRI. | SyRI labels every distance on both sides as highly diverged. Between gene-based blocks that would be nearly every distance, so only clearly unequal ones are called. In rice/sorghum blocks a ratio of 1.75 to 2.4 separates gaps with equal gene numbers best from gaps with unequal ones; for Arabidopsis/grape, whose genomes differ in size, it is 5 to 7. Data: [evidence file](../../Evidence/CHROM-SYNT-001-Evidence.md), section 11. SyRI's rule is available. |
| 3 | Groups with too many sets, or more than 1000 candidates, have a bound on the work instead of on wall-clock time. | The result does not depend on the machine. |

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
