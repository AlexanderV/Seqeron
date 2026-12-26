# Comprehensive Genome Comparison (Core / Dispensable Partition)

| Field | Value |
|-------|-------|
| Algorithm Group | Comparative Genomics |
| Test Unit ID | COMPGEN-COMPARE-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Production |
| Last Reviewed | 2026-12-25 |

## 1. Overview

`CompareGenomes` performs a comprehensive pairwise comparison of two gene-annotated genomes. It partitions genes into the **core (conserved)** set — genes that have an ortholog in the other genome — and each genome's **dispensable (genome-specific)** set — genes with no ortholog, following the pan-genome model of Tettelin et al. (2005) [1]. Shared genes are found as reciprocal best hits [2][3]; gene-order conservation is summarised by `OverallSynteny`, MCScanX's fraction of collinear genes [4]. The method is an aggregator: orthologs, syntenic blocks, and rearrangements come from the validated sub-methods, and this unit defines the partition and the synteny-fraction semantics. It is specification-driven (the partition is exact given the ortholog set), heuristic only in the alignment-free similarity of the default ortholog detection; protein bit-score RBH or InParanoid co-orthologs can be supplied instead.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Comparing two genomes asks which genes are shared and which are unique. Tettelin et al. (2005) [1] framed this through the **pan-genome**: a **core genome** of "genes present in all strains" and a **dispensable genome** of "genes absent from one or more strains and genes that are unique to each strain." For two genomes, "present in all" means present in both; a gene present in only one is that genome's dispensable/specific gene. Operationally, two genes in different genomes are taken to be the "same" gene (orthologs) when they are reciprocal best hits [2][3].

### 2.2 Core Model

Let `O` be the set of ortholog (reciprocal-best-hit) pairs between genome 1 and genome 2. Define:

- **Core (conserved) genes:** `ConservedGenes` = number of ortholog groups (connected components of the graph of `O`); for one-to-one pairs this is `|O|` [1][2].
- **Genome-specific (dispensable) genes:** `GenomeSpecificGenes1 = |{g ∈ genome1 : g has no pair in O}|`, and symmetrically for genome 2 [1].
- **Overall synteny:** `OverallSynteny = (distinct genes of both genomes in blocks) / (|genome1| + |genome2|)`: MCScanX `out_utils.cc` `print_align`, "Number of collinear genes / Number of all genes" of an inter-genome run (`-b 2`) [4]. A gene anchoring two blocks counts once. Syntenic blocks are MCScanX collinear chains scoring ≥ 250 with E-value < 1e-5 (an isolated run needs 7 collinear anchors) [4].

Because the RBH matching maps each gene to at most one partner, `ConservedGenes + GenomeSpecificGenes_i = |genome_i|` for each genome (INV-02). With many-to-many (co-ortholog) pairs, every gene with a partner is core and is not counted as genome-specific.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `ConservedGenes == Orthologs.Count` for one-to-one pairs (always for the default RBH) | Conserved set is exactly the ortholog pairs [1][2]. |
| INV-02 | `ConservedGenes + GenomeSpecificGenes_i == |genome_i|` for i ∈ {1,2}, one-to-one pairs | RBH is a matching; every gene is core or that genome's dispensable gene [1]. |
| INV-03 | `0 ≤ OverallSynteny ≤ 1` | Distinct collinear genes are a subset of all genes [4]. |
| INV-04 | Swapping genome1/genome2 keeps `ConservedGenes`, swaps `GenomeSpecificGenes1 ↔ GenomeSpecificGenes2` | The RBH matching is reciprocal/symmetric [2][3]. |

### 2.5 Comparison with Related Methods

| Aspect | CompareGenomes (this) | Single sub-method |
|--------|------------------------|-------------------|
| Output | Partition + synteny + orthologs + blocks + rearrangements | One facet only |
| Conserved-gene basis | Reciprocal best hits | RBH alone gives pairs, not the partition |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| genome1Genes | IReadOnlyList&lt;Gene&gt; | required | Genome-1 genes in chromosomal order; each carries a sequence for ortholog detection | non-null |
| genome2Genes | IReadOnlyList&lt;Gene&gt; | required | Genome-2 genes in chromosomal order | non-null |
| minOrthologIdentity | double | 0.3 | Minimum 5-mer Jaccard similarity of a reciprocal best hit (not a percent identity) | 0–1 |
| minSyntenicBlockSize | int | 5 | MCScanX `MATCH_SIZE`: score cutoff 50 × value (E-value < 1e-5 also applies) | ≥ 1 |
| orthologs (second overload) | IEnumerable&lt;OrthologPair&gt; | required | Ortholog pairs, one-to-one or many-to-many (`FindOrthologsByAlignment`, InParanoid co-orthologs, external hits) | ids of the two lists |
| circularChromosomes (second overload) | IReadOnlyCollection&lt;string&gt; | null | Circular chromosome ids for the rearrangement analysis | |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| SyntenicBlocks | IReadOnlyList&lt;SyntenicBlock&gt; | Collinear blocks from MCScanX chaining |
| Orthologs | IReadOnlyList&lt;OrthologPair&gt; | Reciprocal-best-hit pairs, or the distinct supplied pairs |
| Rearrangements | IReadOnlyList&lt;RearrangementEvent&gt; | Breakpoint-derived rearrangements |
| OverallSynteny | double | Fraction of collinear genes over both genomes, 0–1 |
| ConservedGenes | int | Core ortholog groups (= Orthologs.Count when one-to-one) |
| GenomeSpecificGenes1 | int | Genome-1 dispensable gene count |
| GenomeSpecificGenes2 | int | Genome-2 dispensable gene count |

### 3.3 Preconditions and Validation

Both gene lists must be non-null (`ArgumentNullException` otherwise). A gene id repeated within one genome, or a supplied pair naming an unknown gene, throws `ArgumentException`. Genes without an ortholog pair, including genes without a sequence in the default mode, count as genome-specific. Empty lists are valid and yield an all-zero result with empty collections. Ortholog detection ignores genes with null/empty sequence. Sequence comparison is case-insensitive (uppercased internally). Coordinates are the genes' own 0-based positions.

## 4. Algorithm

### 4.1 High-Level Steps

1. Find reciprocal-best-hit orthologs between the two genomes (or take the supplied pairs).
2. Find syntenic blocks over all pairs (MCScanX collinear chains), recording the genes of the blocks.
3. Detect rearrangements (breakpoints) on the single-copy pairs (both genes in exactly one pair).
4. Partition: core = ortholog groups; genome-specific = genes of each genome not in any pair.
5. Compute `OverallSynteny` = distinct collinear genes of both genomes ÷ all genes of both genomes.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Default conserved-gene gate: reciprocal best 5-mer Jaccard hit ≥ `minOrthologIdentity`, k-mer coverage ≥ 0.5 [2] and, for nucleotide pairs of 50 nt or more, BLASTN-style E-value ≤ 1e-6 [2] (see Reciprocal_Best_Hits). It is not Tettelin's alignment criterion (≥ 50% conservation over ≥ 50% length) [1]; that rule is §4.4.
- Syntenic-block report rule: MCScanX score ≥ 250 and E-value < 1e-5 [4] — so `OverallSynteny` is non-zero only with a significant run (7 or more isolated collinear orthologs).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| CompareGenomes | O(n·m·L) | O(n+m) | n,m = gene counts; L = per-pair k-mer similarity cost; dominated by all-vs-all RBH similarity. |

### 4.4 Tettelin conservation (`FindConservedGenesFromAlignments`)

Methods, "Shared and Strain-Specific Genes" [1]: each strain pair is compared by (i) `ssearch` (protein vs proteins),
(ii) `fasta` (ORF DNA vs the other strain's complete DNA) and (iii) `tfasty` (protein vs the other strain's complete DNA),
all FASTA 3.4; "a gene was considered conserved if at least one of these three methods produced an alignment with a minimum
of 50% sequence conservation over 50% of the protein/gene length". The method applies this rule to the programs' tabular
(`-m 8`) output, one strain pair and direction per call:

- conserved ⇔ some single alignment has percent identity ≥ 50 and aligned query span |qend − qstart| + 1 ≥ 0.5 × query
  length (protein length for (i)/(iii), DNA length for (ii); reverse-strand DNA rows have qend < qstart);
- no E-value filter beyond the programs' own reporting limit; the paper states no program options;
- "sequence conservation" is not defined in the paper: percent identity is used (`minPercentIdentity` is adjustable).

Search (i) can be run in the library: `SearchProteinsSsearch` (`ComparativeGenomics.Ssearch.cs`, or
`otherProteins` of the method) is a port of `ssearch36` of FASTA 36.3.8i (Apache-2.0): Smith-Waterman, BLOSUM50, gap cost
10 + 2k, E() ≤ 10, further non-overlapping alignments of a sequence, and the `-m 8` columns. E() comes from the regression
of the library scores on ln(length) (500 sequences or more) or from 500 shuffles (fewer). In FASTA 36.3.8i all shuffles are
of the last library sequence, and they are seeded from the clock; the port keeps the former and takes a fixed seed
(`SsearchOptions.ShuffleSeed`), so for small libraries its E() and bit scores are one of the values `ssearch36` can print.
Not offered: other matrices, `-S`, libraries above 60,000 sequences; gap penalties without FASTA parameters are rejected
when the statistics need them. Gap costs are limited to 32,767 and queries to 40,000 residues. The search corresponds to
`ssearch36 -p`: without `-p`, `ssearch36` reads an `ACGTUN`-rich first query as DNA.

Search (ii) can be run in the library too: `SearchDnaFasta` (`ComparativeGenomics.Fasta.cs`, or `otherGenome` of the
method) is a port of the DNA search of `fasta36` 36.3.8i (Apache-2.0): both query strands, ktup 6 word heuristic (3, 2, 1
for queries below 100, 50 and 21 nt), joined initial regions, banded optimization, matrix +5/−4, gap cost 12 + 4k, library
sequences above 149,990 nt read in pieces overlapping by 150 nt, further non-overlapping alignments, E() < 2. E() comes
from the statistics of the optimized library scores, or, when the library has fewer than 250 pieces, from 500 shuffles of
the last piece (fixed seed, `FastaDnaSearchOptions.ShuffleSeed`; `fasta36` seeds from the clock). The port reproduces the
`-m 8` lines of `fasta36 -n -T 1`, including the order of ties and the effect of its worker buffers on the shuffle
statistics; with several threads `fasta36` itself can differ. Not offered: other matrices, gap costs or ktup, `-S`,
protein search, queries above 40,000 nt, more than 30,000 library pieces.

Search (iii) can be run in the library as well: `SearchTranslatedDnaTfasty` (`ComparativeGenomics.Tfasty.cs`,
`.FastaTfastyAligner.cs`; also run by `otherGenome`) is a port of `tfasty36` 36.3.8i (Apache-2.0): the library
translated in the three frames of both strands (standard code), ktup 2 word heuristic (1 for queries of at most 40
residues), joined initial regions, banded optimization and linear-space alignment with frameshifts and single-nucleotide
changes within codons (BLOSUM50, gap cost 12 + 2k, frameshift 20, changed nucleotide 24), library sequences above 149,988
nt read in pieces overlapping by 450 nt, further non-overlapping alignments, E() < 2. E() comes from the statistics of the
optimized library scores, or, when the library has fewer than 250 pieces, from 500 codon shuffles of the last piece (fixed
seed, `TfastySearchOptions.ShuffleSeed`). The port reproduces the `-m 8` lines of `tfasty36 -T 1`, FASTA's column
conventions included: the library end coordinate is that of the first nucleotide of the last codon, and a frameshift counts
both in the alignment length and in the gap column. Not offered: `tfastx`, other matrices, gap, frameshift costs, genetic
codes or ktup, `-S`, queries above 40,000 residues, more than 30,000 library pieces. The paper used FASTA 3.4, whose
results can differ from those of 36.3.8i.

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ComparativeGenomics.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs)

- `ComparativeGenomics.CompareGenomes(...)`: aggregator producing the core/dispensable partition, OverallSynteny, orthologs, blocks, and rearrangements. Second overload: same analysis on supplied ortholog pairs.
- MCP `compare_genomes`: `orthologMethod` `kmer` (default) or `alignment` (proteins); `circularChromosomes`.
- `ComparativeGenomics.FindConservedGenesFromAlignments` / `ParseFastaTabularAlignments` (§4.4, `ComparativeGenomics.Tettelin.cs`); MCP `find_conserved_genes`.
- `ComparativeGenomics.SearchProteinsSsearch` (`ComparativeGenomics.Ssearch.cs`, `.FastaLocalAlignment.cs`, `.FastaStatistics.cs`).
- `ComparativeGenomics.SearchDnaFasta` (`.Fasta.cs`, `.FastaDnaAligner.cs`) and `SearchTranslatedDnaTfasty` (`.Tfasty.cs`, `.FastaTfastyAligner.cs`).
- Delegates to `FindReciprocalBestHits`, `FindSyntenicBlocks`, `DetectRearrangements`.

### 5.2 Current Behavior

With the default overload the conserved set is the k-mer RBH matching. `GenomeSpecificGenes_i` count genes of genome i absent from every pair. Ortholog detection uses alignment-free k-mer Jaccard (not the suffix tree) because it is a scoring-based all-vs-all similarity, not exact substring location.

### 5.3 Conformance to Theory / Spec

**Implemented (from the cited theory/reference):**

- Core genome = genes present in both genomes; dispensable = genes unique to one genome [1]; co-orthologs supplied to the second overload are all core.
- Conserved genes = reciprocal best hits [2][3]; the bit-score criterion on proteins via `FindOrthologsByAlignment`.
- OverallSynteny = MCScanX collinear genes / all genes [4] (verified against the compiled MCScanX program).

**Intentionally simplified:**

- Default ortholog similarity: alignment-free 5-mer Jaccard (id ≥ 0.3, coverage ≥ 0.5) with a BLASTN-style significance gate instead of an alignment score; **consequence:** diverged genes are reported as genome-specific. Use the second overload with alignment-based pairs.

**Not implemented:**

- Multi-genome (≥3) pan-genome: see `PanGenomeAnalyzer`; this method is strictly pairwise.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Alignment-free default ortholog similarity | Assumption | Diverged genes missed | accepted | Alignment-based pairs can be supplied. |
| 2 | OverallSynteny needs a significant collinear run (≥7 isolated anchors) | Assumption | Synteny can read 0 with few conserved orthologs | accepted | MCScanX defaults score ≥ 250, E < 1e-5 [4]. |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Both genomes empty | All counts 0, empty collections, OverallSynteny 0 | No ortholog pairs possible. |
| No shared genes | ConservedGenes 0; all genes genome-specific | "genes unique to each strain" [1]. |
| All genes shared | GenomeSpecific 0 for both | All core [1]. |
| < 7 isolated collinear orthologs | Conserved > 0 but OverallSynteny 0 | MCScanX score and E-value thresholds [4]. |
| null genome list | ArgumentNullException | Contract. |

### 6.2 Limitations

Pairwise only (no pan-genome growth curves). Default ortholog detection is alignment-free, so highly diverged but truly orthologous genes below the k-mer gate may be miscounted as genome-specific. `OverallSynteny` reflects the MCScanX reporting threshold rather than every collinear pair. Rearrangements use single-copy markers only.

## 7. Examples and Related Material

### 7.1 Worked Example

```csharp
var g1 = new List<ComparativeGenomics.Gene> {
    new("a1", "G1", 0, 60, '+', sharedSeq),
    new("b1", "G1", 100, 160, '+', uniqueSeq1),
};
var g2 = new List<ComparativeGenomics.Gene> {
    new("c2", "G2", 0, 60, '+', sharedSeq),
    new("d2", "G2", 100, 160, '+', uniqueSeq2),
};
var r = ComparativeGenomics.CompareGenomes(g1, g2);
// r.ConservedGenes == 1, r.GenomeSpecificGenes1 == 1, r.GenomeSpecificGenes2 == 1
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ComparativeGenomics_CompareGenomes_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ComparativeGenomics_CompareGenomes_Tests.cs) — covers `INV-01`–`INV-04`
- Evidence: [COMPGEN-COMPARE-001-Evidence.md](../../../docs/Evidence/COMPGEN-COMPARE-001-Evidence.md)
- Related algorithms: [Reciprocal_Best_Hits](./Reciprocal_Best_Hits.md), [Synteny_Block_Detection](./Synteny_Block_Detection.md), [Genome_Rearrangement_Detection](./Genome_Rearrangement_Detection.md)

## 8. References

1. Tettelin H, Masignani V, Cieslewicz MJ, et al. 2005. Genome analysis of multiple pathogenic isolates of *Streptococcus agalactiae*: Implications for the microbial "pan-genome". *PNAS* 102(39):13950–13955. https://doi.org/10.1073/pnas.0506758102
2. Moreno-Hagelsieb G, Latimer K. 2008. Choosing BLAST options for better detection of orthologs as reciprocal best hits. *Bioinformatics* 24(3):319–324. https://doi.org/10.1093/bioinformatics/btm585
3. Tatusov RL, Koonin EV, Lipman DJ. 1997. A genomic perspective on protein families. *Science* 278(5338):631–637. https://doi.org/10.1126/science.278.5338.631
4. Wang Y, Tang H, DeBarry JD, et al. 2012. MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. *Nucleic Acids Research* 40(7):e49. https://doi.org/10.1093/nar/gkr1293
5. MCScanX source, `out_utils.cc` `print_align`, https://raw.githubusercontent.com/wyp1125/MCScanX/master/out_utils.cc (accessed 2026-12-23).
