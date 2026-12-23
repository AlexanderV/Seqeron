# Genome Binning

| Field | Value |
|-------|-------|
| Algorithm Group | Metagenomics |
| Test Unit ID | META-BIN-001 |
| Related Projects | N/A |
| Implementation Status | MetaBAT 2 ported (`BinContigsMetaBat2`); `BinContigs` is a repository design with proxy quality |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Genome binning groups assembled metagenomic contigs into bins intended to represent their genomes of origin, producing candidate metagenome-assembled genomes (MAGs). Classical binning methods use compositional signals such as GC content and oligonucleotide frequencies, often combined with coverage information, to cluster contigs from the same organism. The repository implementation follows that general pattern with a deterministic k-means workflow over GC content, tetranucleotide frequencies, and coverage. It also reports completeness and contamination as proxy scores rather than marker-gene-based estimates.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Metagenomic assemblies interleave contigs from many organisms, so binning attempts to recover organism-level groupings after assembly. Composition-based methods rely on the observation that genomes tend to maintain characteristic GC content and oligonucleotide usage signatures, while coverage adds an orthogonal abundance signal when contigs from the same organism share similar read depth patterns (Teeling et al., 2004).

### 2.2 Core Model

The theoretical basis for the current feature set is a joint representation of each contig by composition and abundance-related signals:

- GC content as the fraction of `G` and `C` bases in the contig.
- Tetranucleotide usage as TETRA z-scores over the `4^4 = 256` possible 4-mers (Teeling et al., 2004).
- Coverage as a depth-derived abundance feature.

The implementation combines these signals with a composite distance described in the source code:

$$
d(a, b) = |GC_a - GC_b| + |Cov_a - Cov_b| + \frac{1 - r_{z}(a, b)}{2}
$$

where $r_{z}(a, b)$ is the Pearson correlation between the two TETRA z-score vectors (below). The repository then applies hard clustering by k-means over that feature space.

#### TETRA z-score tetranucleotide signature

The TETRA method (Teeling et al., 2004) compares each observed tetranucleotide count to the value predicted by a **maximal-order (2nd-order) Markov model** of the sequence's di-/trinucleotide composition, and converts the divergence to a z-score using the Schbath (1997) variance approximation. With $N(\cdot)$ the observed overlapping-word count summed over the sequence and its reverse complement (the strands are counted separately, as in pyani `tetra.py`, so no word spans their junction):

$$
E(n_1 n_2 n_3 n_4) = \frac{N(n_1 n_2 n_3)\, N(n_2 n_3 n_4)}{N(n_2 n_3)}
$$

$$
\mathrm{var}(n_1 n_2 n_3 n_4) = E(n_1 n_2 n_3 n_4)\,\frac{[N(n_2 n_3) - N(n_1 n_2 n_3)]\,[N(n_2 n_3) - N(n_2 n_3 n_4)]}{N(n_2 n_3)^2}
$$

$$
z(n_1 n_2 n_3 n_4) = \frac{N(n_1 n_2 n_3 n_4) - E(n_1 n_2 n_3 n_4)}{\sqrt{\mathrm{var}(n_1 n_2 n_3 n_4)}}
$$

Two sequences are then compared by the **Pearson correlation of their 256-component z-score vectors** (Teeling et al., 2004). When $N(n_2 n_3)=0$ or the variance is non-positive the z-score is defined as 0. A word containing a non-ACGT symbol is not counted; contigs of one genome can be pooled by joining them with `N`. All 256 words are scored (an unobserved word with E > 0 has z = −E/√var). pyani 0.2/0.3 deviates from the formula in three ways that the library does not reproduce: only observed words are scored, a zero-variance z is replaced by 1/N(n2n3)², and the last tetranucleotide window of each strand is not counted (`tools/review/oracles/B17/tetra_oracle.py`). The signature is exposed via `CalculateTetranucleotideZScores` / `TetranucleotideZScoreCorrelation` and is the composition term of `BinContigs`.

The document also cites MIMAG quality categories for interpreting MAG quality:

- High-quality: `> 90%` complete and `< 5%` contamination.
- Medium-quality: `>= 50%` complete and `< 10%` contamination.
- Low-quality: `< 50%` complete and `< 10%` contamination.

### 2.3 Modeling Assumptions (Optional)

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Contigs from the same genome have similar GC content and tetranucleotide composition | Composition-based clustering may merge unrelated contigs or split one genome across bins |
| ASM-02 | Coverage carries organism-specific signal that helps separate bins | Coverage contributes noise instead of separation when samples or contigs do not preserve comparable abundance patterns |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Each reported bin is a hard cluster of contigs rather than an overlapping assignment | The implementation uses k-means assignments, so each contig index belongs to one cluster |
| INV-02 | Reported completeness and contamination proxy values are clamped to `[0, 100]` | Both formulas use `Math.Min(..., 100)` in the implementation |
| INV-03 | Bins smaller than the configured minimum size are not emitted | The code skips clusters whose `totalLength` is below `minBinSize` |
| INV-04 | The TETRA z-score signature has exactly 256 components; the z-score correlation of a signature with itself is `1.0` | `CalculateTetranucleotideZScores` enumerates all `4^4` tetranucleotides; Pearson correlation of any non-constant vector with itself is `1.0` |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `contigs` | `IEnumerable<(string ContigId, string Sequence, double Coverage)>` | required | Input contigs with sequence and coverage data | Empty input yields no output bins |
| `numBins` | `int` | `10` | Maximum number of bins (`k`) for k-means clustering | Effective `k` becomes `min(numBins, contigCount)` |
| `minBinSize` | `double` | `500000` | Minimum total assembled length required for a bin to be reported | Clusters below this threshold are skipped |
| `expectedGenomeSize` | `double` | `4000000` | Expected genome size in base pairs for completeness estimation | Used only in the completeness proxy formula |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `BinId` | `string` | Generated bin identifier of the form `bin.<n>` |
| `ContigIds` | `IReadOnlyList<string>` | Contig identifiers assigned to the bin |
| `TotalLength` | `double` | Sum of sequence lengths of all contigs in the bin |
| `GcContent` | `double` | Mean GC content over the bin's contigs |
| `Coverage` | `double` | Mean raw coverage over the bin's contigs |
| `Completeness` | `double` | Proxy completeness percentage based on total length versus `expectedGenomeSize` |
| `Contamination` | `double` | Proxy contamination percentage based on within-bin GC standard deviation |
| `PredictedTaxonomy` | `string` | Empty as returned by the binners; filled by `AssignBinTaxonomy` (§5.6) |

### 3.3 Preconditions and Validation

An empty input collection produces no bins. Coverage values are normalized internally to `[0, 1]` using the maximum observed coverage before clustering. Empty sequences produce zero GC content and an all-zero signature. Null sequences, negative or non-finite coverage, `numBins < 1`, negative `minBinSize` and non-positive `expectedGenomeSize` are rejected. After clustering, any cluster whose total assembled length is less than `minBinSize` is filtered out before output.

## 4. Algorithm

### 4.1 High-Level Steps

1. Materialize the input contigs.
2. Compute GC content, the TETRA z-score vector and coverage for each contig.
3. Normalize coverage values by the maximum coverage observed in the input set.
4. Initialize `k` centroids by spreading selections across GC-sorted contigs.
5. Run k-means assignment and centroid updates until assignments stabilize or `50` iterations are reached.
6. Group contigs by final cluster assignment.
7. Discard clusters whose total sequence length is below `minBinSize`.
8. Emit `GenomeBin` records with mean GC content, mean coverage, completeness proxy, and contamination proxy.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The source code defines the composite distance as the sum of GC difference, normalized coverage difference, and TNF Pearson distance. The signature distance is `(1 - r) / 2`, which maps Pearson correlation into `[0, 1]` (r = 0 when a signature is constant). Completeness is computed as `min(totalLength / expectedGenomeSize * 100, 100)`. Contamination is computed as `min(gcStdDev / 0.5 * 100, 100)`, where `0.5` is treated as the theoretical maximum standard deviation for GC fractions in `[0, 1]`.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `BinContigs` | `O(n * k * i)` | `O(n * f)` | `n` = contigs, `k` = bins, `i` = k-means iterations, `f` = feature dimensions |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MetagenomicsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs)

- `MetagenomicsAnalyzer.BinContigs(IEnumerable<(string ContigId, string Sequence, double Coverage)>, int, double, double)`: Performs the repository's contig binning workflow and emits `GenomeBin` results (k-means path).
- `MetagenomicsAnalyzer.BinContigsMetaBat2(IEnumerable<MetaBatContig>, MetaBat2Options?, double)` ([MetagenomicsAnalyzer.MetaBat2.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.MetaBat2.cs)): MetaBAT 2.
- `MetagenomicsAnalyzer.CalculateTetranucleotideZScores(string)`: TETRA z-score tetranucleotide signature — a 256-component map of Teeling/Schbath z-scores.
- `MetagenomicsAnalyzer.TetranucleotideZScoreCorrelation(string, string)`: Pearson correlation of two sequences' z-score signatures (the TETRA tetranucleotide correlation coefficient).

### 5.2 Current Behavior

The repository implementation fixes the clustering method to k-means and uses deterministic centroid initialization by spreading across GC-sorted contigs. Coverage is normalized by the maximum input coverage, but average coverage in the output bin record is reported in the original scale. Completeness and contamination are proxies rather than marker-gene-derived scores. The binners leave `PredictedTaxonomy` empty (they have no reference database); see §5.6.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Use of GC content, tetranucleotide frequency, and coverage as binning features.
- The full TETRA z-score signature (the composition term of the default `BinContigs`, also exposed as `CalculateTetranucleotideZScores` / `TetranucleotideZScoreCorrelation`): reverse-complement strand extension, the maximal-order (2nd-order) Markov expected count `E = N(n1n2n3)·N(n2n3n4)/N(n2n3)`, the Schbath variance approximation `var = E·[N(n2n3)−N(n1n2n3)][N(n2n3)−N(n2n3n4)]/N(n2n3)²`, the z-score `(N−E)/√var` over all 256 tetranucleotides, and Pearson correlation of the z-score vectors (Teeling et al., 2004; Schbath, 1997).
- MetaBAT 2 (Kang et al., 2019) as `BinContigsMetaBat2`: port of `metabat2` 2.15, identical partitions on 700 random communities; see §5.5.
- Hard clustering of contigs into bins.
- **CheckM-style marker-gene completeness/contamination (opt-in):** the exact CheckM formula over collocated single-copy marker SETS — Completeness `= 100·(1/|M|)·Σ_{s∈M} |s∩G_M|/|s|` and Contamination `= 100·(1/|M|)·Σ_{s∈M} Σ_{g∈s}(N_g−1)/|s|` (Parks et al., 2015, Eqs. 1–2; reference impl `MarkerSet.genomeCheck`). Markers are detected by searching a bin's predicted proteins with `Plan7ProfileHmm.HmmSearch` (`hmmsearch` parity) and CheckM's hit test (GA/TC/NC sequence and domain cutoffs, else E ≤ 1e-10 with ≥ 70 % of the model; always ≥ 30 % of the model aligned). With named genes (`FindMarkerGeneHits`, `DetectMarkersInGenes`, `EstimateBinQualityFromGenes`) CheckM's adjacent-gene merging applies (names `scaffold_number`, as Prodigal writes them), and its Pfam clan filter when clan data is supplied (`ParsePfamClans` of `Pfam-A.hmm.dat`; other clan members must be among the profiles). Scores and E-values are compared at the precision of the hmmsearch table, as CheckM does. `--individual_markers` is an option of `EstimateBinQualityFromMarkerCounts`; a repeated id within a set counts once. Strain heterogeneity (AAI > 0.9 between copies of multi-copy markers, over the model columns) is reported in `BinMarkerQuality.StrainHeterogeneity`; CheckM aligns the copies with `hmmalign`, the library uses the optimal-accuracy alignment of each copy's best domain (identical AAI formula; values can differ for fragmented or multi-domain copies). Bundled **CC0** universal single-copy marker sets are provided: (a) nine ribosomal-protein Pfam HMMs (S2, S7, S8, S9, S10, S11, S19, L1, L3); and (b) the **Pfam-defined subsets of the GTDB domain-level universal sets bac120 (Bacteria, 6 Pfam markers) and ar122 (Archaea, 35 Pfam markers)** (Parks et al. 2018, *Nat Biotechnol* 36:996; GTDB-Tk marker lists) so routine domain-level completeness/contamination works out of the box. A caller-supplied loader accepts arbitrary marker HMMs. Methods: `EstimateBinQualityFromMarkerCounts`, `DetectMarkers`, `EstimateBinQualityFromMarkers`, `LoadBundledRibosomalMarkerHmms`, `BundledRibosomalMarkerSets`, `LoadBundledBacterialMarkerHmms`, `BundledBacterialMarkerSets`, `LoadBundledArchaealMarkerHmms`, `BundledArchaealMarkerSets`, `LoadMarkerHmms`.

**Intentionally simplified:**

- The `BinContigs` composite distance and k-means are a repository design, not a published binner; **users should rely on:** `BinContigsMetaBat2` for a published algorithm.
- The **default** `BinContigs` bin quality still uses `totalLength / expectedGenomeSize` as a completeness proxy and within-bin GC standard deviation as a contamination proxy (unchanged for backward compatibility); **consequence:** the `GenomeBin.Completeness`/`Contamination` fields are proxies. For marker-gene-based estimates use the opt-in `EstimateBinQualityFromMarkers` path (above), which is the CheckM-equivalent calculation.
- `BinContigs` fixes the clustering method to k-means with `k = numBins`.

**Not implemented:**

- The **full CheckM lineage-specific marker database** (the `checkm_data` package: per-lineage Pfam/TIGRFAM collocated marker sets) and the **reference-genome tree** used for tree-based lineage placement, plus operon-based marker-set collocation; **users should rely on:** running CheckM itself, or supplying their lineage-specific marker HMMs via `LoadMarkerHmms`. This large gated trained DB is not bundled. The bundled domain-level sets are the **Pfam (CC0)** subsets of GTDB bac120/ar122 only — the **TIGRFAM-defined** members (CC BY-SA 4.0, not public domain) are deliberately not bundled and are caller-supplied. Each bundled Pfam family is treated as its own singleton marker set (CheckM's operon-based collocation grouping needs the lineage DB).
- Gene-based (protein) taxonomy of bins as GTDB-Tk or CAT/BAT compute it from predicted ORFs; **users should rely on:** `AssignBinTaxonomy` (k-mer classifications, §5.6) or those tools.

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Completeness proxy by expected genome size | Deviation | Length-rich but incomplete bins can appear more complete than marker-gene-based tools would report | accepted | Controlled by the caller-supplied `expectedGenomeSize` parameter |
| 2 | Contamination proxy by GC variance | Assumption | Low-variance mixed bins and high-variance single-genome bins can be misinterpreted relative to marker-gene methods | accepted | The code documents this as a proxy tied to within-bin GC dispersion |

### 5.5 MetaBAT 2 (`BinContigsMetaBat2`)

Contigs of at least `MinContig` (2500) bp form a graph; 1000 bp to `MinContig` are only recruited. Steps
(`metabat2.cpp` 2.15): 136-dimensional L2-normalised tetranucleotide frequencies; distance from two
length-dependent logistic models; TNF cutoff sampled with glibc `rand()` (`Seed`); at most `MaxEdges` neighbours;
edge score = geometric combination of abundance overlap (normal depth distributions), rank-mapped TNF and (>= 3
samples) depth correlation; label propagation (Fisher's method) while edges are added down to `MinS`; bins below
`MinClusterSize` dissolved and recruited by Spearman correlation (>= 3 samples; at most 10 % / 15 %); long
singletons rescued. Memory is O(n) (the reference allocates an n x n matrix for the cutoff estimate); time is
O(n²), single-threaded. Differences: deterministic default seed 1 (reference: clock), short-contig recruitment
as under `-v`, bins numbered by first contig, inputs are arrays rather than FASTA / depth files (FASTA output,
`--saveCls`, `--unbinned` not provided). Oracle: `tools/review/oracles/B17/metabat2_oracle.py`.

### 5.6 Bin taxonomy (`AssignBinTaxonomy`)

Each member contig is classified with `ClassifyReads` (Kraken); the bin takes BAT's weighted-LCA vote
(`VoteBinTaxonomy` = CAT_pack `tax.py` `find_weighted_LCA`): a vote supports its taxon and all ancestors, a taxon
qualifies when its support exceeds `floor(f * total)` (BAT default `f = 0.3`), and the qualifying taxa that are not
ancestors of another are reported, deepest first. BAT's voters are ORFs weighted by DIAMOND bit score; here they
are contigs weighted by the k-mers on the winning root-to-leaf path. Contigs without hits do not vote. Oracle:
`tools/review/oracles/B17/bin_taxonomy_oracle.py` (6000 random votes, identical).

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty input collection | No bins are returned | The method exits early when the contig list is empty |
| `numBins` greater than the number of contigs | Effective `k` equals the number of contigs | The implementation sets `k = min(numBins, contigCount)` |
| Cluster total length below `minBinSize` | Cluster is omitted from the output | Post-clustering filter on `totalLength` |
| Bin with fewer than two contigs | `Contamination = 0` | The GC-variance helper returns `0` when fewer than two values are present |

### 6.2 Limitations

`BinContigs` / `BinContigsMetaBat2` do not use marker genes; marker-gene quality estimation is the separate opt-in path of §5.3, which bundles only the domain-level Pfam (CC0) subsets and no lineage-specific database. There is no plasmid/genomic-island-specific handling. The cited literature notes that short-read metagenome binning can fail disproportionately for plasmids and genomic islands, so output bins should be interpreted as an algorithmic approximation rather than production-grade MAG curation.

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests (default binning): [MetagenomicsAnalyzer_GenomeBinning_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_GenomeBinning_Tests.cs)
- Tests (TETRA z-score signature): [MetagenomicsAnalyzer_TetranucleotideZScore_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_TetranucleotideZScore_Tests.cs) — covers `INV-04`
- Tests (CheckM marker-gene QC): [MetagenomicsAnalyzer_MarkerGeneQuality_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_MarkerGeneQuality_Tests.cs)
- TestSpec: [META-BIN-001](../../../tests/TestSpecs/META-BIN-001.md)
- Tests (MetaBAT 2): [MetagenomicsAnalyzer_MetaBat2Binning_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_MetaBat2Binning_Tests.cs)
- Evidence: [META-BIN-001-Evidence.md](../../../docs/Evidence/META-BIN-001-Evidence.md), [META-BIN-001-MarkerQC-Evidence.md](../../../docs/Evidence/META-BIN-001-MarkerQC-Evidence.md)

## 8. References

12. von Meijenfeldt FAB, Arkhipova K, Cambuy DD, Coutinho FH, Dutilh BE. 2019. Robust taxonomic classification of uncharted microbial sequences and bins with CAT and BAT. Genome Biology 20:217; code MGXlab/CAT_pack `tax.py`.

1. Teeling, H., et al. 2004. TETRA: a web-service and a stand-alone program for the analysis and comparison of tetranucleotide usage patterns in DNA sequences. BMC Bioinformatics 5:163. doi:10.1186/1471-2105-5-163.
2. Teeling, H., Meyerdierks, A., Bauer, M., Amann, R., Glöckner, F. O. 2004. Application of tetranucleotide frequencies for the assignment of genomic fragments. Environmental Microbiology 6(9):938-947. doi:10.1111/j.1462-2920.2004.00624.x.
3. Schbath, S. 1997. An efficient statistic to detect over- and under-represented words in DNA sequences. Journal of Computational Biology 4(2):189-192. https://pubmed.ncbi.nlm.nih.gov/9228617/
4. Parks, D. H., et al. 2015. CheckM: assessing the quality of microbial genomes recovered from isolates, single cells, and metagenomes. Genome Research 25(7):1043-1055. https://pmc.ncbi.nlm.nih.gov/articles/PMC4484387/ (reference implementation: `MarkerSet.genomeCheck`, https://raw.githubusercontent.com/Ecogenomics/CheckM/master/checkm/markerSets.py)
7. Xu, L., et al. 2022. A revisit to universal single-copy genes in bacterial genomes. https://pmc.ncbi.nlm.nih.gov/articles/PMC9411617/
8. EMBL-EBI InterPro / Pfam profile HMMs (CC0). https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/PF00410/?annotation=hmm ; licence: https://interpro-documentation.readthedocs.io/en/latest/pfam.html
9. Parks, D. H., et al. 2018. A standardized bacterial taxonomy based on genome phylogeny substantially revises the tree of life. Nat Biotechnol 36:996-1004. GTDB methods: https://gtdb.ecogenomic.org/methods ; bac120/ar122 marker lists (GTDB-Tk `gtdbtk.{bac120,ar122}.marker_info.tsv`): https://github.com/Ecogenomics/GTDBTk
10. TIGRFAMs licence — CC BY-SA 4.0 (NOT bundled). https://reusabledata.org/tigrfams ; https://www.ncbi.nlm.nih.gov/refseq/annotation_prok/tigrfams/
5. Maguire, F., et al. 2020. Metagenome-assembled genome binning methods with short reads disproportionately fail for plasmids and genomic Islands. Microbial Genomics 6(10). doi:10.1099/mgen.0.000436.
11. Kang, D. D., et al. 2019. MetaBAT 2: an adaptive binning algorithm for robust and efficient genome reconstruction from metagenome assemblies. PeerJ 7:e7359.
6. Wikipedia contributors. Binning (metagenomics). Wikipedia. https://en.wikipedia.org/wiki/Binning_(metagenomics)

