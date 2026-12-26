# Genome Binning

| Field | Value |
|-------|-------|
| Algorithm Group | Metagenomics |
| Test Unit ID | META-BIN-001 |
| Related Projects | N/A |
| Implementation Status | MetaBAT 2 ported (`BinContigsMetaBat2`; `BinContigs` is the same binner with one depth per contig); marker-gene quality via `AssignBinQuality`; CONCOCT 1.1.0 ported (`BinContigsConcoct`, §5.8); MaxBin 2.2.7 ported (`BinContigsMaxBin`, §5.9) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Genome binning groups assembled metagenomic contigs into bins intended to represent their genomes of origin, producing candidate metagenome-assembled genomes (MAGs). The library's binner is MetaBAT 2 (Kang et al., 2019), ported from `metabat2` 2.15. Bin completeness and contamination are only estimated from marker genes (CheckM); the binners leave them unset.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Metagenomic assemblies interleave contigs from many organisms, so binning attempts to recover organism-level groupings after assembly. Composition-based methods rely on the observation that genomes tend to maintain characteristic GC content and oligonucleotide usage signatures, while coverage adds an orthogonal abundance signal when contigs from the same organism share similar read depth patterns (Teeling et al., 2004).

### 2.2 Core Model

The binner (MetaBAT 2, §5.5) combines a length-dependent tetranucleotide-frequency distance with the overlap of the per-sample depth distributions and, with at least three samples, the depth correlation.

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

Two sequences are then compared by the **Pearson correlation of their 256-component z-score vectors** (Teeling et al., 2004). When $N(n_2 n_3)=0$ or the variance is non-positive the z-score is defined as 0. A word containing a non-ACGT symbol is not counted; contigs of one genome can be pooled by joining them with `N`. All 256 words are scored (an unobserved word with E > 0 has z = −E/√var). pyani 0.2/0.3 deviates from the formula in three ways that the library does not reproduce: only observed words are scored, a zero-variance z is replaced by 1/N(n2n3)², and the last tetranucleotide window of each strand is not counted (`tools/review/oracles/B17/tetra_oracle.py`). The signature is exposed via `CalculateTetranucleotideZScores` / `TetranucleotideZScoreCorrelation` and is not used by the binner.

The document also cites MIMAG quality categories for interpreting MAG quality:

- High-quality: `> 90%` complete and `< 5%` contamination.
- Medium-quality: `>= 50%` complete and `< 10%` contamination.
- Low-quality: `< 50%` complete and `< 10%` contamination.

### 2.3 Modeling Assumptions (Optional)

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Contigs from the same genome have similar tetranucleotide composition | Contigs of one genome may be split or those of different genomes merged |
| ASM-02 | Contigs from the same genome have similar depth in each sample | Depth separates less well |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every input contig is in exactly one of: a bin, unbinned, too short, low depth (or, with a depth file, left out for lack of a depth line) | Hard clustering; `BinContigsMetaBat2WithUnbinned` lists the rest |
| INV-02 | Every reported bin has at least `MinClusterSize` bp | Smaller clusters are dissolved and not reported |
| INV-03 | `Completeness` / `Contamination` are null unless `AssignBinQuality` filled them | The binners have no genes |
| INV-04 | The TETRA z-score signature has exactly 256 components; the z-score correlation of a signature with itself is `1.0` | `CalculateTetranucleotideZScores` enumerates all `4^4` tetranucleotides; Pearson correlation of any non-constant vector with itself is `1.0` |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `contigs` | `(ContigId, Sequence, Coverage)` (`BinContigs`) or `MetaBatContig` (per-sample mean depths, optional variances) | required | Contigs | Unique ids; finite depths >= 0 |
| `options` | `MetaBat2Options` | `metabat2` defaults | `MinContig` 2500, `MinClusterSize` 200000, `MinCV` 1, `MinCVSum` 1, `MaxP` 95, `MinS` 60, `MaxEdges` 200, `PTnf` 0, `NoAdd`, `Seed` 1 | ranges as in §5.5 |

`ParseMetaBatDepthTable` reads `jgi_summarize_bam_contig_depths` output (`contigName contigLen totalAvgDepth (bam bam-var)*`, or with `meanOnly` = `--cvExt` `contigName depth*`); `ToMetaBatContigs` joins it with the assembly by contig name (cut at the first blank), leaving out contigs without a line.

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `BinId` | `string` | `bin.<n>`, numbered by first contig |
| `ContigIds` | `IReadOnlyList<string>` | Member contigs |
| `TotalLength` | `double` | Sum of member lengths |
| `GcContent` | `double` | Mean GC content over the bin's contigs |
| `Coverage` | `double` | Mean over contigs of the mean depth over samples |
| `Completeness` | `double?` | CheckM completeness after `AssignBinQuality`, else null |
| `Contamination` | `double?` | CheckM contamination after `AssignBinQuality`, else null |
| `PredictedTaxonomy` | `string` | Empty as returned by the binners; filled by `AssignBinTaxonomy` (§5.6) |

`MetaBat2Binning` (from `BinContigsMetaBat2WithUnbinned`) adds `Unbinned`, `TooShort` (< 1000 bp) and `LowDepth`, the contents of `metabat2 --unbinned`'s `*.unbinned`, `*.tooShort` and `*.lowDepth` files.

### 3.3 Preconditions and Validation

An empty input produces no bins. Null ids/sequences, duplicate ids, unequal sample counts, negative or non-finite depths and out-of-range options are rejected. A depth table without data lines, with another column count, an invalid number or a repeated contig throws `FormatException`.

## 4. Algorithm

See §5.5. Time O(n²), memory O(n).

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MetagenomicsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs)

- `MetagenomicsAnalyzer.BinContigs(IEnumerable<(string ContigId, string Sequence, double Coverage)>, MetaBat2Options?)`: MetaBAT 2 with one sample (`--cvExt`).
- `MetagenomicsAnalyzer.BinContigsMetaBat2` / `BinContigsMetaBat2WithUnbinned` / `ParseMetaBatDepthTable` / `ToMetaBatContigs` ([MetagenomicsAnalyzer.MetaBat2.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.MetaBat2.cs)).
- `MetagenomicsAnalyzer.AssignBinQuality(bins, genes, markerSets, markerHmms)`: CheckM estimates per bin.
- `MetagenomicsAnalyzer.CalculateTetranucleotideZScores(string)`: TETRA z-score tetranucleotide signature — a 256-component map of Teeling/Schbath z-scores.
- `MetagenomicsAnalyzer.TetranucleotideZScoreCorrelation(string, string)`: Pearson correlation of two sequences' z-score signatures (the TETRA tetranucleotide correlation coefficient).

### 5.2 Current Behavior

`BinContigs` delegates to `BinContigsMetaBat2`. The repository's former k-means binner (GC + scaled coverage + TETRA correlation, a design no publication prescribes) and its length / GC-spread "completeness" and "contamination" were removed (review B17, 2026-12-23).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- The full TETRA z-score signature (exposed as `CalculateTetranucleotideZScores` / `TetranucleotideZScoreCorrelation`): reverse-complement strand extension, the maximal-order (2nd-order) Markov expected count `E = N(n1n2n3)·N(n2n3n4)/N(n2n3)`, the Schbath variance approximation `var = E·[N(n2n3)−N(n1n2n3)][N(n2n3)−N(n2n3n4)]/N(n2n3)²`, the z-score `(N−E)/√var` over all 256 tetranucleotides, and Pearson correlation of the z-score vectors (Teeling et al., 2004; Schbath, 1997).
- MetaBAT 2 (Kang et al., 2019): port of `metabat2` 2.15, identical partitions and unbinned / too-short / low-depth lists on random communities read through the depth-file parser; see §5.5.
- **CheckM-style marker-gene completeness/contamination (opt-in):** the exact CheckM formula over collocated single-copy marker SETS — Completeness `= 100·(1/|M|)·Σ_{s∈M} |s∩G_M|/|s|` and Contamination `= 100·(1/|M|)·Σ_{s∈M} Σ_{g∈s}(N_g−1)/|s|` (Parks et al., 2015, Eqs. 1–2; reference impl `MarkerSet.genomeCheck`). Markers are detected by searching a bin's predicted proteins with `Plan7ProfileHmm.HmmSearch` (`hmmsearch` parity) and CheckM's hit test (GA/TC/NC sequence and domain cutoffs, else E ≤ 1e-10 with ≥ 70 % of the model; always ≥ 30 % of the model aligned). With named genes (`FindMarkerGeneHits`, `DetectMarkersInGenes`, `EstimateBinQualityFromGenes`) CheckM's adjacent-gene merging applies (names `scaffold_number`, as Prodigal writes them), and its Pfam clan filter when clan data is supplied (`ParsePfamClans` of `Pfam-A.hmm.dat`; other clan members must be among the profiles). Scores and E-values are compared at the precision of the hmmsearch table, as CheckM does. `--individual_markers` is an option of `EstimateBinQualityFromMarkerCounts`; a repeated id within a set counts once. Strain heterogeneity (AAI > 0.9 between copies of multi-copy markers, over the model columns) is reported in `BinMarkerQuality.StrainHeterogeneity`; As CheckM does, each copy (merged genes concatenated, one final `*` removed per gene) is aligned to its profile as by `hmmalign` (`Plan7ProfileHmm.AlignSequence`) and masked to the model columns; a copy that no path emits is all gaps (F91). Bundled **CC0** universal single-copy marker sets are provided: (a) nine ribosomal-protein Pfam HMMs (S2, S7, S8, S9, S10, S11, S19, L1, L3); and (b) the **Pfam-defined subsets of the GTDB domain-level universal sets bac120 (Bacteria, 6 Pfam markers) and ar122 (Archaea, 35 Pfam markers)** (Parks et al. 2018, *Nat Biotechnol* 36:996; GTDB-Tk marker lists) so routine domain-level completeness/contamination works out of the box. A caller-supplied loader accepts arbitrary marker HMMs. Methods: `EstimateBinQualityFromMarkerCounts`, `DetectMarkers`, `EstimateBinQualityFromMarkers`, `LoadBundledRibosomalMarkerHmms`, `BundledRibosomalMarkerSets`, `LoadBundledBacterialMarkerHmms`, `BundledBacterialMarkerSets`, `LoadBundledArchaealMarkerHmms`, `BundledArchaealMarkerSets`, `LoadMarkerHmms`.

**Not implemented:**

- The **full CheckM lineage-specific marker database** (the `checkm_data` package: per-lineage Pfam/TIGRFAM collocated marker sets) and the **reference-genome tree** used for tree-based lineage placement, plus operon-based marker-set collocation; **users should rely on:** running CheckM itself, or supplying its marker file (§5.7) and marker HMMs (`LoadMarkerHmms`). This large gated trained DB is not bundled. The bundled domain-level sets are the **Pfam (CC0)** subsets of GTDB bac120/ar122 only — the **TIGRFAM-defined** members (CC BY-SA 4.0, not public domain) are deliberately not bundled and are caller-supplied. Each bundled Pfam family is treated as its own singleton marker set (CheckM's operon-based collocation grouping needs the lineage DB).
- Gene-based (protein) taxonomy of bins as GTDB-Tk or CAT/BAT compute it from predicted ORFs; **users should rely on:** `AssignBinTaxonomy` (k-mer classifications, §5.6) or those tools.

### 5.4 Deviations and Assumptions (Optional)

Listed in §5.5.

### 5.5 MetaBAT 2 (`BinContigsMetaBat2`)

Contigs of at least `MinContig` (2500) bp form a graph; 1000 bp to `MinContig` are only recruited. Steps
(`metabat2.cpp` 2.15): 136-dimensional L2-normalised tetranucleotide frequencies; distance from two
length-dependent logistic models; TNF cutoff sampled with glibc `rand()` (`Seed`); at most `MaxEdges` neighbours;
edge score = geometric combination of abundance overlap (normal depth distributions), rank-mapped TNF and (>= 3
samples) depth correlation; label propagation (Fisher's method) while edges are added down to `MinS`; bins below
`MinClusterSize` dissolved and recruited by Spearman correlation (>= 3 samples; at most 10 % / 15 %); long
singletons rescued. Memory is O(n) (the reference allocates an n x n matrix for the cutoff estimate); time is
O(n²), single-threaded. Differences: deterministic default seed 1 (reference: clock), short-contig recruitment
as under `-v`, bins numbered by first contig; a depth file that is not in assembly order is accepted
(assembly order is used; the reference stops); a short or malformed depth line throws (the reference drops a short
line's contig with a warning); FASTA and `--saveCls` outputs are not written. Oracle: `tools/review/oracles/B17/metabat2_oracle.py`.

### 5.6 Bin taxonomy (`AssignBinTaxonomy`)

Each member contig is classified with `ClassifyReads` (Kraken); the bin takes BAT's weighted-LCA vote
(`VoteBinTaxonomy` = CAT_pack `tax.py` `find_weighted_LCA`): a vote supports its taxon and all ancestors, a taxon
qualifies when its support exceeds `floor(f * total)` (BAT default `f = 0.3`), and the qualifying taxa that are not
ancestors of another are reported, deepest first. BAT's voters are ORFs weighted by DIAMOND bit score; here they
are contigs weighted by the k-mers on the winning root-to-leaf path. Contigs without hits do not vote. Oracle:
`tools/review/oracles/B17/bin_taxonomy_oracle.py` (6000 random votes, identical).

### 5.7 CheckM marker-set files

`ParseCheckMMarkerSets` / `LoadCheckMMarkerFile` (gzip by content) read the three kinds of `checkm` marker file as
`MarkerSetParser.getMarkerSets` 1.4.0 does: `# [Taxon Marker File]` (one list for all bins, the first set is used),
`# [Lineage Marker File]` (`lineage.ms`, per bin; the selected set comes from `selected_marker_sets.tsv`,
`ParseCheckMSelectedMarkerSets`, following chains) and HMMER3 files (all accessions as one set). `TIGR00398`,
`TIGR00399` and caller exclusions are removed and empty collocated sets dropped. Each `CheckMMarkerSet.Sets` feeds
`EstimateBinQualityFromMarkerCounts`, `AssessBinFromGenes` or `AssignBinQuality`; the HMMs of the markers are
caller-supplied. Oracle: `tools/review/oracles/B17/checkm_markerfile_oracle.py`.

### 5.8 CONCOCT (`BinContigsConcoct`)

Port of `concoct` 1.1.0 (`input.py`, `transform.py`, `c_vbgmm_fit.c`), all command options except the output files.
Composition: canonical k-mers (k = 4, 136 features) of contigs longer than 1000 bp, pseudo-count 1, row-normalised,
natural log. Coverage: `+ read_length / length`, per-sample then per-contig normalisation, plus the total of the
per-sample normalised values, log. PCA (canonical `PrincipalComponents`) keeps the smallest number of components with
more than 90 % of the variance. Clustering: GSL MT19937 (seed 1) random assignment, k-means, variational Bayesian
Gaussian mixture (Bishop 2006 §10.2; `beta0 = 1e-3`, `nu0 = D`, `W0^-1 = diag(D·var)`; 400 components, responsibilities
below 1e-6 dropped, components with weight below 0.1 removed) until the lower bound changes by at most 1e-4.
CONCOCT's two scripts around the command are separate calls: `CutUpContigs` (`cut_up_fasta.py`: parts
`<contig>.concoct_part_<n>` of `chunk_size` bases every `chunk_size - overlap` bases, `--merge_last`, defaults 1999 /
1900) with `ToCutUpBed` (the `--bedfile`, whose start column is `chunk_size * part` whatever the overlap), and
`MergeCutupClustering` (`merge_cutup_clustering.py`: majority cluster of the parts, ties to the first seen).
Oracle: `tools/review/oracles/B17/concoct_cutup_oracle.py`.

Reproducibility: with the same seed the labels are those of `concoct`
(`tools/review/oracles/B17/concoct_oracle.py`). The exceptions are results that rounding noise decides in `concoct`
too: `TotalPercentagePca = 100` with a component of zero variance (for example one sample, whose normalised coverage is
constant), and exact ties among a handful of contigs. The sign of a principal component is that of scikit-learn < 1.5
and does not affect the clustering.

### 5.9 MaxBin 2 (`BinContigsMaxBin`)

Port of MaxBin 2.2.7: `run_MaxBin.pl`, `_getmarker.pl` and the core program (`EManager.cpp`). Contigs shorter than
1000 bp are set aside. Seeds: per single-copy marker gene the contigs with a `hmmsearch` domain covering at least 40 %
of the model; the marker whose contig count is the median (ties: shortest model) gives the seed contigs (on the whole
data set a harder rule is tried when the median is below 2). EM: per contig and seed the product of the tetranucleotide
distance probability (two fixed normal distributions of Euclidean distance) and, per sample, the Poisson probability of
the abundance; seeds are re-estimated as length x probability weighted means; stop after 5 unchanged iterations or 50.
A contig is binned when its largest probability exceeds 0.5. Every bin whose median marker count exceeds 1 is binned
again (at most 5 levels); bins below 100 kb of A/C/G/T are dissolved; bins are numbered by decreasing abundance of the
first sample. Outputs per bin: abundance per sample and marker completeness (of 107 genes).

Gene prediction and marker search are MaxBin's external stages (FragGeneScan, GPL, not ported; `hmmsearch --cut_tc` of
its `marker.hmm`, not bundled): the method takes the `--domtblout` hits (`ParseHmmsearchDomtblout`), or proteins of a
gene caller with the marker profiles (`FindMaxBinMarkerHits`, the library's `hmmsearch` port). The bowtie2 abundance
estimation from reads, `-reassembly` and `-plotmarker` are not part of the method.

Reproducibility: with the same hits the bins are those of MaxBin (`tools/review/oracles/B17/maxbin_oracle.py`).
MaxBin's own choice between tied markers or equally long fallback contigs follows Perl hash order (here: input order).
When two seeds collapse to identical parameters all probabilities are 0.5 and MaxBin's assignment is decided by the
last bits of its 80-bit floats; doubles cannot reproduce that. Contigs that MaxBin drops from every output (a re-binned
bin whose run writes no result) are reported as unbinned.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior |
|------|-------------------|
| Empty input collection | No bins |
| Contig < 1000 bp | Too short |
| Contig >= 1000 bp with total effective depth < `MinCVSum` | Low depth |
| Single contig >= `MinClusterSize` | Bin of its own (singleton rescue) |

### 6.2 Limitations

The binner uses no marker genes; `AssignBinQuality` needs predicted proteins and marker HMMs, and the bundled sets are only the domain-level Pfam (CC0) subsets (§5.3). MaxBin needs the hits of an external gene caller and `hmmsearch` (§5.9). Short-read metagenome binning fails disproportionately for plasmids and genomic islands (Maguire et al., 2020).

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests (`BinContigs`, depth file, unbinned, bin quality): [MetagenomicsAnalyzer_GenomeBinning_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_GenomeBinning_Tests.cs)
- Tests (TETRA z-score signature): [MetagenomicsAnalyzer_TetranucleotideZScore_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_TetranucleotideZScore_Tests.cs) — covers `INV-04`
- Tests (CheckM marker-gene QC): [MetagenomicsAnalyzer_MarkerGeneQuality_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_MarkerGeneQuality_Tests.cs)
- TestSpec: [META-BIN-001](../../../tests/TestSpecs/META-BIN-001.md)
- Tests (MetaBAT 2): [MetagenomicsAnalyzer_MetaBat2Binning_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/MetagenomicsAnalyzer_MetaBat2Binning_Tests.cs)
- Evidence: [META-BIN-001-Evidence.md](../../../docs/Evidence/META-BIN-001-Evidence.md), [META-BIN-001-MarkerQC-Evidence.md](../../../docs/Evidence/META-BIN-001-MarkerQC-Evidence.md)

## 8. References

- Wu Y.-W., Simmons B.A., Singer S.W. (2016) MaxBin 2.0: an automated binning algorithm to recover genomes from multiple metagenomic datasets. Bioinformatics 32:605-607. Code: MaxBin 2.2.7 (BSD-3-Clause-LBNL).
- Alneberg J., Bjarnason B.S., de Bruijn I., et al. (2014) Binning metagenomic contigs by coverage and composition. Nat Methods 11:1144-1146. Code: BinPro/CONCOCT 1.1.0.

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

