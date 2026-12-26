# bio-metagenomics tool map (43 tools)

Grouped by sub-task. Each row: **[MCP] tool** · `Method ID` · one-line purpose. Open the linked
per-tool doc for the full I/O schema — do not guess parameters. Server: **Metagenomics** (43).
Method families: `MetagenomicsAnalyzer` (25) and `PanGenomeAnalyzer` (13).

## Classification (build a database, then classify)

| Tool | Method ID | Purpose |
|---|---|---|
| [`build_kmer_database`](../../../../docs/mcp/tools/metagenomics/build_kmer_database.md) | `MetagenomicsAnalyzer.BuildKmerDatabase` | Build Kraken canonical-k-mer → taxon-id database; shared k-mers collapse to taxonomy LCA (`k` default 31). |
| [`classify_reads`](../../../../docs/mcp/tools/metagenomics/classify_reads.md) | `MetagenomicsAnalyzer.ClassifyReads` | Kraken k-mer / LCA classification of reads → per-read taxon, RTL score, Kraken2 C/Q confidence; `confidenceThreshold`, `paired`, Kraken 2 minimizer mode (`minimizerLength`). |

## Profiling & abundance

| Tool | Method ID | Purpose |
|---|---|---|
| [`taxonomic_profile`](../../../../docs/mcp/tools/metagenomics/taxonomic_profile.md) | `MetagenomicsAnalyzer.GenerateTaxonomicProfile` | Aggregate per-read classifications → relative abundance per rank + species-level Shannon/Simpson; excludes unclassified from denominator. |
| [`build_bracken_distribution`](../../../../docs/mcp/tools/metagenomics/build_bracken_distribution.md) | `MetagenomicsAnalyzer.BuildBrackenKmerDistribution` | Bracken-build: k-mer distribution of a Kraken database for one read length. |
| [`estimate_bracken_abundance`](../../../../docs/mcp/tools/metagenomics/estimate_bracken_abundance.md) | `MetagenomicsAnalyzer.EstimateBrackenAbundance` | Bracken re-estimation of abundances at a target rank. |
| [`differential_abundance`](../../../../docs/mcp/tools/metagenomics/differential_abundance.md) | `MetagenomicsAnalyzer.DifferentialAbundance` | Per-taxon differential abundance between two condition groups (Welch t-test, log2 fold change, raw and BH-adjusted p). |
| [`differential_abundance_aldex2`](../../../../docs/mcp/tools/metagenomics/differential_abundance_aldex2.md) | `MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2` | ALDEx2 compositional differential abundance of two conditions from integer counts. |
| [`find_significant_taxa`](../../../../docs/mcp/tools/metagenomics/find_significant_taxa.md) | `MetagenomicsAnalyzer.FindSignificantTaxa` | Per-taxon Mann-Whitney U between two sample groups, BH-adjusted. |
| [`mann_whitney_u`](../../../../docs/mcp/tools/metagenomics/mann_whitney_u.md) | `MetagenomicsAnalyzer.MannWhitneyU` | Mann-Whitney U test of two samples (scipy `mannwhitneyu`). |

## Diversity

| Tool | Method ID | Purpose |
|---|---|---|
| [`alpha_diversity`](../../../../docs/mcp/tools/metagenomics/alpha_diversity.md) | `MetagenomicsAnalyzer.CalculateAlphaDiversity` | Within-sample: Shannon, Simpson, inverse Simpson, Chao1, observed species, Pielou evenness. Accepts counts or fractions. |
| [`beta_diversity`](../../../../docs/mcp/tools/metagenomics/beta_diversity.md) | `MetagenomicsAnalyzer.CalculateBetaDiversity` | Between two samples: Bray-Curtis, Jaccard (presence/absence), shared/unique species; UniFrac (unweighted, weighted, normalized) with `treeNewick`, else null. |
| [`functional_diversity`](../../../../docs/mcp/tools/metagenomics/functional_diversity.md) | `MetagenomicsAnalyzer.CalculateFunctionalDiversity` | Functional richness + Shannon functional diversity over predicted functions. |
| [`tetranucleotide_zscores`](../../../../docs/mcp/tools/metagenomics/tetranucleotide_zscores.md) | `MetagenomicsAnalyzer.CalculateTetranucleotideZScores` | TETRA z-score signature of one DNA sequence. |
| [`tetranucleotide_correlation`](../../../../docs/mcp/tools/metagenomics/tetranucleotide_correlation.md) | `MetagenomicsAnalyzer.TetranucleotideZScoreCorrelation` | Pearson correlation of two TETRA signatures. |

## Pathway enrichment

| Tool | Method ID | Purpose |
|---|---|---|
| [`find_pathway_enrichment`](../../../../docs/mcp/tools/metagenomics/find_pathway_enrichment.md) | `MetagenomicsAnalyzer.FindPathwayEnrichment` | Hypergeometric over-representation with adjusted p and q-values; caller-supplied pathways. |
| [`find_length_biased_pathway_enrichment`](../../../../docs/mcp/tools/metagenomics/find_length_biased_pathway_enrichment.md) | `MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased` | GOseq: over-representation corrected for gene-length bias. |

## Function & resistance

| Tool | Method ID | Purpose |
|---|---|---|
| [`predict_functions`](../../../../docs/mcp/tools/metagenomics/predict_functions.md) | `MetagenomicsAnalyzer.PredictFunctions` | Function / pathway / KO / COG transfer: motif containment or `referenceProteins` alignment search. |
| [`find_resistance_genes`](../../../../docs/mcp/tools/metagenomics/find_resistance_genes.md) | `MetagenomicsAnalyzer.FindResistanceGenes` | Antibiotic resistance: exact motifs, ResFinder gene search (`referenceGenes`), RGI protein homolog model (`proteinModels`) or RGI homolog / variant / overexpression / rRNA models (`rgiModels`). |
| [`find_resistance_genes_in_contigs`](../../../../docs/mcp/tools/metagenomics/find_resistance_genes_in_contigs.md) | `MetagenomicsAnalyzer.FindResistanceGenesInContigs` | RGI 6.0.8 contig input: Prodigal ORF calling, protein homolog / variant / overexpression and rRNA models, nudges. |
| [`find_resistance_genes_in_reads`](../../../../docs/mcp/tools/metagenomics/find_resistance_genes_in_reads.md) | `MetagenomicsAnalyzer.FindAntibioticResistanceGenesInReads` | ResFinder 4.7.3 read input (KMA 1.4.14 `-ifq` / `-ipe`, optional `--nanopore`). |
| [`find_point_mutations`](../../../../docs/mcp/tools/metagenomics/find_point_mutations.md) | `MetagenomicsAnalyzer.FindPointMutations` | ResFinder PointFinder: known chromosomal point mutations of a species from assembled sequences. |
| [`find_point_mutations_in_reads`](../../../../docs/mcp/tools/metagenomics/find_point_mutations_in_reads.md) | `MetagenomicsAnalyzer.FindPointMutationsInReads` | PointFinder on reads (KMA mapping of the species point-mutation database). |
| [`run_resfinder`](../../../../docs/mcp/tools/metagenomics/run_resfinder.md) | `MetagenomicsAnalyzer.RunResFinder` | The whole ResFinder 4.7.3 run on contigs: acquired genes, optional PointFinder, predicted phenotype, JSON and table files. |
| [`run_resfinder_on_reads`](../../../../docs/mcp/tools/metagenomics/run_resfinder_on_reads.md) | `MetagenomicsAnalyzer.RunResFinderOnReads` | The same ResFinder run directly from reads (KMA). |
| [`find_resistance_alleles_in_reads`](../../../../docs/mcp/tools/metagenomics/find_resistance_alleles_in_reads.md) | `MetagenomicsAnalyzer.RgiBwtReport` | CARD RGI on reads (`rgi bwt`): allele and gene mapping reports. |
| [`find_amr_elements`](../../../../docs/mcp/tools/metagenomics/find_amr_elements.md) | `MetagenomicsAnalyzer.FindAmrElements` | NCBI AMRFinderPlus 4.2: proteins and/or contigs against an AMRFinderPlus database; with `organism` also point mutations (POINTP / POINTX / POINTN), susceptible alleles, suppression and (Escherichia, `plus`) StxTyper. |

## Binning

| Tool | Method ID | Purpose |
|---|---|---|
| [`bin_contigs`](../../../../docs/mcp/tools/metagenomics/bin_contigs.md) | `MetagenomicsAnalyzer.BinContigs` | Bin contigs into MAGs: `algorithm` = `metabat2` (default), `concoct` or `maxbin2` (needs `markerDomtblout`, or `markerHmm` + `markerProteins`); lists unbinned contigs; completeness/contamination null. Not guarded. |
| [`cut_up_contigs`](../../../../docs/mcp/tools/metagenomics/cut_up_contigs.md) | `MetagenomicsAnalyzer.CutUpContigs` | CONCOCT `cut_up_fasta.py`: contig parts and BED file. |
| [`merge_cutup_clustering`](../../../../docs/mcp/tools/metagenomics/merge_cutup_clustering.md) | `MetagenomicsAnalyzer.MergeCutupClustering` | CONCOCT `merge_cutup_clustering.py`: majority cluster per contig. |
| [`estimate_bin_quality`](../../../../docs/mcp/tools/metagenomics/estimate_bin_quality.md) | `MetagenomicsAnalyzer.AssessBinFromGenes` | CheckM-style completeness / contamination / strain heterogeneity from marker genes or counts (⚠ META-BIN-001). |

## Pan-genome (PanGenomeAnalyzer — multi-genome comparative)

| Tool | Method ID | Purpose |
|---|---|---|
| [`construct_pangenome`](../../../../docs/mcp/tools/metagenomics/construct_pangenome.md) | `PanGenomeAnalyzer.ConstructPanGenome` | Construct a pan-genome from a set of genomes. |
| [`cluster_genes`](../../../../docs/mcp/tools/metagenomics/cluster_genes.md) | `PanGenomeAnalyzer.ClusterGenes` | Cluster genes from multiple genomes into ortholog groups. |
| [`core_gene_clusters`](../../../../docs/mcp/tools/metagenomics/core_gene_clusters.md) | `PanGenomeAnalyzer.GetCoreGeneClusters` | Filter gene clusters down to the core set. |
| [`accessory_genes`](../../../../docs/mcp/tools/metagenomics/accessory_genes.md) | `PanGenomeAnalyzer.AnalyzeAccessoryGenes` | Summarise accessory gene clusters of a pan-genome. |
| [`core_genome_alignment`](../../../../docs/mcp/tools/metagenomics/core_genome_alignment.md) | `PanGenomeAnalyzer.CreateCoreGenomeAlignment` | Build a per-genome core-genome alignment block. |
| [`gene_presence_absence_matrix`](../../../../docs/mcp/tools/metagenomics/gene_presence_absence_matrix.md) | `PanGenomeAnalyzer.CreatePresenceAbsenceMatrix` | Build a per-genome gene presence/absence matrix. |
| [`find_genome_specific_genes`](../../../../docs/mcp/tools/metagenomics/find_genome_specific_genes.md) | `PanGenomeAnalyzer.FindGenomeSpecificGenes` | List cluster ids unique to each genome. |
| [`align_gene_sequences`](../../../../docs/mcp/tools/metagenomics/align_gene_sequences.md) | `PanGenomeAnalyzer.AlignGeneSequences` | Centre-star alignment of the members of a gene cluster. |
| [`select_phylogenetic_markers`](../../../../docs/mcp/tools/metagenomics/select_phylogenetic_markers.md) | `PanGenomeAnalyzer.SelectPhylogeneticMarkers` | Select single-copy core clusters as phylogenetic markers. |
| [`fit_heaps_law`](../../../../docs/mcp/tools/metagenomics/fit_heaps_law.md) | `PanGenomeAnalyzer.FitHeapsLaw` | Fit Heaps' law to the pan-genome new-gene-discovery curve (open vs closed pan-genome). |
| [`fit_core_new_gene_decay`](../../../../docs/mcp/tools/metagenomics/fit_core_new_gene_decay.md) | `PanGenomeAnalyzer.FitExponentialDecay` | Tettelin 2005 exponential fits of core genome and new genes. |
| [`chao_pan_genome_size`](../../../../docs/mcp/tools/metagenomics/chao_pan_genome_size.md) | `PanGenomeAnalyzer.EstimatePanGenomeSizeChao` | Chao lower bound of the pan-genome size. |
| [`genome_fluidity`](../../../../docs/mcp/tools/metagenomics/genome_fluidity.md) | `PanGenomeAnalyzer.EstimateGenomeFluidity` | Genome fluidity and its jackknife variance. |
| [`fit_pan_genome_power_law`](../../../../docs/mcp/tools/metagenomics/fit_pan_genome_power_law.md) | `PanGenomeAnalyzer.FitPanGenomePowerLaw` | Pan-genome size power law κ·N^γ (open if γ > 0). |
| [`binomial_mixture_estimate`](../../../../docs/mcp/tools/metagenomics/binomial_mixture_estimate.md) | `PanGenomeAnalyzer.EstimateBinomialMixture` | Binomial mixture pan-/core-genome size estimates. |

> For pairwise/MSA alignment of markers use **`bio-alignment`**; for phylogenetic tree building from
> selected markers use **`bio-phylo-popgen`**. This skill owns the metagenomics/community subset above.
