# bio-metagenomics tool map (19 tools)

Grouped by sub-task. Each row: **[MCP] tool** · `Method ID` · one-line purpose. Open the linked
per-tool doc for the full I/O schema — do not guess parameters. Server: **Metagenomics** (19).
Method families: `MetagenomicsAnalyzer` (10) and `PanGenomeAnalyzer` (9).

## Classification (build a database, then classify)

| Tool | Method ID | Purpose |
|---|---|---|
| [`build_kmer_database`](../../../../docs/mcp/tools/metagenomics/build_kmer_database.md) | `MetagenomicsAnalyzer.BuildKmerDatabase` | Build Kraken canonical-k-mer → taxon-id database; shared k-mers collapse to taxonomy LCA (`k` default 31). |
| [`classify_reads`](../../../../docs/mcp/tools/metagenomics/classify_reads.md) | `MetagenomicsAnalyzer.ClassifyReads` | Kraken k-mer / LCA classification of reads → per-read taxon, RTL score, Kraken2 C/Q confidence. |

## Profiling & abundance

| Tool | Method ID | Purpose |
|---|---|---|
| [`taxonomic_profile`](../../../../docs/mcp/tools/metagenomics/taxonomic_profile.md) | `MetagenomicsAnalyzer.GenerateTaxonomicProfile` | Aggregate per-read classifications → relative abundance per rank + species-level Shannon/Simpson; excludes unclassified from denominator. |
| [`differential_abundance`](../../../../docs/mcp/tools/metagenomics/differential_abundance.md) | `MetagenomicsAnalyzer.DifferentialAbundance` | Per-taxon differential abundance between two condition groups (Welch t-test, log2 fold change, raw and BH-adjusted p). |

## Diversity

| Tool | Method ID | Purpose |
|---|---|---|
| [`alpha_diversity`](../../../../docs/mcp/tools/metagenomics/alpha_diversity.md) | `MetagenomicsAnalyzer.CalculateAlphaDiversity` | Within-sample: Shannon, Simpson, inverse Simpson, Chao1, observed species, Pielou evenness. Accepts counts or fractions. |
| [`beta_diversity`](../../../../docs/mcp/tools/metagenomics/beta_diversity.md) | `MetagenomicsAnalyzer.CalculateBetaDiversity` | Between two samples: Bray-Curtis, Jaccard (presence/absence), shared/unique species; UniFrac (unweighted, weighted, normalized) with `treeNewick`, else null. |
| [`functional_diversity`](../../../../docs/mcp/tools/metagenomics/functional_diversity.md) | `MetagenomicsAnalyzer.CalculateFunctionalDiversity` | Functional richness + Shannon functional diversity over predicted functions. |

## Function & resistance

| Tool | Method ID | Purpose |
|---|---|---|
| [`predict_functions`](../../../../docs/mcp/tools/metagenomics/predict_functions.md) | `MetagenomicsAnalyzer.PredictFunctions` | Function / pathway / KO / COG transfer: motif containment or `referenceProteins` alignment search. |
| [`find_resistance_genes`](../../../../docs/mcp/tools/metagenomics/find_resistance_genes.md) | `MetagenomicsAnalyzer.FindResistanceGenes` | Antibiotic resistance: exact motifs, ResFinder gene search (`referenceGenes`) or RGI protein homolog model (`proteinModels`). |
| [`find_resistance_genes_in_contigs`](../../../../docs/mcp/tools/metagenomics/find_resistance_genes_in_contigs.md) | `MetagenomicsAnalyzer.FindResistanceGenesInContigs` | RGI 6.0.8 contig input: Prodigal ORF calling, protein homolog / variant / overexpression and rRNA models, nudges. |
| [`find_resistance_genes_in_reads`](../../../../docs/mcp/tools/metagenomics/find_resistance_genes_in_reads.md) | `MetagenomicsAnalyzer.FindResistanceGenesInReads` | ResFinder 4.7.3 read input (KMA 1.4.14 `-ifq` / `-ipe`, optional `--nanopore`). |
| [`find_point_mutations`](../../../../docs/mcp/tools/metagenomics/find_point_mutations.md) | `MetagenomicsAnalyzer.FindPointMutations` | ResFinder PointFinder: known chromosomal point mutations of a species from assembled sequences. |
| [`find_point_mutations_in_reads`](../../../../docs/mcp/tools/metagenomics/find_point_mutations_in_reads.md) | `MetagenomicsAnalyzer.FindPointMutationsInReads` | PointFinder on reads (KMA mapping of the species point-mutation database). |
| [`find_amr_elements`](../../../../docs/mcp/tools/metagenomics/find_amr_elements.md) | `MetagenomicsAnalyzer.FindAmrElements` | NCBI AMRFinderPlus 4.2: proteins and/or contigs against an AMRFinderPlus database; with `organism` also point mutations (POINTP / POINTX / POINTN), susceptible alleles, suppression and (Escherichia, `plus`) StxTyper. |

## Binning

| Tool | Method ID | Purpose |
|---|---|---|
| [`bin_contigs`](../../../../docs/mcp/tools/metagenomics/bin_contigs.md) | `MetagenomicsAnalyzer.BinContigs` | Bin contigs into MAGs with MetaBAT 2; lists unbinned contigs; completeness/contamination null. Not guarded; marker-gene QC is META-BIN-001. |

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
| [`select_phylogenetic_markers`](../../../../docs/mcp/tools/metagenomics/select_phylogenetic_markers.md) | `PanGenomeAnalyzer.SelectPhylogeneticMarkers` | Select single-copy core clusters as phylogenetic markers. |
| [`fit_heaps_law`](../../../../docs/mcp/tools/metagenomics/fit_heaps_law.md) | `PanGenomeAnalyzer.FitHeapsLaw` | Fit Heaps' law to the pan-genome new-gene-discovery curve (open vs closed pan-genome). |
| [`fit_core_new_gene_decay`](../../../../docs/mcp/tools/metagenomics/fit_core_new_gene_decay.md) | `PanGenomeAnalyzer.FitExponentialDecay` | Tettelin 2005 exponential fits of core genome and new genes. |
| [`chao_pan_genome_size`](../../../../docs/mcp/tools/metagenomics/chao_pan_genome_size.md) | `PanGenomeAnalyzer.EstimatePanGenomeSizeChao` | Chao lower bound of the pan-genome size. |
| [`binomial_mixture_estimate`](../../../../docs/mcp/tools/metagenomics/binomial_mixture_estimate.md) | `PanGenomeAnalyzer.EstimateBinomialMixture` | Binomial mixture pan-/core-genome size estimates. |

> For pairwise/MSA alignment of markers use **`bio-alignment`**; for phylogenetic tree building from
> selected markers use **`bio-phylo-popgen`**. This skill owns the metagenomics/community subset above.
