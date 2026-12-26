# Seqeron.Mcp.Metagenomics

MCP server — **Taxonomic classification, diversity, pan-genome and functional profiling.**

Exposes **45 tools** — the same validated `Seqeron.Genomics` algorithms as the C# API, callable over
MCP. Every tool carries an explicit JSON input/output schema and a Schema+Binding test, with a
per-tool doc under [`docs/mcp/tools/metagenomics/`](../../../../docs/mcp/tools/metagenomics). Rollout status:
[`docs/mcp/MCP_STATUS.md`](../../../../docs/mcp/MCP_STATUS.md).

## Run

```bash
dotnet run --project Seqeron.Mcp.Metagenomics
```

Register it in any MCP client as a stdio server (`command: dotnet`, `args: ["run","--project","Seqeron.Mcp.Metagenomics"]`). New to MCP? The [hub guide](../../../../docs/mcp/README.md) lists all 11 servers and how to wire them up.

## Tools (37)

| Tool | Description |
|------|-------------|
| `accessory_genes` | Summarise accessory clusters (present in >1 but not all genomes) with their genome membership and frequency = genomeCount / totalGenomes. |
| `alpha_diversity` | Compute Shannon, Simpson, inverse Simpson, Chao1 (Chao 1984), observed species, and Pielou's evenness for a sample's abundance vector. |
| `beta_diversity` | Compute Bray–Curtis and Jaccard distances plus shared/unique species counts between two samples; optional rooted Newick tree adds unweighted / weighted / normalized weighted UniFrac. |
| `bin_contigs` | Cluster contigs into metagenome-assembled genomes with MetaBAT 2, CONCOCT or MaxBin 2 (`algorithm`; MaxBin needs the marker-gene `markerDomtblout`, or `markerHmm` + `markerProteins`; per-contig depths or a `jgi_summarize_bam_contig_depths` file); lists unbinned / too-short / low-depth contigs; `kmerDatabase` + `taxonomy` fill `predictedTaxonomy` |
| `binomial_mixture_estimate` | Binomial mixture estimates of pan- and core-genome size (micropan binomixEstimate()). |
| `build_bracken_distribution` | Bracken k-mer distribution of a Kraken database (`bracken-build`). |
| `build_kmer_database` | Build a Kraken canonical-k-mer→taxon-id database from labeled reference sequences. |
| `chao_pan_genome_size` | Chao lower-bound estimate of the pan-genome size (micropan chao()). |
| `cut_up_contigs` | Cut contigs into `<contig>.concoct_part_<n>` parts with a BED file (CONCOCT `cut_up_fasta.py`). |
| `merge_cutup_clustering` | Merge the clustering of contig parts back to contigs by majority (CONCOCT `merge_cutup_clustering.py`). |
| `classify_reads` | Classify metagenomic reads with the Kraken k-mer/LCA algorithm against a canonical-k-mer→taxon-id database and a taxonomy tree. |
| `cluster_genes` | Cluster genes from multiple genomes into ortholog groups (CD-HIT greedy incremental clustering, CD-HIT global identity over its band alignment). |
| `align_gene_sequences` | Centre-star multiple alignment of gene / protein sequences with the parsimony-informative site count. |
| `construct_pangenome` | Construct a pan-genome (core/accessory/unique partition, genome fluidity, open-vs-closed classification per Tettelin 2005) from a set of… |
| `core_gene_clusters` | Filter gene clusters down to the core set: those with genomeCount / totalGenomes >= threshold (Roary: present in at least 99% of samples). |
| `core_genome_alignment` | Core genome alignment row of one genome: each supplied core cluster is aligned (centre-star, BLASTN scores), rows are concatenated in cluster order, absent genes are gaps and paralog clusters are left out (Roary). |
| `differential_abundance` | Welch's t-test for differential taxon abundance between two condition groups, with log2 fold change and Benjamini-Hochberg adjusted p-value; optional total-sum-scaling or CLR transform. |
| `differential_abundance_aldex2` | ALDEx2 compositional differential abundance from read counts (Dirichlet Monte-Carlo, log-ratios, Welch/Wilcoxon, effect sizes). |
| `estimate_bin_quality` | CheckM-style completeness, contamination and strain heterogeneity from bin proteins (bundled or caller-supplied marker HMMs) or marker copy numbers. |
| `estimate_bracken_abundance` | Bracken abundance re-estimation (`est_abundance.py`). |
| `find_amr_elements` | AMRFinderPlus (without `--organism`): blastp / tblastn / hmmsearch against a caller-supplied database, curated identity and coverage cut-offs, HMM trusted cut-offs, family hierarchy, frameshifts and fusions. |
| `find_genome_specific_genes` | For each genome, list the cluster ids that occur only in that genome (singleton accessory clusters). |
| `find_length_biased_pathway_enrichment` | GOseq pathway over-representation corrected for gene-length selection bias (Wallenius, resampling or hypergeometric). |
| `find_pathway_enrichment` | Hypergeometric pathway over-representation with `p.adjust` adjustment and Storey q-values. |
| `find_point_mutations` | PointFinder chromosomal point-mutation resistance (ResFinder 4.7.3): per-gene search, codon / nucleotide comparison, indels, premature stops, RNA genes, promoters, phenotypes and the unknown-mutation report, over one caller-supplied species database. |
| `find_point_mutations_in_reads` | The same PointFinder analysis directly from sequencing reads (ResFinder 4.7.3 read input: KMA 1.4.14 mapping, incl. `--nanopore`), over one caller-supplied species database. |
| `run_resfinder` | The whole ResFinder 4.7.3 analysis of assembled contigs: acquired (and DisinFinder) genes, optional PointFinder mutations, predicted phenotype per antibiotic, JSON result, phenotype tables and text files. |
| `run_resfinder_on_reads` | The same ResFinder 4.7.3 analysis directly from sequencing reads (KMA 1.4.14 mapping). |
| `find_resistance_alleles_in_reads` | CARD RGI on reads (`rgi bwt`): allele / gene mapping reports, from reads (KMA 1.4.14 or BWA-MEM 0.7.17 in process) or from a KMA / Bowtie2 / BWA SAM. |
| `find_resistance_genes_in_reads` | Acquired resistance genes directly from sequencing reads (ResFinder 4.7.3 read input: one KMA database per antibiotic class; depth, coverage, identity, consensus). |
| `find_resistance_genes` | Antibiotic-resistance search over one caller-supplied database: exact marker motifs, ResFinder acquired-gene nucleotide search (`referenceGenes`), or CARD RGI protein homolog model (`proteinModels`). |
| `find_resistance_genes_in_contigs` | CARD RGI on contigs: Prodigal ORF calling, protein models with the Strict-to-Perfect nudge, rRNA models. |
| `find_significant_taxa` | Per-taxon Mann-Whitney U test between two sample groups with Benjamini-Hochberg adjustment. |
| `fit_core_new_gene_decay` | Tettelin 2005 exponential decay fits of the core genome and of the new genes per genome. |
| `fit_heaps_law` | Fit Heaps' law n(N) = Intercept · N^(-Alpha) to the order-averaged new-gene-discovery curve (Tettelin 2008; |
| `genome_fluidity` | Genome fluidity with its jackknife variance (Kislyuk et al. 2011). |
| `fit_pan_genome_power_law` | Pan-genome size power law P(N) = κ·N^γ fitted to the median sizes (Tettelin et al. 2008). |
| `functional_diversity` | Compute functional richness, Shannon functional diversity, and per-pathway hit counts from a set of functional annotations. |
| `gene_presence_absence_matrix` | Build a per-genome gene presence/absence matrix against a list of gene clusters. |
| `mann_whitney_u` | Mann-Whitney U test of two samples (two-sided or one-sided), as SciPy. |
| `predict_functions` | Transfer function / pathway / KO / COG annotations by motif containment (`functionDatabase`) or by a `blastp` search with default settings (`referenceProteins`). |
| `select_phylogenetic_markers` | Pick phylogenetic markers: single-copy core clusters (present in all genomes with exactly one gene each) whose aligned members have >= 1 parsimony-informative site, ranked by descending parsimony-informative-site count, capped at maxMarkers. |
| `taxonomic_profile` | Aggregate per-read classifications into rank-wise abundances plus Shannon/Simpson diversity (computed at species level). |
| `tetranucleotide_correlation` | Pearson correlation of TETRA z-score signatures. |
| `tetranucleotide_zscores` | TETRA tetranucleotide z-scores of a DNA sequence. |
