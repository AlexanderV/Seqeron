using System.Text.Json.Serialization;

namespace Seqeron.Mcp.Metagenomics.Tools;

// =====================================================================
// Shared input DTOs
// =====================================================================

/// <summary>Input read for taxonomic classification (<c>Mate2</c>: second mate of a paired-end read).</summary>
public record ReadInput(string Id, string Sequence, string? Mate2 = null);

/// <summary>Canonical-k-mer → taxon-id mapping entry (flattened from a dictionary).</summary>
public record KmerDatabaseEntry(string Kmer, int TaxonId);

/// <summary>Reference genome (taxon id + nucleotide sequence) for k-mer DB construction.</summary>
public record ReferenceGenomeInput(int TaxonId, string Sequence);

/// <summary>One taxonomy-tree node (NCBI-style). The root is self-parented (ParentId == Id).</summary>
public record TaxonNodeInput(int Id, string Name, string Rank, int ParentId);

/// <summary>Single (species/taxon → fractional abundance) entry.</summary>
public record AbundanceItem(string Name, double Fraction);

/// <summary>One sample's abundance vector for differential-abundance analysis.</summary>
public record AbundanceSample(IReadOnlyList<AbundanceItem> Items);

/// <summary>Contig with coverage for genome binning.</summary>
public record ContigInput(
    string ContigId,
    string Sequence,
    double? Coverage = null,
    IReadOnlyList<double>? Depths = null,
    IReadOnlyList<double>? DepthVariances = null);

/// <summary>Contig id and sequence (cut_up_contigs).</summary>
public record ContigSequenceInput(string ContigId, string Sequence);

/// <summary>Result of cut_up_contigs.</summary>
public record CutUpContigsResult(
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.ContigChunk> Items, string Bed);

/// <summary>Cluster of one contig or contig part (a line of CONCOCT's clustering_gt&lt;L&gt;.csv).</summary>
public record ContigClusterInput(string ContigId, int ClusterId);

/// <summary>Result of merge_cutup_clustering.</summary>
public record MergeCutupClusteringResult(
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.ConcoctAssignment> Items,
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.CutupClusterConflict> Conflicts);

/// <summary>Predicted protein for functional annotation.</summary>
public record ProteinInput(string GeneId, string ProteinSequence);

/// <summary>Function-database entry (motif → function/pathway/KO, optional COG category).</summary>
public record FunctionDatabaseEntry(string Motif, string Function, string Pathway, string Ko, string? CogCategory = null);

/// <summary>Gene (id + nucleotide sequence) used as input by several tools.</summary>
public record GeneInput(string GeneId, string Sequence);

/// <summary>Resistance-gene database entry (motif → name/antibiotic class).</summary>
public record ResistanceDatabaseEntry(string Motif, string Name, string AntibioticClass);

/// <summary>Reference resistance gene (nucleotide) for the ResFinder-style search.</summary>
public record ReferenceGeneEntry(string GeneId, string Sequence, string Name, string AntibioticClass);

/// <summary>Genome (id + ordered list of genes) for pan-genome tools.</summary>
public record GenomeInput(string GenomeId, IReadOnlyList<GeneInput> Genes);

// =====================================================================
// MetagenomicsAnalyzer result DTOs
// =====================================================================

/// <summary>Result of classify_reads.</summary>
public record ClassifyReadsResult(
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.TaxonomicClassification> Items);

/// <summary>Result of build_kmer_database.</summary>
public record BuildKmerDatabaseResult(IReadOnlyList<KmerDatabaseEntry> Entries, int Count);

/// <summary>Result of taxonomic_profile (dictionaries flattened to lists).</summary>
public record TaxonomicProfileResult(
    IReadOnlyList<AbundanceItem> KingdomAbundance,
    IReadOnlyList<AbundanceItem> PhylumAbundance,
    IReadOnlyList<AbundanceItem> GenusAbundance,
    IReadOnlyList<AbundanceItem> SpeciesAbundance,
    double ShannonDiversity,
    double SimpsonDiversity,
    int TotalReads,
    int ClassifiedReads,
    IReadOnlyList<AbundanceItem> ClassAbundance,
    IReadOnlyList<AbundanceItem> OrderAbundance,
    IReadOnlyList<AbundanceItem> FamilyAbundance,
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.CladeAbundance> Clades);

/// <summary>Result of bin_contigs.</summary>
public record BinContigsResult(
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.GenomeBin> Items,
    IReadOnlyList<string> Unbinned,
    IReadOnlyList<string> TooShort,
    IReadOnlyList<string> LowDepth,
    IReadOnlyList<MaxBinBinSummary>? MaxBinBins = null);

/// <summary>MaxBin values of one bin of bin_contigs (algorithm maxbin2).</summary>
public record MaxBinBinSummary(
    string BinId, IReadOnlyList<double> Abundance, double MarkerCompleteness, long GenomeSize, double GcPercent);

/// <summary>Result of predict_functions.</summary>
public record PredictFunctionsResult(
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.FunctionalAnnotation> Items);

/// <summary>Pathway-occurrence count item used by functional_diversity.</summary>
public record PathwayCountItem(string Pathway, int Count);

/// <summary>Result of functional_diversity.</summary>
public record FunctionalDiversityResult(
    double FunctionalRichness,
    double FunctionalDiversity,
    IReadOnlyList<PathwayCountItem> PathwayCounts);

/// <summary>CARD detection model for find_resistance_genes: <c>ModelType</c> is protein_homolog, protein_variant,
/// protein_overexpression or rrna_gene_variant; <c>Snps</c> are the curated mutations (e.g. S83L).</summary>
public record RgiModelEntry(
    string ModelType,
    string Id,
    string Sequence,
    string Name,
    string AntibioticClass,
    double BitScoreCutoff,
    IReadOnlyList<string>? Snps = null,
    string? DnaSequence = null,
    bool IsPartial = false);

/// <summary>One resistance-gene hit. <c>Coverage</c> and coordinates are set by the referenceGenes and
/// proteinModels / rgiModels searches; <c>Category</c>, <c>BitScore</c> and <c>EValue</c> by proteinModels and rgiModels;
/// <c>ModelType</c>, <c>Mutation</c> and <c>Nudged</c> by rgiModels.</summary>
public record ResistanceGeneItem(
    string GeneId,
    string ResistanceGene,
    string AntibioticClass,
    double Identity,
    double? Coverage = null,
    int? QueryStart = null,
    int? QueryEnd = null,
    int? ReferenceStart = null,
    int? ReferenceEnd = null,
    bool? ReverseStrand = null,
    string? ReferenceId = null,
    string? Category = null,
    double? BitScore = null,
    double? EValue = null,
    string? ModelType = null,
    string? Mutation = null,
    bool? Nudged = null);

/// <summary>One open reading frame reported by find_resistance_genes_in_contigs (1-based inclusive contig
/// coordinates; <c>Partial</c> = Prodigal's left/right end flags).</summary>
public record ContigOrfItem(
    string OrfId, string ContigId, int Start, int End, string Strand, string Partial, string ProteinSequence);

/// <summary>One hit of find_resistance_genes_in_contigs. <c>Hit.GeneId</c> is the ORF id (protein models) or the contig
/// id (rRNA models); the other fields are RGI's contig columns (null for rRNA hits).</summary>
public record ContigResistanceHit(
    ResistanceGeneItem Hit,
    string ContigId,
    int? Start = null,
    int? End = null,
    string? Strand = null,
    string? Note = null,
    int? PossibleStart = null,
    int? PossibleEnd = null,
    string? PossibleProteinSequence = null,
    string? MissedBases = null);

/// <summary>Result of find_resistance_genes_in_contigs.</summary>
public record FindResistanceGenesInContigsResult(
    bool Metagenomic, IReadOnlyList<ContigOrfItem> Orfs, IReadOnlyList<ContigResistanceHit> Hits);

/// <summary>Result of find_resistance_genes.</summary>
public record FindResistanceGenesResult(IReadOnlyList<ResistanceGeneItem> Items);

/// <summary>
/// One taxon's differential-abundance result (Welch t-test). <c>FoldChange</c> is log2(mean2/mean1) and is written as
/// the string "Infinity" / "-Infinity" for a taxon absent from condition 1 / condition 2.
/// </summary>
public record DifferentialAbundanceItem(
    string Taxon,
    [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] double FoldChange,
    double PValue,
    bool Significant,
    double AdjustedPValue);

/// <summary>Result of differential_abundance.</summary>
public record DifferentialAbundanceResult(IReadOnlyList<DifferentialAbundanceItem> Items);

/// <summary>One taxon of an ALDEx2 analysis. The effect and its interval are written as "Infinity" / "-Infinity" when
/// the within-condition difference is 0.</summary>
public record Aldex2Item(
    string Taxon,
    double MedianClr,
    double MedianClrCondition1,
    double MedianClrCondition2,
    double DifferenceBetween,
    double DifferenceWithin,
    [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] double Effect,
    [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] double EffectLow,
    [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] double EffectHigh,
    double Overlap,
    double WelchPValue,
    double WelchAdjustedPValue,
    double WilcoxonPValue,
    double WilcoxonAdjustedPValue);

/// <summary>Result of differential_abundance_aldex2.</summary>
public record Aldex2Result(IReadOnlyList<Aldex2Item> Items);

/// <summary>One pathway (id + member genes) for find_pathway_enrichment.</summary>
public record PathwayInput(string PathwayId, IReadOnlyList<string> Genes);

/// <summary>One pathway's enrichment; <c>QValue</c> is null when pi0 cannot be estimated.</summary>
public record PathwayEnrichmentItem(
    string Pathway,
    int Overlap,
    int PathwaySize,
    int QuerySize,
    int BackgroundSize,
    double PValue,
    double AdjustedPValue,
    double? QValue);

/// <summary>Result of find_pathway_enrichment.</summary>
public record PathwayEnrichmentResult(IReadOnlyList<PathwayEnrichmentItem> Items);

/// <summary>One gene of the universe with its length (null when unknown).</summary>
public record GeneLengthInput(string Gene, double? Length = null);

/// <summary>One pathway's GOseq enrichment; <c>PValue</c> is goseq's over_represented_pvalue.</summary>
public record LengthBiasedEnrichmentItem(
    string Pathway,
    int Overlap,
    int PathwaySize,
    int QuerySize,
    int BackgroundSize,
    double PValue,
    double UnderRepresentedPValue,
    double AdjustedPValue);

/// <summary>Result of find_length_biased_pathway_enrichment.</summary>
public record LengthBiasedEnrichmentResult(IReadOnlyList<LengthBiasedEnrichmentItem> Items);

/// <summary>Result of find_significant_taxa.</summary>
public record FindSignificantTaxaResult(
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.SignificantTaxon> Items);

/// <summary>Result of build_bracken_distribution.</summary>
public record BrackenDistributionResult(
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.BrackenKmerDistributionEntry> Items);

/// <summary>Reads assigned directly to a taxon.</summary>
public record TaxonReadCount(int TaxonId, long Reads);

/// <summary>Copy number of one marker.</summary>
public record MarkerCountItem(string MarkerId, int Count);

/// <summary>Copies of one marker; <c>GeneIds</c> are the genes carrying them (gene-based search only).</summary>
public record MarkerCopiesItem(string MarkerId, int Copies, IReadOnlyList<string>? GeneIds = null);

/// <summary>Result of estimate_bin_quality.</summary>
public record BinQualityResult(
    double Completeness,
    double Contamination,
    double? StrainHeterogeneity,
    int MarkerSetCount,
    int MarkerCount,
    int MarkersPresent,
    IReadOnlyList<MarkerCopiesItem> Markers);

/// <summary>One tetranucleotide z-score.</summary>
public record TetranucleotideZScoreItem(string Tetranucleotide, double ZScore);

/// <summary>Result of tetranucleotide_zscores.</summary>
public record TetranucleotideZScoresResult(IReadOnlyList<TetranucleotideZScoreItem> Items);

/// <summary>Result of tetranucleotide_correlation.</summary>
public record TetranucleotideCorrelationResult(double? Correlation);

// =====================================================================
// PanGenomeAnalyzer result DTOs
// =====================================================================

/// <summary>(genome → its gene ids) mapping entry.</summary>
public record GenomeToGenesItem(string GenomeId, IReadOnlyList<string> GeneIds);

/// <summary>Pan-genome statistics (enum serialized as string).</summary>
public record PanGenomeStatisticsDto(
    int TotalGenomes,
    int TotalGenes,
    int CoreGeneCount,
    int AccessoryGeneCount,
    int UniqueGeneCount,
    double CoreFraction,
    double GenomeFluidity,
    string Type);

/// <summary>Result of construct_pangenome (with dictionaries flattened).</summary>
public record PanGenomeResultDto(
    IReadOnlyList<string> CoreGenes,
    IReadOnlyList<string> AccessoryGenes,
    IReadOnlyList<string> UniqueGenes,
    IReadOnlyList<GenomeToGenesItem> GenomeToGenes,
    PanGenomeStatisticsDto Statistics);

/// <summary>Result of cluster_genes.</summary>
public record ClusterGenesResult(
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.PanGenomeAnalyzer.GeneCluster> Items);

/// <summary>One (cluster → present?) entry within a presence/absence row.</summary>
public record GenePresenceItem(string ClusterId, bool Present);

/// <summary>One row of the presence/absence matrix (per genome).</summary>
public record GenePresenceRowDto(
    string GenomeId,
    IReadOnlyList<GenePresenceItem> GenePresence,
    int TotalGenes,
    int PresentGenes);

/// <summary>Result of gene_presence_absence_matrix.</summary>
public record PresenceAbsenceMatrixResult(IReadOnlyList<GenePresenceRowDto> Items);

/// <summary>Result of fit_heaps_law (Func predictor field dropped). Heaps' law decay
/// model n(N) = Intercept · N^(-Alpha); IsOpen is true when Alpha &lt; 1 (Tettelin 2008).</summary>
public record HeapsLawFitDto(double Intercept, double Alpha, bool IsOpen);

/// <summary>One exponential decay fit F(n) = Amplitude·exp(−n/DecayConstant) + Asymptote
/// (Tettelin 2005); a value that is not defined is null.</summary>
public record ExponentialDecayFitDto(
    double? Amplitude,
    double? DecayConstant,
    double? Asymptote,
    double? AmplitudeStandardError,
    double? DecayConstantStandardError,
    double? AsymptoteStandardError,
    double? RSquared,
    bool Converged,
    int FirstGenomeCount,
    IReadOnlyList<double> MeanCurve);

/// <summary>Result of fit_core_new_gene_decay.</summary>
public record ExponentialDecayModelDto(ExponentialDecayFitDto CoreGenes, ExponentialDecayFitDto NewGenes);

/// <summary>Result of chao_pan_genome_size.</summary>
public record ChaoPanGenomeSizeResult(int PanGenomeSize);

public record GenomeFluidityDto(double Fluidity, double? Variance, double? StandardError, int GenomeCount);

public record PanGenomePowerLawDto(
    double? Kappa, double? Gamma, double? KappaStandardError, double? GammaStandardError, double? RSquared,
    bool IsOpen, bool Converged, IReadOnlyList<double> MedianCurve);

/// <summary>Result of binomial_mixture_estimate.</summary>
public record BinomialMixtureResultDto(
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.PanGenomeAnalyzer.BinomialMixtureModel> Models,
    global::Seqeron.Genomics.Metagenomics.PanGenomeAnalyzer.BinomialMixtureModel Best);

/// <summary>Result of core_gene_clusters.</summary>
public record CoreGeneClustersResult(
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.PanGenomeAnalyzer.GeneCluster> Items);

/// <summary>One genome's row of the core genome alignment.</summary>
public record GenomeAlignmentRow(string GenomeId, string Alignment);

/// <summary>
/// Result of core_genome_alignment (concatenated alignment): the row of the requested genome, or (no genome id)
/// an empty <c>Result</c> and the rows of all genomes.
/// </summary>
public record CoreGenomeAlignmentResult(string Result, IReadOnlyList<GenomeAlignmentRow>? Rows = null);

/// <summary>One presence/absence row given to the pan-genome estimators.</summary>
public record PresenceAbsenceRowInput(string GenomeId, IReadOnlyList<GenePresenceItem> GenePresence);

/// <summary>Result of align_gene_sequences.</summary>
public record AlignGeneSequencesResult(IReadOnlyList<string> Aligned, int ParsimonyInformativeSites);

/// <summary>One accessory-cluster summary.</summary>
public record AccessoryGeneItem(
    string ClusterId,
    IReadOnlyList<string> GenomesWithGene,
    double Frequency);

/// <summary>Result of accessory_genes.</summary>
public record AccessoryGenesResult(IReadOnlyList<AccessoryGeneItem> Items);

/// <summary>Genes unique to a single genome.</summary>
public record GenomeSpecificGeneItem(string GenomeId, IReadOnlyList<string> UniqueGeneIds);

/// <summary>Result of find_genome_specific_genes.</summary>
public record GenomeSpecificGenesResult(IReadOnlyList<GenomeSpecificGeneItem> Items);

/// <summary>Result of select_phylogenetic_markers.</summary>
public record SelectPhylogeneticMarkersResult(
    IReadOnlyList<global::Seqeron.Genomics.Metagenomics.PanGenomeAnalyzer.GeneCluster> Items);

/// <summary>Beta diversity of two samples; a metric that is not defined or not computed is null.</summary>
public record BetaDiversityResult(
    string Sample1,
    string Sample2,
    double? BrayCurtis,
    double JaccardDistance,
    double? UniFracDistance,
    int SharedSpecies,
    int UniqueToSample1,
    int UniqueToSample2,
    double? WeightedUniFracDistance,
    double? NormalizedWeightedUniFracDistance);

/// <summary>Reference sequence file of one gene of a PointFinder species database (<c>&lt;gene&gt;.fsa</c>).</summary>
public record PointFinderGeneFasta(string Gene, string Fasta);

/// <summary>One species directory of a PointFinder database, as file contents: <c>genes.txt</c>, the mutation table
/// (<c>phenotypes.txt</c> or the legacy <c>resistens-overview.txt</c>), every <c>.fsa</c>, optional
/// <c>RNA_genes.txt</c> and ResFinder's <c>antibiotic_classes.txt</c>.</summary>
public record PointFinderDatabaseInput(
    string GenesTxt,
    string MutationTable,
    IReadOnlyList<PointFinderGeneFasta> GeneFasta,
    string? RnaGenesTxt = null,
    string? AntibioticClassesTxt = null,
    string TableFormat = "phenotypes");

/// <summary>A gene found on a contig by find_point_mutations (identity and coverage in percent, as ResFinder).</summary>
public record PointFinderRegionItem(
    string Gene, string ReferenceId, string ContigId, double Identity, double Coverage, int AlignmentLength,
    int ReferenceLength, int ReferenceStart, int ReferenceEnd, int ContigStart, int ContigEnd);

/// <summary>A sequence variation of a found gene. <c>Known</c>: listed in the phenotype table.</summary>
public record PointFinderVariantItem(
    string Gene, string ReferenceId, string Name, string Type, int Position, int EndPosition, string ReferenceCodon,
    string VariantCodon, string Change, string? ReferenceAa, string? VariantAa, bool Known);

/// <summary>Resistance call for one antibiotic of the database.</summary>
public record PointFinderPhenotypeItem(
    string Antibiotic, IReadOnlyList<string> Classes, bool Resistant, IReadOnlyList<string> Variants,
    IReadOnlyList<string> Pmids);

/// <summary>Result of find_point_mutations; <c>Results</c> and <c>Table</c> are ResFinder's
/// <c>PointFinder_results.txt</c> and <c>PointFinder_table.txt</c>.</summary>
public record FindPointMutationsResult(
    IReadOnlyList<PointFinderRegionItem> Regions,
    IReadOnlyList<PointFinderVariantItem> Variants,
    IReadOnlyList<PointFinderPhenotypeItem> Phenotypes,
    string Results,
    string Table);

/// <summary>A sequencing read; qualities is the FASTQ quality line (omit for FASTA).</summary>
public record SequencingReadInput(string Sequence, string? Qualities = null);

/// <summary>An acquired resistance gene found in reads (identity and coverage 0-1, as find_resistance_genes).</summary>
public record ReadResistanceItem(
    string Gene, string AntibioticClass, string ReferenceId, double Identity, double Coverage, double Depth,
    int ReferenceLength, int ReferenceStart, int ReferenceEnd, int AlignmentLength, int Gaps, long Score, double QValue,
    double PValue, string Consensus);

/// <summary>Result of find_resistance_genes_in_reads.</summary>
public record FindResistanceGenesInReadsResult(IReadOnlyList<ReadResistanceItem> Hits);

/// <summary>A gene found in reads by find_point_mutations_in_reads (identity and coverage in percent).</summary>
public record PointFinderReadRegionItem(
    string Gene, string ReferenceId, double Identity, double Coverage, double Depth, int AlignmentLength,
    int ReferenceLength, int ReferenceStart, int ReferenceEnd);

/// <summary>Result of find_point_mutations_in_reads.</summary>
public record FindPointMutationsInReadsResult(
    IReadOnlyList<PointFinderReadRegionItem> Regions,
    IReadOnlyList<PointFinderVariantItem> Variants,
    IReadOnlyList<PointFinderPhenotypeItem> Phenotypes,
    string Results,
    string Table);

/// <summary>Result of find_amr_elements; <c>Report</c> is the tab-separated report of <c>amrfinder</c>, <c>MutationAllReport</c> the
/// <c>--mutation_all</c> table (null unless requested).</summary>
public record FindAmrElementsResult(IReadOnlyList<Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.AmrFinderHit> Hits, string Report,
    string? MutationAllReport = null, IReadOnlyList<string>? Organisms = null);

/// <summary>A DisinFinder database as file contents: the gene files (<c>&lt;name&gt;.fsa</c>), <c>phenotypes.txt</c>,
/// <c>disinfectant_classes.txt</c> and <c>config</c>.</summary>
public record DisinFinderDatabaseInput(
    IReadOnlyList<ResFinderDatabaseFasta> DatabaseFasta,
    string PhenotypesTxt,
    string ClassesTxt,
    string? ConfigTxt = null);

/// <summary>One gene file of a ResFinder database: its name without <c>.fsa</c> and its content.</summary>
public record ResFinderDatabaseFasta(string Database, string Fasta);

/// <summary>A ResFinder database (<c>resfinder_db</c>) as file contents.</summary>
public record ResFinderDatabaseInput(
    IReadOnlyList<ResFinderDatabaseFasta> DatabaseFasta,
    string PhenotypesTxt,
    string AntibioticClassesTxt,
    string? ConfigTxt = null,
    string? PhenotypePanelsTxt = null,
    DisinFinderDatabaseInput? Disinfectant = null);

/// <summary>A gene ResFinder found (identity and coverage in percent; contig positions 0 for read input).</summary>
public record ResFinderGeneItem(
    string Finder, string Database, string ReferenceId, string Gene, double Identity, double Coverage,
    int AlignmentLength, int ReferenceLength, int ReferenceStart, int ReferenceEnd, string? ContigId, int ContigStart,
    int ContigEnd, double? Depth, int? SplitLength);

/// <summary>Predicted phenotype for one antibiotic.</summary>
public record ResFinderPhenotypeItem(
    string Antibiotic, IReadOnlyList<string> Classes, bool Resistant, int Match, bool SpeciesRelevant,
    IReadOnlyList<string> Genes, IReadOnlyList<string> Variants);

/// <summary>The text files of the acquired or disinfectant search.</summary>
public record ResFinderFilesItem(
    string ResultsTab, string ResultsTable, string Results, string ResistanceGeneSequences, string HitInGenomeSequences);

/// <summary>Result of <c>run_resfinder</c> / <c>run_resfinder_on_reads</c>: genes, point mutations, phenotypes and
/// ResFinder's result files.</summary>
public record RunResFinderResult(
    IReadOnlyList<ResFinderGeneItem> Genes,
    IReadOnlyList<PointFinderVariantItem> Variants,
    IReadOnlyList<ResFinderPhenotypeItem> Phenotypes,
    string ResultSummary,
    string Json,
    string PhenotypeTable,
    string? SpeciesPhenotypeTable,
    ResFinderFilesItem? ResFinderFiles,
    ResFinderFilesItem? DisinFinderFiles,
    string? PointFinderResults,
    string? PointFinderTable);

/// <summary>The report files of <c>rgi bwt</c> (find_resistance_alleles_in_reads).</summary>
public record FindResistanceAllelesInReadsResult(
    string AlleleMappingData, string GeneMappingData, string AlleleMappingJson, string ReferenceMappingStats,
    string OverallMappingStats, string ArtifactsMappingStats, string? BaitsMappingStats);
