using SourceCa = Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;
using SourceGa = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Mcp.Chromosome.Models;

#region Input DTOs

/// <summary>
/// Named DNA/RNA sequence (id + sequence). Replaces value-tuple inputs.
/// </summary>
public record NamedSequence(string Id, string Sequence);

/// <summary>One reference genome of <c>evaluate_assembly_metaquast</c>.</summary>
public record MetaReference(string Name, IReadOnlyList<NamedSequence> Sequences);

/// <summary>One external splice-site score of miniprot's <c>--spsc</c> file: contig name, 0-based position, strand, type D (donor) or A (acceptor), score.</summary>
public record SpliceSiteScore(string Contig, long Position, string Strand, string Type, int Score);

/// <summary>
/// Chromosome descriptor used for karyotype analysis.
/// </summary>
public record ChromosomeInput(string Name, long Length, bool IsSexChromosome);

/// <summary>
/// Ortholog gene pair between two species used for synteny block detection.
/// </summary>
public record OrthologPair(
    string Chr1, int Start1, int End1, string Gene1,
    string Chr2, int Start2, int End2, string Gene2);

/// <summary>
/// Read-depth sample at a single chromosome position.
/// </summary>
public record DepthSample(string Chromosome, int Position, double Depth);

/// <summary>
/// K-mer with its observed count from a k-mer spectrum.
/// </summary>
public record KmerCount(string Kmer, int Count);

#endregion

#region Output DTOs (wrappers for tuples / scalars / nested-tuple records)

public record PloidyResult(int PloidyLevel, double? UnroundedPloidy);

public record TelomereLengthEstimate(double TelomereLength);

public record HeterochromatinRegion(int Start, int End, string Type, int RepeatLength);

public record HeterochromatinRegionsResult(IReadOnlyList<HeterochromatinRegion> Items);

public record SyntenyBlocksResult(IReadOnlyList<SourceCa.SyntenyBlock> Items);

public record CytogeneticBandsResult(IReadOnlyList<SourceCa.CytogeneticBand> Items);

public record RearrangementsResult(IReadOnlyList<SourceCa.ChromosomalRearrangement> Items);

public record CopyNumberStatesResult(IReadOnlyList<SourceCa.CopyNumberState> Items);

public record WholeChromosomeAneuploidy(string Chromosome, int CopyNumber, string Type);

public record WholeChromosomeAneuploidiesResult(IReadOnlyList<WholeChromosomeAneuploidy> Items);

public record CentromereInterval(int Start, int End);

public record ArmLevelAneuploidiesResult(IReadOnlyList<SourceCa.ArmLevelAneuploidy> Items);

public record ArmRatioResult(double ArmRatio);

public record ChromosomeClassification(string Classification);

public record CellDivisionsEstimate(double CellDivisions);

public record NxStatisticsListResult(IReadOnlyList<SourceGa.NxStatistics> Items);

public record AuNResult(double AuN);

public record GapsResult(IReadOnlyList<SourceGa.GapInfo> Items);

public record GapDistributionResult(
    int Count,
    double MeanLength,
    double MedianLength,
    int MaxLength,
    IReadOnlyDictionary<string, int> AgpComponentTypeCounts);

/// <summary>
/// Contig entry inside a scaffold (replaces value-tuple in source ScaffoldStructure).
/// </summary>
public record ScaffoldContig(string ContigId, int Start, int End);

/// <summary>
/// Scaffold structure with named contigs (MCP-serializable variant of source ScaffoldStructure).
/// </summary>
public record ScaffoldStructureItem(
    string ScaffoldId,
    IReadOnlyList<ScaffoldContig> Contigs,
    IReadOnlyList<SourceGa.GapInfo> Gaps,
    int TotalLength,
    int ContigLength,
    int GapLength);

public record ScaffoldStructuresResult(IReadOnlyList<ScaffoldStructureItem> Items);

public record NamedSequencesResult(IReadOnlyList<NamedSequence> Items);

/// <summary>
/// Result of <c>estimate_completeness_from_kmers</c> (GenomeAssemblyAnalyzer.KmerCompletenessEstimate).
/// Assembly fields are null without an assembly; <see cref="QualityValue"/> is null when unbounded
/// (no assembly-only k-mers) or undefined (no assembly k-mers).
/// </summary>
public record KmerCompletenessResult(
    double? Completeness,
    double ErrorRate,
    long EstimatedGenomeSize,
    int K,
    int SolidThreshold,
    int PeakCoverage,
    long TotalKmers,
    long ErrorKmers,
    long SolidKmers,
    long? AssemblySolidKmers,
    long? AssemblyKmers,
    long? AssemblyOnlyKmers,
    double? AssemblyErrorRate,
    double? QualityValue);

public record RepetitiveRegion(string SequenceId, int Start, int End, int Copies);

public record MarkerHitsResult(IReadOnlyList<SourceGa.MarkerHit> Items);

public record RepetitiveRegionsResult(IReadOnlyList<RepetitiveRegion> Items);

public record TandemRepeat(
    string SequenceId,
    int Start,
    int End,
    string Unit,
    double Copies,
    double Purity);

public record TandemRepeatsResult(IReadOnlyList<TandemRepeat> Items);

public record RepeatContentResult(
    long TotalRepeatLength,
    double RepeatPercentage,
    IReadOnlyDictionary<string, long> RepeatClassLengths);

public record SyntenicBlockItem(
    string Seq1,
    int Start1,
    int End1,
    string Seq2,
    int Start2,
    int End2,
    bool IsInverted);

public record SyntenicBlocksResult(IReadOnlyList<SyntenicBlockItem> Items);

// ===== WP24 (A13-3/A13-4): nucmer anchor extension + delta-filter =====
public record NucmerAlignmentsResult(IReadOnlyList<Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.NucmerAlignment> Items, string? Sam = null,
    IReadOnlyList<Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.NucmerAnchor>? Anchors = null);

public record LocalQualityWindow(
    string SequenceId,
    int Position,
    int WindowSize,
    double GcContent,
    int NCount,
    double Complexity);

public record LocalQualityResult(IReadOnlyList<LocalQualityWindow> Items);

public record SuspiciousRegion(
    string SequenceId,
    int Start,
    int End,
    string Reason,
    double MaxGcDeviation,
    double MaxNFraction,
    double MaxDustScore);

public record SuspiciousRegionsResult(IReadOnlyList<SuspiciousRegion> Items);

public record LengthDistributionResult(IReadOnlyDictionary<string, int> Distribution);

#endregion

// ---- GenomeScope 2.0 k-mer spectrum fit (B10 R1-WP23, A11-4) ----
public record KmerHistogramBin(int Coverage, long Frequency);

public record GenomeScopeFitResult(
    int Ploidy, int K, double Repetitiveness, IReadOnlyList<double> Heterozygosities, double Heterozygosity,
    double KmerCoverage, double KmerCoverageStdErr, double Bias, double ModelLength, double GenomeSize,
    double RepeatLength, double UniqueLength, double RepeatFraction, double ErrorRate, double ErrorKmers,
    double TotalKmers, double Deviance, int Round, int Topology = 0);

// ---- Spliced protein-to-genome alignment (B10 R1-WP23, A11-3b) ----
public record SplicedProteinHitsResult(IReadOnlyList<SourceGa.SplicedProteinHit> Items);

/// <summary>One region of <c>map_miniprot_protein</c>; contig coordinates are forward, 0-based, end exclusive.</summary>
public record MiniprotRegionItem(string SequenceId, char Strand, long Start, long End, int ProteinStart, int ProteinEnd, int ChainScore,
    int UngappedChainScore, int AnchorCount, int Parent, int SubCount, bool WindowAligned, long WindowStart, long WindowEnd);

/// <summary>Result of <c>map_miniprot_protein</c>.</summary>
public record MiniprotMappingResult(long BlockCount, long KmerBlockPairs, int QuerySketchSize, int MaxOccurrence, int AnchorCount, int PreChainedAnchorCount,
    int ChainCount, IReadOnlyList<MiniprotRegionItem> Regions);

// ---- R3-WP4b (A20-19): tools for public APIs without one ----
public record DeltaTextResult(string Delta);

// ===== R4-WP11c: promer (protein MUMmer) =====
public record PromerAlignmentsResult(IReadOnlyList<Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.PromerAlignment> Items, string Delta);

public record PromerClustersResult(IReadOnlyList<Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.PromerCluster> Items, string ClusterText);

public record PromerAnchorsResult(IReadOnlyList<Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.PromerAnchor> Items);

public record PromerPreproResult(string Text);

public record OrfSegmentItem(string ContigId, int Start, int End, string Strand, int Frame, string Protein, string TargetName);

public record OrfSegmentsResult(IReadOnlyList<OrfSegmentItem> Items);

public record WindowExon(int NucStart, int NucEnd, int ResidueStart, int ResidueEnd);

public record WindowIntron(int Start, int End);

public record SplicedWindowResult(
    bool Aligned, int Score, int NucStart, int NucEnd, int ResidueStart, int ResidueEnd, int Identities, int Frameshifts,
    IReadOnlyList<WindowExon> Exons, IReadOnlyList<WindowIntron> Introns,
    int StopCodons = 0, int DistStop = -1, bool HasTerminalStop = false, IReadOnlyList<int>? ExonStopCodons = null);

public record HmmerDomainRowInput(
    string TargetName, int TargetLength, int QueryLength, double SequenceScore, int HmmFrom, int HmmTo, int EnvFrom, int EnvTo);

public record ProfileDomainRowsInput(
    string Id, double ScoreCutoff, double MeanLength, double Sigma, IReadOnlyList<HmmerDomainRowInput> Rows);

public record ProfileCallItem(string ProfileId, string Class, IReadOnlyList<string> GeneIds, double? BestScore);

public record ProfileClassificationResult(SourceGa.CompletenessResult Summary, IReadOnlyList<ProfileCallItem> Calls);

/// <summary><c>assess_busco_genome_completeness</c>: a Missing BUSCO has no score (<c>bestScore</c> null; JSON has no NaN).</summary>
public record BuscoGenomeResult(
    SourceGa.CompletenessResult Summary, IReadOnlyList<ProfileCallItem> Calls, IReadOnlyList<SourceGa.BuscoMiniprotGene> Genes,
    double StopCodonPercent, double? AverageIdentity);

public record MixtureCoefficientsResult(bool IsZeroModel, IReadOnlyList<double> Coefficients);

public record AgpTextResult(string Agp, int Objects);

public record WindowMaskerCountsResult(
    string Format, int UnitSize, int TLow, int TExtend, int TThreshold, int THigh, int UnitCount, string? Text, string? Base64);

public record ReferenceAlignmentsResult(IReadOnlyList<SourceGa.ReferenceAlignment> Items);

/// <summary>show_snps_assemblies result: the typed show-snps records and the show-snps text (flags as requested).</summary>
public record ShowSnpsResult(IReadOnlyList<SourceGa.SnpRecord> Snps, string Text);

public record BuscoScoreCutoff(string Id, double Score);

public record BuscoScoreCutoffsResult(IReadOnlyList<BuscoScoreCutoff> Items);

public record BuscoLengthCutoff(string Id, double MeanLength, double Sigma);

public record BuscoLengthCutoffsResult(IReadOnlyList<BuscoLengthCutoff> Items);

public record AgpComponentTypeResult(string ComponentType, bool UnknownSize);

// ===== R7-WP3: show-coords / show-aligns =====
public record ShowCoordsRowItem(long ReferenceStart, long ReferenceEnd, long QueryStart, long QueryEnd, long ReferenceSpan, long QuerySpan,
    float Identity, float Similarity, float Stop, long ReferenceLength, long QueryLength, float ReferenceCoverage, float QueryCoverage,
    int ReferenceFrame, int QueryFrame, string Reference, string Query, string Tags);

/// <summary>Result of <c>show_coords</c>: the stdout text, the printed rows in order and the stderr warnings.</summary>
public record ShowCoordsToolResult(string Text, IReadOnlyList<ShowCoordsRowItem> Rows, IReadOnlyList<string> Warnings);

/// <summary>Result of <c>show_aligns</c>: the stdout text and the stderr warnings.</summary>
public record ShowAlignsToolResult(string Text, IReadOnlyList<string> Warnings);

// ===== R20b: show-tiling =====
/// <summary>Result of <c>show_tiling</c>: stdout text, the placed contigs in output order and the contents of the <c>-t</c> / <c>-u</c> / <c>-p</c> files.</summary>
public record ShowTilingToolResult(string Text, IReadOnlyList<SourceGa.ShowTilingTile> Tiles, string ContigList, string Unusable, string? PseudoMolecule);
