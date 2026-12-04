using SourceCa = Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;
using SourceGa = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Mcp.Chromosome.Models;

#region Input DTOs

/// <summary>
/// Named DNA/RNA sequence (id + sequence). Replaces value-tuple inputs.
/// </summary>
public record NamedSequence(string Id, string Sequence);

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

public record PloidyResult(int PloidyLevel, double Confidence);

public record TelomereLengthEstimate(double TelomereLength);

public record HeterochromatinRegion(int Start, int End, string Type);

public record HeterochromatinRegionsResult(IReadOnlyList<HeterochromatinRegion> Items);

public record SyntenyBlocksResult(IReadOnlyList<SourceCa.SyntenyBlock> Items);

public record CytogeneticBandsResult(IReadOnlyList<SourceCa.CytogeneticBand> Items);

public record RearrangementsResult(IReadOnlyList<SourceCa.ChromosomalRearrangement> Items);

public record CopyNumberStatesResult(IReadOnlyList<SourceCa.CopyNumberState> Items);

public record WholeChromosomeAneuploidy(string Chromosome, int CopyNumber, string Type);

public record WholeChromosomeAneuploidiesResult(IReadOnlyList<WholeChromosomeAneuploidy> Items);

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
public record NucmerAlignmentsResult(IReadOnlyList<Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.NucmerAlignment> Items);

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
