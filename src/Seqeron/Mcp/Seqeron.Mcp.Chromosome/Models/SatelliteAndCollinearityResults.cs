using System.Text.Json.Serialization;
using SourceCa = Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Mcp.Chromosome.Models;

#region Input DTOs

/// <summary>Reference alpha-satellite consensus monomer. <c>BoxType</c>: A, B or None; <c>Family</c>: a suprachromosomal family name such as Sf1.</summary>
public record AlphaSatelliteReferenceInput(string Name, string Sequence, string BoxType, string Family = "Unknown");

/// <summary>Position of one monomer: 0-based start, exclusive end.</summary>
public record MonomerSpan(int Start, int End);

/// <summary>Start position of a gene.</summary>
public record GeneLocation(string Chromosome, int Start, string Gene);

/// <summary>Pair of homologous genes.</summary>
public record GenePair(string Gene1, string Gene2);

#endregion

#region Output DTOs

public record InterstitialTelomericRepeatsResult(IReadOnlyList<SourceCa.InterstitialTelomericRepeat> Items);

public record CentromereCandidatesResult(IReadOnlyList<SourceCa.CentromereCandidate> Items);

public record BinGcContentResult(
    [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] IReadOnlyList<double> GcContent);

/// <summary>Alpha-satellite monomer with its closest reference consensus.</summary>
public record AlphaSatelliteMonomerItem(
    int Start, int End, bool IsReverseStrand, string Reference, string BoxType, string Family, double Identity);

public record AlphaSatelliteMonomersResult(IReadOnlyList<AlphaSatelliteMonomerItem> Items);

public record AlphaSatelliteDetectionResult(
    bool IsAlphaSatellite,
    double PeriodicityScore,
    int BestPeriod,
    double AtContent,
    int CenpBBoxCount,
    int MonomerCount,
    double MonomerCoverage,
    [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] double MeanMonomerIdentity);

public record CenpBBoxesResult(IReadOnlyList<int> Forward, IReadOnlyList<int> Reverse);

public record HigherOrderRepeatDetectionResult(
    bool HasHigherOrderStructure,
    int MonomersPerUnit,
    int HorUnitLengthBp,
    int HorCopyNumber,
    int MonomerCount,
    [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] double MeanInterHorIdentity,
    [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] double MeanIntraHorIdentity,
    double PeriodSupport);

public record HigherOrderRepeatAnnotationResult(
    IReadOnlyList<AlphaSatelliteMonomerItem> Monomers,
    IReadOnlyList<int> MonomerTypes,
    [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] double TypeSimilarityPercent,
    IReadOnlyList<SourceCa.HigherOrderRepeat> Repeats);

public record HigherOrderRepeatCopiesResult(IReadOnlyList<SourceCa.HigherOrderRepeatCopy> Items);

public record SuprachromosomalFamilyAssignment(
    bool IsAlphaSatellite,
    string Family,
    int MonomersPerUnit,
    IReadOnlyList<string> BoxTypePattern,
    string? BestReferenceName,
    [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] double MeanReferenceIdentity,
    [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] double FamilySupport);

/// <summary>Collinear block with its MCScanX statistics; output of the block finders and input of <c>align_collinear_blocks</c>.</summary>
public record CollinearBlockItem(
    SourceCa.SyntenyBlock Block, double Score, double EValue, IReadOnlyList<GenePair> GenePairs);

public record CollinearBlocksResult(IReadOnlyList<CollinearBlockItem> Items);

public record CollinearRowsResult(IReadOnlyList<SourceCa.CollinearRow> Items);

public record TandemPairsResult(IReadOnlyList<GenePair> Items);

#endregion
