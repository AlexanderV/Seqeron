namespace Seqeron.Mcp.MolTools.Models;

// MRNA-IVT-001 result wrappers (research-grade, alpha, not for clinical or diagnostic use)
public sealed record T7PromoterDto(int Start, int TranscriptionStart, bool IsForwardStrand, string Matched, int Mismatches, string PlusOneBase = "G");
public sealed record T7PromotersResult(IReadOnlyList<T7PromoterDto> Promoters);
public sealed record IvtTerminationSignalDto(string Kind, int Start, int End, double? StemFreeEnergy);
public sealed record IvtTerminationResult(IReadOnlyList<IvtTerminationSignalDto> Signals);
public sealed record LinearizationDto(string Enzyme, string Status, int SiteCount, int? RunOffEnd, int? ExtraBases, string Overhang, bool IsTypeIIS, bool Dsrna3PrimeOverhangRisk);
public sealed record LinearizationSitesResult(IReadOnlyList<LinearizationDto> Candidates);
public sealed record ThreePrimeStemResult(int StemPairs);
public sealed record IvtTemplateCheckResult(
    IReadOnlyList<T7PromoterDto> Promoters,
    IReadOnlyList<IvtTerminationSignalDto> TerminationSignals,
    int ThreePrimeStemPairs,
    IReadOnlyList<LinearizationDto> Linearization,
    IReadOnlyList<string> Warnings);
