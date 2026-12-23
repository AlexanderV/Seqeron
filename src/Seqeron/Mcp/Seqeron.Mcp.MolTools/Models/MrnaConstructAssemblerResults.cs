namespace Seqeron.Mcp.MolTools.Models;

// MRNA-ASSEMBLE-001 result wrappers (research-grade, alpha, not for clinical or diagnostic use)
public sealed record MrnaConstructLayoutDto(
    SpanDto Leader, SpanDto FivePrimeUtr, SpanDto Cds, SpanDto ThreePrimeUtr, SpanDto PolyA,
    SpanDto? Signal, IReadOnlyList<SpanDto> Epitopes, IReadOnlyList<SpanDto> Linkers, SpanDto? Mitd, SpanDto Stops);
public sealed record MrnaRoundTripResult(
    string TranslatedToStop, string TranslatedFull, bool Matches, bool StartsWithAtg, int StopCodonCount, int? InternalStopIndex,
    bool FrameOk, IReadOnlyList<string> RecoveredEpitopes, IReadOnlyList<MrnaIssueDto> Issues, bool IsValid);
public sealed record MrnaGcResult(double GlobalGc, double MinWindowGc, double MaxWindowGc, bool Breach);
public sealed record MrnaJunctionKmerDto(int Junction, int Start, int K, string Peptide, bool InPlannedEpitope);
public sealed record MrnaJunctionScreenResult(IReadOnlyList<MrnaJunctionKmerDto> Junctions, int Count, int FlaggedCount);
public sealed record MrnaConstructSiteDto(string Enzyme, string Element, int Position, int TranscriptPosition);
public sealed record MrnaModificationDto(int Position, string Nucleoside);
public sealed record MrnaConstructResult(
    string PlannedProtein,
    IReadOnlyList<int> UsedOrder,
    IReadOnlyList<SpanDto> EpitopeSpans,
    IReadOnlyList<SpanDto> LinkerSpans,
    bool StartMethionineAdded,
    string Cds,
    string Leader,
    string TranscriptRna,
    string TranscriptDna,
    MrnaConstructLayoutDto Layout,
    string Template,
    int PolyAEndInTemplate,
    MrnaRoundTripResult RoundTrip,
    CapStartResult Cap,
    PolyAAnalysisResult Tail,
    LinearizationDto Linearization,
    FivePrimeUtrResult FivePrimeUtr,
    ImmunostimProfileResult Immunostim,
    MrnaGcResult Gc,
    IReadOnlyList<MrnaJunctionKmerDto> Junctions,
    double ModifiedUridineFraction,
    IReadOnlyList<MrnaModificationDto> Modifications,
    IReadOnlyList<MrnaConstructSiteDto> Sites,
    IReadOnlyList<MrnaIssueDto> Issues,
    bool IsValid);
