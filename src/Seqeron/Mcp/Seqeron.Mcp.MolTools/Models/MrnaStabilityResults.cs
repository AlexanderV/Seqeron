namespace Seqeron.Mcp.MolTools.Models;

// MRNA-STABILITY-001 result wrappers (research-grade, alpha, not for clinical or diagnostic use).
// Half-lives are null when the rate is not positive (+infinity has no JSON representation).
public sealed record MrnaDegScoreResult(
    string Sequence, string Structure, string LoopTypes, IReadOnlyList<double> PerPosition, double Score,
    double EstimatedKDegPerHour, double? EstimatedHalfLifeHours, bool UridinesMasked);

public sealed record MrnaUnpairedProfileResult(
    IReadOnlyList<double> PUnpaired, double Sup, double Aup, double EnsembleFreeEnergy, string MfeStructure, double MfeFreeEnergy);

public sealed record MrnaAupInitResult(double AupInit, int CdsStart, int Window);

public sealed record MrnaCleavageConditionDto(string Name, double TemperatureC, double Ph, double MgMilliMolar, double KUnpairedPerNtPerMin);

public sealed record MrnaCleavageRateResult(
    double KCleavagePerMinute, double? HalfLifeMinutes, double? HalfLifeDays, double KUnpairedPerNtPerMin, string? Condition,
    IReadOnlyList<MrnaCleavageConditionDto> PublishedConditions);

public sealed record MrnaTranslationDescriptorsDto(double Cai, double AupInit14, double GcFraction, int CodonCount);

public sealed record MrnaStabilityAssessResult(
    MrnaDegScoreResult DegScoreCds, MrnaUnpairedProfileResult Unpaired, MrnaTranslationDescriptorsDto Translation, IReadOnlyList<string> Limitations);
