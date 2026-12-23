namespace Seqeron.Mcp.MolTools.Models;

// MRNA-TAIL-CAP-001 result wrappers (research-grade, alpha, not for clinical or diagnostic use)
public sealed record MrnaIssueDto(string Code, string Severity, string Message);
public sealed record CapStartResult(int PromoterIndex, string Initiator, string RequiredInitiator, string CapType, bool IsCompatible, IReadOnlyList<MrnaIssueDto> Issues);
public sealed record PolyATailResult(string TailRna, string CodingStrandDna, string TemplateStrandDna, int Length);
public sealed record PolyAElementDto(int Start, int Length, string Sequence);
public sealed record PolyAAnalysisResult(int Length, IReadOnlyList<int> ARuns, int LongestARun, IReadOnlyList<PolyAElementDto> NonAElements, bool HasOpenThreePrimeEnd, IReadOnlyList<MrnaIssueDto> Issues);
