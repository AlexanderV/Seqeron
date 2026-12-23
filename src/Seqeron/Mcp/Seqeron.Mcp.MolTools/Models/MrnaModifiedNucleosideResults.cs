namespace Seqeron.Mcp.MolTools.Models;

// MRNA-MODNUC-001 result wrappers (research-grade, alpha, not for clinical or diagnostic use)
public sealed record ModifiedSitesResult(string Nucleoside, char ParentBase, IReadOnlyList<int> Positions, string? ModifiedText, int Count);
public sealed record ModifiedFreeEnergyResult(string DotBracket, double Unmodified, double Delta, double Modified, int ReplacedStacks, int ReplacedTerminals, int UnparameterisedStacks);
public sealed record DuplexFreeEnergyResult(string TopStrand, double DeltaG37, int PseudouridineCount);
