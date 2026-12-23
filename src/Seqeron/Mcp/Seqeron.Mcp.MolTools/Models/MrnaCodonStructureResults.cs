namespace Seqeron.Mcp.MolTools.Models;

// MRNA-CODON-STRUCT-001 result wrappers (research-grade, alpha, not for clinical or diagnostic use)
public sealed record MrnaJointDesignResult(string Protein, string Sequence, string Structure, double Mfe, double Cai, double SumLogAdaptiveness, double Objective, double Lambda, int? BeamSize);
public sealed record MrnaMfeNoDanglesResult(double Mfe, int Length);
public sealed record MrnaCodonScoreResult(double Mfe, double Cai, double SumLogAdaptiveness, double Objective, double Lambda, int Codons);
public sealed record MrnaCodingCountResult(double Log10Codings, int Residues);
