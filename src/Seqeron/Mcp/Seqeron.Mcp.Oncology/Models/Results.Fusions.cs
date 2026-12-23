using System.Text.Json.Serialization;

namespace Seqeron.Mcp.Oncology.Tools;

// ================================
// Gene fusions (ONCO-FUSION-001 .. ONCO-FUSION-003)
// ================================

/// <summary>
/// A fusion candidate with its read support. Mirrors the supported-read fields of
/// <c>OncologyAnalyzer.FusionCandidate</c> (Arriba output specification; Uhrig et al. 2021).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gene5Prime">5' (upstream) partner gene symbol.</param>
/// <param name="Gene3Prime">3' (downstream) partner gene symbol.</param>
/// <param name="SplitReads5Prime">Arriba split_reads1: split reads anchored in the 5' partner.</param>
/// <param name="SplitReads3Prime">Arriba split_reads2: split reads anchored in the 3' partner.</param>
/// <param name="DiscordantMates">Arriba discordant_mates: spanning fragments without a junction read.</param>
public record FusionCandidateItem(
    string Gene5Prime,
    string Gene3Prime,
    int SplitReads5Prime,
    int SplitReads3Prime,
    int DiscordantMates);

/// <summary>Result of fusion_total_support. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="TotalSupport">split_reads1 + split_reads2 + discordant_mates.</param>
public record FusionTotalSupportResult(int TotalSupport);

/// <summary>Result of fusion_is_in_frame. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IsInFrame">Whether the junction preserves the reading frame.</param>
public record FusionIsInFrameResult(bool IsInFrame);

/// <summary>
/// A called fusion. Mirrors the reported fields of <c>OncologyAnalyzer.FusionCall</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gene5Prime">5' partner gene symbol.</param>
/// <param name="Gene3Prime">3' partner gene symbol.</param>
/// <param name="JunctionReads">Junction (split) reads: split_reads1 + split_reads2.</param>
/// <param name="DiscordantMates">Spanning fragments without a junction read.</param>
/// <param name="TotalSupport">Junction reads plus discordant mates.</param>
/// <param name="ReadingFrame">Reading-frame name: InFrame, OutOfFrame, Unknown or StopCodon.</param>
/// <param name="IsReadThrough">
/// Whether the call is a read-through transcript; read-throughs keep the hyphen designation
/// (Bruford et al. 2021).
/// </param>
public record FusionCallItem(
    string Gene5Prime,
    string Gene3Prime,
    int JunctionReads,
    int DiscordantMates,
    int TotalSupport,
    string ReadingFrame,
    bool IsReadThrough = false);

/// <summary>Result of detect_fusions. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Calls">The candidates that pass the detection thresholds.</param>
public record DetectFusionsResult(IReadOnlyList<FusionCallItem> Calls);

/// <summary>Result of fusion_annotation. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Designation">The HGNC fusion designation, e.g. BCR::ABL1 (Bruford et al. 2021).</param>
public record FusionAnnotationResult(string Designation);

/// <summary>
/// Result of match_known_fusions. Mirrors <c>OncologyAnalyzer.KnownFusionMatch</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Designation">The HGNC designation of the call.</param>
/// <param name="IsKnown">Whether the designation is in the supplied catalogue.</param>
/// <param name="Annotation">The catalogue annotation, or null when there is no match.</param>
/// <param name="IsReciprocalMatch">Whether the match was found only under the reciprocal orientation.</param>
public record MatchKnownFusionsResult(
    string Designation,
    bool IsKnown,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] string? Annotation,
    bool IsReciprocalMatch);

/// <summary>
/// A fusion junction with the coding-frame inputs. Mirrors <c>OncologyAnalyzer.FusionBreakpoint</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gene5Prime">5' partner gene symbol.</param>
/// <param name="Gene3Prime">3' partner gene symbol.</param>
/// <param name="Site5Prime">Breakpoint-site name in the 5' partner (Arriba site vocabulary).</param>
/// <param name="Site3Prime">Breakpoint-site name in the 3' partner.</param>
/// <param name="FivePrimeCodingBases">Coding bases the 5' partner contributes upstream of the breakpoint.</param>
/// <param name="ThreePrimeStartPhase">Coding-start phase of the 3' partner: 0, 1 or 2.</param>
/// <param name="FivePrimeStopCodonRetained">Whether the 5' partner retains its complete stop codon.</param>
/// <param name="ThreePrimeCodingBases">Coding bases retained by the 3' partner; -1 = unknown.</param>
public record FusionBreakpointItem(
    string Gene5Prime,
    string Gene3Prime,
    string Site5Prime,
    string Site3Prime,
    int FivePrimeCodingBases,
    int ThreePrimeStartPhase,
    bool FivePrimeStopCodonRetained = false,
    int ThreePrimeCodingBases = -1);

/// <summary>
/// Result of analyze_fusion_breakpoint. Mirrors <c>OncologyAnalyzer.BreakpointAnalysis</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gene5Prime">5' partner, carried through unchanged.</param>
/// <param name="Gene3Prime">3' partner, carried through unchanged.</param>
/// <param name="Site5Prime">Breakpoint-site name in the 5' partner.</param>
/// <param name="Site3Prime">Breakpoint-site name in the 3' partner.</param>
/// <param name="BreakpointInCoding">Whether both breakpoints fall in coding sequence.</param>
/// <param name="FrameStatus">Frame-status name: InFrame, OutOfFrame, Unknown or StopCodon.</param>
public record AnalyzeFusionBreakpointResult(
    string Gene5Prime,
    string Gene3Prime,
    string Site5Prime,
    string Site3Prime,
    bool BreakpointInCoding,
    string FrameStatus);

/// <summary>
/// Result of predict_fusion_protein. Mirrors <c>OncologyAnalyzer.FusionProteinPrediction</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ChimericCds">The chimeric coding sequence: the 5' prefix joined to the 3' suffix.</param>
/// <param name="Peptide">The translated peptide, truncated at the first stop codon.</param>
/// <param name="Effect">Frame-effect name: InFrame, OutOfFrame, Unknown or StopCodon.</param>
/// <param name="HasPrematureStop">Whether a stop codon occurs before the end of the open reading frame.</param>
/// <param name="InFrameWithMutation">Whether the junction is in frame but carries a mutated codon.</param>
public record PredictFusionProteinResult(
    string ChimericCds,
    string Peptide,
    string Effect,
    bool HasPrematureStop,
    bool InFrameWithMutation);
