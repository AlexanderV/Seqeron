using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.MolTools;
using Seqeron.Mcp.MolTools.Models;

namespace Seqeron.Mcp.MolTools.Tools;

// mRNA construct design tools (MRNA-IVT-001). Research-grade, alpha, not for clinical or diagnostic use.
public partial class MolToolsTools
{
    #region MrnaIvtTemplate

    private static T7PromoterDto ToDto(T7PromoterHit h) => new(h.Start, h.TranscriptionStart, h.IsForwardStrand, h.Matched, h.Mismatches, h.PlusOneBase.ToString());

    private static IvtTerminationSignalDto ToDto(IvtTerminationSignal s) => new(s.Kind.ToString(), s.Start, s.End, s.StemFreeEnergy);

    private static LinearizationDto ToDto(LinearizationAssessment a) =>
        new(a.Enzyme, a.Status.ToString(), a.SiteCount, a.RunOffEnd, a.ExtraBases, a.Overhang.ToString(), a.IsTypeIIS, a.Dsrna3PrimeOverhangRisk);

    [McpServerTool(Name = "mrna_ivt_find_promoters", Title = "MolTools — Find T7 Promoters", ReadOnly = true), Description("Finds the T7 promoter core TAATACGACTCACTATAG (-17..+1; RefSeq NC_001604.1) on both strands of an IVT template with at most max_mismatches differences. Coordinates are 0-based on the supplied strand; transcriptionStart is the index of +1 (forward hit: start + 17; for a reverse-strand hit the transcript runs towards lower indices); plusOneBase is the template base at +1. With plus_one_purine = true the conserved 17-nt upstream part TAATACGACTCACTATA (-17..-1) is matched and +1 may be G (standard) or A (AG-initiated templates: CleanCap AG, BNT162b2), mismatches then count -17..-1 only. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static T7PromotersResult mrna_ivt_find_promoters(
        [Description("Template DNA (A, C, G, T; case-insensitive; U is rejected).")] string template,
        [Description("Maximum mismatches to the core, 0..18 (default 0).")] int max_mismatches = 0,
        [Description("False (default): match the 18-nt core TAATACGACTCACTATAG (+1 = G). True: match the 17-nt upstream part and accept G or A at +1 (AG-initiated templates), max_mismatches 0..17.")] bool plus_one_purine = false)
    {
        RequireNotEmpty(template, nameof(template), "Template");
        var hits = plus_one_purine
            ? MrnaIvtTemplate.FindT7PromoterCores(template, max_mismatches)
            : MrnaIvtTemplate.FindT7Promoters(template, max_mismatches);
        return new T7PromotersResult(hits.Select(ToDto).ToList());
    }

    [McpServerTool(Name = "mrna_ivt_termination_signals", Title = "MolTools — T7 Premature-Termination Signals", ReadOnly = true), Description("Finds premature-termination signals of T7 RNA polymerase on a transcript given in DNA spelling: stem-loop followed by a U tract (Tphi type), the interrupted U tract UUUUCUUG (PTH type; Macdonald 1993/1994) and U-rich runs; A-, C- and G-runs are never signals. The stem and run thresholds are documented assumptions exposed as parameters. Start is 0-based, end exclusive. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static IvtTerminationResult mrna_ivt_termination_signals(
        [Description("Transcript in DNA spelling (A, C, G, T; case-insensitive).")] string transcript,
        [Description("Minimum U run for a U-rich flag (default 6; assumption).")] int min_uracil_run = 6,
        [Description("Minimum stem base pairs (default 6; assumption).")] int min_stem_pairs = 6,
        [Description("Maximum stem free energy in kcal/mol (default -10; assumption).")] double max_stem_energy = -10.0,
        [Description("Maximum unpaired gap between the stem and the U tract (default 10; assumption).")] int max_gap_to_u_tract = 10)
    {
        RequireNotEmpty(transcript, nameof(transcript), "Transcript");
        var options = new IvtTerminationOptions(min_uracil_run, min_stem_pairs, max_stem_energy, max_gap_to_u_tract);
        return new IvtTerminationResult(MrnaIvtTemplate.FindTerminationSignals(transcript, options).Select(ToDto).ToList());
    }

    [McpServerTool(Name = "mrna_ivt_assess_linearization", Title = "MolTools — Assess Plasmid Linearisation With One Enzyme", ReadOnly = true), Description("Assesses linearising an IVT plasmid with one restriction enzyme (all 754 REBASE enzymes): site count (equal to Biopython search), run-off end = top-strand cut - ovhg, extra non-poly(A) bases appended to the transcript (0 = scarless; Type IIS BspQI/SapI placed in reverse orientation one base after the poly(A) give 0), overhang class and the dsRNA risk of a 3' overhang (Mu 2018; NEB; Grier 2016). Status: Eligible | NoSite | MultipleSites | SiteInsideTranscript | TruncatesPolyA. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static LinearizationDto mrna_ivt_assess_linearization(
        [Description("Plasmid DNA, top strand (A, C, G, T).")] string plasmid,
        [Description("0-based exclusive end of the poly(A) tract (0..length); when only the reverse strand carries a T7 promoter, the first index of the poly(T) tract on the supplied strand.")] int poly_a_end,
        [Description("Enzyme name, e.g. BspQI, SapI, EcoRI (case-insensitive).")] string enzyme,
        [Description("Plasmid is circular (default true).")] bool circular = true)
    {
        RequireNotEmpty(plasmid, nameof(plasmid), "Plasmid");
        RequireNotEmpty(enzyme, nameof(enzyme), "Enzyme");
        return ToDto(MrnaIvtTemplate.AssessLinearization(plasmid, poly_a_end, enzyme, circular));
    }

    [McpServerTool(Name = "mrna_ivt_linearization_sites", Title = "MolTools — Eligible Linearisation Enzymes", ReadOnly = true), Description("Lists the eligible linearisation enzymes of an IVT plasmid (unique site, run-off at or after the poly(A) end), ordered: extra bases = 0 first, then blunt or 5' overhang before 3' overhang, then extra bases, then name. Default panel = all 754 REBASE enzymes. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static LinearizationSitesResult mrna_ivt_linearization_sites(
        [Description("Plasmid DNA, top strand (A, C, G, T).")] string plasmid,
        [Description("0-based exclusive end of the poly(A) tract; when only the reverse strand carries a T7 promoter, the first index of the poly(T) tract on the supplied strand.")] int poly_a_end,
        [Description("Plasmid is circular (default true).")] bool circular = true,
        [Description("Optional enzyme panel (names); omit for all REBASE enzymes.")] string[]? enzymes = null)
    {
        RequireNotEmpty(plasmid, nameof(plasmid), "Plasmid");
        return new LinearizationSitesResult(MrnaIvtTemplate.FindLinearizationSites(plasmid, poly_a_end, circular, enzymes).Select(ToDto).ToList());
    }

    [McpServerTool(Name = "mrna_ivt_three_prime_stem", Title = "MolTools — Transcript 3'-End Self-Complementarity", ReadOnly = true), Description("Longest stem (at least 2 base pairs, hairpin loop at least 3 nt) that closes at the 3' terminus of a transcript inside the 3'-terminal window; 0 when none. Advisory: 2-3 bp 3'-end hairpins can prime RNA-templated extension (Gholamalipour 2018; Cazenave and Uhlenbeck 1994). Research-grade, alpha, not for clinical or diagnostic use.")]
    public static ThreePrimeStemResult mrna_ivt_three_prime_stem(
        [Description("Transcript in DNA spelling (A, C, G, T).")] string transcript,
        [Description("Number of 3'-terminal nucleotides inspected (default 20).")] int window = 20)
    {
        RequireNotEmpty(transcript, nameof(transcript), "Transcript");
        return new ThreePrimeStemResult(MrnaIvtTemplate.ThreePrimeSelfComplementarityStem(transcript, window));
    }

    [McpServerTool(Name = "mrna_ivt_template_check", Title = "MolTools — IVT Template Design Check", ReadOnly = true), Description("One-call check of an IVT plasmid: T7 promoters, premature-termination signals in the transcript (+1 up to the poly(A) end), the 3'-end self-complementarity stem, the eligible linearisation enzymes, and warnings (no promoter, no eligible enzyme, termination signal, 3' stem). Composition of mrna_ivt_find_promoters, mrna_ivt_termination_signals, mrna_ivt_three_prime_stem and mrna_ivt_linearization_sites. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static IvtTemplateCheckResult mrna_ivt_template_check(
        [Description("Plasmid DNA, top strand (A, C, G, T).")] string plasmid,
        [Description("0-based exclusive end of the poly(A) tract; when only the reverse strand carries a T7 promoter, the first index of the poly(T) tract on the supplied strand.")] int poly_a_end,
        [Description("Plasmid is circular (default true).")] bool circular = true)
    {
        RequireNotEmpty(plasmid, nameof(plasmid), "Plasmid");
        var r = MrnaIvtTemplate.AnalyzeTemplate(plasmid, poly_a_end, circular);
        return new IvtTemplateCheckResult(
            r.Promoters.Select(ToDto).ToList(), r.TerminationSignals.Select(ToDto).ToList(),
            r.ThreePrimeSelfComplementarityStem, r.Linearization.Select(ToDto).ToList(), r.Warnings);
    }

    #endregion
}
