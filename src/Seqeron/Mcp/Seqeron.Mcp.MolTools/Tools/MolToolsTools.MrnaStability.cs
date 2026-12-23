using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.MolTools;
using Seqeron.Mcp.MolTools.Models;

namespace Seqeron.Mcp.MolTools.Tools;

// mRNA stability and translation-efficiency descriptors (MRNA-STABILITY-001). Research-grade, alpha, not for clinical or diagnostic use.
public partial class MolToolsTools
{
    #region MrnaStability

    private static double? FiniteOrNull(double v) => double.IsFinite(v) ? v : null;

    private static MrnaDegScoreResult ToDto(DegScoreResult r) =>
        new(r.Sequence, r.Structure, r.LoopTypes, r.PerPosition, r.Score, r.EstimatedKDegPerHour, FiniteOrNull(r.EstimatedHalfLifeHours), r.UridinesMasked);

    private static MrnaUnpairedProfileResult ToDto(UnpairedProfile p) =>
        new(p.PUnpaired, p.Sup, p.Aup, p.EnsembleFreeEnergy, p.MfeStructure, p.MfeFreeEnergy);

    [McpServerTool(Name = "mrna_degscore", Title = "MolTools — DegScore 2.1 Degradation Score and In-Solution Half-Life", ReadOnly = true), Description("DegScore 2.1 (Leppek 2022, Nat Commun 13:1536; eternagame/DegScore) of an mRNA: a ridge-regression per-nucleotide degradation score from the nucleotide and bpRNA loop type (E/H/I/B/M/S) in a +-12-nt window, summed over [start_index, end_index), mapped to est_k_deg = 0.00217096 x score + 0.0522089 per hour and half-life ln2 / k. The structure is the given dot-bracket or, if omitted, the repository Turner-2004 MFE structure (EternaFold, the tool's default folder, is not reproduced). mask_uridines zeroes the score at every U (the published pseudouridine mimic only). The half-life is an in-solution (accelerated hydrolysis) value for unmodified RNA, not an in-cell half-life. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaDegScoreResult mrna_degscore(
        [Description("RNA sequence (DNA T read as U; case-insensitive; A, C, G, U, T only).")] string sequence,
        [Description("Dot-bracket structure ('(', ')', '.') of the same length; omit to fold the MFE structure.")] string? structure = null,
        [Description("Set the score of every U to zero (published pseudouridine mimic; default false).")] bool mask_uridines = false,
        [Description("First summed position, 0-based (default 0).")] int start_index = 0,
        [Description("End of the summed range, exclusive, 0-based (default: sequence length).")] int? end_index = null)
    {
        RequireNotEmpty(sequence, nameof(sequence), "Sequence");
        var r = string.IsNullOrEmpty(structure)
            ? MrnaStability.CalculateDegScore(sequence, mask_uridines, start_index, end_index)
            : MrnaStability.CalculateDegScore(sequence, structure, mask_uridines, start_index, end_index);
        return ToDto(r);
    }

    [McpServerTool(Name = "mrna_unpaired_profile", Title = "MolTools — Unpaired Probabilities, SUP and AUP of an RNA", ReadOnly = true), Description("Equilibrium probability that each nucleotide is unpaired in the McCaskill ensemble (Turner 2004 / NNDB parameters, 37 C): p_unpaired(i) = 1 - sum_j p(i:j), their sum SUP and the mean AUP = SUP / N (Wayment-Steele 2021, NAR 49:10604, eq. 4-6; AUP 0.34-0.40 is typical of conventionally designed mRNAs, 0.22-0.28 of Eterna designs). Also returns the ensemble free energy and the MFE structure. O(N^3): about 9 s for 1000 nt. Values differ slightly from ViennaRNA's default parameter file. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaUnpairedProfileResult mrna_unpaired_profile(
        [Description("RNA sequence (DNA T read as U; case-insensitive; A, C, G, U, T only; at most 46 340 nt).")] string sequence)
    {
        RequireNotEmpty(sequence, nameof(sequence), "Sequence");
        return ToDto(MrnaStability.CalculateUnpairedProfile(sequence));
    }

    [McpServerTool(Name = "mrna_aup_init", Title = "MolTools — AUP_init,14 Translation-Initiation Accessibility", ReadOnly = true), Description("AUP_init,14 (Wayment-Steele 2021): the mean unpaired probability of the first 14 nucleotides of the coding sequence, evaluated in the McCaskill ensemble of the WHOLE construct (5'UTR + CDS + 3'UTR), so the UTRs shape it. A higher value means a more exposed ribosome initiation site and is expected to correlate with higher translation efficiency. The window must lie inside the construct (no clipping). Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaAupInitResult mrna_aup_init(
        [Description("The folded RNA, for example 5'UTR + CDS (+ 3'UTR) (DNA T read as U; A, C, G, U, T only).")] string construct,
        [Description("0-based index of the first CDS nucleotide (the start of the AUG).")] int cds_start,
        [Description("Window length (default 14).")] int window = 14)
    {
        RequireNotEmpty(construct, nameof(construct), "Construct");
        return new MrnaAupInitResult(MrnaStability.CalculateAupInit(construct, cds_start, window), cds_start, window);
    }

    [McpServerTool(Name = "mrna_cleavage_rate", Title = "MolTools — In-Solution Cleavage Rate and Half-Life from AUP", ReadOnly = true), Description("First-order hydrolysis rate of an RNA, k = k_unpaired x N x AUP, half-life ln2 / k (Wayment-Steele 2021, eq. 7): longer RNAs degrade faster in proportion to length and structure (smaller AUP) slows hydrolysis. Give k_unpaired (per nucleotide per minute) or the name of one of the six published in-solution conditions of Table 1 (cold chain, cold chain SAM RNA, cold chain pKa shifted, temperature excursion, manufacturing IVT, physiological), whose k_unpaired is derived from the printed rows; the list is returned. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaCleavageRateResult mrna_cleavage_rate(
        [Description("Number of nucleotides (>= 0).")] int length,
        [Description("Average unpaired probability, 0..1.")] double aup,
        [Description("Cleavage constant of an unpaired nucleotide, per nt per minute (>= 0). Omit when condition is given.")] double? k_unpaired_per_nt_per_min = null,
        [Description("Name of a published condition (case-insensitive substring match of the Table 1 names). Omit when k_unpaired_per_nt_per_min is given.")] string? condition = null)
    {
        if (k_unpaired_per_nt_per_min.HasValue == !string.IsNullOrWhiteSpace(condition))
            throw new System.ArgumentException("Provide exactly one of k_unpaired_per_nt_per_min or condition.", nameof(condition));

        CleavageCondition? chosen = null;
        if (!string.IsNullOrWhiteSpace(condition))
        {
            string wanted = condition.Trim().Replace(",", string.Empty).Replace("(", string.Empty).Replace(")", string.Empty);
            chosen = MrnaStability.PublishedConditions.FirstOrDefault(c =>
                c.Name.Replace(",", string.Empty).Replace("(", string.Empty).Replace(")", string.Empty)
                    .Contains(wanted, StringComparison.OrdinalIgnoreCase))
                ?? throw new System.ArgumentException(
                    $"Unknown condition '{condition}'. Expected one of: {string.Join(" | ", MrnaStability.PublishedConditions.Select(c => c.Name))}.", nameof(condition));
        }

        double k = chosen?.KUnpairedPerNtPerMin ?? k_unpaired_per_nt_per_min!.Value;
        double rate = MrnaStability.EstimateCleavageRatePerMinute(length, aup, k);
        double halfLife = MrnaStability.HalfLifeFromRate(rate);
        return new MrnaCleavageRateResult(
            rate, FiniteOrNull(halfLife), FiniteOrNull(halfLife / 1440.0), k, chosen?.Name,
            MrnaStability.PublishedConditions.Select(c => new MrnaCleavageConditionDto(c.Name, c.TemperatureC, c.Ph, c.MgMilliMolar, c.KUnpairedPerNtPerMin)).ToList());
    }

    [McpServerTool(Name = "mrna_stability_assess", Title = "MolTools — mRNA Stability and Translation-Efficiency Assessment", ReadOnly = true), Description("Composite research assessment of an mRNA construct 5'UTR + CDS + 3'UTR: DegScore 2.1 of the whole construct summed over the CDS (est. in-solution half-life, mask_uridines = published pseudouridine mimic), the construct's unpaired profile (SUP, AUP, ensemble free energy, MFE structure) and the translation descriptors CAI (codon table), AUP_init,14 and GC fraction, reported separately (no composite score or threshold exists in the sources). The report lists its limitations: in-solution half-life of unmodified RNA, not in-cell; no 5'UTR ribosome-load model (no open parameter set); descriptors, not validated predictors; Turner-2004/NNDB engine, not EternaFold. O(N^3) in the construct length. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaStabilityAssessResult mrna_stability_assess(
        [Description("Coding sequence (A, C, G, U/T; at least 14 nt: the AUP_init,14 window is its first 14 nucleotides).")] string cds,
        [Description("Codon usage of the host for CAI: preset id (EColiK12 | Yeast | Human) or inline custom table.")] CodonUsageTableInput codon_usage,
        [Description("5'UTR (optional).")] string? utr5 = null,
        [Description("3'UTR (optional).")] string? utr3 = null,
        [Description("Set the DegScore of every U to zero (published pseudouridine mimic; default false).")] bool mask_uridines = false)
    {
        RequireNotEmpty(cds, nameof(cds), "CDS");
        var table = ResolveCodonUsageTable(codon_usage);
        var r = MrnaStability.AssessStability(cds, utr5, utr3, table, mask_uridines);
        var t = r.Translation;
        return new MrnaStabilityAssessResult(
            ToDto(r.DegScoreCds), ToDto(r.Unpaired), new MrnaTranslationDescriptorsDto(t.Cai, t.AupInit14, t.GcFraction, t.CodonCount), r.Limitations);
    }

    #endregion
}
