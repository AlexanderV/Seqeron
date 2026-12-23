namespace Seqeron.Mcp.Oncology.Tools;

// A documented "null when undefined" member carries JsonIgnore(Condition = Never): the MCP serializer
// (McpJsonUtilities.DefaultOptions) otherwise drops null properties, contradicting the declared output
// schema (INV-7: an undefined statistic reaches the model as an explicit JSON null).

// ================================
// TMB (ONCO-TMB-001)
// ================================

/// <summary>
/// An annotated tumour variant as the TMB counting rules see it. Mirrors
/// <c>OncologyAnalyzer.TmbVariant</c> (Chalmers et al. 2017, Genome Medicine 9:34).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Effect">Coding effect: NonSynonymous, Synonymous or NonCoding.</param>
/// <param name="TumorVaf">Tumour variant allele frequency in [0, 1].</param>
/// <param name="IsGermline">Germline by any evidence the caller has; never counted.</param>
/// <param name="IsKnownOrLikelyDriver">Known or likely somatic driver; excluded when the rules say so.</param>
public record TmbVariantItem(
    string Effect,
    double TumorVaf,
    bool IsGermline = false,
    bool IsKnownOrLikelyDriver = false);

/// <summary>
/// Result of the three TMB tools (<c>calculate_tmb</c>, <c>calculate_tmb_from_somatic_calls</c>,
/// <c>calculate_tmb_from_variants</c>), which differ only in how the numerator is counted.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="TmbPerMb">Tumour mutational burden in mutations per megabase.</param>
public record TmbResult(double TmbPerMb);

/// <summary>Result of classify_tmb. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Status">TMB status name: Low or High.</param>
public record ClassifyTmbResult(string Status);

/// <summary>Result of classify_tmb_tier. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Tier">TMB tier name: Low, Intermediate or High.</param>
public record ClassifyTmbTierResult(string Tier);

// ================================
// MSI (ONCO-MSI-001)
// ================================

/// <summary>Result of msi_score. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Score">Fraction of unstable loci among the valid loci.</param>
public record MsiScoreResult(double Score);

/// <summary>Result of classify_msi_status. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Status">MSI status name: MSS, MSI_Low or MSI_High.</param>
public record ClassifyMsiStatusResult(string Status);

/// <summary>Result of classify_bethesda_panel. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Status">MSI status name: MSS, MSI_Low or MSI_High.</param>
public record ClassifyBethesdaPanelResult(string Status);

/// <summary>Result of detect_msi. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="UnstableLoci">Number of unstable loci.</param>
/// <param name="TotalLoci">Number of evaluated loci.</param>
/// <param name="Score">Unstable loci divided by evaluated loci.</param>
/// <param name="Status">MSI status name: MSS, MSI_Low or MSI_High.</param>
public record DetectMsiResult(int UnstableLoci, int TotalLoci, double Score, string Status);
