using System.Text.Json.Serialization;

namespace Seqeron.Mcp.Oncology.Tools;

// ================================
// Mutational signatures (ONCO-SIG-001 .. ONCO-SIG-004)
// ================================

/// <summary>Result of classify_sbs_context. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Channel">The COSMIC SBS96 channel, e.g. A[C&gt;A]A.</param>
public record ClassifySbsContextResult(string Channel);

/// <summary>Result of list_sbs96_channels. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Channels">The 96 COSMIC SBS96 channel names, in their canonical order.</param>
public record ListSbs96ChannelsResult(IReadOnlyList<string> Channels);

/// <summary>
/// One substitution with its trinucleotide context, as the SBS96 classification sees it.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="FivePrime">The 5' flanking base (one of A, C, G, T).</param>
/// <param name="ReferenceAllele">The substituted reference base (one of A, C, G, T).</param>
/// <param name="AlternateAllele">The alternate base (one of A, C, G, T), different from the reference.</param>
/// <param name="ThreePrime">The 3' flanking base (one of A, C, G, T).</param>
public record TrinucleotideVariantItem(
    string FivePrime,
    string ReferenceAllele,
    string AlternateAllele,
    string ThreePrime);

/// <summary>Result of build_sbs96_catalog. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Catalog">All 96 channels with their counts; unpopulated channels are present with 0.</param>
public record BuildSbs96CatalogResult(IReadOnlyDictionary<string, int> Catalog);

/// <summary>
/// Result of signature_cosine_similarity.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="CosineSimilarity">Cosine similarity of the two vectors; null when a vector has no direction.</param>
public record SignatureCosineSimilarityResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? CosineSimilarity);

/// <summary>
/// Result of reconstruct_signature_catalog.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Catalog">The reconstructed per-channel counts, signatures times exposures.</param>
public record ReconstructSignatureCatalogResult(IReadOnlyList<double> Catalog);

/// <summary>
/// Result of fit_signatures. Mirrors <c>OncologyAnalyzer.SignatureFitResult</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Exposures">Non-negative exposure of every signature.</param>
/// <param name="NormalizedExposures">The exposures divided by their sum.</param>
/// <param name="Reconstruction">The catalogue the fitted exposures reproduce.</param>
/// <param name="ReconstructionCosineSimilarity">
/// Cosine similarity between the observed and the reconstructed catalogue; null when not finite.
/// </param>
public record FitSignaturesResult(
    IReadOnlyList<double> Exposures,
    IReadOnlyList<double> NormalizedExposures,
    IReadOnlyList<double> Reconstruction,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? ReconstructionCosineSimilarity);

/// <summary>
/// Result of extract_signatures. Mirrors <c>OncologyAnalyzer.SignatureExtractionResult</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Signatures">The extracted signatures (channels x rank), L1-normalised per signature.</param>
/// <param name="Exposures">The per-sample exposures (rank x samples).</param>
/// <param name="FinalResidual">Value of the objective after the last update.</param>
/// <param name="Iterations">Number of multiplicative updates performed.</param>
/// <param name="ObjectiveHistory">The objective after each recorded update.</param>
public record ExtractSignaturesResult(
    IReadOnlyList<IReadOnlyList<double>> Signatures,
    IReadOnlyList<IReadOnlyList<double>> Exposures,
    double FinalResidual,
    int Iterations,
    IReadOnlyList<double> ObjectiveHistory);

/// <summary>
/// Stability diagnostics of one candidate rank. Mirrors <c>OncologyAnalyzer.RankStability</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Rank">The candidate rank.</param>
/// <param name="CopheneticCorrelation">Cophenetic correlation of the consensus matrix; null when not finite.</param>
/// <param name="AverageStability">Average silhouette of the signature clusters; null when not finite.</param>
/// <param name="MinimumStability">Smallest cluster silhouette; null when not finite.</param>
/// <param name="MeanReconstructionError">Mean reconstruction error over the runs; null when not finite.</param>
/// <param name="MedianSampleRelativeL2Error">Median per-sample relative L2 error; null when not finite.</param>
/// <param name="RankSumPValue">Wilcoxon rank-sum p against the next rank; null when not computed.</param>
public record RankStabilityItem(
    int Rank,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? CopheneticCorrelation,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? AverageStability,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? MinimumStability,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? MeanReconstructionError,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? MedianSampleRelativeL2Error,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? RankSumPValue);

/// <summary>Result of select_signature_rank. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="SelectedRank">The rank the selection block picks.</param>
/// <param name="PerRank">Diagnostics of every evaluated rank, in ascending rank order.</param>
public record SelectSignatureRankResult(int SelectedRank, IReadOnlyList<RankStabilityItem> PerRank);

/// <summary>
/// One extracted-to-reference signature match. Mirrors <c>OncologyAnalyzer.SignatureMatch</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ExtractedIndex">Index of the extracted signature.</param>
/// <param name="ReferenceIndex">Index of the best-matching reference signature.</param>
/// <param name="CosineSimilarity">Cosine similarity of that match; null when not finite.</param>
public record SignatureMatchItem(
    int ExtractedIndex,
    int ReferenceIndex,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? CosineSimilarity);

/// <summary>
/// Result of match_to_reference_signatures.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Matches">One match per extracted signature, in input order.</param>
public record MatchToReferenceSignaturesResult(IReadOnlyList<SignatureMatchItem> Matches);

/// <summary>
/// Bootstrap confidence interval of one signature's exposure. Mirrors
/// <c>OncologyAnalyzer.ExposureConfidenceInterval</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="PointEstimate">Exposure fitted on the observed catalogue.</param>
/// <param name="Mean">Mean exposure over the bootstrap replicates.</param>
/// <param name="Lower">Lower percentile bound.</param>
/// <param name="Upper">Upper percentile bound.</param>
/// <param name="Confidence">The two-sided confidence level.</param>
public record ExposureConfidenceIntervalItem(
    double PointEstimate,
    double Mean,
    double Lower,
    double Upper,
    double Confidence);

/// <summary>
/// Result of bootstrap_signature_exposures.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Intervals">One interval per signature, in signature order.</param>
public record BootstrapSignatureExposuresResult(IReadOnlyList<ExposureConfidenceIntervalItem> Intervals);

/// <summary>Result of get_mutational_process. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Process">The curated COSMIC aetiology name, or Unknown.</param>
public record GetMutationalProcessResult(string Process);

/// <summary>
/// One signature label with its fitted exposure.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Signature">COSMIC signature label, e.g. SBS2.</param>
/// <param name="Exposure">Non-negative exposure of that signature.</param>
public record SignatureExposureItem(string Signature, double Exposure);

/// <summary>
/// One active mutational process. Mirrors <c>OncologyAnalyzer.ProcessActivity</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Process">The curated COSMIC aetiology name.</param>
/// <param name="Contribution">Its share of the normalised exposure, in [0, 1].</param>
public record ProcessActivityItem(string Process, double Contribution);

/// <summary>
/// Result of classify_mutational_process.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ActiveProcesses">The processes above the contribution cut-off.</param>
/// <param name="DominantProcess">The process with the largest contribution.</param>
public record ClassifyMutationalProcessResult(
    IReadOnlyList<ProcessActivityItem> ActiveProcesses,
    string DominantProcess);
