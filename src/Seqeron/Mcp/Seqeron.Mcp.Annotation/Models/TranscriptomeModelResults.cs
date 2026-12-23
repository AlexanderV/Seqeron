using System.Text.Json.Serialization;

namespace Seqeron.Mcp.Annotation.Tools;

// DTOs of AnnotationTools.Transcriptome.cs. Undefined values are "NaN" in JSON.

#region Count model

/// <summary>Raw read counts of a gene in every sample, optionally with the weight of every count in the likelihood and a normalisation
/// factor for every sample. Either all genes have these or none.</summary>
public record GeneCountsInputDto(
    string GeneId,
    IReadOnlyList<double> Counts,
    IReadOnlyList<double>? Weights = null,
    IReadOnlyList<double>? NormalizationFactors = null);

/// <summary>Variable of a design: a factor (<c>Levels</c>, optional <c>Reference</c>) or a numeric covariate (<c>Values</c>).</summary>
public record CountModelVariableDto(
    string Name,
    IReadOnlyList<string>? Levels = null,
    string? Reference = null,
    IReadOnlyList<double>? Values = null);

/// <summary>Design of a count model: additive <c>Variables</c>, or a <c>Matrix</c> (samples × coefficients) with <c>CoefficientNames</c>.</summary>
public record CountModelDesignDto(
    IReadOnlyList<CountModelVariableDto>? Variables = null,
    IReadOnlyList<string>? CoefficientNames = null,
    IReadOnlyList<IReadOnlyList<double>>? Matrix = null);

/// <summary>Contrast of a count model: two levels of a factor, one coefficient, or weights of all coefficients.</summary>
public record CountModelContrastDto(
    string? Factor = null,
    string? Numerator = null,
    string? Denominator = null,
    string? Coefficient = null,
    IReadOnlyList<double>? Weights = null);

[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record CountWaldTestDto(
    string GeneId, double BaseMean, double Log2FoldChange, double StandardError, double Dispersion,
    double PValue, double AdjustedPValue, bool IsSignificant, string Regulation);

[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record CountLikelihoodRatioDto(
    string GeneId, double BaseMean, double Dispersion, double Statistic, double PValue, double AdjustedPValue, bool IsSignificant);

[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record ShrunkenFoldChangeDto(
    string GeneId, double Log2FoldChange, double PosteriorDeviation, double FalseSignRate, double SValue);

/// <summary>Result of count_model_wald_test.</summary>
public record CountModelWaldTestResult(IReadOnlyList<string> CoefficientNames, IReadOnlyList<CountWaldTestDto> Results);

/// <summary>Result of count_model_likelihood_ratio_test.</summary>
public record CountModelLikelihoodRatioTestResult(
    IReadOnlyList<string> CoefficientNames, IReadOnlyList<string> ReducedCoefficientNames, IReadOnlyList<CountLikelihoodRatioDto> Results);

/// <summary>Result of count_model_shrink_fold_changes.</summary>
[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record CountModelShrinkFoldChangesResult(double PriorScale, IReadOnlyList<ShrunkenFoldChangeDto> Results);

/// <summary>Result of calculate_size_factors.</summary>
public record CalculateSizeFactorsResult(IReadOnlyList<double> SizeFactors);

/// <summary>Result of calculate_tmm_factors.</summary>
public record CalculateTmmFactorsResult(IReadOnlyList<double> Factors);

#endregion

#region Gene set enrichment

/// <summary>Gene with its ranking metric.</summary>
public record RankedGeneInputDto(string GeneId, double Metric);

[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record GeneSetEnrichmentDto(
    string GeneSetId, string GeneSetName, int Size, double EnrichmentScore, double NormalizedEnrichmentScore,
    double PValue, double AdjustedPValue, double FdrQValue, IReadOnlyList<string> LeadingEdge);

/// <summary>Result of gene_set_enrichment_analysis.</summary>
public record GeneSetEnrichmentAnalysisResult(IReadOnlyList<GeneSetEnrichmentDto> Results);

#endregion

#region Splicing events and isoform usage

/// <summary>Annotated transcript with its exons (inclusive, forward-strand coordinates).</summary>
public record AnnotatedIsoformInputDto(
    string TranscriptId, string GeneId, IReadOnlyList<ExonRangeDto> Exons,
    string Strand = "+", string SequenceName = "", double Expression = 0);

[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record LocalSplicingEventDto(
    string EventId, string GeneId, string EventType, string Strand, int Start, int End,
    IReadOnlyList<string> InclusionTranscripts, IReadOnlyList<string> ExclusionTranscripts, double InclusionLevel);

/// <summary>Result of find_alternative_splicing_events.</summary>
public record FindAlternativeSplicingEventsResult(IReadOnlyList<LocalSplicingEventDto> Events);

/// <summary>Transcripts of the two forms of an event.</summary>
public record SplicingEventTranscriptsInputDto(
    string EventId, IReadOnlyList<string> InclusionTranscripts, IReadOnlyList<string> ExclusionTranscripts);

/// <summary>PSI and total expression of an event in every sample.</summary>
[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record EventPsiDto(string EventId, IReadOnlyList<double> Psi, IReadOnlyList<double> TotalExpression);

/// <summary>Result of calculate_event_psi.</summary>
public record CalculateEventPsiResult(IReadOnlyList<EventPsiDto> Events);

/// <summary>PSI and expression of an event in the replicates of two conditions; "NaN" marks a missing value.</summary>
[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record SplicingReplicatesInputDto(
    string EventId, IReadOnlyList<double> Psi1, IReadOnlyList<double> Expression1,
    IReadOnlyList<double> Psi2, IReadOnlyList<double> Expression2);

/// <summary>PSI of an event in the replicates of two conditions; "NaN" marks a missing value.</summary>
[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record PsiReplicatesInputDto(string EventId, IReadOnlyList<double> Psi1, IReadOnlyList<double> Psi2);

/// <summary>Junction read counts of an event in the replicates of two conditions.</summary>
public record SplicingReadCountsInputDto(
    string EventId, IReadOnlyList<int> Inclusion1, IReadOnlyList<int> Skipping1,
    IReadOnlyList<int> Inclusion2, IReadOnlyList<int> Skipping2,
    double InclusionLength = 1, double SkippingLength = 1);

[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record DifferentialSplicingTestDto(
    string EventId, double DeltaPsi, double MeanLog10Expression, double PValue, double AdjustedPValue);

[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record SplicingRankTestDto(string EventId, double DeltaPsi, double PValue, double AdjustedPValue);

[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record SplicingLikelihoodRatioDto(
    string EventId, double Psi1, double Psi2, double DeltaPsi, double StandardDeviation1, double StandardDeviation2,
    double Correlation, double LikelihoodRatio, double PValue, double AdjustedPValue);

/// <summary>Result of test_differential_splicing.</summary>
public record TestDifferentialSplicingResult(IReadOnlyList<DifferentialSplicingTestDto> Results);

/// <summary>Result of test_differential_splicing_by_rank.</summary>
public record TestDifferentialSplicingByRankResult(IReadOnlyList<SplicingRankTestDto> Results);

/// <summary>Result of test_differential_splicing_by_likelihood_ratio.</summary>
public record TestDifferentialSplicingByLikelihoodRatioResult(IReadOnlyList<SplicingLikelihoodRatioDto> Results);

/// <summary>Expression of an isoform in the replicates of two conditions.</summary>
public record IsoformReplicatesInputDto(
    string TranscriptId, string GeneId, IReadOnlyList<double> Expression1, IReadOnlyList<double> Expression2);

[JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)]
public record IsoformSwitchTestDto(
    string GeneId, string DecreasedTranscript, string IncreasedTranscript,
    double DecreasedUsageChange, double IncreasedUsageChange, double SwitchScore,
    double DecreasedPValue, double IncreasedPValue, double DecreasedAdjustedPValue, double IncreasedAdjustedPValue);

/// <summary>Result of test_isoform_switching.</summary>
public record TestIsoformSwitchingResult(IReadOnlyList<IsoformSwitchTestDto> Switches);

#endregion
