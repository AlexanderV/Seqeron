namespace Seqeron.Mcp.Oncology.Tools;

// ================================
// Actionability, HLA and complex rearrangements (ONCO-ACTION-001, ONCO-HLA-001, ONCO-SV-001)
// ================================

/// <summary>
/// A therapy curated at an OncoKB level for one variant. Mirrors
/// <c>OncologyAnalyzer.TherapyAssociation</c> (Chakravarty et al. 2017, JCO Precision Oncology 1:1-16).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Drug">Name of the drug or drug combination.</param>
/// <param name="Level">OncoKB level name, case-insensitive: Level1, Level2, Level3A, Level3B, Level4, R1, R2 or None.</param>
public record TherapyAssociationItem(string Drug, string Level);

/// <summary>
/// A variant with its curated therapy associations. Mirrors
/// <c>OncologyAnalyzer.VariantActionabilityInput</c> (OncoKB).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gene">Hugo gene symbol of the variant.</param>
/// <param name="ProteinChange">Protein change or alteration name, e.g. p.V600E.</param>
/// <param name="Associations">The curated therapy associations of the variant; may be empty.</param>
public record VariantActionabilityInputItem(
    string Gene,
    string ProteinChange,
    IReadOnlyList<TherapyAssociationItem> Associations);

/// <summary>
/// The actionability of one variant. Mirrors <c>OncologyAnalyzer.ActionabilityAssessment</c>, flattened so
/// that the variant's gene and alteration are read without a nested object (OncoKB).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gene">Hugo gene symbol of the variant.</param>
/// <param name="ProteinChange">Protein change or alteration name.</param>
/// <param name="Associations">The curated therapy associations, as supplied.</param>
/// <param name="HighestSensitiveLevel">Highest sensitivity level (Level1 … Level4, else None).</param>
/// <param name="HighestResistanceLevel">Highest resistance level (R1, R2, else None).</param>
/// <param name="HighestCombinedLevel">Highest level in the combined order R1 &gt; 1 &gt; 2 &gt; 3A &gt; 3B &gt; 4 &gt; R2.</param>
/// <param name="IsActionable">Whether the combined level is not None.</param>
public record ActionabilityAssessmentItem(
    string Gene,
    string ProteinChange,
    IReadOnlyList<TherapyAssociationItem> Associations,
    string HighestSensitiveLevel,
    string HighestResistanceLevel,
    string HighestCombinedLevel,
    bool IsActionable);

/// <summary>
/// An OncoTree tumour type. Mirrors <c>OncoTreeTumorType</c> (OncoTree, Kundra et al. 2021, JCO Clinical
/// Cancer Informatics 5:221-230). Two items with equal fields denote the same tumour type within one call.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Code">OncoTree code, e.g. MEL; null for a main type or a tumour-type group.</param>
/// <param name="Subtype">Subtype name, e.g. Melanoma; null for a main type.</param>
/// <param name="MainType">Main type name, e.g. Melanoma.</param>
/// <param name="Tissue">Tissue name, e.g. Skin; null when unknown.</param>
/// <param name="Form">Tumour form name, case-insensitive: Solid, Liquid, Mixed or Unknown.</param>
public record OncoTreeTumorTypeItem(
    string? Code,
    string? Subtype,
    string MainType,
    string? Tissue,
    string Form);

/// <summary>
/// A curated therapy, i.e. a drug or a drug combination. Mirrors <c>OncologyAnalyzer.CuratedTherapy</c>
/// (OncoKB). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Drugs">The drugs of the therapy; at least one, none blank.</param>
public record CuratedTherapyItem(IReadOnlyList<string> Drugs)
{
    /// <summary>The therapy name, the drugs joined with '+' in the order they were curated in.</summary>
    public string Name => string.Join('+', Drugs);
}

/// <summary>
/// One curated therapeutic evidence row. Mirrors <c>OncologyAnalyzer.CuratedTherapyEvidence</c> (OncoKB).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Level">Curated OncoKB level name; Level3B is not curated and is rejected.</param>
/// <param name="TumorTypes">Tumour types the row was curated for; empty means every tumour type.</param>
/// <param name="Therapies">The therapies of the row; at least one.</param>
/// <param name="Alterations">Alterations the row was curated for; empty means every alteration.</param>
public record CuratedTherapyEvidenceItem(
    string Level,
    IReadOnlyList<OncoTreeTumorTypeItem> TumorTypes,
    IReadOnlyList<CuratedTherapyItem> Therapies,
    IReadOnlyList<string>? Alterations = null)
{
    /// <summary>Tumour types explicitly excluded from the row.</summary>
    public IReadOnlyList<OncoTreeTumorTypeItem>? ExcludedTumorTypes { get; init; }

    /// <summary>Level the row propagates to in another solid indication (3B, 4 or None).</summary>
    public string? SolidPropagationLevel { get; init; }

    /// <summary>Level the row propagates to in another liquid indication (3B, 4 or None).</summary>
    public string? LiquidPropagationLevel { get; init; }

    /// <summary>Broader alterations the row also covers.</summary>
    public IReadOnlyList<string>? BroaderAlterations { get; init; }
}

/// <summary>
/// A therapy reported for a tumour type. Mirrors <c>OncologyAnalyzer.ResolvedTherapy</c> (OncoKB).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Therapy">The therapy.</param>
/// <param name="Level">OncoKB level the therapy is reported at in this tumour type.</param>
/// <param name="FdaLevel">FDA evidence level of that OncoKB level (None, Level2 or Level3).</param>
public record ResolvedTherapyItem(CuratedTherapyItem Therapy, string Level, string FdaLevel);

/// <summary>
/// A curated diagnostic implication. Mirrors
/// <c>OncologyAnalyzer.CuratedImplication&lt;OncoKbDiagnosticLevel&gt;</c> (OncoKB).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Level">OncoKB diagnostic level name: Dx1, Dx2, Dx3 or None.</param>
/// <param name="TumorTypes">Tumour types the implication was curated for.</param>
public record CuratedImplicationItem(string Level, IReadOnlyList<OncoTreeTumorTypeItem> TumorTypes)
{
    /// <summary>Tumour types explicitly excluded from the implication.</summary>
    public IReadOnlyList<OncoTreeTumorTypeItem>? ExcludedTumorTypes { get; init; }
}

/// <summary>
/// A curated prognostic implication. Mirrors
/// <c>OncologyAnalyzer.CuratedImplication&lt;OncoKbPrognosticLevel&gt;</c> (OncoKB).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Level">OncoKB prognostic level name: Px1, Px2, Px3 or None.</param>
/// <param name="TumorTypes">Tumour types the implication was curated for.</param>
public record CuratedPrognosticImplicationItem(string Level, IReadOnlyList<OncoTreeTumorTypeItem> TumorTypes)
{
    /// <summary>Tumour types explicitly excluded from the implication.</summary>
    public IReadOnlyList<OncoTreeTumorTypeItem>? ExcludedTumorTypes { get; init; }
}

/// <summary>
/// One annotated variant of a sample. Mirrors <c>OncologyAnalyzer.AnnotatedSampleVariant</c>
/// (oncokb-annotator <c>AnnotatorCore.process_clinical_data</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Variant">The variant with its therapy associations.</param>
/// <param name="Diagnostic">OncoKB diagnostic level name of the row: Dx1, Dx2, Dx3 or None.</param>
/// <param name="Prognostic">OncoKB prognostic level name of the row: Px1, Px2, Px3 or None.</param>
public record AnnotatedSampleVariantItem(
    VariantActionabilityInputItem Variant,
    string Diagnostic,
    string Prognostic)
{
    /// <summary>Oncogenicity name of the variant (OncoKB), case-insensitive; null for Unknown.</summary>
    public string? Oncogenicity { get; init; }

    /// <summary>Germline pathogenicity name of the variant, case-insensitive; null for Unknown.</summary>
    public string? Pathogenicity { get; init; }

    /// <summary>Display name of the variant in the sample tables; null for gene + protein change.</summary>
    public string? VariantName { get; init; }
}

/// <summary>
/// A drug reported for one variant of a sample. Mirrors <c>OncologyAnalyzer.SampleTherapy</c>
/// (oncokb-annotator). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Drug">The drug.</param>
/// <param name="Variant">The variant it was reported for.</param>
public record SampleTherapyItem(string Drug, string Variant);

/// <summary>
/// An HLA allele pair with its allele-specific copy numbers. Mirrors
/// <c>OncologyAnalyzer.HlaAlleleCopyNumber</c> (LOHHLA, McGranahan et al. 2017, Cell 171(6):1259-1271).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Allele1">Name of the first allele.</param>
/// <param name="Allele1CopyNumber">Copy number of the first allele; LOHHLA's raw value may be negative.</param>
/// <param name="Allele2">Name of the second allele.</param>
/// <param name="Allele2CopyNumber">Copy number of the second allele; LOHHLA's raw value may be negative.</param>
/// <param name="AllelicImbalancePValue">P value of the allelic-imbalance test, in [0, 1].</param>
public record HlaAlleleCopyNumberItem(
    string Allele1,
    double Allele1CopyNumber,
    string Allele2,
    double Allele2CopyNumber,
    double AllelicImbalancePValue);

/// <summary>
/// A pairwise alignment. Mirrors <c>AlignmentResult</c> of <c>Seqeron.Genomics.Infrastructure</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="AlignedSequence1">First aligned row, gaps included.</param>
/// <param name="AlignedSequence2">Second aligned row, gaps included; same length as the first.</param>
/// <param name="Score">Alignment score.</param>
/// <param name="AlignmentType">Alignment type name, case-insensitive: Global, Local or SemiGlobal.</param>
/// <param name="StartPosition1">0-based start of the alignment in the first sequence.</param>
/// <param name="StartPosition2">0-based start of the alignment in the second sequence.</param>
/// <param name="EndPosition1">0-based end of the alignment in the first sequence.</param>
/// <param name="EndPosition2">0-based end of the alignment in the second sequence.</param>
public record AlignmentResultItem(
    string AlignedSequence1,
    string AlignedSequence2,
    int Score,
    string AlignmentType,
    int StartPosition1,
    int StartPosition2,
    int EndPosition1,
    int EndPosition2);

/// <summary>
/// A position at which two HLA alleles differ. Mirrors <c>OncologyAnalyzer.HlaMismatchSite</c>
/// (LOHHLA step 3). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Position1">1-based position in the first allele sequence.</param>
/// <param name="Position2">1-based position in the second allele sequence.</param>
public record HlaMismatchSiteItem(int Position1, int Position2);

/// <summary>
/// The span of a read over an HLA allele. Mirrors <c>OncologyAnalyzer.HlaReadSpan</c> (LOHHLA step 4).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Name">Read name; reads of one name are counted once.</param>
/// <param name="Start">1-based first covered position.</param>
/// <param name="End">1-based last covered position, not before the start.</param>
public record HlaReadSpanItem(string Name, int Start, int End);

/// <summary>
/// Tumour and normal depth at one position of an HLA allele. Mirrors
/// <c>OncologyAnalyzer.HlaPositionDepth</c> (LOHHLA). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Position">1-based position in the allele sequence.</param>
/// <param name="TumorDepth">Tumour read depth at the position (&gt;= 0).</param>
/// <param name="NormalDepth">Normal read depth at the position (&gt;= 0).</param>
public record HlaPositionDepthItem(int Position, int TumorDepth, int NormalDepth);

/// <summary>
/// The coverage of one HLA allele. Mirrors <c>OncologyAnalyzer.HlaAlleleCoverage</c> (LOHHLA).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Allele">Name of the allele.</param>
/// <param name="Depths">Depth per covered position; a position may not repeat.</param>
/// <param name="UniqueReadDepths">Depth per position from allele-unique reads only; may be empty.</param>
public record HlaAlleleCoverageItem(
    string Allele,
    IReadOnlyList<HlaPositionDepthItem> Depths,
    IReadOnlyList<HlaPositionDepthItem> UniqueReadDepths);

/// <summary>
/// One LOHHLA copy-number estimate with its t confidence interval. Mirrors
/// <c>OncologyAnalyzer.HlaCopyNumberEstimate</c> (McGranahan et al. 2017).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="CopyNumber">The estimated allele copy number.</param>
/// <param name="Lower">Lower bound of the 95 % interval; null when R's t.test gives none.</param>
/// <param name="Upper">Upper bound of the 95 % interval; null when R's t.test gives none.</param>
public record HlaCopyNumberEstimateItem(double CopyNumber, double? Lower, double? Upper);

/// <summary>
/// The four LOHHLA copy-number estimates of one allele. Mirrors
/// <c>OncologyAnalyzer.HlaAlleleCopyNumberEstimates</c> (McGranahan et al. 2017). Each is null when the
/// locus does not support it. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="BinnedWithBaf">Binned estimate using the BAF (LOHHLA <c>copyNum_withBAFBin</c>).</param>
/// <param name="BinnedWithoutBaf">Binned estimate without the BAF.</param>
/// <param name="PerSiteWithBaf">Per-site estimate using the BAF.</param>
/// <param name="PerSiteWithoutBaf">Per-site legacy estimate without the BAF.</param>
public record HlaAlleleCopyNumberEstimatesItem(
    HlaCopyNumberEstimateItem? BinnedWithBaf,
    HlaCopyNumberEstimateItem? BinnedWithoutBaf,
    HlaCopyNumberEstimateItem? PerSiteWithBaf,
    HlaCopyNumberEstimateItem? PerSiteWithoutBaf);

/// <summary>
/// A segment profile to screen for a complex rearrangement. Mirrors
/// <c>OncologyAnalyzer.ComplexRearrangementInput</c> (ONCO-SV-001).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="SegmentCopyNumbers">Total copy number per segment in genome order (&gt;= 0).</param>
/// <param name="StructuralVariantCount">Number of structural variants in the region (&gt;= 0).</param>
public record ComplexRearrangementInputItem(
    IReadOnlyList<int> SegmentCopyNumbers,
    int StructuralVariantCount);

/// <summary>Result of to_fda_evidence_level. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="FdaEvidenceLevel">FDA evidence level name: None, Level2 or Level3.</param>
public record ToFdaEvidenceLevelResult(string FdaEvidenceLevel);

/// <summary>Result of default_propagation_level. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Level">The level the evidence propagates to, or None.</param>
public record DefaultPropagationLevelResult(string Level);

/// <summary>Result of compare_oncokb_levels. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Comparison">Negative, zero or positive as the first level ranks below, equal to or above the second.</param>
public record CompareOncokbLevelsResult(int Comparison);

/// <summary>Result of classify_actionability_level. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Level">Highest level of the variant in the combined order, or None.</param>
public record ClassifyActionabilityLevelResult(string Level);

/// <summary>Result of assess_actionability. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Assessments">One assessment per input variant, in input order.</param>
public record AssessActionabilityResult(IReadOnlyList<ActionabilityAssessmentItem> Assessments);

/// <summary>Result of is_standard_care_level. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IsStandardCare">Whether the level is one of the standard-care levels 1, 2 and R1.</param>
public record IsStandardCareLevelResult(bool IsStandardCare);

/// <summary>Result of get_therapy_recommendations. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Associations">The therapy associations, most actionable first; empty when there are none.</param>
public record GetTherapyRecommendationsResult(IReadOnlyList<TherapyAssociationItem> Associations);

/// <summary>Result of assess_tumor_type_actionability. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Assessment">The actionability of the alteration in the queried tumour type.</param>
/// <param name="Therapies">The reported therapies, most actionable first.</param>
public record AssessTumorTypeActionabilityResult(
    ActionabilityAssessmentItem Assessment,
    IReadOnlyList<ResolvedTherapyItem> Therapies);

/// <summary>Result of assess_diagnostic_implications. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="HighestLevel">Highest diagnostic level present, or None.</param>
/// <param name="Implications">The curated implications that apply, as supplied.</param>
public record AssessDiagnosticImplicationsResult(
    string HighestLevel,
    IReadOnlyList<CuratedImplicationItem> Implications);

/// <summary>Result of assess_prognostic_implications. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="HighestLevel">Highest prognostic level present, or None.</param>
/// <param name="Implications">The curated implications that apply, as supplied.</param>
public record AssessPrognosticImplicationsResult(
    string HighestLevel,
    IReadOnlyList<CuratedPrognosticImplicationItem> Implications);

/// <summary>Result of assess_sample_actionability. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="HighestLevel">Highest therapeutic level of the sample in the combined order.</param>
/// <param name="HighestSensitiveLevel">Highest sensitivity level of the sample.</param>
/// <param name="HighestResistanceLevel">Highest resistance level of the sample.</param>
/// <param name="HighestDiagnosticLevel">Highest diagnostic level of the sample.</param>
/// <param name="HighestPrognosticLevel">Highest prognostic level of the sample.</param>
/// <param name="TherapiesByLevel">Drugs reported per level, keyed by the level name.</param>
/// <param name="SensitiveVariantCount">Distinct variants with a sensitivity level.</param>
/// <param name="ResistanceVariantCount">Distinct variants with a resistance level.</param>
/// <param name="DiagnosticVariantCount">Rows carrying a diagnostic level.</param>
/// <param name="PrognosticVariantCount">Rows carrying a prognostic level.</param>
/// <param name="VariantCount">Input rows (oncokb-annotator's #MUTATIONS).</param>
/// <param name="OncogenicVariants">Variants annotated as oncogenic.</param>
/// <param name="GermlinePathogenicVariants">Variants annotated as germline pathogenic.</param>
/// <param name="ResistanceVariants">Variants carrying a resistance level.</param>
public record AssessSampleActionabilityResult(
    string HighestLevel,
    string HighestSensitiveLevel,
    string HighestResistanceLevel,
    string HighestDiagnosticLevel,
    string HighestPrognosticLevel,
    IReadOnlyDictionary<string, IReadOnlyList<SampleTherapyItem>> TherapiesByLevel,
    int SensitiveVariantCount,
    int ResistanceVariantCount,
    int DiagnosticVariantCount,
    int PrognosticVariantCount,
    int VariantCount,
    IReadOnlyList<string> OncogenicVariants,
    IReadOnlyList<string> GermlinePathogenicVariants,
    IReadOnlyList<string> ResistanceVariants);

/// <summary>Result of parse_hla_allele. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Name">The canonical allele name, with the HLA- prefix where the gene carries one.</param>
/// <param name="Gene">The gene, the part before the '*'.</param>
/// <param name="Fields">The colon-separated fields, two to four of them.</param>
/// <param name="Suffix">Expression-status suffix name: None, Null, Low, Secreted, Cytoplasm, Aberrant or Questionable.</param>
/// <param name="AlleleGroup">First field, the allele group.</param>
/// <param name="Protein">Second field, the specific protein; empty when the name has one field.</param>
public record ParseHlaAlleleResult(
    string Name,
    string Gene,
    IReadOnlyList<string> Fields,
    string Suffix,
    string AlleleGroup,
    string Protein);

/// <summary>Result of parse_hla_allele_group. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Name">The canonical group name.</param>
/// <param name="Gene">The gene, the part before the '*'.</param>
/// <param name="Fields">The colon-separated fields: two for a P group, three for a G group.</param>
/// <param name="Kind">Group kind: P or G.</param>
public record ParseHlaAlleleGroupResult(
    string Name,
    string Gene,
    IReadOnlyList<string> Fields,
    string Kind);

/// <summary>Result of detect_hla_loh. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IsLoh">Whether exactly one allele is lost (copy number &lt; 0.5 and p &lt; 0.01, both strict).</param>
/// <param name="LostAllele">Which allele is lost: None, Allele1, Allele2 or Both.</param>
/// <param name="AllelicImbalanceSignificant">Whether the imbalance p value is below 0.01.</param>
public record DetectHlaLohResult(bool IsLoh, string LostAllele, bool AllelicImbalanceSignificant);

/// <summary>Result of find_hla_mismatch_sites. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Sites">The differing columns, as 1-based positions in both sequences.</param>
public record FindHlaMismatchSitesResult(IReadOnlyList<HlaMismatchSiteItem> Sites);

/// <summary>Result of count_hla_unique_reads. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Counts">Reads assigned to each distinct mismatch position, zero included.</param>
public record CountHlaUniqueReadsResult(IReadOnlyDictionary<int, int> Counts);

/// <summary>Result of estimate_hla_allele_loss. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Assessment">Whether the locus was assessed, else why not: NoMismatchSites, NoCoveredPosition or NoCoveredMismatchSite.</param>
/// <param name="Warnings">Flag names of the LOHHLA warnings, or None.</param>
/// <param name="CoveredMismatchSites">Mismatch sites covered in both alleles.</param>
/// <param name="SupportingSitePercent">Percentage of sites supporting the lower-coverage allele; null when not assessed.</param>
/// <param name="Allele1MedianLogR">Median logR of the first allele; null when not assessed.</param>
/// <param name="Allele2MedianLogR">Median logR of the second allele; null when not assessed.</param>
/// <param name="LowerCoverageAllele">The allele with the lower coverage: None, Allele1, Allele2 or Both.</param>
/// <param name="Allele1CopyNumbers">The four copy-number estimates of the first allele.</param>
/// <param name="Allele2CopyNumbers">The four copy-number estimates of the second allele.</param>
/// <param name="AllelicImbalancePValue">Paired t-test p value over the binned sites; null when R's t.test gives none.</param>
/// <param name="UnpairedPValue">Unpaired t-test p value over the binned sites; null when none.</param>
/// <param name="AllReadsPairedPValue">Paired p value over all reads; null when none.</param>
/// <param name="AllReadsUnpairedPValue">Unpaired p value over all reads; null when none.</param>
/// <param name="Loh">The LOH call; null when LOHHLA makes none.</param>
public record EstimateHlaAlleleLossResult(
    string Assessment,
    string Warnings,
    int CoveredMismatchSites,
    double? SupportingSitePercent,
    double? Allele1MedianLogR,
    double? Allele2MedianLogR,
    string LowerCoverageAllele,
    HlaAlleleCopyNumberEstimatesItem Allele1CopyNumbers,
    HlaAlleleCopyNumberEstimatesItem Allele2CopyNumbers,
    double? AllelicImbalancePValue,
    double? UnpairedPValue,
    double? AllReadsPairedPValue,
    double? AllReadsUnpairedPValue,
    DetectHlaLohResult? Loh);

/// <summary>Result of count_copy_number_state_oscillations. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="OscillationCount">Number of copy-number state transitions between adjacent segments.</param>
public record CountCopyNumberStateOscillationsResult(int OscillationCount);

/// <summary>Result of test_breakpoint_clustering. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="BreakpointCount">Number of breakpoints supplied.</param>
/// <param name="MeanGap">Mean distance between adjacent breakpoints.</param>
/// <param name="CoefficientOfVariation">Population standard deviation of the gaps over their mean.</param>
/// <param name="IsClustered">Whether the gaps are over-dispersed (coefficient of variation &gt; 1).</param>
/// <param name="PValue">P value of the clustering test; null when the test gives none.</param>
public record TestBreakpointClusteringResult(
    int BreakpointCount,
    double MeanGap,
    double CoefficientOfVariation,
    bool IsClustered,
    double? PValue);

/// <summary>Result of classify_complex_rearrangement. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Type">Rearrangement type name: NotComplex or Chromothripsis.</param>
/// <param name="Confidence">Chromothripsis confidence name: None, Low or High.</param>
/// <param name="OscillationCount">Number of copy-number state transitions.</param>
/// <param name="OscillatingSegmentCount">Longest run of adjacent oscillating segments.</param>
/// <param name="DistinctStateCount">Number of distinct copy-number states.</param>
/// <param name="StructuralVariantCount">Structural variants in the region, as supplied.</param>
public record ClassifyComplexRearrangementResult(
    string Type,
    string Confidence,
    int OscillationCount,
    int OscillatingSegmentCount,
    int DistinctStateCount,
    int StructuralVariantCount);
