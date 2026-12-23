using System.Text.Json.Serialization;

namespace Seqeron.Mcp.Oncology.Tools;

// A documented "null when undefined" member carries JsonIgnore(Condition = Never): the MCP serializer
// (McpJsonUtilities.DefaultOptions) otherwise drops null properties, contradicting the declared output
// schema (INV-7: an undefined statistic reaches the model as an explicit JSON null).

// ================================
// ctDNA detection (ONCO-CTDNA-001, ONCO-MRD-001)
// ================================

/// <summary>Result of ctdna_detection_probability. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="DetectionProbability">Poisson probability p = 1 - e^(-n*d*k) of sampling at least one mutant molecule.</param>
public record CtdnaDetectionProbabilityResult(double DetectionProbability);

/// <summary>Result of expected_mutant_molecules. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="ExpectedMutantMolecules">Poisson mean lambda = n*d*k of mutant molecules.</param>
public record ExpectedMutantMoleculesResult(double ExpectedMutantMolecules);

/// <summary>Result of is_ctdna_detected. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IsDetected">Whether the Poisson detection probability reaches the requested operating point.</param>
public record IsCtdnaDetectedResult(bool IsDetected);

/// <summary>Result of ctdna_tumor_fraction. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="TumorFraction">Twice the mean plasma variant allele fraction of the reporters.</param>
public record CtdnaTumorFractionResult(double TumorFraction);

/// <summary>Result of ctdna_mean_vaf. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="MeanVaf">Mean plasma variant allele fraction over the reporters.</param>
public record CtdnaMeanVafResult(double MeanVaf);

/// <summary>Result of haploid_genome_equivalents. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="GenomeEquivalents">Haploid genome equivalents of the cfDNA input mass.</param>
public record HaploidGenomeEquivalentsResult(double GenomeEquivalents);

// ================================
// MRD (ONCO-MRD-001)
// ================================

/// <summary>
/// One tracked tumour marker in a plasma sample. Mirrors <c>OncologyAnalyzer.TumorMarker</c>
/// (Reinert et al. 2019, JAMA Oncology 5(8):1124-1131).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Contig / chromosome identifier of the locus.</param>
/// <param name="Position">1-based reference position.</param>
/// <param name="ReferenceAllele">Reference allele.</param>
/// <param name="AlternateAllele">Alternate (mutant) allele.</param>
/// <param name="PlasmaAltReads">Mutant supporting reads in plasma (&gt;= 0, &lt;= PlasmaTotalReads).</param>
/// <param name="PlasmaTotalReads">Total covering reads in plasma (&gt;= 0).</param>
public record TumorMarkerItem(
    string Chromosome,
    int Position,
    string ReferenceAllele,
    string AlternateAllele,
    int PlasmaAltReads,
    int PlasmaTotalReads);

/// <summary>Result of is_mrd_variant_detected. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IsDetected">Whether the marker reaches the supporting-read cut-off.</param>
public record IsMrdVariantDetectedResult(bool IsDetected);

/// <summary>
/// Result of detect_mrd, and of one timepoint of track_variants_over_time.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Status">MRD status name: Positive or Negative.</param>
/// <param name="DetectedVariantCount">Markers that reached the supporting-read cut-off.</param>
/// <param name="TrackedVariantCount">Markers supplied.</param>
/// <param name="IntegratedMutantAlleleFraction">Depth-weighted aggregate mutant fraction over the markers.</param>
/// <param name="DetectionProbability">Poisson detection probability at the supplied genome equivalents.</param>
public record DetectMrdResult(
    string Status,
    int DetectedVariantCount,
    int TrackedVariantCount,
    double IntegratedMutantAlleleFraction,
    double DetectionProbability);

/// <summary>One timepoint of a longitudinal MRD track. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="TimepointIndex">0-based index of the timepoint in input order.</param>
/// <param name="Result">The MRD result of that timepoint.</param>
public record MrdTimepointItem(int TimepointIndex, DetectMrdResult Result);

/// <summary>Result of track_variants_over_time. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Timepoints">One result per timepoint, in input order.</param>
/// <param name="FirstPositiveIndex">Index of the earliest MRD-positive timepoint, or -1 when none is positive.</param>
public record TrackVariantsOverTimeResult(IReadOnlyList<MrdTimepointItem> Timepoints, int FirstPositiveIndex);

// ================================
// INVAR (ONCO-MRD-001)
// ================================

/// <summary>
/// A tracked patient-specific locus for INVAR ctDNA signal estimation. Mirrors
/// <c>OncologyAnalyzer.InvarLocus</c> (Wan et al. 2020, Science Translational Medicine 12(548):eaaz8084).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="PlasmaAltReads">Mutant supporting reads observed in plasma (&gt;= 0).</param>
/// <param name="PlasmaTotalReads">Total covering reads in plasma (&gt;= 0).</param>
/// <param name="TumorAlleleFraction">Tumour allele fraction TUMOUR_AF of the tracked variant, in (0, 1].</param>
/// <param name="BackgroundErrorRate">Background (non-reference) error rate e, in [0, 1).</param>
public record InvarLocusItem(
    int PlasmaAltReads,
    int PlasmaTotalReads,
    double TumorAlleleFraction,
    double BackgroundErrorRate)
{
    /// <summary>Read depth the background rate was estimated from (INVAR BACKGROUND_DP); 0 = not known.</summary>
    public long BackgroundDepth { get; init; }

    /// <summary>Mutation class and trinucleotide context pooled by IMAFv2; null = a group of its own.</summary>
    public string? MutationContext { get; init; }

    /// <summary>INVAR LOCUS_NOISE.PASS; default true.</summary>
    public bool LocusNoisePass { get; init; } = true;

    /// <summary>INVAR BOTH_STRANDS.PASS; default true.</summary>
    public bool BothStrandsPass { get; init; } = true;

    /// <summary>INVAR OUTLIER.PASS; default true.</summary>
    public bool OutlierPass { get; init; } = true;
}

/// <summary>Result of integrated_mutant_allele_fraction. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IntegratedMutantAlleleFraction">INVAR2 IMAFv2: the background-subtracted, depth-weighted mutant fraction.</param>
public record IntegratedMutantAlleleFractionResult(double IntegratedMutantAlleleFraction);

/// <summary>
/// Result of estimate_invar_signal and estimate_invar_signal_with_size, which differ only in whether the
/// fragment-size profile weighs the molecules.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="IntegratedMutantAlleleFractionV2">
/// INVAR2 IMAFv2; null for the per-molecule (size-weighted) estimator, whose input carries no locus table.
/// </param>
/// <param name="EstimatedTumorFraction">Maximum-likelihood ctDNA fraction p-hat of the INVAR EM estimator.</param>
/// <param name="LikelihoodRatio">INVAR_SCORE: logL(p-hat) - logL(p = 0), averaged per molecule.</param>
/// <param name="Detected">Whether a mutant read is present and the statistic reaches the detection threshold.</param>
/// <param name="LocusCount">Informative loci (molecules for the size-weighted estimator) used.</param>
public record EstimateInvarSignalResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? IntegratedMutantAlleleFractionV2,
    double EstimatedTumorFraction,
    double LikelihoodRatio,
    bool Detected,
    int LocusCount);

/// <summary>
/// One molecule covering a tracked locus, for the INVAR fragment-size-weighted test. Mirrors
/// <c>OncologyAnalyzer.InvarMolecule</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="IsMutant">Whether the molecule supports the tumour (alternate) allele.</param>
/// <param name="FragmentLength">cfDNA fragment length in bp, inside the size window of the profile.</param>
/// <param name="TumorAlleleFraction">Tumour allele fraction of the tracked variant, in (0, 1].</param>
/// <param name="BackgroundErrorRate">Background (non-reference) error rate, in [0, 1).</param>
public record InvarMoleculeItem(
    bool IsMutant,
    int FragmentLength,
    double TumorAlleleFraction,
    double BackgroundErrorRate)
{
    /// <summary>Read depth behind the background rate (INVAR BACKGROUND_DP); 0 = not known.</summary>
    public long BackgroundDepth { get; init; }
}

/// <summary>
/// A cfDNA fragment-size profile: the probability of each fragment length among mutant (tumour) and
/// wild-type (normal) molecules. Result of build_fragment_size_profile and input of
/// estimate_invar_signal_with_size / score_invar_control (Evidence rule 6: JSON in, JSON out).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="MinLength">Minimum fragment length of the size window.</param>
/// <param name="MaxLength">Maximum fragment length of the size window.</param>
/// <param name="MutantProbabilities">Length to probability for tumour-derived molecules; a missing length takes 1/(max-min+1).</param>
/// <param name="NormalProbabilities">Length to probability for wild-type molecules; a missing length takes 1/(max-min+1).</param>
public record FragmentSizeProfileItem(
    int MinLength,
    int MaxLength,
    IReadOnlyDictionary<int, double> MutantProbabilities,
    IReadOnlyDictionary<int, double> NormalProbabilities);

/// <summary>Result of exclude_sample_mutant_molecules. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Counts">Pooled mutant counts per fragment length after the sample's own mutant molecules were left out.</param>
public record ExcludeSampleMutantMoleculesResult(IReadOnlyDictionary<int, int> Counts);

/// <summary>One locus verdict of the INVAR outlier suppression. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Locus">The locus that was tested.</param>
/// <param name="IsOutlier">Whether the locus carries more mutant reads than the null ctDNA estimate allows.</param>
/// <param name="BinomialTailProbability">P(X &gt;= observed mutant reads) under the null estimate.</param>
public record InvarOutlierResultItem(InvarLocusItem Locus, bool IsOutlier, double BinomialTailProbability);

/// <summary>Result of suppress_outlier_loci. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Loci">One verdict per input locus, in input order.</param>
public record SuppressOutlierLociResult(IReadOnlyList<InvarOutlierResultItem> Loci);

/// <summary>
/// One control-sample observation at a tracked locus. Mirrors
/// <c>OncologyAnalyzer.ControlLocusObservation</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ControlSampleId">Identifier of the control sample (non-empty).</param>
/// <param name="AltForwardReads">Mutant reads on the forward strand (&gt;= 0).</param>
/// <param name="AltReverseReads">Mutant reads on the reverse strand (&gt;= 0).</param>
/// <param name="TotalReads">Total covering reads (&gt;= alt reads).</param>
public record ControlLocusObservationItem(
    string ControlSampleId,
    int AltForwardReads,
    int AltReverseReads,
    int TotalReads);

/// <summary>Result of estimate_locus_background. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="BackgroundErrorRate">INVAR BACKGROUND_AF: pooled mutant reads over pooled depth.</param>
/// <param name="ControlSampleCount">Distinct control samples seen.</param>
/// <param name="ControlSamplesWithSignal">Control samples carrying at least one mutant read.</param>
/// <param name="LocusNoisePass">INVAR LOCUS_NOISE.PASS verdict of the locus.</param>
/// <param name="BackgroundDepth">INVAR BACKGROUND_DP: the pooled control depth.</param>
public record EstimateLocusBackgroundResult(
    double BackgroundErrorRate,
    int ControlSampleCount,
    int ControlSamplesWithSignal,
    bool LocusNoisePass,
    long BackgroundDepth);

/// <summary>Result of passes_both_strands_filter. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="PassesFilter">INVAR BOTH_STRANDS.PASS verdict.</param>
public record PassesBothStrandsFilterResult(bool PassesFilter);

/// <summary>
/// One off-target (background) observation. Mirrors <c>OncologyAnalyzer.OffTargetObservation</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ReferenceBase">Reference base: a single A, C, G or T.</param>
/// <param name="AlternateBase">Alternate base: a single A, C, G or T other than the reference, or null for a reference-only depth row.</param>
/// <param name="Trinucleotide">Trinucleotide context; three bases whose middle base is the reference base.</param>
/// <param name="AltForwardReads">Mutant reads on the forward strand (&gt;= 0).</param>
/// <param name="AltReverseReads">Mutant reads on the reverse strand (&gt;= 0).</param>
/// <param name="TotalReads">Total covering reads (&gt;= alt reads).</param>
/// <param name="LocusNoisePass">INVAR LOCUS_NOISE.PASS of the record; default true.</param>
public record OffTargetObservationItem(
    string ReferenceBase,
    string? AlternateBase,
    string Trinucleotide,
    int AltForwardReads,
    int AltReverseReads,
    int TotalReads,
    bool LocusNoisePass = true);

/// <summary>
/// The background error rate of one mutation class and trinucleotide context. Mirrors
/// <c>OncologyAnalyzer.InvarContextBackground</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="MutationContext">Mutation class and context, e.g. A[C&gt;T]G.</param>
/// <param name="MutantReads">Pooled mutant reads of the class.</param>
/// <param name="Depth">Pooled reference depth of the class.</param>
/// <param name="BackgroundErrorRate">Mutant reads over depth.</param>
public record InvarContextBackgroundItem(
    string MutationContext,
    long MutantReads,
    long Depth,
    double BackgroundErrorRate);

/// <summary>Result of estimate_context_backgrounds. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Backgrounds">One background rate per mutation class and trinucleotide context.</param>
public record EstimateContextBackgroundsResult(IReadOnlyDictionary<string, InvarContextBackgroundItem> Backgrounds);

/// <summary>Result of is_invar_contamination_risk. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IsContaminationRisk">Whether the pooled patient-specific allele fraction exceeds the threshold.</param>
public record IsInvarContaminationRiskResult(bool IsContaminationRisk);

/// <summary>
/// One INVAR score observation of a sample. Mirrors <c>OncologyAnalyzer.InvarScoreObservation</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Score">The sample's INVAR_SCORE.</param>
/// <param name="MutantReadsPresent">Whether the sample carries at least one mutant read.</param>
/// <param name="InformativeReads">Informative reads behind the score.</param>
public record InvarScoreObservationItem(double Score, bool MutantReadsPresent, long InformativeReads);

/// <summary>Result of calibrate_invar_detection_threshold. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="ScoreThreshold">INVAR_SCORE cut-off of the calibrated operating point.</param>
/// <param name="Specificity">Share of usable control samples below the cut-off.</param>
public record CalibrateInvarDetectionThresholdResult(double ScoreThreshold, double Specificity);

/// <summary>Result of score_invar_control. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Scores">The sample's own score first, then the bootstrap resamples.</param>
public record ScoreInvarControlResult(IReadOnlyList<InvarScoreObservationItem> Scores);

// ================================
// CHIP (ONCO-CHIP-001)
// ================================

/// <summary>
/// A variant with clonal-haematopoiesis evidence. Mirrors <c>OncologyAnalyzer.ChipVariant</c>
/// (Steensma et al. 2015, Blood 126(1):9-16).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Contig / chromosome identifier of the locus.</param>
/// <param name="Position">1-based reference position.</param>
/// <param name="ReferenceAllele">Reference allele.</param>
/// <param name="AlternateAllele">Alternate (mutant) allele.</param>
/// <param name="Gene">HGNC gene symbol the variant falls in (compared case-insensitively).</param>
/// <param name="Vaf">Variant allele fraction in the sequenced sample, in [0, 1].</param>
/// <param name="AltReads">Mutant supporting reads at the locus (&gt;= 0); used as matched-WBC evidence.</param>
public record ChipVariantItem(
    string Chromosome,
    int Position,
    string ReferenceAllele,
    string AlternateAllele,
    string Gene,
    double Vaf,
    int AltReads = 0);

/// <summary>Result of is_canonical_chip_gene. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IsCanonicalChipGene">Whether the gene symbol belongs to the CHIP driver-gene panel.</param>
public record IsCanonicalChipGeneResult(bool IsCanonicalChipGene);

/// <summary>
/// Result of the three tools that return a subset of their input variants
/// (<c>identify_chip_variants</c>, <c>filter_chip</c>, <c>identify_who_chip_drivers</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Variants">The retained variants, in input order.</param>
public record ChipVariantsResult(IReadOnlyList<ChipVariantItem> Variants);

/// <summary>
/// A matched white-blood-cell observation. Mirrors <c>OncologyAnalyzer.WbcObservation</c>
/// (Bolton et al. 2020, Nature Genetics 52(11):1219-1226).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Contig / chromosome identifier of the locus.</param>
/// <param name="Position">1-based reference position.</param>
/// <param name="ReferenceAllele">Reference allele.</param>
/// <param name="AlternateAllele">Alternate (mutant) allele.</param>
/// <param name="Vaf">White-blood-cell variant allele fraction, in [0, 1].</param>
/// <param name="AltReads">Mutant supporting reads in the WBC sample (&gt;= 0).</param>
/// <param name="MaxPopulationFrequency">Highest gnomAD frequency in any population; 0 = not reported.</param>
public record WbcObservationItem(
    string Chromosome,
    int Position,
    string ReferenceAllele,
    string AlternateAllele,
    double Vaf,
    int AltReads = 0,
    double MaxPopulationFrequency = 0.0);

/// <summary>One origin call of the matched-WBC rule. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Variant">The tumour variant whose origin was called.</param>
/// <param name="Origin">Origin name: Tumor, Chip or Germline.</param>
/// <param name="WbcVaf">Matched-WBC allele fraction used, or 0 when the locus is absent from the WBC sample.</param>
/// <param name="WbcAltReads">Matched-WBC supporting reads used, or 0 when absent.</param>
public record VariantOriginCallItem(
    ChipVariantItem Variant,
    string Origin,
    double WbcVaf,
    int WbcAltReads);

/// <summary>Result of call_variant_origin. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Calls">One call per input variant, in input order.</param>
public record CallVariantOriginResult(IReadOnlyList<VariantOriginCallItem> Calls);

/// <summary>
/// A protein-level mutation as the WHO clonal-haematopoiesis criteria see it. Mirrors
/// <c>OncologyAnalyzer.ChipMutation</c> (Khoury et al. 2022, Leukemia 36:1703-1719, Suppl. Table S1).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Class">Mutation class name: Frameshift, Nonsense, SpliceSite, Missense, InFrameDeletion, InFrameInsertion, InFrameDelins or Other.</param>
/// <param name="FirstResidue">First affected residue (1-based), or null when unknown.</param>
/// <param name="LastResidue">Last affected residue (1-based, &gt;= FirstResidue), or null for a single residue / unknown.</param>
/// <param name="ReferenceResidue">Reference amino acid of a substitution, or null.</param>
/// <param name="AlternateResidues">Alternate amino acid(s) of a substitution, or null.</param>
/// <param name="Exon">Exon the change falls in, or null when unknown.</param>
public record ChipMutationItem(
    string Class,
    int? FirstResidue = null,
    int? LastResidue = null,
    string? ReferenceResidue = null,
    string? AlternateResidues = null,
    int? Exon = null);

/// <summary>Result of classify_who_chip_driver. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Status">WHO driver status name: Driver, NotDriver or Undetermined.</param>
public record ClassifyWhoChipDriverResult(string Status);

/// <summary>
/// One candidate of identify_who_chip_drivers: a variant and the protein-level mutation it encodes.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Variant">The variant with its allele fraction.</param>
/// <param name="Mutation">The protein-level mutation tested against the WHO criteria.</param>
public record WhoChipCandidateItem(ChipVariantItem Variant, ChipMutationItem Mutation);

/// <summary>
/// Optional annotation of a plasma cfDNA variant. Mirrors
/// <c>OncologyAnalyzer.CfDnaVariantAnnotation</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Quality">Variant quality score, or null when not reported.</param>
/// <param name="IsReadEdge">Whether the support sits at a read edge.</param>
/// <param name="IsSynonymous">Whether the change is synonymous.</param>
/// <param name="CalledInBiopsy">Whether the variant was also called in the matched biopsy.</param>
/// <param name="CalledInCfDna">Whether the variant was called in cfDNA; default true.</param>
/// <param name="BiopsyAltReads">Mutant reads in the biopsy, or null when not reported.</param>
public record CfDnaVariantAnnotationItem(
    double? Quality = null,
    bool IsReadEdge = false,
    bool IsSynonymous = false,
    bool CalledInBiopsy = false,
    bool CalledInCfDna = true,
    int? BiopsyAltReads = null);

/// <summary>
/// Paired plasma and matched white-blood-cell read counts of one variant. Mirrors
/// <c>OncologyAnalyzer.CfDnaWbcCounts</c> (Razavi et al. 2019, Nature Medicine 25:1928-1937).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Contig / chromosome identifier of the locus.</param>
/// <param name="Position">1-based reference position.</param>
/// <param name="ReferenceAllele">Reference allele.</param>
/// <param name="AlternateAllele">Alternate (mutant) allele.</param>
/// <param name="Gene">HGNC gene symbol (not used by the origin rule; reported back).</param>
/// <param name="CfDnaAltReads">Mutant reads in plasma (&gt;= 0, &lt;= CfDnaDepth).</param>
/// <param name="CfDnaDepth">Total covering reads in plasma (&gt;= 0).</param>
/// <param name="WbcAltReads">Mutant reads in the matched WBC sample (&gt;= 0, &lt;= WbcDepth).</param>
/// <param name="WbcDepth">Total covering reads in the matched WBC sample (&gt;= 0).</param>
/// <param name="Annotation">Optional quality / read-edge / synonymous / biopsy annotation.</param>
public record CfDnaWbcCountsItem(
    string Chromosome,
    int Position,
    string ReferenceAllele,
    string AlternateAllele,
    string Gene,
    int CfDnaAltReads,
    int CfDnaDepth,
    int WbcAltReads,
    int WbcDepth,
    CfDnaVariantAnnotationItem? Annotation = null);

/// <summary>One cfDNA origin call with its evidence. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Counts">The read counts the call was made from.</param>
/// <param name="Origin">Origin label name, e.g. WbcMatchedJoint, WbcMatchedRatio, Somatic, Germline, LowDepth, Ambiguous.</param>
/// <param name="Posterior">P(cfDNA allele frequency &gt;= k x WBC allele frequency | counts).</param>
/// <param name="SmoothedRatio">Smoothed cfDNA / WBC allele-fraction ratio.</param>
/// <param name="WbcScore">WBC evidence score AD_wbc / sqrt(AD_wbc + 2).</param>
/// <param name="Source">Source classification name derived from the origin and the biopsy data.</param>
/// <param name="IsWbcMatched">Whether the label attributes the variant to white blood cells.</param>
public record CfDnaOriginCallItem(
    CfDnaWbcCountsItem Counts,
    string Origin,
    double Posterior,
    double SmoothedRatio,
    double WbcScore,
    string Source,
    bool IsWbcMatched);

/// <summary>Result of call_cfdna_variant_origin. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Calls">One call per input count row, in input order.</param>
public record CallCfdnaVariantOriginResult(IReadOnlyList<CfDnaOriginCallItem> Calls);

/// <summary>Result of cfdna_exceeds_wbc_probability. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Probability">P(cfDNA allele frequency &gt;= k x WBC allele frequency | counts).</param>
public record CfdnaExceedsWbcProbabilityResult(double Probability);
