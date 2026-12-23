using System.Text.Json.Serialization;

namespace Seqeron.Mcp.Oncology.Tools;

// ================================
// Driver genes (ONCO-DRIVER-001)
// ================================

/// <summary>
/// One protein-level mutation of a gene. Mirrors <c>OncologyAnalyzer.GeneMutation</c>
/// (Vogelstein et al. 2013, Science 339:1546-1558).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gene">Gene symbol.</param>
/// <param name="ProteinPosition">1-based codon / residue position of the mutation.</param>
/// <param name="Consequence">
/// Mutation consequence name: Missense, Nonsense, Frameshift, SpliceSite, Other, InframeIndel or
/// TranslationStartSite.
/// </param>
public record GeneMutationItem(string Gene, int ProteinPosition, string Consequence);

/// <summary>
/// One entry of a cancer-hotspot set: a gene and the codon that recurs in it (Chang et al. 2016).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gene">Gene symbol.</param>
/// <param name="ProteinPosition">1-based codon position of the hotspot.</param>
public record HotspotItem(string Gene, int ProteinPosition);

/// <summary>
/// Result of classify_gene. Mirrors <c>OncologyAnalyzer.DriverGeneClassification</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gene">The gene the mutations belong to.</param>
/// <param name="Role">Driver-gene role name: Oncogene, TumorSuppressor or Ambiguous.</param>
/// <param name="TruncatingFraction">Fraction of inactivating (truncating) mutations.</param>
/// <param name="RecurrentMissenseFraction">Fraction of missense mutations at recurrent positions.</param>
/// <param name="MutationCount">Number of mutations the fractions were computed over.</param>
public record ClassifyGeneResult(
    string Gene,
    string Role,
    double TruncatingFraction,
    double RecurrentMissenseFraction,
    int MutationCount);

/// <summary>Result of score_driver_potential. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="DriverScore">The larger of the recurrent-missense and truncating fractions, in [0, 1].</param>
public record ScoreDriverPotentialResult(double DriverScore);

/// <summary>Result of match_cancer_hotspots. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IsHotspot">Whether the (gene, codon) pair is in the supplied hotspot set.</param>
public record MatchCancerHotspotsResult(bool IsHotspot);

/// <summary>Result of identify_driver_mutations. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Mutations">The subset of the input that falls in a curated driver gene, in input order.</param>
public record IdentifyDriverMutationsResult(IReadOnlyList<GeneMutationItem> Mutations);

// ================================
// Sequencing artifacts (ONCO-ARTIFACT-001)
// ================================

/// <summary>Result of giv_score. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Score">
/// Global imbalance value read1 / read2; null when the ratio is not finite (no read-2 observation against
/// a non-empty read 1).
/// </param>
public record GivScoreResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Score);

/// <summary>Result of strand_bias. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Score">GATK FisherStrand FS in Phred units; null when not finite.</param>
public record StrandBiasResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Score);

/// <summary>Result of strand_odds_ratio. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Score">GATK symmetric odds-ratio SOR; null when not finite.</param>
public record StrandOddsRatioResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Score);

/// <summary>
/// Strand- and read-resolved evidence of one candidate substitution. Mirrors
/// <c>OncologyAnalyzer.ArtifactObservation</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ReferenceAllele">Reference base (one of A, C, G, T).</param>
/// <param name="AlternateAllele">Alternate base (one of A, C, G, T).</param>
/// <param name="RefForward">Reference-supporting reads on the forward strand.</param>
/// <param name="RefReverse">Reference-supporting reads on the reverse strand.</param>
/// <param name="AltForward">Alternate-supporting reads on the forward strand.</param>
/// <param name="AltReverse">Alternate-supporting reads on the reverse strand.</param>
/// <param name="AltReadsR1">Alternate-supporting reads in read 1.</param>
/// <param name="AltReadsR2">Alternate-supporting reads in read 2.</param>
public record ArtifactObservationItem(
    string ReferenceAllele,
    string AlternateAllele,
    int RefForward,
    int RefReverse,
    int AltForward,
    int AltReverse,
    int AltReadsR1,
    int AltReadsR2);

/// <summary>
/// One artifact call. Mirrors <c>OncologyAnalyzer.ArtifactCall</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Type">Artifact type name: None, FfpeDeamination or OxoG.</param>
/// <param name="GivScore">Global imbalance value read1 / read2; null when not finite.</param>
/// <param name="StrandBiasPhred">GATK FisherStrand FS in Phred units; null when not finite.</param>
/// <param name="IsArtifact">Whether the evidence crosses the damage thresholds.</param>
public record ArtifactCallItem(
    string Type,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? GivScore,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? StrandBiasPhred,
    bool IsArtifact);

/// <summary>Result of classify_artifact. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Type">Artifact type name: None, FfpeDeamination or OxoG.</param>
/// <param name="GivScore">Global imbalance value read1 / read2; null when not finite.</param>
/// <param name="StrandBiasPhred">GATK FisherStrand FS in Phred units; null when not finite.</param>
/// <param name="IsArtifact">Whether the evidence crosses the damage thresholds.</param>
public record ClassifyArtifactResult(
    string Type,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? GivScore,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? StrandBiasPhred,
    bool IsArtifact);

/// <summary>Result of detect_oxog_artifacts. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Calls">One call per input observation, in input order.</param>
public record DetectOxogArtifactsResult(IReadOnlyList<ArtifactCallItem> Calls);

/// <summary>Result of filter_artifacts. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Variants">The observations that survive the artifact filter, in input order.</param>
public record FilterArtifactsResult(IReadOnlyList<ArtifactObservationItem> Variants);

/// <summary>
/// One substitution-family damage row of estimate_oxidative_damage. Mirrors
/// <c>OncologyAnalyzer.GivEstimate</c> (Damage-estimator <c>estimate_damage.pl</c>; Chen et al. 2017).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ReferenceBase">Reference base of the family.</param>
/// <param name="ReadBase">Observed read base of the family.</param>
/// <param name="VariantType">The family label, reference base and read base joined by an underscore.</param>
/// <param name="Count">Number of reads in the family.</param>
/// <param name="Frequency">Family count over the reference-base totals.</param>
/// <param name="GivScore">Family frequency over that of its reverse complement; null when not finite.</param>
public record GivEstimateResult(
    string ReferenceBase,
    string ReadBase,
    string VariantType,
    long Count,
    double Frequency,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? GivScore);

/// <summary>Result of estimate_oxidative_damage. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Estimates">One row per substitution family, in the reference tool's order.</param>
public record EstimateOxidativeDamageResult(IReadOnlyList<GivEstimateResult> Estimates);

/// <summary>
/// Read-orientation counts of one candidate site. Mirrors <c>OncologyAnalyzer.ReadOrientationSite</c>
/// (GATK <c>LearnReadOrientationModel</c> / <c>ReadOrientationFilter</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ReferenceContext">The three-base reference context, the site being the middle base.</param>
/// <param name="AlternateAllele">Alternate base (one of A, C, G, T), different from the middle base.</param>
/// <param name="RefF1R2">Reference-supporting reads in the F1R2 orientation.</param>
/// <param name="RefF2R1">Reference-supporting reads in the F2R1 orientation.</param>
/// <param name="AltF1R2">Alternate-supporting reads in the F1R2 orientation.</param>
/// <param name="AltF2R1">Alternate-supporting reads in the F2R1 orientation.</param>
/// <param name="OtherCount">Reads supporting neither allele.</param>
public record ReadOrientationSiteItem(
    string ReferenceContext,
    string AlternateAllele,
    int RefF1R2,
    int RefF2R1,
    int AltF1R2,
    int AltF2R1,
    int OtherCount = 0);

/// <summary>
/// The learned prior of one reference context. Mirrors <c>OncologyAnalyzer.ReadOrientationPrior</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ReferenceContext">The three-base reference context this prior belongs to.</param>
/// <param name="Probabilities">
/// Prior probability of each of the 12 artifact / genotype states, in the order F1R2A, F1R2C, F1R2G,
/// F1R2T, F2R1A, F2R1C, F2R1G, F2R1T, HomRef, GermlineHet, SomaticHet, HomVar.
/// </param>
/// <param name="NumExamples">Sites of this context the EM saw.</param>
/// <param name="NumAltExamples">Sites of this context that carry an alternate read.</param>
public record ReadOrientationPriorItem(
    string ReferenceContext,
    IReadOnlyList<double> Probabilities,
    int NumExamples,
    int NumAltExamples);

/// <summary>Result of learn_read_orientation_model. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Priors">The prior of every three-base reference context, keyed by that context.</param>
public record LearnReadOrientationModelResult(IReadOnlyDictionary<string, ReadOrientationPriorItem> Priors);

/// <summary>
/// Result of read_orientation_artifact_probability.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ArtifactProbability">
/// Posterior probability in [0, 1] that the alternate allele is a read-orientation artifact; null when not
/// finite. 0 for a reference context that is not modelled (a base other than A, C, G, T).
/// </param>
public record ReadOrientationArtifactProbabilityResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? ArtifactProbability);

// ================================
// Cancer-variant annotation (ONCO-ANNOT-001)
// ================================

/// <summary>
/// A cancer variant with the evidence an AMP/ASCO/CAP tier assignment needs. Mirrors
/// <c>OncologyAnalyzer.CancerVariantAnnotationInput</c> (Li et al. 2017, J Mol Diagn 19(1):4-23).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gene">Gene symbol.</param>
/// <param name="ProteinChange">Protein-level change, e.g. p.V600E.</param>
/// <param name="EvidenceLevel">Clinical evidence level name: None, A, B, C or D.</param>
/// <param name="PopulationMaf">Population minor allele frequency in [0, 1].</param>
/// <param name="HasCancerAssociation">Whether the variant has a published cancer association.</param>
/// <param name="HasBenignEvidence">Whether the variant has published benign evidence.</param>
public record CancerVariantAnnotationInputItem(
    string Gene,
    string ProteinChange,
    string EvidenceLevel,
    double PopulationMaf,
    bool HasCancerAssociation,
    bool HasBenignEvidence = false);

/// <summary>Result of classify_variant_tier. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Tier">
/// Variant tier name: TierI_StrongClinicalSignificance, TierII_PotentialClinicalSignificance,
/// TierIII_UnknownClinicalSignificance or TierIV_BenignOrLikelyBenign.
/// </param>
public record ClassifyVariantTierResult(string Tier);

/// <summary>
/// One annotated cancer variant. Mirrors <c>OncologyAnalyzer.CancerVariantAnnotation</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Variant">The variant that was annotated.</param>
/// <param name="Tier">The AMP/ASCO/CAP tier name.</param>
public record CancerVariantAnnotationItem(CancerVariantAnnotationInputItem Variant, string Tier);

/// <summary>Result of annotate_cancer_variants. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Annotations">One annotation per input variant, in input order.</param>
public record AnnotateCancerVariantsResult(IReadOnlyList<CancerVariantAnnotationItem> Annotations);

/// <summary>Result of get_cosmic_annotation. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="CosmicId">The catalogued COSMIC identifier, or null when the variant is not catalogued.</param>
public record GetCosmicAnnotationResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] string? CosmicId);
