using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region CallSomaticMutations

    /// <summary>
    /// Classifies each tumor variant as somatic, germline, or not-detected by comparing the tumor and
    /// matched-normal allele frequencies. A variant is <see cref="SomaticStatus.Somatic"/> when its tumor
    /// VAF is at or above <paramref name="tumorVafThreshold"/> (present in tumor) and its matched-normal
    /// VAF is at or below <paramref name="normalVafThreshold"/> (absent from the normal, i.e. the normal is
    /// homozygous reference). This realizes the somatic state S = {(f_t, f_n): f_t ≠ f_n} restricted to a
    /// ref/ref normal genotype (Saunders et al. 2012; Kim et al. 2018).
    /// <para>
    /// This is a deterministic VAF-threshold rule (tumor limit of detection τ_t, normal absence ceiling τ_n),
    /// not a probabilistic caller: it does not weigh read depth or base quality. The published Strelka joint
    /// allele-frequency model is available as
    /// <see cref="CallStrelkaSomaticSnv(StrelkaSnvSite, StrelkaSnvModelOptions?)"/> (indels:
    /// <see cref="CallStrelkaSomaticIndel"/>) and the Mutect2
    /// likelihood model (TLOD/NLOD) is available as
    /// <see cref="CallSomaticMutationsMutect2(IEnumerable{VariantObservation}, int, bool, double, double)"/>.
    /// </para>
    /// </summary>
    /// <param name="variants">Tumor variant observations with matched-normal read evidence.</param>
    /// <param name="tumorVafThreshold">Minimum tumor VAF for presence (default <see cref="DefaultTumorVafThreshold"/>).</param>
    /// <param name="normalVafThreshold">Maximum normal VAF for absence (default <see cref="DefaultNormalVafThreshold"/>).</param>
    /// <returns>One <see cref="SomaticCall"/> per input variant, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A threshold is outside [0, 1].</exception>
    public static IReadOnlyList<SomaticCall> CallSomaticMutations(
        IEnumerable<VariantObservation> variants,
        double tumorVafThreshold = DefaultTumorVafThreshold,
        double normalVafThreshold = DefaultNormalVafThreshold)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentGuard.ThrowIfNotFraction(tumorVafThreshold);
        ArgumentGuard.ThrowIfNotFraction(normalVafThreshold);

        var calls = new List<SomaticCall>();
        foreach (var variant in variants)
        {
            calls.Add(Classify(variant, tumorVafThreshold, normalVafThreshold));
        }

        return calls;
    }

    /// <summary>
    /// Classifies a single variant. See <see cref="CallSomaticMutations(IEnumerable{VariantObservation}, double, double)"/>.
    /// </summary>
    public static SomaticCall Classify(
        VariantObservation variant,
        double tumorVafThreshold = DefaultTumorVafThreshold,
        double normalVafThreshold = DefaultNormalVafThreshold)
    {
        ArgumentGuard.ThrowIfNotFraction(tumorVafThreshold);
        ArgumentGuard.ThrowIfNotFraction(normalVafThreshold);

        double tumorVaf = CalculateVaf(variant.TumorAltReads, variant.TumorTotalReads);
        double normalVaf = CalculateVaf(variant.NormalAltReads, variant.NormalTotalReads);

        SomaticStatus status;
        if (tumorVaf < tumorVafThreshold)
        {
            // Not present in the tumor above the detection limit (Yan et al. 2021).
            status = SomaticStatus.NotDetected;
        }
        else if (normalVaf <= normalVafThreshold)
        {
            // Present in tumor, absent in normal (ref/ref) → somatic (Saunders et al. 2012).
            status = SomaticStatus.Somatic;
        }
        else
        {
            // Present in both tumor and normal → germline (Benjamin et al. 2019, Mutect2).
            status = SomaticStatus.Germline;
        }

        double score = status == SomaticStatus.Somatic
            ? CalculateSomaticScore(tumorVaf, normalVaf)
            : 0.0;

        return new SomaticCall(variant, tumorVaf, normalVaf, status, score);
    }

    #endregion


    #region FilterGermlineVariants

    /// <summary>
    /// Removes germline variants, returning only somatic calls. A variant is filtered out as germline
    /// when its matched-normal VAF exceeds <paramref name="normalVafThreshold"/>, mirroring Mutect2's rule
    /// of skipping variants clearly present in the matched normal (Benjamin et al. 2019). Variants not
    /// detected in the tumor (below <paramref name="tumorVafThreshold"/>) are also excluded.
    /// </summary>
    /// <param name="variants">Tumor variant observations with matched-normal read evidence.</param>
    /// <param name="tumorVafThreshold">Minimum tumor VAF for presence (default <see cref="DefaultTumorVafThreshold"/>).</param>
    /// <param name="normalVafThreshold">Maximum normal VAF for absence (default <see cref="DefaultNormalVafThreshold"/>).</param>
    /// <returns>The subset of variants classified as <see cref="SomaticStatus.Somatic"/>, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    public static IReadOnlyList<SomaticCall> FilterGermlineVariants(
        IEnumerable<VariantObservation> variants,
        double tumorVafThreshold = DefaultTumorVafThreshold,
        double normalVafThreshold = DefaultNormalVafThreshold)
    {
        ArgumentNullException.ThrowIfNull(variants);

        return CallSomaticMutations(variants, tumorVafThreshold, normalVafThreshold)
            .Where(c => c.Status == SomaticStatus.Somatic)
            .ToList();
    }

    #endregion


    #region CalculateSomaticScore

    /// <summary>
    /// Computes a deterministic somatic-confidence score in [0, 1] from a variant's read evidence. The
    /// score increases with tumor presence (f_t) and with the separation f_t − f_n between tumor and normal
    /// allele frequencies, reflecting the somatic criterion that f_t ≠ f_n with the normal at ref/ref
    /// (Saunders et al. 2012). When the normal VAF equals or exceeds the tumor VAF the score is 0
    /// (no somatic evidence).
    /// </summary>
    /// <param name="variant">The variant observation to score.</param>
    /// <returns>Somatic confidence in [0, 1].</returns>
    public static double CalculateSomaticScore(VariantObservation variant)
    {
        double tumorVaf = CalculateVaf(variant.TumorAltReads, variant.TumorTotalReads);
        double normalVaf = CalculateVaf(variant.NormalAltReads, variant.NormalTotalReads);
        return CalculateSomaticScore(tumorVaf, normalVaf);
    }

    /// <summary>
    /// Computes the somatic-confidence score from tumor and normal allele frequencies:
    /// score = max(0, f_t − f_n), bounded in [0, 1] because both VAFs are in [0, 1].
    /// </summary>
    private static double CalculateSomaticScore(double tumorVaf, double normalVaf)
    {
        // Separation between tumor and normal allele frequencies; 0 when the normal carries the allele
        // at or above the tumor level (no somatic signal). Bounded in [0, 1] since both VAFs are in [0, 1].
        double separation = tumorVaf - normalVaf;
        return separation > 0.0 ? separation : 0.0;
    }

    #endregion


    #region Mutect2 somatic likelihoods model (pileup and read x allele likelihood-matrix forms)

    /// <summary>
    /// Mutect2 default <c>--tumor-lod-to-emit</c>: an alt allele is emitted only when its tumor log10 odds
    /// (TLOD) exceeds 3.0. Source: GATK <c>M2ArgumentCollection.DEFAULT_EMISSION_LOG_10_ODDS = 3.0</c>
    /// (broadinstitute/gatk, tools/walkers/mutect/M2ArgumentCollection.java).
    /// </summary>
    public const double DefaultMutect2TumorLog10OddsThreshold = 3.0;

    /// <summary>
    /// Mutect2 default <c>--normal-lod</c>: with a matched normal, an allele is genotyped as somatic only
    /// when the normal log10 odds of hom-ref versus het (NLOD) exceeds 2.2; otherwise it is skipped as
    /// germline. Source: GATK <c>M2ArgumentCollection.DEFAULT_NORMAL_LOG_10_ODDS = 2.2</c>.
    /// </summary>
    public const double DefaultMutect2NormalLog10OddsThreshold = 2.2;

    /// <summary>
    /// Mutect2 default <c>--phred-scaled-global-read-mismapping-rate</c> (45): each read's likelihood under
    /// any allele is floored at (best allele likelihood) × 10^(−45/10). Source: GATK
    /// <c>LikelihoodEngineArgumentCollection.phredScaledGlobalReadMismappingRate = 45</c>, applied by
    /// <c>SomaticGenotypingEngine</c> through <c>AlleleLikelihoods.normalizeLikelihoods</c>.
    /// </summary>
    public const int DefaultMutect2GlobalReadMismappingRatePhred = 45;

    /// <summary>
    /// Pair-HMM tri-state correction: a mismatching base of quality Q has likelihood ε/3 (ε = 10^(−Q/10)),
    /// the error spread over the three other bases. Source: GATK <c>PairHMM.TRISTATE_CORRECTION = 3.0</c>.
    /// </summary>
    private const double PairHmmTristateCorrection = 3.0;

    /// <summary>
    /// Mutect2 default <c>--base-quality-score-threshold</c> (18): before the Pair-HMM, a base quality below this
    /// value is replaced by <see cref="Mutect2MinUsableBaseQuality"/>. Source: GATK
    /// <c>PairHMM.BASE_QUALITY_SCORE_THRESHOLD = 18</c>, applied by
    /// <c>PairHMMLikelihoodCalculationEngine.capMinimumReadQualities</c>.
    /// </summary>
    public const int DefaultMutect2BaseQualityScoreThreshold = 18;

    /// <summary>GATK <c>QualityUtils.MIN_USABLE_Q_SCORE = 6</c>, the quality assigned to sub-threshold bases.</summary>
    private const int Mutect2MinUsableBaseQuality = 6;

    /// <summary>Largest Phred value a GATK/SAM quality byte can hold here (MAPQ 255, base qualities &lt; 128).</summary>
    private const int Mutect2MaxQuality = 255;

    /// <summary>
    /// Convergence threshold of the Dirichlet mean-field iteration (L1 change / total &lt; 0.001).
    /// Source: GATK <c>SomaticLikelihoodsEngine.CONVERGENCE_THRESHOLD = 0.001</c>.
    /// </summary>
    private const double Mutect2ConvergenceThreshold = 0.001;

    /// <summary>Responsibility below which a likelihood term is dropped (GATK <c>NEGLIGIBLE_RESPONSIBILITY = 1e-10</c>).</summary>
    private const double Mutect2NegligibleResponsibility = 1.0e-10;

    /// <summary>x·ln x is treated as 0 below this x (GATK <c>SomaticLikelihoodsEngine.xLogx</c> cut-off 1e-8).</summary>
    private const double Mutect2EntropyCutoff = 1.0e-8;

    /// <summary>
    /// Result of the Mutect2 somatic likelihoods model for one variant.
    /// </summary>
    /// <param name="Variant">The variant that was classified.</param>
    /// <param name="TumorVaf">Empirical tumor VAF f_t = altReads / totalReads.</param>
    /// <param name="NormalVaf">Empirical matched-normal VAF f_n (0 when uncovered).</param>
    /// <param name="TumorLog10Odds">Mutect2 TLOD: log10 evidence ratio of {ref, alt} vs {ref} in the tumor.</param>
    /// <param name="NormalLog10Odds">
    /// Mutect2 NLOD: log10 odds that the normal is hom-ref rather than het (NaN when no matched normal).
    /// </param>
    /// <param name="Status">Somatic (TLOD &gt; τ_T and, with a normal, NLOD &gt; τ_N); Germline (TLOD &gt; τ_T, NLOD ≤ τ_N); NotDetected (TLOD ≤ τ_T).</param>
    public readonly record struct Mutect2SomaticCall(
        VariantObservation Variant,
        double TumorVaf,
        double NormalVaf,
        double TumorLog10Odds,
        double NormalLog10Odds,
        SomaticStatus Status)
    {
        /// <summary>
        /// Mutect2's Bayesian allele-fraction estimate of the alt allele in the tumor (the VCF <c>FORMAT/AF</c>
        /// value): β_alt / (β_ref + β_alt), the mean of the Dirichlet posterior β = α + Σ_r z̄_r with flat prior
        /// α = (1, 1) (GATK <c>SomaticGenotypingEngine.addGenotypes</c>). 0.5 (the prior mean) for an empty
        /// pileup. Differs from the empirical <see cref="TumorVaf"/> by the pseudocounts and base-quality
        /// weighting. GATK reports it only for emitted alleles; here it is computed for every input.
        /// </summary>
        public double TumorAlleleFraction { get; init; }

        /// <summary>
        /// The same estimate for the matched-normal sample (GATK writes <c>FORMAT/AF</c> per sample);
        /// NaN when there is no matched normal.
        /// </summary>
        public double NormalAlleleFraction { get; init; }
    }

    /// <summary>One read (fragment) covering a variant site.</summary>
    /// <param name="BaseQuality">Phred base quality of the read base at the site (0–255).</param>
    /// <param name="MappingQuality">
    /// Read mapping quality; when given, the base quality is capped by it as in Mutect2. Null applies no cap.
    /// </param>
    public readonly record struct Mutect2Read(int BaseQuality, int? MappingQuality = null);

    /// <summary>Reads of one sample at a biallelic site, split by the allele their base supports.</summary>
    /// <param name="RefReads">Reads whose base is the reference allele.</param>
    /// <param name="AltReads">Reads whose base is the alternate allele.</param>
    /// <param name="OtherReads">
    /// Optional reads whose base matches neither allele. Mutect2 keeps them in the likelihood matrix as equally
    /// unlikely (ε/3) under both alleles.
    /// </param>
    public sealed record Mutect2Pileup(
        IReadOnlyList<Mutect2Read> RefReads,
        IReadOnlyList<Mutect2Read> AltReads,
        IReadOnlyList<Mutect2Read>? OtherReads = null);

    /// <summary>A variant site with per-read tumor and (optionally) matched-normal evidence.</summary>
    /// <param name="Chromosome">Chromosome name.</param>
    /// <param name="Position">1-based position.</param>
    /// <param name="ReferenceAllele">Reference allele.</param>
    /// <param name="AlternateAllele">Alternate allele.</param>
    /// <param name="Tumor">Tumor reads.</param>
    /// <param name="Normal">Matched-normal reads; null selects tumor-only mode (an empty pileup is an uncovered normal).</param>
    public sealed record Mutect2ReadEvidence(
        string Chromosome,
        int Position,
        string ReferenceAllele,
        string AlternateAllele,
        Mutect2Pileup Tumor,
        Mutect2Pileup? Normal = null);

    /// <summary>
    /// A site with any number of alternate alleles (SNVs, MNVs, indels) described by read x allele
    /// log-likelihood matrices, the input of GATK <c>SomaticGenotypingEngine</c> after marginalizing haplotype
    /// likelihoods to the alleles of the site.
    /// </summary>
    /// <param name="Chromosome">Chromosome name.</param>
    /// <param name="Position">1-based position.</param>
    /// <param name="ReferenceAllele">Reference allele (matrix column 0).</param>
    /// <param name="AlternateAlleles">Alternate alleles; <c>AlternateAlleles[i]</c> is matrix column i + 1.</param>
    /// <param name="Tumor">
    /// One row per tumor read (or fragment), one natural-log likelihood ln P(read | allele) per allele
    /// (reference first). Only differences within a row matter. A GATK/Pair-HMM log10 likelihood is converted
    /// by multiplying by ln 10.
    /// </param>
    /// <param name="Normal">Matched-normal matrix; null selects tumor-only mode (no rows = uncovered normal).</param>
    public sealed record Mutect2LikelihoodSite(
        string Chromosome,
        int Position,
        string ReferenceAllele,
        IReadOnlyList<string> AlternateAlleles,
        IReadOnlyList<IReadOnlyList<double>> Tumor,
        IReadOnlyList<IReadOnlyList<double>>? Normal = null);

    /// <summary>Mutect2 statistics of one alternate allele.</summary>
    /// <param name="AlternateAllele">The alternate allele.</param>
    /// <param name="TumorLog10Odds">
    /// TLOD: log10 evidence of all alleles of the site minus that of all alleles except this one.
    /// </param>
    /// <param name="NormalLog10Odds">NLOD: log10 odds hom-ref vs ref/alt het in the normal (NaN tumor-only).</param>
    /// <param name="NormalArtifactLog10Odds">NALOD: the TLOD computation applied to the normal (NaN tumor-only).</param>
    /// <param name="TumorAlleleFraction">
    /// Posterior mean allele fraction (<c>FORMAT/AF</c>) over the reference and the emitted alternate alleles,
    /// as GATK <c>addGenotypes</c>. For an allele that is not emitted (GATK reports none) it is computed over
    /// the reference, the emitted alleles and this allele.
    /// </param>
    /// <param name="NormalAlleleFraction">The same for the normal (NaN tumor-only).</param>
    /// <param name="Status">
    /// NotDetected (TLOD ≤ τ_T: not emitted); Germline (emitted, NLOD ≤ τ_N); otherwise Somatic.
    /// </param>
    public sealed record Mutect2AlleleCall(
        string AlternateAllele,
        double TumorLog10Odds,
        double NormalLog10Odds,
        double NormalArtifactLog10Odds,
        double TumorAlleleFraction,
        double NormalAlleleFraction,
        SomaticStatus Status);

    /// <summary>Mutect2 result of one (possibly multiallelic) site.</summary>
    /// <param name="Chromosome">Chromosome name.</param>
    /// <param name="Position">1-based position.</param>
    /// <param name="ReferenceAllele">Reference allele.</param>
    /// <param name="Alleles">One entry per alternate allele, in input order.</param>
    /// <param name="TumorReadCount">Rows of the tumor matrix.</param>
    /// <param name="NormalReadCount">Rows of the normal matrix (0 tumor-only).</param>
    public sealed record Mutect2SiteCall(
        string Chromosome,
        int Position,
        string ReferenceAllele,
        IReadOnlyList<Mutect2AlleleCall> Alleles,
        int TumorReadCount,
        int NormalReadCount)
    {
        /// <summary>
        /// True when at least one allele is Somatic, i.e. Mutect2 writes the site (it then lists every emitted
        /// allele, germline ones included, for <c>FilterMutectCalls</c>).
        /// </summary>
        public bool IsEmitted => Alleles.Any(a => a.Status == SomaticStatus.Somatic);
    }

    /// <summary>
    /// Classifies tumor variants with the GATK Mutect2 somatic likelihoods model evaluated on a biallelic
    /// pileup (Benjamin et al. 2019, <c>docs/mutect/mutect.tex</c>; <c>SomaticGenotypingEngine</c>):
    /// <list type="number">
    /// <item><description>Read likelihoods from base quality Q (Pair-HMM form): a read matching an allele has
    /// likelihood 1−ε, a mismatching read ε/3, ε = 10^(−Q/10); each read's worse likelihood is floored at the
    /// best × 10^(−4.5) (global mismapping rate Q45).</description></item>
    /// <item><description>TLOD = [ln P(R | {ref, alt}) − ln P(R | {ref})] / ln 10, where the evidence is the
    /// variational (mean-field Dirichlet, flat prior α = (1, 1)) model evidence of
    /// <c>SomaticLikelihoodsEngine.logEvidence</c>.</description></item>
    /// <item><description>NLOD = [Σ_r ln ℓ_r,ref − Σ_r (ln(ℓ_r,ref + ℓ_r,alt) + ln ½)] / ln 10 — hom-ref vs
    /// het in the normal (<c>diploidAltLogOdds</c>).</description></item>
    /// <item><description>Emit when TLOD &gt; <paramref name="tumorLog10OddsThreshold"/>; with a matched normal
    /// the allele is somatic only if NLOD &gt; <paramref name="normalLog10OddsThreshold"/>, otherwise it is
    /// skipped as germline. Tumor-only (<paramref name="hasMatchedNormal"/> = false) skips the normal test.</description></item>
    /// </list>
    /// Read counts are the only evidence available in <see cref="VariantObservation"/>, so every read is
    /// assigned the same base quality <paramref name="baseQuality"/> and ref reads = total − alt (biallelic
    /// site); use <see cref="CallSomaticMutationsMutect2(IEnumerable{Mutect2ReadEvidence}, double, double, int)"/>
    /// for per-read qualities. As in Mutect2, a quality below
    /// <see cref="DefaultMutect2BaseQualityScoreThreshold"/> is replaced by 6. The likelihoods are those of the
    /// variant base under the ungapped alignment (the shared likelihood of the other read bases cancels in both
    /// log-odds). Not modelled here (they need full reads or act in <c>FilterMutectCalls</c>): local assembly,
    /// haplotype Pair-HMM gap paths, fragment merging / PCR-quality capping of overlapping mates,
    /// germline-resource population priors and the post-call filters.
    /// </summary>
    /// <param name="variants">Tumor variant observations with matched-normal read evidence.</param>
    /// <param name="baseQuality">Phred base quality Q (≥ 1) assigned to every read.</param>
    /// <param name="hasMatchedNormal">
    /// True for tumor–normal mode (the NLOD test is applied even when the normal has zero coverage, where
    /// NLOD = 0 and the allele is skipped as in Mutect2); false for tumor-only mode (ℓ_n = 1).
    /// </param>
    /// <param name="tumorLog10OddsThreshold">TLOD emission threshold (default 3.0).</param>
    /// <param name="normalLog10OddsThreshold">NLOD threshold (default 2.2).</param>
    /// <returns>One <see cref="Mutect2SomaticCall"/> per input variant, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="baseQuality"/> &lt; 1, a threshold is NaN/infinite, or a variant has invalid read counts.
    /// </exception>
    public static IReadOnlyList<Mutect2SomaticCall> CallSomaticMutationsMutect2(
        IEnumerable<VariantObservation> variants,
        int baseQuality,
        bool hasMatchedNormal = true,
        double tumorLog10OddsThreshold = DefaultMutect2TumorLog10OddsThreshold,
        double normalLog10OddsThreshold = DefaultMutect2NormalLog10OddsThreshold)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ValidateBaseQuality(baseQuality);
        ValidateFiniteThreshold(tumorLog10OddsThreshold, nameof(tumorLog10OddsThreshold));
        ValidateFiniteThreshold(normalLog10OddsThreshold, nameof(normalLog10OddsThreshold));

        var calls = new List<Mutect2SomaticCall>();
        foreach (VariantObservation variant in variants)
        {
            CalculateVaf(variant.TumorAltReads, variant.TumorTotalReads); // validates the counts
            var tumor = Mutect2UniformReadClasses(
                variant.TumorTotalReads - variant.TumorAltReads, variant.TumorAltReads, baseQuality);
            Mutect2ReadClass[]? normal = null;
            if (hasMatchedNormal)
            {
                CalculateVaf(variant.NormalAltReads, variant.NormalTotalReads);
                normal = Mutect2UniformReadClasses(
                    variant.NormalTotalReads - variant.NormalAltReads, variant.NormalAltReads, baseQuality);
            }

            calls.Add(Mutect2Call(variant, tumor, normal, tumorLog10OddsThreshold, normalLog10OddsThreshold));
        }

        return calls;
    }

    /// <summary>
    /// Classifies variants with the GATK Mutect2 somatic likelihoods model from per-read base qualities. Each
    /// read's quality is first capped by its mapping quality (when given) and replaced by 6 when below
    /// <paramref name="baseQualityScoreThreshold"/> (<c>capMinimumReadQualities</c>); the model is then that of
    /// <see cref="CallSomaticMutationsMutect2(IEnumerable{VariantObservation}, int, bool, double, double)"/>:
    /// likelihoods 1−ε / ε/3 with the Q45 mismapping floor, variational TLOD, diploid NLOD, and the posterior
    /// allele fractions. A site is tumor-only when its <see cref="Mutect2ReadEvidence.Normal"/> is null. Each
    /// read is treated as an independent fragment (supply one entry per overlapping mate pair).
    /// </summary>
    /// <param name="variants">Sites with per-read evidence.</param>
    /// <param name="tumorLog10OddsThreshold">TLOD emission threshold (default 3.0).</param>
    /// <param name="normalLog10OddsThreshold">NLOD threshold (default 2.2).</param>
    /// <param name="baseQualityScoreThreshold">GATK <c>--base-quality-score-threshold</c> (default 18, at least 6).</param>
    /// <returns>One call per site, in input order; the VCF-like <see cref="Mutect2SomaticCall.Variant"/> carries the read counts.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/>, a site, a tumor pileup or a read list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A quality or threshold is out of range.</exception>
    public static IReadOnlyList<Mutect2SomaticCall> CallSomaticMutationsMutect2(
        IEnumerable<Mutect2ReadEvidence> variants,
        double tumorLog10OddsThreshold = DefaultMutect2TumorLog10OddsThreshold,
        double normalLog10OddsThreshold = DefaultMutect2NormalLog10OddsThreshold,
        int baseQualityScoreThreshold = DefaultMutect2BaseQualityScoreThreshold)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ValidateFiniteThreshold(tumorLog10OddsThreshold, nameof(tumorLog10OddsThreshold));
        ValidateFiniteThreshold(normalLog10OddsThreshold, nameof(normalLog10OddsThreshold));
        ValidateBaseQualityScoreThreshold(baseQualityScoreThreshold);

        var calls = new List<Mutect2SomaticCall>();
        foreach (Mutect2ReadEvidence site in variants)
        {
            ArgumentNullException.ThrowIfNull(site);
            var tumor = Mutect2PileupReadClasses(site.Tumor, baseQualityScoreThreshold);
            var normal = site.Normal is null ? null : Mutect2PileupReadClasses(site.Normal, baseQualityScoreThreshold);
            var variant = new VariantObservation(
                site.Chromosome, site.Position, site.ReferenceAllele, site.AlternateAllele,
                site.Tumor.AltReads.Count, Mutect2Depth(site.Tumor),
                site.Normal?.AltReads.Count ?? 0, site.Normal is null ? 0 : Mutect2Depth(site.Normal));

            calls.Add(Mutect2Call(variant, tumor, normal, tumorLog10OddsThreshold, normalLog10OddsThreshold));
        }

        return calls;
    }

    /// <summary>
    /// Evaluates the GATK Mutect2 somatic likelihoods model on read x allele log-likelihood matrices, for any
    /// number of alternate alleles (GATK <c>SomaticGenotypingEngine.callMutations</c>):
    /// <list type="number">
    /// <item><description>Each read's likelihoods are floored at (its best allele) − Q/10·ln 10,
    /// Q = <paramref name="globalReadMismappingRatePhred"/> (<c>AlleleLikelihoods.normalizeLikelihoods</c>).</description></item>
    /// <item><description>TLOD of alt a = [ln P(R | all alleles) − ln P(R | all alleles but a)] / ln 10, the
    /// variational Dirichlet model evidence with pseudocounts 1 (ref) and 1 − ln 2 / ln(minimum AF) (alts; 1
    /// when the minimum AF is 0) (<c>somaticLogOdds</c>, <c>SomaticLikelihoodsEngine.logEvidence</c>). NALOD
    /// is the same on the normal.</description></item>
    /// <item><description>NLOD of alt a = hom-ref vs ref/a het in the normal (<c>diploidAltLogOdds</c>).</description></item>
    /// <item><description>An alt is emitted when TLOD &gt; τ_T and genotyped as somatic when, with a normal,
    /// NLOD &gt; τ_N.</description></item>
    /// <item><description>Allele fractions: posterior mean with flat prior over ref + emitted alts
    /// (<c>addGenotypes</c>).</description></item>
    /// </list>
    /// The caller supplies what precedes these steps: assembly, realignment / Pair-HMM, marginalization of
    /// haplotypes to alleles (maximum over the haplotypes carrying each allele), merging of overlapping mates into
    /// one row (sum of their log-likelihoods, applied after the floor in GATK) and read selection. The biallelic
    /// pileup forms are the special case of rows (ln(1−ε), ln(ε/3)).
    /// </summary>
    /// <param name="sites">Sites with their likelihood matrices.</param>
    /// <param name="tumorLog10OddsThreshold">TLOD emission threshold τ_T (default 3.0).</param>
    /// <param name="normalLog10OddsThreshold">NLOD threshold τ_N (default 2.2).</param>
    /// <param name="minimumAlleleFraction">GATK <c>--minimum-allele-fraction</c> in [0, 1) (default 0).</param>
    /// <param name="globalReadMismappingRatePhred">
    /// GATK <c>--phred-scaled-global-read-mismapping-rate</c> (default 45); 0 or less disables the floor.
    /// </param>
    /// <returns>One <see cref="Mutect2SiteCall"/> per site, in input order.</returns>
    /// <exception cref="ArgumentNullException">A required argument, allele, matrix or row is null.</exception>
    /// <exception cref="ArgumentException">
    /// A site has no alternate allele, or a row does not have one value per allele.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A threshold or the minimum AF is out of range, or a likelihood is NaN, +∞, or still −∞ after the floor.
    /// </exception>
    public static IReadOnlyList<Mutect2SiteCall> CallSomaticMutationsMutect2(
        IEnumerable<Mutect2LikelihoodSite> sites,
        double tumorLog10OddsThreshold = DefaultMutect2TumorLog10OddsThreshold,
        double normalLog10OddsThreshold = DefaultMutect2NormalLog10OddsThreshold,
        double minimumAlleleFraction = 0.0,
        int globalReadMismappingRatePhred = DefaultMutect2GlobalReadMismappingRatePhred)
    {
        ArgumentNullException.ThrowIfNull(sites);
        ValidateFiniteThreshold(tumorLog10OddsThreshold, nameof(tumorLog10OddsThreshold));
        ValidateFiniteThreshold(normalLog10OddsThreshold, nameof(normalLog10OddsThreshold));
        if (!(minimumAlleleFraction >= 0.0 && minimumAlleleFraction < 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(minimumAlleleFraction), minimumAlleleFraction, "Minimum allele fraction must be in [0, 1).");
        }

        // SomaticGenotypingEngine constructor: altPseudocount.
        double altPseudocount = minimumAlleleFraction == 0.0 ? 1.0 : 1.0 - Math.Log(2.0) / Math.Log(minimumAlleleFraction);

        var calls = new List<Mutect2SiteCall>();
        foreach (Mutect2LikelihoodSite site in sites)
        {
            ArgumentNullException.ThrowIfNull(site);
            ArgumentNullException.ThrowIfNull(site.AlternateAlleles);
            if (site.AlternateAlleles.Count == 0)
            {
                throw new ArgumentException("A site needs at least one alternate allele.", nameof(sites));
            }

            foreach (string allele in site.AlternateAlleles)
            {
                ArgumentNullException.ThrowIfNull(allele);
            }

            int alleleCount = site.AlternateAlleles.Count + 1;
            var tumor = Mutect2MatrixReadClasses(site.Tumor, alleleCount, globalReadMismappingRatePhred);
            var normal = site.Normal is null
                ? null
                : Mutect2MatrixReadClasses(site.Normal, alleleCount, globalReadMismappingRatePhred);

            Mutect2AlleleStatistics[] statistics = Mutect2Genotype(
                tumor, normal, alleleCount, tumorLog10OddsThreshold, normalLog10OddsThreshold, altPseudocount);

            var alleles = statistics.Select((a, i) => new Mutect2AlleleCall(
                site.AlternateAlleles[i], a.TumorLog10Odds, a.NormalLog10Odds, a.NormalArtifactLog10Odds,
                a.TumorAlleleFraction, a.NormalAlleleFraction, a.Status)).ToArray();

            calls.Add(new Mutect2SiteCall(
                site.Chromosome, site.Position, site.ReferenceAllele, alleles,
                site.Tumor.Count, site.Normal?.Count ?? 0));
        }

        return calls;
    }

    private static int Mutect2Depth(Mutect2Pileup pileup)
        => pileup.RefReads.Count + pileup.AltReads.Count + (pileup.OtherReads?.Count ?? 0);

    /// <summary>TLOD / NLOD / allele fractions and the emit / germline decision for one site.</summary>
    private static Mutect2SomaticCall Mutect2Call(
        VariantObservation variant, Mutect2ReadClass[] tumor, Mutect2ReadClass[]? normal,
        double tumorLog10OddsThreshold, double normalLog10OddsThreshold)
    {
        Mutect2AlleleStatistics alt = Mutect2Genotype(
            tumor, normal, Mutect2BiallelicCount, tumorLog10OddsThreshold, normalLog10OddsThreshold, altPseudocount: 1.0)[0];

        return new Mutect2SomaticCall(
            variant,
            CalculateVaf(variant.TumorAltReads, variant.TumorTotalReads),
            CalculateVaf(variant.NormalAltReads, variant.NormalTotalReads),
            alt.TumorLog10Odds,
            alt.NormalLog10Odds,
            alt.Status)
        {
            TumorAlleleFraction = alt.TumorAlleleFraction,
            NormalAlleleFraction = alt.NormalAlleleFraction,
        };
    }

    /// <summary>Per-alt statistics of one site (allele 0 is the reference).</summary>
    private readonly record struct Mutect2AlleleStatistics(
        double TumorLog10Odds,
        double NormalLog10Odds,
        double NormalArtifactLog10Odds,
        double TumorAlleleFraction,
        double NormalAlleleFraction,
        SomaticStatus Status);

    /// <summary>
    /// The core shared by every Mutect2 form: TLOD / NLOD / NALOD per alt allele, the emit and germline
    /// decisions and the allele fractions over ref + emitted alts.
    /// </summary>
    private static Mutect2AlleleStatistics[] Mutect2Genotype(
        Mutect2ReadClass[] tumor, Mutect2ReadClass[]? normal, int alleleCount,
        double tumorLog10OddsThreshold, double normalLog10OddsThreshold, double altPseudocount)
    {
        double[] tlod = Mutect2SomaticLog10Odds(tumor, alleleCount, altPseudocount);
        double[]? nalod = normal is null ? null : Mutect2SomaticLog10Odds(normal, alleleCount, altPseudocount);
        int[] emitted = Enumerable.Range(1, alleleCount - 1).Where(a => tlod[a - 1] > tumorLog10OddsThreshold).ToArray();

        var result = new Mutect2AlleleStatistics[alleleCount - 1];
        for (int a = 1; a < alleleCount; a++)
        {
            double nlod = normal is null ? double.NaN : Mutect2NormalLog10Odds(normal, a);

            SomaticStatus status;
            if (!(tlod[a - 1] > tumorLog10OddsThreshold))
            {
                status = SomaticStatus.NotDetected;
            }
            else if (normal is null || nlod > normalLog10OddsThreshold)
            {
                status = SomaticStatus.Somatic;
            }
            else
            {
                status = SomaticStatus.Germline;
            }

            int[] subset = emitted.Append(0).Append(a).Distinct().Order().ToArray();
            int index = Array.IndexOf(subset, a);
            result[a - 1] = new Mutect2AlleleStatistics(
                tlod[a - 1],
                nlod,
                nalod is null ? double.NaN : nalod[a - 1],
                Mutect2AlleleFractions(tumor, subset)[index],
                normal is null ? double.NaN : Mutect2AlleleFractions(normal, subset)[index],
                status);
        }

        return result;
    }

    /// <summary>
    /// Mutect2 tumor log10 odds (TLOD) that an alt allele exists, for a biallelic pileup of
    /// <paramref name="refReads"/> ref and <paramref name="altReads"/> alt reads at uniform base quality:
    /// the log10 ratio of the variational model evidence with alleles {ref, alt} to that with {ref} only
    /// (GATK <c>SomaticGenotypingEngine.somaticLogOdds</c> / <c>SomaticLikelihoodsEngine.logEvidence</c>,
    /// flat Dirichlet prior (1, 1)). A quality below 18 is replaced by 6, as in Mutect2. Returns 0 for an
    /// empty pileup (GATK: evidence 0 with no reads).
    /// </summary>
    /// <param name="refReads">Reads supporting the reference allele (≥ 0).</param>
    /// <param name="altReads">Reads supporting the alternate allele (≥ 0).</param>
    /// <param name="baseQuality">Phred base quality Q (≥ 1).</param>
    /// <returns>TLOD in log10 units.</returns>
    public static double CalculateMutect2TumorLog10Odds(int refReads, int altReads, int baseQuality)
    {
        ValidateReadCounts(refReads, altReads);
        ValidateBaseQuality(baseQuality);
        return Mutect2BiallelicTumorLog10Odds(Mutect2UniformReadClasses(refReads, altReads, baseQuality));
    }

    /// <summary>
    /// <see cref="CalculateMutect2TumorLog10Odds(int, int, int)"/> from per-read qualities.
    /// </summary>
    /// <param name="pileup">Tumor reads.</param>
    /// <param name="baseQualityScoreThreshold">Qualities below this are replaced by 6 (default 18, at least 6).</param>
    /// <returns>TLOD in log10 units.</returns>
    public static double CalculateMutect2TumorLog10Odds(
        Mutect2Pileup pileup, int baseQualityScoreThreshold = DefaultMutect2BaseQualityScoreThreshold)
    {
        ValidateBaseQualityScoreThreshold(baseQualityScoreThreshold);
        return Mutect2BiallelicTumorLog10Odds(Mutect2PileupReadClasses(pileup, baseQualityScoreThreshold));
    }

    /// <summary>
    /// Mutect2 normal log10 odds (NLOD) that the normal is homozygous reference rather than heterozygous:
    /// NLOD = [Σ_r ln ℓ_r,ref − Σ_r (logsumexp(ln ℓ_r,ref, ln ℓ_r,alt) + ln ½)] / ln 10
    /// (GATK <c>SomaticGenotypingEngine.diploidAltLogOdds</c>). Returns 0 for an empty pileup.
    /// </summary>
    /// <param name="refReads">Normal reads supporting the reference allele (≥ 0).</param>
    /// <param name="altReads">Normal reads supporting the alternate allele (≥ 0).</param>
    /// <param name="baseQuality">Phred base quality Q (≥ 1).</param>
    /// <returns>NLOD in log10 units.</returns>
    public static double CalculateMutect2NormalLog10Odds(int refReads, int altReads, int baseQuality)
    {
        ValidateReadCounts(refReads, altReads);
        ValidateBaseQuality(baseQuality);
        return Mutect2NormalLog10Odds(Mutect2UniformReadClasses(refReads, altReads, baseQuality), alt: 1);
    }

    /// <summary>
    /// <see cref="CalculateMutect2NormalLog10Odds(int, int, int)"/> from per-read qualities.
    /// </summary>
    /// <param name="pileup">Matched-normal reads.</param>
    /// <param name="baseQualityScoreThreshold">Qualities below this are replaced by 6 (default 18, at least 6).</param>
    /// <returns>NLOD in log10 units.</returns>
    public static double CalculateMutect2NormalLog10Odds(
        Mutect2Pileup pileup, int baseQualityScoreThreshold = DefaultMutect2BaseQualityScoreThreshold)
    {
        ValidateBaseQualityScoreThreshold(baseQualityScoreThreshold);
        return Mutect2NormalLog10Odds(Mutect2PileupReadClasses(pileup, baseQualityScoreThreshold), alt: 1);
    }

    /// <summary>
    /// Mutect2's Bayesian alt allele-fraction estimate for a biallelic pileup at uniform base quality:
    /// β_alt / (β_ref + β_alt) of the Dirichlet posterior with flat prior (1, 1); see
    /// <see cref="Mutect2SomaticCall.TumorAlleleFraction"/>. 0.5 for an empty pileup.
    /// </summary>
    /// <param name="refReads">Reads supporting the reference allele (≥ 0).</param>
    /// <param name="altReads">Reads supporting the alternate allele (≥ 0).</param>
    /// <param name="baseQuality">Phred base quality Q (≥ 1).</param>
    /// <returns>Allele fraction in (0, 1).</returns>
    public static double CalculateMutect2AlleleFraction(int refReads, int altReads, int baseQuality)
    {
        ValidateReadCounts(refReads, altReads);
        ValidateBaseQuality(baseQuality);
        return Mutect2BiallelicAlleleFraction(Mutect2UniformReadClasses(refReads, altReads, baseQuality));
    }

    /// <summary>
    /// <see cref="CalculateMutect2AlleleFraction(int, int, int)"/> from per-read qualities.
    /// </summary>
    /// <param name="pileup">Reads of one sample.</param>
    /// <param name="baseQualityScoreThreshold">Qualities below this are replaced by 6 (default 18, at least 6).</param>
    /// <returns>Allele fraction in (0, 1).</returns>
    public static double CalculateMutect2AlleleFraction(
        Mutect2Pileup pileup, int baseQualityScoreThreshold = DefaultMutect2BaseQualityScoreThreshold)
    {
        ValidateBaseQualityScoreThreshold(baseQualityScoreThreshold);
        return Mutect2BiallelicAlleleFraction(Mutect2PileupReadClasses(pileup, baseQualityScoreThreshold));
    }

    private const int Mutect2BiallelicCount = 2;

    /// <summary>Reads sharing one log-likelihood row (reference first): identical responsibilities.</summary>
    private readonly record struct Mutect2ReadClass(double[] LogLikelihoods, int Count);

    private static Mutect2ReadClass[] Mutect2UniformReadClasses(int refReads, int altReads, int baseQuality)
    {
        int quality = Mutect2EffectiveBaseQuality(baseQuality, null, DefaultMutect2BaseQualityScoreThreshold);
        return new[]
        {
            new Mutect2ReadClass(Mutect2ReadLogLikelihoods(quality, supportsRef: true, supportsAlt: false), refReads),
            new Mutect2ReadClass(Mutect2ReadLogLikelihoods(quality, supportsRef: false, supportsAlt: true), altReads),
        }.Where(c => c.Count > 0).ToArray();
    }

    private static Mutect2ReadClass[] Mutect2MatrixReadClasses(
        IReadOnlyList<IReadOnlyList<double>> matrix, int alleleCount, int mismappingRatePhred)
    {
        ArgumentNullException.ThrowIfNull(matrix);

        var classes = new Mutect2ReadClass[matrix.Count];
        for (int r = 0; r < classes.Length; r++)
        {
            IReadOnlyList<double> values = matrix[r];
            ArgumentNullException.ThrowIfNull(values);
            if (values.Count != alleleCount)
            {
                throw new ArgumentException(
                    $"Read {r} has {values.Count} likelihoods; the site has {alleleCount} alleles.", nameof(matrix));
            }

            double[] row = values.ToArray();
            bool valid = !row.Any(v => double.IsNaN(v) || double.IsPositiveInfinity(v));
            Mutect2ApplyMismappingFloor(row, mismappingRatePhred);
            if (!valid || !row.All(double.IsFinite))
            {
                throw new ArgumentOutOfRangeException(
                    nameof(matrix), $"Read {r} has a NaN or infinite log-likelihood.");
            }

            classes[r] = new Mutect2ReadClass(row, 1);
        }

        return classes;
    }

    /// <summary>
    /// GATK <c>AlleleLikelihoods.normalizeLikelihoods</c> for one read: every allele's natural-log likelihood
    /// is at least best + ln(10^(−Q/10)). Q ≤ 0 disables it.
    /// </summary>
    private static void Mutect2ApplyMismappingFloor(double[] row, int mismappingRatePhred)
    {
        if (mismappingRatePhred <= 0)
        {
            return;
        }

        double cap = row.Max() - mismappingRatePhred / 10.0 * Math.Log(10.0);
        for (int a = 0; a < row.Length; a++)
        {
            row[a] = Math.Max(row[a], cap);
        }
    }

    private static Mutect2ReadClass[] Mutect2PileupReadClasses(Mutect2Pileup pileup, int baseQualityScoreThreshold)
    {
        ArgumentNullException.ThrowIfNull(pileup);
        ArgumentNullException.ThrowIfNull(pileup.RefReads);
        ArgumentNullException.ThrowIfNull(pileup.AltReads);

        var classes = new Dictionary<(int Quality, bool SupportsRef, bool SupportsAlt), int>();
        Add(pileup.RefReads, supportsRef: true, supportsAlt: false);
        Add(pileup.AltReads, supportsRef: false, supportsAlt: true);
        Add(pileup.OtherReads ?? Array.Empty<Mutect2Read>(), supportsRef: false, supportsAlt: false);
        return classes.Select(c => new Mutect2ReadClass(
            Mutect2ReadLogLikelihoods(c.Key.Quality, c.Key.SupportsRef, c.Key.SupportsAlt), c.Value)).ToArray();

        void Add(IReadOnlyList<Mutect2Read> reads, bool supportsRef, bool supportsAlt)
        {
            foreach (Mutect2Read read in reads)
            {
                if (read.BaseQuality is < 0 or > Mutect2MaxQuality || read.MappingQuality is < 0 or > Mutect2MaxQuality)
                {
                    throw new ArgumentOutOfRangeException(nameof(reads), read, "Base and mapping qualities must be in [0, 255].");
                }

                int quality = Mutect2EffectiveBaseQuality(read.BaseQuality, read.MappingQuality, baseQualityScoreThreshold);
                var key = (quality, supportsRef, supportsAlt);
                classes[key] = classes.GetValueOrDefault(key) + 1;
            }
        }
    }

    /// <summary>GATK <c>capMinimumReadQualities</c>: cap by MAPQ, then replace sub-threshold qualities by 6.</summary>
    private static int Mutect2EffectiveBaseQuality(int baseQuality, int? mappingQuality, int threshold)
    {
        int capped = mappingQuality is int mapq ? Math.Min(baseQuality, mapq) : baseQuality;
        return capped < threshold ? Mutect2MinUsableBaseQuality : capped;
    }

    /// <summary>
    /// P(observed base | allele) of one base call of Phred quality Q (ε = 10^(−Q/10)): 1 − ε for the allele it
    /// matches, ε/3 for any other. Shared by the Mutect2 (Pair-HMM form) and Strelka likelihoods.
    /// </summary>
    private static (double Match, double Mismatch) BaseCallProbabilities(int baseQuality)
    {
        double epsilon = QualityScoreAnalyzer.PhredToErrorProbability(baseQuality);
        return (1.0 - epsilon, epsilon / PairHmmTristateCorrection);
    }

    /// <summary>
    /// Log-likelihood row (ref, alt) of one base of quality Q: ln(1−ε) for the allele it matches, ln(ε/3)
    /// otherwise, floored by the global mismapping rate Q45.
    /// </summary>
    private static double[] Mutect2ReadLogLikelihoods(int baseQuality, bool supportsRef, bool supportsAlt)
    {
        (double matchProbability, double mismatchProbability) = BaseCallProbabilities(baseQuality);
        double match = Math.Log(matchProbability);
        double mismatch = Math.Log(mismatchProbability);

        double[] row = { supportsRef ? match : mismatch, supportsAlt ? match : mismatch };
        Mutect2ApplyMismappingFloor(row, DefaultMutect2GlobalReadMismappingRatePhred);
        return row;
    }

    private static double Mutect2BiallelicTumorLog10Odds(Mutect2ReadClass[] reads)
        => Mutect2SomaticLog10Odds(reads, Mutect2BiallelicCount, altPseudocount: 1.0)[0];

    private static double Mutect2BiallelicAlleleFraction(Mutect2ReadClass[] reads)
        => Mutect2AlleleFractions(reads, new[] { 0, 1 })[1];

    /// <summary>
    /// GATK <c>SomaticGenotypingEngine.somaticLogOdds</c>: for each alt, log10 evidence with all alleles minus
    /// log10 evidence without it (0 with no reads). Element i belongs to allele i + 1.
    /// </summary>
    private static double[] Mutect2SomaticLog10Odds(Mutect2ReadClass[] reads, int alleleCount, double altPseudocount)
    {
        var odds = new double[alleleCount - 1];
        if (reads.Length == 0)
        {
            return odds;
        }

        int[] all = Enumerable.Range(0, alleleCount).ToArray();
        double withAll = Mutect2LogEvidence(reads, all, altPseudocount);
        for (int a = 1; a < alleleCount; a++)
        {
            double without = Mutect2LogEvidence(reads, all.Where(i => i != a).ToArray(), altPseudocount);
            odds[a - 1] = (withAll - without) / Math.Log(10.0);
        }

        return odds;
    }

    private static double Mutect2NormalLog10Odds(Mutect2ReadClass[] reads, int alt)
    {
        double logHalf = Math.Log(0.5);
        double homRef = reads.Sum(c => c.Count * c.LogLikelihoods[0]);
        double het = reads.Sum(c => c.Count * (StatisticsHelper.LogAddExp(c.LogLikelihoods[0], c.LogLikelihoods[alt]) + logHalf));
        return (homRef - het) / Math.Log(10.0);
    }

    /// <summary>Posterior mean allele fractions of the given allele columns with a flat prior (<c>addGenotypes</c>).</summary>
    private static double[] Mutect2AlleleFractions(Mutect2ReadClass[] reads, int[] alleles)
    {
        double[] flat = Enumerable.Repeat(1.0, alleles.Length).ToArray();
        // No reads: GATK uses the flat prior pseudocounts themselves.
        double[] posterior = reads.Length == 0 ? flat : Mutect2AlleleFractionsPosterior(reads, alleles, flat);
        double sum = posterior.Sum();
        return posterior.Select(p => p / sum).ToArray();
    }

    /// <summary>
    /// GATK <c>SomaticLikelihoodsEngine.alleleFractionsPosterior</c> with Dirichlet prior α: iterate
    /// β = α + Σ_r z̄_r with z̄_ra ∝ exp(ψ(β_a) − ψ(Σβ))·ℓ_ra from β = (1, …, 1) until
    /// ‖β_new − β‖₁ / Σβ_new &lt; 0.001.
    /// </summary>
    private static double[] Mutect2AlleleFractionsPosterior(Mutect2ReadClass[] reads, int[] alleles, double[] prior)
    {
        double[] posterior = Enumerable.Repeat(1.0, alleles.Length).ToArray();
        var responsibilities = new double[alleles.Length];
        bool converged = false;
        while (!converged)
        {
            double[] updated = (double[])prior.Clone();
            double[] logWeights = Mutect2EffectiveLogWeights(posterior);
            foreach (Mutect2ReadClass c in reads)
            {
                Mutect2Responsibilities(logWeights, c, alleles, responsibilities);
                for (int a = 0; a < alleles.Length; a++)
                {
                    updated[a] += c.Count * responsibilities[a];
                }
            }

            double distance = 0.0;
            for (int a = 0; a < alleles.Length; a++)
            {
                distance += Math.Abs(posterior[a] - updated[a]);
            }

            converged = distance / updated.Sum() < Mutect2ConvergenceThreshold;
            posterior = updated;
        }

        return posterior;
    }

    /// <summary>
    /// Variational log model evidence ln P(R | allele set) of GATK <c>SomaticLikelihoodsEngine.logEvidence</c>
    /// at the converged posterior β:
    /// ln P = g(α) − g(β) + Σ_r Σ_a z̄_ra (ln ℓ_ra − ln z̄_ra), g(ω) = lnΓ(Σω) − Σ lnΓ(ω_a), with α = 1 for
    /// the first (reference) allele of the set and <paramref name="altPseudocount"/> for the others.
    /// </summary>
    private static double Mutect2LogEvidence(Mutect2ReadClass[] reads, int[] alleles, double altPseudocount)
    {
        double[] prior = alleles.Select((_, i) => i == 0 ? 1.0 : altPseudocount).ToArray();
        double[] posterior = Mutect2AlleleFractionsPosterior(reads, alleles, prior);
        double[] logWeights = Mutect2EffectiveLogWeights(posterior);
        var responsibilities = new double[alleles.Length];

        double evidence = LogDirichletNormalization(prior) - LogDirichletNormalization(posterior);
        foreach (Mutect2ReadClass c in reads)
        {
            Mutect2Responsibilities(logWeights, c, alleles, responsibilities);
            double contribution = 0.0;
            for (int a = 0; a < alleles.Length; a++)
            {
                contribution += LikelihoodTerm(c.LogLikelihoods[alleles[a]], responsibilities[a]);
            }

            for (int a = 0; a < alleles.Length; a++)
            {
                contribution -= XLogX(responsibilities[a]);
            }

            evidence += c.Count * contribution;
        }

        return evidence;
    }

    /// <summary>ψ(β_a) − ψ(Σβ) (GATK <c>Dirichlet.effectiveLogMultinomialWeights</c>).</summary>
    private static double[] Mutect2EffectiveLogWeights(double[] posterior)
    {
        double digammaSum = StatisticsHelper.Digamma(posterior.Sum());
        return posterior.Select(b => StatisticsHelper.Digamma(b) - digammaSum).ToArray();
    }

    /// <summary>Mean-field responsibilities z̄_ra = softmax_a(w_a + ln ℓ_ra) of one read class.</summary>
    private static void Mutect2Responsibilities(
        double[] logWeights, Mutect2ReadClass read, int[] alleles, double[] responsibilities)
    {
        double norm = double.NegativeInfinity;
        for (int a = 0; a < alleles.Length; a++)
        {
            responsibilities[a] = logWeights[a] + read.LogLikelihoods[alleles[a]];
            norm = a == 0 ? responsibilities[0] : StatisticsHelper.LogAddExp(norm, responsibilities[a]);
        }

        for (int a = 0; a < alleles.Length; a++)
        {
            responsibilities[a] = Math.Exp(responsibilities[a] - norm);
        }
    }

    /// <summary>ln ℓ · z̄, dropped when z̄ is negligible (GATK <c>likelihoodsContribution</c>).</summary>
    private static double LikelihoodTerm(double logLikelihood, double responsibility)
        => responsibility < Mutect2NegligibleResponsibility ? 0.0 : logLikelihood * responsibility;

    /// <summary>x ln x with the GATK cut-off (0 for x &lt; 1e-8).</summary>
    private static double XLogX(double x) => x < Mutect2EntropyCutoff ? 0.0 : x * Math.Log(x);

    /// <summary>Dirichlet log normalization g(ω) = lnΓ(Σω) − Σ lnΓ(ω_a).</summary>
    private static double LogDirichletNormalization(double[] parameters)
    {
        double sum = 0.0;
        double sumLogGamma = 0.0;
        foreach (double p in parameters)
        {
            sum += p;
            sumLogGamma += StatisticsHelper.LogGamma(p);
        }

        return StatisticsHelper.LogGamma(sum) - sumLogGamma;
    }

    private static void ValidateBaseQuality(int baseQuality)
    {
        if (baseQuality < 1)
        {
            throw new ArgumentOutOfRangeException(nameof(baseQuality), baseQuality, "Phred base quality must be at least 1.");
        }
    }

    private static void ValidateBaseQualityScoreThreshold(int threshold)
    {
        // GATK PairHMMLikelihoodCalculationEngine rejects a threshold below MIN_USABLE_Q_SCORE.
        if (threshold is < Mutect2MinUsableBaseQuality or > Mutect2MaxQuality)
        {
            throw new ArgumentOutOfRangeException(
                nameof(threshold), threshold, "Base-quality score threshold must be in [6, 255].");
        }
    }

    private static void ValidateReadCounts(int refReads, int altReads)
    {
        RequireNonNegative(refReads, nameof(refReads));
        RequireNonNegative(altReads, nameof(altReads));
    }

    private static void ValidateFiniteThreshold(double value, string paramName)
    {
        if (!double.IsFinite(value))
        {
            throw new ArgumentOutOfRangeException(paramName, value, "Log-odds threshold must be finite.");
        }
    }

    #endregion


    #region Strelka somatic SNV model (Saunders et al. 2012)

    /// <summary>
    /// Strelka prior probability of a somatic state, P(S) = 1×10⁻⁶ (Saunders et al. 2012, §2.3; the
    /// <c>somatic_snv_rate</c> default of the original <c>strelka_shared.hh</c>).
    /// </summary>
    public const double DefaultStrelkaSomaticSnvPrior = 1e-6;

    /// <summary>
    /// Strelka shared (tumor and normal) site noise rate μ = 5×10⁻⁷ for SNVs (Saunders et al. 2012, §2.3.1).
    /// </summary>
    public const double DefaultStrelkaNoiseRate = 5e-7;

    /// <summary>Strelka fraction σ = 0.5 of SNV noise that is confined to one strand (Saunders et al. 2012, §2.3.1).</summary>
    public const double DefaultStrelkaStrandNoiseFraction = 0.5;

    /// <summary>Strelka germline SNV heterozygosity θ = 0.001 (Saunders et al. 2012, §2.3.1).</summary>
    public const double DefaultStrelkaHeterozygosity = 0.001;

    /// <summary>
    /// Minimum normal-ref/ref somatic quality for a reported SNV: 15 (Strelka workflow
    /// <c>ssnvQuality_LowerBound = 15</c>; Saunders et al. 2012 reports SNV calls with Q ≥ 15).
    /// </summary>
    public const int DefaultStrelkaMinSomaticQuality = 15;

    /// <summary>Allele-frequency grid: 0, 0.1, …, 1 — 11 points per allele-pair axis (Saunders et al. 2012, §2.3.2).</summary>
    private const int StrelkaFrequencySteps = 10;

    private const int StrelkaBaseCount = 4;

    /// <summary>Strelka <c>MAX_DIPLOID_THETA</c>.</summary>
    private const double StrelkaMaxDiploidTheta = 0.38068;

    /// <summary>Unordered base pairs (allele-frequency axes); bases are indexed A, C, G, T.</summary>
    private static readonly (int First, int Second)[] StrelkaAllelePairs =
        { (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3) };

    /// <summary>Frequency states: 4 homozygous + 6 axes × 9 interior frequencies.</summary>
    private const int StrelkaStateCount = StrelkaBaseCount + 6 * (StrelkaFrequencySteps - 1);

    /// <summary>Strand-noise states: 3 non-reference alleles × on-strand frequencies 0.1–0.4.</summary>
    private const int StrelkaStrandStateCount = 3 * (StrelkaFrequencySteps / 2 - 1);

    /// <summary>One base call covering a site, as used by the Strelka model.</summary>
    /// <param name="Base">Called base (A, C, G or T).</param>
    /// <param name="BaseQuality">Phred base quality Q (≥ 1); error probability e = 10^(−Q/10).</param>
    /// <param name="IsForwardStrand">
    /// Read strand. Null when unknown; the single-strand noise states are then not evaluated (see
    /// <see cref="StrelkaSomaticSnvResult.StrandNoiseModelled"/>).
    /// </param>
    public readonly record struct StrelkaRead(char Base, int BaseQuality, bool? IsForwardStrand = null);

    /// <summary>A candidate SNV site with tumor and matched-normal base calls.</summary>
    /// <param name="ReferenceBase">Reference base (A, C, G or T).</param>
    /// <param name="TumorReads">Tumor base calls (Strelka tier-1 filtering is the caller's responsibility).</param>
    /// <param name="NormalReads">Matched-normal base calls (tier 1).</param>
    /// <param name="TumorTier2Reads">
    /// Optional tumor base calls under the permissive tier-2 read filtration; supply together with
    /// <paramref name="NormalTier2Reads"/> to obtain Q = min(Q_tier1, Q_tier2).
    /// </param>
    /// <param name="NormalTier2Reads">Optional normal tier-2 base calls.</param>
    public sealed record StrelkaSnvSite(
        char ReferenceBase,
        IReadOnlyList<StrelkaRead> TumorReads,
        IReadOnlyList<StrelkaRead> NormalReads,
        IReadOnlyList<StrelkaRead>? TumorTier2Reads = null,
        IReadOnlyList<StrelkaRead>? NormalTier2Reads = null);

    /// <summary>Parameters of the Strelka somatic SNV model; defaults are those of Saunders et al. 2012.</summary>
    public sealed record StrelkaSnvModelOptions
    {
        /// <summary>Prior probability of a somatic state, P(S), in (0, 1).</summary>
        public double SomaticPrior { get; init; } = DefaultStrelkaSomaticSnvPrior;

        /// <summary>Shared site noise rate μ, in (0, 1).</summary>
        public double NoiseRate { get; init; } = DefaultStrelkaNoiseRate;

        /// <summary>Single-strand fraction σ of the noise, in [0, 1].</summary>
        public double StrandNoiseFraction { get; init; } = DefaultStrelkaStrandNoiseFraction;

        /// <summary>Germline heterozygosity θ, in (0, 0.5].</summary>
        public double Heterozygosity { get; init; } = DefaultStrelkaHeterozygosity;

        /// <summary>QSS_NT threshold used by <see cref="StrelkaSomaticSnvResult.IsSomatic"/>.</summary>
        public int MinSomaticQuality { get; init; } = DefaultStrelkaMinSomaticQuality;
    }

    /// <summary>Most probable normal genotype (Strelka <c>NT</c>).</summary>
    public enum StrelkaNormalGenotype
    {
        /// <summary>Homozygous reference.</summary>
        Reference,

        /// <summary>Heterozygous (any non-homozygous normal allele frequency).</summary>
        Heterozygous,

        /// <summary>Homozygous non-reference.</summary>
        Homozygous,

        /// <summary>Tier 1 and tier 2 disagree on the normal genotype.</summary>
        Conflict,
    }

    /// <summary>Result of the Strelka somatic SNV model at one site.</summary>
    /// <param name="SomaticQuality">
    /// QSS: Phred-scaled posterior probability that there is no somatic variant, −10·log10(1 − P(S|D)),
    /// rounded; the minimum over the two tiers when tier-2 evidence is supplied.
    /// </param>
    /// <param name="NormalGenotype">NT: most probable normal genotype.</param>
    /// <param name="NormalGenotypeSomaticQuality">
    /// QSS_NT: Phred-scaled 1 − P(S|D)·P(G_n|D_n) for G_n = <paramref name="NormalGenotype"/>, rounded;
    /// 0 when QSS is 0 or the tiers disagree on G_n.
    /// </param>
    /// <param name="SomaticProbability">P(S|D) of the tier that determines <paramref name="SomaticQuality"/>.</param>
    /// <param name="NormalGenotypeProbability">
    /// P(G_n|D_n) of the most probable normal frequency state, for the tier that determines
    /// <paramref name="NormalGenotypeSomaticQuality"/>.
    /// </param>
    /// <param name="IsSomatic">
    /// True when NT is <see cref="StrelkaNormalGenotype.Reference"/> and QSS_NT is at least
    /// <see cref="StrelkaSnvModelOptions.MinSomaticQuality"/>.
    /// </param>
    /// <param name="StrandNoiseModelled">
    /// False when a read lacks strand information, so the single-strand noise states were not evaluated.
    /// </param>
    public readonly record struct StrelkaSomaticSnvResult(
        int SomaticQuality,
        StrelkaNormalGenotype NormalGenotype,
        int NormalGenotypeSomaticQuality,
        double SomaticProbability,
        double NormalGenotypeProbability,
        bool IsSomatic,
        bool StrandNoiseModelled);

    /// <summary>
    /// Scores a candidate somatic SNV with the joint tumor/normal allele-frequency model of Strelka
    /// (Saunders et al. 2012, Bioinformatics 28:1811, §2.3), as realized by the original Strelka strand-grid
    /// SNV caller:
    /// <list type="number">
    /// <item><description>Each sample's likelihood L(f) = Π_b P(b | f) is evaluated on the frequency states
    /// {A, C, G, T homozygous; six allele pairs × 0.1 … 0.9}; a base matches its allele with probability 1−e and
    /// each other base has probability e/3, e = 10^(−Q/10).</description></item>
    /// <item><description>Normal frequency prior π(f_n) = (1−μ)·P_diploid(f_n) + μ·P_noise(f_n): P_diploid from θ;
    /// strand-symmetric noise (weight 1−σ) is uniform over the non-diploid frequencies of each axis, weighted by
    /// that axis's diploid mass P(het) + [P(hom₁) + P(hom₂)]/3; single-strand noise (weight σ) mixes the
    /// reference with one other allele at 0.1 … 0.4 on one strand only.</description></item>
    /// <item><description>Joint prior: P(f_t, f_n) = π(f_n)·(1−γ) when f_t = f_n, and π(f_n)·γ·U(f_t) for
    /// f_t ≠ f_n (γ = P(S)); single-strand noise is shared by construction.</description></item>
    /// <item><description>QSS = −10·log10 P(f_t = f_n | D); QSS_NT = −10·log10(1 − P(S|D)·P(G_n|D_n)), where
    /// P(G_n|D_n) is a single-sample posterior (Strelka's polymorphic-site genotype prior) over the normal
    /// frequency states.</description></item>
    /// </list>
    /// Reads must already be filtered as desired (Strelka tiers filter by mapping quality and mismatch
    /// density); contamination of the normal by tumor cells is not part of this 2012 model. Indels are scored by
    /// <see cref="CallStrelkaSomaticIndel"/>. Tumor purity needs no parameter: low tumor allele frequencies are covered by the grid.
    /// </summary>
    /// <param name="site">Reference base and base calls.</param>
    /// <param name="options">Model parameters; null selects the published defaults.</param>
    /// <exception cref="ArgumentNullException"><paramref name="site"/> or a required read list is null.</exception>
    /// <exception cref="ArgumentException">A base is not A/C/G/T, or only one tier-2 list is supplied.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A quality or option is out of range.</exception>
    public static StrelkaSomaticSnvResult CallStrelkaSomaticSnv(
        StrelkaSnvSite site, StrelkaSnvModelOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(site);
        options ??= new StrelkaSnvModelOptions();
        ValidateStrelkaOptions(options);
        int reference = StrelkaBaseIndex(site.ReferenceBase, nameof(site));
        ValidateStrelkaReads(site.TumorReads, nameof(site.TumorReads));
        ValidateStrelkaReads(site.NormalReads, nameof(site.NormalReads));
        if ((site.TumorTier2Reads is null) != (site.NormalTier2Reads is null))
        {
            throw new ArgumentException("Tier-2 evidence needs both tumor and normal reads.", nameof(site));
        }

        IEnumerable<StrelkaRead> allReads = site.TumorReads.Concat(site.NormalReads);
        if (site.TumorTier2Reads is not null)
        {
            ValidateStrelkaReads(site.TumorTier2Reads, nameof(site.TumorTier2Reads));
            ValidateStrelkaReads(site.NormalTier2Reads!, nameof(site.NormalTier2Reads));
            allReads = allReads.Concat(site.TumorTier2Reads).Concat(site.NormalTier2Reads!);
        }

        bool strand = allReads.All(r => r.IsForwardStrand.HasValue);
        StrelkaPriors priors = BuildStrelkaPriors(reference, options);

        StrelkaTier tier1 = EvaluateStrelkaTier(
            reference, site.TumorReads, site.NormalReads, priors, options.SomaticPrior, strand);
        StrelkaTier? tier2 = site.TumorTier2Reads is null
            ? null
            : EvaluateStrelkaTier(
                reference, site.TumorTier2Reads, site.NormalTier2Reads!, priors, options.SomaticPrior, strand);
        StrelkaCombinedTiers combined = CombineStrelkaTiers(tier1, tier2);
        return new StrelkaSomaticSnvResult(
            combined.Quality,
            combined.Genotype,
            combined.GenotypeQuality,
            (combined.QualityTier == 1 ? tier1 : tier2!.Value).SomaticProbability,
            (combined.GenotypeTier == 1 ? tier1 : tier2!.Value).NormalGenotypeProbability,
            combined.Genotype == StrelkaNormalGenotype.Reference && combined.GenotypeQuality >= options.MinSomaticQuality,
            strand);
    }

    /// <summary>
    /// <see cref="CallStrelkaSomaticSnv(StrelkaSnvSite, StrelkaSnvModelOptions?)"/> from read counts: every read
    /// gets base quality <paramref name="baseQuality"/> and the reference reads are total − alt. Counts carry no
    /// strand, so the single-strand noise states are not evaluated.
    /// </summary>
    /// <param name="variant">A single-base substitution with tumor and normal counts.</param>
    /// <param name="baseQuality">Phred base quality Q (≥ 1) of every read.</param>
    /// <param name="options">Model parameters; null selects the published defaults.</param>
    /// <exception cref="ArgumentException">The alleles are not two different A/C/G/T bases.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Counts, quality or options are out of range.</exception>
    public static StrelkaSomaticSnvResult CallStrelkaSomaticSnv(
        VariantObservation variant, int baseQuality, StrelkaSnvModelOptions? options = null)
    {
        ValidateBaseQuality(baseQuality);
        CalculateVaf(variant.TumorAltReads, variant.TumorTotalReads); // validates the counts
        CalculateVaf(variant.NormalAltReads, variant.NormalTotalReads);
        if (variant.ReferenceAllele is not { Length: 1 } || variant.AlternateAllele is not { Length: 1 })
        {
            throw new ArgumentException("The Strelka model here scores single-base substitutions only.", nameof(variant));
        }

        char reference = variant.ReferenceAllele[0];
        char alternate = variant.AlternateAllele[0];
        if (StrelkaBaseIndex(reference, nameof(variant)) == StrelkaBaseIndex(alternate, nameof(variant)))
        {
            throw new ArgumentException("Reference and alternate bases must differ.", nameof(variant));
        }

        StrelkaRead[] Reads(int alt, int total) => Enumerable.Repeat(new StrelkaRead(reference, baseQuality), total - alt)
            .Concat(Enumerable.Repeat(new StrelkaRead(alternate, baseQuality), alt))
            .ToArray();

        return CallStrelkaSomaticSnv(
            new StrelkaSnvSite(
                reference,
                Reads(variant.TumorAltReads, variant.TumorTotalReads),
                Reads(variant.NormalAltReads, variant.NormalTotalReads)),
            options);
    }

    /// <summary>Log priors over the normal frequency states (natural log).</summary>
    private sealed record StrelkaPriors(double[] Somatic, double[] NormalGenotype, double StrandState);

    private readonly record struct StrelkaTier(
        int Quality,
        int NormalGenotypeQuality,
        StrelkaNormalGenotype NormalGenotype,
        double SomaticProbability,
        double NormalGenotypeProbability);

    private readonly record struct StrelkaCombinedTiers(
        int Quality,
        int QualityTier,
        StrelkaNormalGenotype Genotype,
        int GenotypeQuality,
        int GenotypeTier);

    /// <summary>
    /// Strelka two-tier rule: each quality is the lower of the two tiers (tier 1 on ties); tiers that disagree on
    /// the normal genotype give <see cref="StrelkaNormalGenotype.Conflict"/> with genotype quality 0.
    /// </summary>
    private static StrelkaCombinedTiers CombineStrelkaTiers(StrelkaTier tier1, StrelkaTier? tier2)
    {
        StrelkaTier qualityTier = tier1;
        StrelkaTier genotypeTier = tier1;
        int qualityIndex = 1;
        int genotypeIndex = 1;
        bool conflict = false;
        if (tier2 is StrelkaTier second)
        {
            if (second.Quality < tier1.Quality)
            {
                (qualityTier, qualityIndex) = (second, 2);
            }

            if (second.NormalGenotypeQuality < tier1.NormalGenotypeQuality)
            {
                (genotypeTier, genotypeIndex) = (second, 2);
            }

            conflict = tier1.NormalGenotype != second.NormalGenotype;
        }

        return new StrelkaCombinedTiers(
            qualityTier.Quality,
            qualityIndex,
            conflict ? StrelkaNormalGenotype.Conflict : genotypeTier.NormalGenotype,
            conflict || qualityTier.Quality == 0 ? 0 : genotypeTier.NormalGenotypeQuality,
            genotypeIndex);
    }

    /// <summary>
    /// The two factors of the joint frequency prior: ln(1 − γ) for f_t = f_n and ln[γ/(states − 1)] for each
    /// f_t ≠ f_n.
    /// </summary>
    private static (double Same, double Different) StrelkaJointLogPriors(double somaticPrior, int stateCount)
        => (Math.Log(1 - somaticPrior), Math.Log(somaticPrior) - Math.Log(stateCount - 1));

    /// <summary>
    /// Unnormalised ln P of the non-somatic states (f_t = f_n) and, per normal state, of the somatic states, for
    /// the joint prior π(f_n)·(1−γ) if f_t = f_n, π(f_n)·γ/(states−1) otherwise.
    /// </summary>
    private static (double NonSomatic, double[] Somatic) StrelkaJointSums(
        double[] normalPrior, double[] normal, double[] tumor, double somaticPrior)
    {
        (double logSame, double logDifferent) = StrelkaJointLogPriors(somaticPrior, normal.Length);
        double nonSomatic = double.NegativeInfinity;
        var somatic = new double[normal.Length];
        for (int n = 0; n < normal.Length; n++)
        {
            double weighted = normalPrior[n] + normal[n];
            double different = double.NegativeInfinity;
            for (int t = 0; t < tumor.Length; t++)
            {
                if (t == n)
                {
                    nonSomatic = StatisticsHelper.LogAddExp(nonSomatic, weighted + logSame + tumor[t]);
                }
                else
                {
                    different = StatisticsHelper.LogAddExp(different, weighted + logDifferent + tumor[t]);
                }
            }

            somatic[n] = different;
        }

        return (nonSomatic, somatic);
    }

    private static StrelkaPriors BuildStrelkaPriors(int reference, StrelkaSnvModelOptions options)
    {
        double theta = options.Heterozygosity;

        // Diploid genotype priors (10 genotypes: hom b, het pair p) of the genomic and polymorphic-site models.
        var genomicHom = new double[StrelkaBaseCount];
        var genomicHet = new double[StrelkaAllelePairs.Length];
        var polyHom = new double[StrelkaBaseCount];
        var polyHet = new double[StrelkaAllelePairs.Length];
        double nonReference = 0.0;
        for (int b = 0; b < StrelkaBaseCount; b++)
        {
            polyHom[b] = b == reference ? 0.25 * (1 - theta) : 0.25 / 3 * (1 - theta);
            if (b != reference)
            {
                genomicHom[b] = theta / 3 / 2;
                nonReference += genomicHom[b];
            }
        }

        for (int p = 0; p < StrelkaAllelePairs.Length; p++)
        {
            bool hasReference = StrelkaAllelePairs[p].First == reference || StrelkaAllelePairs[p].Second == reference;
            genomicHet[p] = hasReference ? theta / 3 : theta / 3 * theta;
            polyHet[p] = hasReference ? 0.5 / 3 * (1 - theta) : theta / 3;
            nonReference += genomicHet[p];
        }

        genomicHom[reference] = 1 - nonReference;

        // Strand noise: half-axes reference + one allele, weighted by P(ref/ref)/3, spread over 2·4 frequencies.
        double strandState = Math.Log(genomicHom[reference] / 3) +
                             Math.Log(options.NoiseRate * options.StrandNoiseFraction) -
                             Math.Log(StrelkaFrequencySteps - 2);

        return new StrelkaPriors(
            StrelkaFrequencyPrior(genomicHom, genomicHet, options),
            StrelkaFrequencyPrior(polyHom, polyHet, options),
            strandState);
    }

    /// <summary>(1−μ)·diploid prior at the diploid states, μ(1−σ)·axis mass/8 at the other frequencies.</summary>
    private static double[] StrelkaFrequencyPrior(double[] hom, double[] het, StrelkaSnvModelOptions options)
    {
        double logSignal = Math.Log(1 - options.NoiseRate);
        double logNoise = Math.Log(options.NoiseRate * (1 - options.StrandNoiseFraction)) -
                          Math.Log(StrelkaFrequencySteps - 2);
        var prior = new double[StrelkaStateCount];
        for (int b = 0; b < StrelkaBaseCount; b++)
        {
            prior[b] = Math.Log(hom[b]) + logSignal;
        }

        for (int p = 0; p < StrelkaAllelePairs.Length; p++)
        {
            (int first, int second) = StrelkaAllelePairs[p];
            double axis = Math.Log(het[p] + (hom[first] + hom[second]) / 3);
            for (int k = 1; k < StrelkaFrequencySteps; k++)
            {
                prior[StrelkaPairState(p, k)] =
                    k == StrelkaFrequencySteps / 2 ? Math.Log(het[p]) + logSignal : axis + logNoise;
            }
        }

        return prior;
    }

    private static int StrelkaPairState(int pair, int step)
        => StrelkaBaseCount + pair * (StrelkaFrequencySteps - 1) + step - 1;

    /// <summary>ln L(f) over the frequency states; the pair frequency is that of the pair's first allele.</summary>
    private static double[] StrelkaLogLikelihoods(IReadOnlyList<StrelkaRead> reads)
    {
        var likelihood = new double[StrelkaStateCount];
        foreach (StrelkaRead read in reads)
        {
            int observed = StrelkaBaseIndex(read.Base, nameof(reads));
            (double match, double mismatch) = BaseCallProbabilities(read.BaseQuality);
            for (int b = 0; b < StrelkaBaseCount; b++)
            {
                likelihood[b] += Math.Log(observed == b ? match : mismatch);
            }

            for (int p = 0; p < StrelkaAllelePairs.Length; p++)
            {
                (int first, int second) = StrelkaAllelePairs[p];
                for (int k = 1; k < StrelkaFrequencySteps; k++)
                {
                    double f = (double)k / StrelkaFrequencySteps;
                    double pFirst = observed == first ? match : mismatch;
                    double pSecond = observed == second ? match : mismatch;
                    likelihood[StrelkaPairState(p, k)] += Math.Log(f * pFirst + (1 - f) * pSecond);
                }
            }
        }

        return likelihood;
    }

    /// <summary>
    /// ln L of the single-strand noise states: one strand carries reference + allele at frequency f, the other
    /// is error-only reference; the noisy strand is forward or reverse with probability ½ each.
    /// </summary>
    private static double[] StrelkaStrandLogLikelihoods(int reference, IReadOnlyList<StrelkaRead> reads)
    {
        var likelihood = new double[StrelkaStrandStateCount];
        int state = 0;
        for (int alternate = 0; alternate < StrelkaBaseCount; alternate++)
        {
            if (alternate == reference)
            {
                continue;
            }

            for (int k = 1; k < StrelkaFrequencySteps / 2; k++, state++)
            {
                double f = (double)k / StrelkaFrequencySteps;
                double forwardNoise = 0.0;
                double reverseNoise = 0.0;
                foreach (StrelkaRead read in reads)
                {
                    int observed = StrelkaBaseIndex(read.Base, nameof(reads));
                    (double match, double mismatch) = BaseCallProbabilities(read.BaseQuality);
                    double onStrand, offStrand;
                    if (observed == reference)
                    {
                        onStrand = match * (1 - f) + mismatch * f;
                        offStrand = match;
                    }
                    else
                    {
                        onStrand = observed == alternate ? match * f + mismatch * (1 - f) : mismatch;
                        offStrand = mismatch;
                    }

                    bool forward = read.IsForwardStrand == true;
                    forwardNoise += Math.Log(forward ? onStrand : offStrand);
                    reverseNoise += Math.Log(forward ? offStrand : onStrand);
                }

                likelihood[state] = StatisticsHelper.LogAddExp(forwardNoise, reverseNoise) + Math.Log(0.5);
            }
        }

        return likelihood;
    }

    private static StrelkaTier EvaluateStrelkaTier(
        int reference,
        IReadOnlyList<StrelkaRead> tumorReads,
        IReadOnlyList<StrelkaRead> normalReads,
        StrelkaPriors priors,
        double somaticPrior,
        bool strand)
    {
        double[] tumor = StrelkaLogLikelihoods(tumorReads);
        double[] normal = StrelkaLogLikelihoods(normalReads);

        (double logSame, _) = StrelkaJointLogPriors(somaticPrior, StrelkaStateCount);
        (double nonSomatic, double[] somaticByNormal) = StrelkaJointSums(priors.Somatic, normal, tumor, somaticPrior);
        double somatic = somaticByNormal.Aggregate(double.NegativeInfinity, StatisticsHelper.LogAddExp);

        if (strand && priors.StrandState > double.NegativeInfinity)
        {
            double[] tumorStrand = StrelkaStrandLogLikelihoods(reference, tumorReads);
            double[] normalStrand = StrelkaStrandLogLikelihoods(reference, normalReads);
            for (int s = 0; s < StrelkaStrandStateCount; s++)
            {
                nonSomatic = StatisticsHelper.LogAddExp(
                    nonSomatic, priors.StrandState + logSame + normalStrand[s] + tumorStrand[s]);
            }
        }

        double total = StatisticsHelper.LogAddExp(nonSomatic, somatic);
        double logNonSomatic = nonSomatic - total;
        double somaticProbability = Math.Exp(somatic - total);

        // Single-sample normal posterior.
        int best = 0;
        var posterior = new double[StrelkaStateCount];
        for (int n = 0; n < StrelkaStateCount; n++)
        {
            posterior[n] = priors.NormalGenotype[n] + normal[n];
            if (posterior[n] > posterior[best])
            {
                best = n;
            }
        }

        double evidence = double.NegativeInfinity;
        double others = double.NegativeInfinity;
        for (int n = 0; n < StrelkaStateCount; n++)
        {
            evidence = StatisticsHelper.LogAddExp(evidence, posterior[n]);
            if (n != best)
            {
                others = StatisticsHelper.LogAddExp(others, posterior[n]);
            }
        }

        double logOtherGenotype = others - evidence;
        double logGenotype = posterior[best] - evidence;
        // ln[1 − P(S)·P(G)] = ln[(1 − P(S)) + P(S)·(1 − P(G))].
        double logWrong = StatisticsHelper.LogAddExp(logNonSomatic, (somatic - total) + logOtherGenotype);

        StrelkaNormalGenotype genotype = StrelkaGenotypeOfState(best, reference);

        return new StrelkaTier(
            StrelkaPhred(logNonSomatic),
            StrelkaPhred(logWrong),
            genotype,
            somaticProbability,
            Math.Exp(logGenotype));
    }

    /// <summary>Strelka <c>NT</c> of a frequency state: any non-homozygous frequency is heterozygous.</summary>
    private static StrelkaNormalGenotype StrelkaGenotypeOfState(int state, int reference)
    {
        if (state >= StrelkaBaseCount)
        {
            return StrelkaNormalGenotype.Heterozygous;
        }

        return state == reference ? StrelkaNormalGenotype.Reference : StrelkaNormalGenotype.Homozygous;
    }

    /// <summary>Strelka <c>error_prob_to_qphred</c>: ⌊−10·max(−307, log10 p) + ½⌋.</summary>
    private static int StrelkaPhred(double logProbability)
        => (int)Math.Floor(-10.0 * Math.Max(-307.0, logProbability / Math.Log(10.0)) + 0.5);

    private static int StrelkaBaseIndex(char nucleotide, string parameterName)
        => char.ToUpperInvariant(nucleotide) switch
        {
            'A' => 0,
            'C' => 1,
            'G' => 2,
            'T' => 3,
            _ => throw new ArgumentException($"Base '{nucleotide}' is not A, C, G or T.", parameterName),
        };

    private static void ValidateStrelkaReads(IReadOnlyList<StrelkaRead> reads, string parameterName)
    {
        if (reads is null)
        {
            throw new ArgumentNullException(parameterName);
        }

        foreach (StrelkaRead read in reads)
        {
            StrelkaBaseIndex(read.Base, parameterName);
            ValidateBaseQuality(read.BaseQuality);
        }
    }

    private static void ValidateStrelkaOptions(StrelkaSnvModelOptions options)
    {
        if (!(options.SomaticPrior > 0 && options.SomaticPrior < 1))
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.SomaticPrior, "SomaticPrior must be in (0, 1).");
        }

        if (!(options.NoiseRate > 0 && options.NoiseRate < 1))
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.NoiseRate, "NoiseRate must be in (0, 1).");
        }

        if (!(options.StrandNoiseFraction >= 0 && options.StrandNoiseFraction <= 1))
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.StrandNoiseFraction, "StrandNoiseFraction must be in [0, 1].");
        }

        if (!(options.Heterozygosity > 0 && options.Heterozygosity <= 0.5))
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.Heterozygosity, "Heterozygosity must be in (0, 0.5].");
        }
    }

    #endregion


    #region Strelka somatic indel model (Saunders et al. 2012)

    /// <summary>
    /// Strelka prior probability of a somatic indel state, P(S) = 1×10⁻⁶ (Saunders et al. 2012;
    /// <c>somatic_indel_rate</c> of the original <c>strelka_shared.hh</c> and <c>sindelPrior</c> of the workflow).
    /// </summary>
    public const double DefaultStrelkaSomaticIndelPrior = 1e-6;

    /// <summary>
    /// Strelka shared (tumor and normal) indel noise rate μ = 1×10⁻⁷ (Saunders et al. 2012;
    /// <c>shared_indel_error_rate</c> of the original <c>strelka_shared.hh</c>). The Strelka workflow 1.0 BWA
    /// configuration file raises it to 1×10⁻⁶ (<c>sindelNoise</c>).
    /// </summary>
    public const double DefaultStrelkaIndelNoiseRate = 1e-7;

    /// <summary>Strelka germline indel heterozygosity θ = 0.0001 (<c>germlineIndelTheta</c>).</summary>
    public const double DefaultStrelkaIndelHeterozygosity = 1e-4;

    /// <summary>
    /// Minimum QSI_NT (normal reference) of a passing somatic indel: 30 (workflow
    /// <c>sindelQuality_LowerBound</c>).
    /// </summary>
    public const int DefaultStrelkaMinIndelSomaticQuality = 30;

    /// <summary>Allele-frequency states: reference, homozygous indel, 0.5, then 0.1–0.4 and 0.6–0.9.</summary>
    private const int StrelkaIndelStateCount = 11;

    /// <summary>Diploid genotype states (reference, homozygous, heterozygous) that precede the noise states.</summary>
    private const int StrelkaIndelGenotypeCount = 3;

    /// <summary>Frequencies on each side of 0.5 (0.1–0.4 and their complements).</summary>
    private const int StrelkaIndelHalfGridSize = StrelkaFrequencySteps / 2 - 1;

    /// <summary>Homopolymer lengths above this use the error rate of this length.</summary>
    private const int StrelkaMaxHomopolymerLength = 40;

    /// <summary>Minimum share of the two top alleles among the three top ones at an indel locus.</summary>
    private const double StrelkaMinExplainedAlleleFraction = 0.9;

    private static readonly string[] StrelkaIndelGenotypeLabels = { "ref", "hom", "het" };

    /// <summary>Side of an open-ended breakpoint allele; <see cref="None"/> for an ordinary indel.</summary>
    public enum StrelkaBreakpoint
    {
        /// <summary>Insertion, deletion or complex (deletion plus insertion) allele.</summary>
        None,

        /// <summary>Left side of an open-ended breakpoint.</summary>
        Left,

        /// <summary>Right side of an open-ended breakpoint.</summary>
        Right,
    }

    /// <summary>An indel allele in reference-window coordinates (normalised / left-aligned by the caller).</summary>
    /// <param name="Position">
    /// 0-based offset in <see cref="StrelkaIndelSite.ReferenceSequence"/> of the first deleted base; for a pure
    /// insertion, of the base before which the sequence is inserted (VCF anchor base = Position − 1).
    /// </param>
    /// <param name="DeletedLength">Number of reference bases deleted (0 for a pure insertion).</param>
    /// <param name="InsertedSequence">Inserted bases; empty for a pure deletion.</param>
    /// <param name="Breakpoint">Open-ended breakpoint side; such alleles delete and insert nothing.</param>
    public sealed record StrelkaIndelAllele(
        int Position,
        int DeletedLength,
        string InsertedSequence = "",
        StrelkaBreakpoint Breakpoint = StrelkaBreakpoint.None);

    /// <summary>Likelihood of one read under an alternative indel allele that overlaps the candidate.</summary>
    /// <param name="Allele">The alternative allele.</param>
    /// <param name="LogLikelihood">Natural-log likelihood of the best alignment of the read to that allele.</param>
    public readonly record struct StrelkaAlternateIndelLikelihood(StrelkaIndelAllele Allele, double LogLikelihood);

    /// <summary>
    /// Allele evidence of one read at a candidate indel, obtained by the caller's realignment. Each likelihood is
    /// that of the best read alignment containing / not containing the allele: the sum over non-N aligned bases of
    /// ln(1−e) for a match and ln(e/3) for a mismatch, e = 10^(−Q/10). Only reads whose alignment spans an indel
    /// breakpoint by at least the sample's minimum flank belong here.
    /// </summary>
    /// <param name="ReferenceLogLikelihood">ln P(read | reference allele, no overlapping indel).</param>
    /// <param name="IndelLogLikelihood">ln P(read | candidate indel allele).</param>
    /// <param name="NonAmbiguousBaseCount">Number of non-N bases of the read.</param>
    /// <param name="ReadLength">Read length.</param>
    /// <param name="IsTier2Only">True for reads admitted only by the permissive tier-2 filtration.</param>
    /// <param name="AlternateAlleles">
    /// Likelihoods under other indel alleles overlapping the candidate (the two highest per read are used).
    /// </param>
    public sealed record StrelkaIndelRead(
        double ReferenceLogLikelihood,
        double IndelLogLikelihood,
        int NonAmbiguousBaseCount,
        int ReadLength,
        bool IsTier2Only = false,
        IReadOnlyList<StrelkaAlternateIndelLikelihood>? AlternateAlleles = null);

    /// <summary>A candidate somatic indel with tumor and matched-normal read evidence.</summary>
    /// <param name="ReferenceSequence">
    /// Reference window around the indel, used for the repeat context. Repeat and homopolymer counts stop at the
    /// window ends, so include flanks longer than the repeat tracts of interest.
    /// </param>
    /// <param name="Indel">The candidate allele.</param>
    /// <param name="TumorReads">Tumor reads (tier 1 and tier 2).</param>
    /// <param name="NormalReads">Matched-normal reads (tier 1 and tier 2).</param>
    public sealed record StrelkaIndelSite(
        string ReferenceSequence,
        StrelkaIndelAllele Indel,
        IReadOnlyList<StrelkaIndelRead> TumorReads,
        IReadOnlyList<StrelkaIndelRead> NormalReads);

    /// <summary>
    /// Parameters of the Strelka somatic indel model. Model priors are those of Saunders et al. 2012; read
    /// handling defaults are those of the Strelka workflow 1.0 command line.
    /// </summary>
    public sealed record StrelkaIndelModelOptions
    {
        /// <summary>Size in bases of the whole reference genome (site prior 1/(2·size)). Required.</summary>
        public required long GenomeSize { get; init; }

        /// <summary>Prior probability of a somatic state, P(S), in (0, 1).</summary>
        public double SomaticPrior { get; init; } = DefaultStrelkaSomaticIndelPrior;

        /// <summary>Shared indel noise rate μ, in (0, 1).</summary>
        public double NoiseRate { get; init; } = DefaultStrelkaIndelNoiseRate;

        /// <summary>Germline indel heterozygosity θ, in (0, 0.38068].</summary>
        public double Heterozygosity { get; init; } = DefaultStrelkaIndelHeterozygosity;

        /// <summary>Per-base match probability of a read that originates elsewhere, tier 1.</summary>
        public double NonSiteMatchProbability { get; init; } = 0.5;

        /// <summary>The same for the tier-2 evaluation.</summary>
        public double Tier2NonSiteMatchProbability { get; init; } = 0.25;

        /// <summary>Minimum breakpoint flank of tumor reads (sets the expected heterozygous read ratio).</summary>
        public int TumorMinBreakpointFlank { get; init; } = 6;

        /// <summary>Minimum breakpoint flank of normal reads.</summary>
        public int NormalMinBreakpointFlank { get; init; } = 1;

        /// <summary>Evaluate both evidence tiers (as the Strelka workflow does) or tier 1 only.</summary>
        public bool UseTier2 { get; init; } = true;

        /// <summary>
        /// Constant per-read indel error probability replacing the homopolymer-length model
        /// (<c>--indel-error-rate</c>); null uses the model.
        /// </summary>
        public double? IndelErrorRate { get; init; }

        /// <summary>QSI_NT threshold used by <see cref="StrelkaSomaticIndelResult.IsSomatic"/>.</summary>
        public int MinSomaticQuality { get; init; } = DefaultStrelkaMinIndelSomaticQuality;

        /// <summary>Workflow filter <c>Repeat</c>: maximum reference repeat count (<c>indelMaxRefRepeat</c>).</summary>
        public int MaxReferenceRepeat { get; init; } = 8;

        /// <summary>Workflow filter <c>iHpol</c>: maximum interrupted homopolymer length (<c>indelMaxIntHpolLength</c>).</summary>
        public int MaxInterruptedHomopolymerLength { get; init; } = 14;
    }

    /// <summary>Result of the Strelka somatic indel model.</summary>
    /// <param name="SomaticQuality">
    /// QSI: Phred-scaled 1 − P(S|D), rounded; the minimum over tiers. 0 when the locus is rejected by the
    /// multiple-allele filter.
    /// </param>
    /// <param name="NormalGenotype">NT: normal genotype; heterozygous means allele frequency 0.5.</param>
    /// <param name="NormalGenotypeSomaticQuality">
    /// QSI_NT: Phred-scaled 1 − P(S, G_n = NT | D), rounded; 0 when QSI is 0 or the tiers disagree on NT.
    /// </param>
    /// <param name="SomaticProbability">P(S|D) of the tier that determines QSI (0 for a rejected locus).</param>
    /// <param name="SomaticNormalGenotypeProbability">P(S, G_n|D) of the tier that determines QSI_NT.</param>
    /// <param name="IsSomatic">NT is reference and QSI_NT reaches the threshold (the workflow filters are separate).</param>
    /// <param name="SomaticTier">Tier (1 or 2) of QSI (TQSI).</param>
    /// <param name="NormalGenotypeTier">Tier (1 or 2) of QSI_NT (TQSI_NT).</param>
    /// <param name="SomaticGenotype">SGT, most probable "normal-&gt;tumor" state; null when QSI is 0.</param>
    /// <param name="IsOverlap">The two best supported alleles are both non-reference (VCF <c>OVERLAP</c>).</param>
    /// <param name="IsMultiAlleleRejected">A tier failed the multiple-indel-allele filter.</param>
    /// <param name="RepeatUnit">RU: repeat unit of the indel; null when undefined (complex or breakpoint).</param>
    /// <param name="ReferenceRepeatCount">RC: repeat count in the reference.</param>
    /// <param name="IndelRepeatCount">IC: repeat count in the indel allele.</param>
    /// <param name="InterruptedHomopolymerLength">IHP: longest interrupted homopolymer at the indel.</param>
    /// <param name="IndelErrorProbability">Probability that a read supporting the indel is an error.</param>
    /// <param name="ReferenceErrorProbability">Probability that a read supporting the reference is an error.</param>
    /// <param name="IsRepeatFiltered">Fails the workflow <c>Repeat</c> filter.</param>
    /// <param name="IsInterruptedHomopolymerFiltered">Fails the workflow <c>iHpol</c> filter.</param>
    public readonly record struct StrelkaSomaticIndelResult(
        int SomaticQuality,
        StrelkaNormalGenotype NormalGenotype,
        int NormalGenotypeSomaticQuality,
        double SomaticProbability,
        double SomaticNormalGenotypeProbability,
        bool IsSomatic,
        int SomaticTier,
        int NormalGenotypeTier,
        string? SomaticGenotype,
        bool IsOverlap,
        bool IsMultiAlleleRejected,
        string? RepeatUnit,
        int ReferenceRepeatCount,
        int IndelRepeatCount,
        int InterruptedHomopolymerLength,
        double IndelErrorProbability,
        double ReferenceErrorProbability,
        bool IsRepeatFiltered,
        bool IsInterruptedHomopolymerFiltered);

    /// <summary>
    /// Scores a candidate somatic indel with the joint tumor/normal allele-frequency model of Strelka
    /// (Saunders et al. 2012, Bioinformatics 28:1811), as realized by the original Strelka grid indel caller:
    /// <list type="number">
    /// <item><description>Per-read errors come from the homopolymer context of the indel. Each read contributes
    /// L(f) = P(r|f)·P(site) + m^n·(1 − P(site)), P(site) = 1/(2·genome size), m the non-site match probability
    /// and n its non-N length; frequencies are 0, 1, 0.5 and 0.1–0.4 / 0.6–0.9, the heterozygous read ratio being
    /// corrected for indel length, read length and breakpoint flank.</description></item>
    /// <item><description>Normal prior: (1−μ)·{1 − 3θ/2, θ/2, θ} on the diploid states and μ/8 on each other
    /// frequency. Joint prior: ×(1−γ) if f_t = f_n, ×γ/10 otherwise (γ = P(S)).</description></item>
    /// <item><description>QSI = −10·log10 P(f_t = f_n | D); NT maximises P(S, G_n|D) over {ref, hom, het} and
    /// QSI_NT = −10·log10(1 − P(S, G_n = NT | D)).</description></item>
    /// <item><description>Two tiers (tier 1 reads; all reads with the tier-2 non-site probability): the lower
    /// quality wins and disagreeing genotypes give <see cref="StrelkaNormalGenotype.Conflict"/>. A tier whose two
    /// best supported alleles do not include the candidate, or leave more than 10% to a third, scores 0.</description></item>
    /// </list>
    /// Candidate discovery, realignment and the read-depth / filtered-basecall workflow filters are the
    /// caller's task.
    /// </summary>
    /// <param name="site">Reference window, candidate allele and per-read likelihoods.</param>
    /// <param name="options">Model parameters; <see cref="StrelkaIndelModelOptions.GenomeSize"/> is required.</param>
    /// <exception cref="ArgumentNullException">An argument, read list or read is null.</exception>
    /// <exception cref="ArgumentException">The allele or an alternate allele is inconsistent.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A position, read value or option is out of range.</exception>
    public static StrelkaSomaticIndelResult CallStrelkaSomaticIndel(
        StrelkaIndelSite site, StrelkaIndelModelOptions options)
    {
        ArgumentNullException.ThrowIfNull(site);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentNullException.ThrowIfNull(site.ReferenceSequence);
        ValidateStrelkaIndelOptions(options);
        string reference = site.ReferenceSequence.ToUpperInvariant();
        ValidateStrelkaIndelAllele(site.Indel, reference.Length);
        ValidateStrelkaIndelReads(site.TumorReads, site.Indel, reference.Length, nameof(site.TumorReads));
        ValidateStrelkaIndelReads(site.NormalReads, site.Indel, reference.Length, nameof(site.NormalReads));

        StrelkaRepeatContext repeat = StrelkaRepeat(reference, site.Indel);
        (double indelError, double referenceError) = StrelkaIndelErrorProbabilities(site.Indel, repeat, options);
        var model = new StrelkaIndelModel(StrelkaUpperCase(site.Indel), indelError, referenceError, options);

        StrelkaIndelTier tier1 = EvaluateStrelkaIndelTier(model, site, isTier2: false);
        StrelkaIndelTier? tier2 = options.UseTier2 && tier1.Call.Quality > 0
            ? EvaluateStrelkaIndelTier(model, site, isTier2: true)
            : null;
        StrelkaCombinedTiers combined = CombineStrelkaTiers(tier1.Call, tier2?.Call);
        StrelkaIndelTier somaticTier = combined.QualityTier == 1 ? tier1 : tier2!.Value;
        StrelkaIndelTier genotypeTier = combined.GenotypeTier == 1 ? tier1 : tier2!.Value;

        return new StrelkaSomaticIndelResult(
            combined.Quality,
            combined.Genotype,
            combined.GenotypeQuality,
            somaticTier.Call.SomaticProbability,
            genotypeTier.Call.NormalGenotypeProbability,
            combined.Genotype == StrelkaNormalGenotype.Reference && combined.GenotypeQuality >= options.MinSomaticQuality,
            combined.QualityTier,
            combined.GenotypeTier,
            combined.Quality == 0 ? null : genotypeTier.SomaticGenotype,
            genotypeTier.IsOverlap,
            tier1.IsRejected || (tier2?.IsRejected ?? false),
            repeat.Unit,
            repeat.ReferenceCount,
            repeat.IndelCount,
            repeat.InterruptedHomopolymer,
            indelError,
            referenceError,
            repeat.ReferenceCount > options.MaxReferenceRepeat,
            repeat.InterruptedHomopolymer > options.MaxInterruptedHomopolymerLength);
    }

    /// <summary>Quantities shared by the two tiers of one candidate indel.</summary>
    private sealed record StrelkaIndelModel(
        StrelkaIndelAllele Indel,
        double IndelError,
        double ReferenceError,
        StrelkaIndelModelOptions Options);

    private readonly record struct StrelkaIndelTier(
        StrelkaTier Call,
        string? SomaticGenotype,
        bool IsOverlap,
        bool IsRejected);

    private readonly record struct StrelkaRepeatContext(
        string? Unit,
        int ReferenceCount,
        int IndelCount,
        int InterruptedHomopolymer);

    private static StrelkaIndelTier EvaluateStrelkaIndelTier(
        StrelkaIndelModel model, StrelkaIndelSite site, bool isTier2)
    {
        StrelkaIndelModelOptions options = model.Options;
        (bool rejected, bool overlap) = StrelkaMultipleIndelAlleles(model, site, isTier2);
        if (rejected)
        {
            return new StrelkaIndelTier(
                new StrelkaTier(0, 0, StrelkaNormalGenotype.Reference, 0.0, 0.0), null, false, true);
        }

        double[] normal = StrelkaIndelLogLikelihoods(model, site.NormalReads, options.NormalMinBreakpointFlank, isTier2);
        double[] tumor = StrelkaIndelLogLikelihoods(model, site.TumorReads, options.TumorMinBreakpointFlank, isTier2);
        double[] prior = StrelkaIndelNormalPrior(options);
        (double nonSomatic, double[] somatic) = StrelkaJointSums(prior, normal, tumor, options.SomaticPrior);

        double allSomatic = somatic.Aggregate(double.NegativeInfinity, StatisticsHelper.LogAddExp);
        double total = StatisticsHelper.LogAddExp(nonSomatic, allSomatic);
        int quality = StrelkaPhred(nonSomatic - total);

        // NT: the diploid normal genotype for which "not somatic or not from that genotype" is least probable.
        int best = 0;
        double bestLogWrong = double.PositiveInfinity;
        for (int genotype = 0; genotype < StrelkaIndelGenotypeCount; genotype++)
        {
            double logWrong = nonSomatic;
            for (int n = 0; n < StrelkaIndelStateCount; n++)
            {
                if (n != genotype)
                {
                    logWrong = StatisticsHelper.LogAddExp(logWrong, somatic[n]);
                }
            }

            if (Math.Exp(logWrong - total) < Math.Exp(bestLogWrong - total))
            {
                best = genotype;
                bestLogWrong = logWrong;
            }
        }

        var normalGenotype = best switch
        {
            0 => StrelkaNormalGenotype.Reference,
            1 => StrelkaNormalGenotype.Homozygous,
            _ => StrelkaNormalGenotype.Heterozygous,
        };

        return new StrelkaIndelTier(
            new StrelkaTier(
                quality,
                StrelkaPhred(bestLogWrong - total),
                normalGenotype,
                Math.Exp(allSomatic - total),
                Math.Exp(somatic[best] - total)),
            StrelkaSomaticGenotype(prior, normal, tumor, options.SomaticPrior),
            overlap,
            false);
    }

    /// <summary>SGT: most probable joint state whose normal is a diploid genotype.</summary>
    private static string StrelkaSomaticGenotype(double[] prior, double[] normal, double[] tumor, double somaticPrior)
    {
        (double logSame, double logDifferent) = StrelkaJointLogPriors(somaticPrior, StrelkaIndelStateCount);
        (int Normal, int Tumor) best = (0, 0);
        double bestValue = double.NegativeInfinity;
        for (int n = 0; n < StrelkaIndelGenotypeCount; n++)
        {
            for (int t = 0; t < StrelkaIndelStateCount; t++)
            {
                double value = prior[n] + normal[n] + tumor[t] + (t == n ? logSame : logDifferent);
                if (value > bestValue)
                {
                    best = (n, t);
                    bestValue = value;
                }
            }
        }

        return $"{StrelkaIndelGenotypeLabels[best.Normal]}->" +
               StrelkaIndelGenotypeLabels[Math.Min(best.Tumor, StrelkaIndelGenotypeCount - 1)];
    }

    /// <summary>ln prior of the normal states: (1−μ)·diploid prior, then μ/8 on each noise frequency.</summary>
    private static double[] StrelkaIndelNormalPrior(StrelkaIndelModelOptions options)
    {
        double theta = options.Heterozygosity;
        double logSignal = Math.Log(1 - options.NoiseRate);
        var prior = new double[StrelkaIndelStateCount];
        prior[0] = Math.Log(1 - 3 * theta / 2) + logSignal;
        prior[1] = Math.Log(theta / 2) + logSignal;
        prior[2] = Math.Log(theta) + logSignal;
        Array.Fill(
            prior,
            Math.Log(options.NoiseRate) - Math.Log(2 * StrelkaIndelHalfGridSize),
            StrelkaIndelGenotypeCount,
            2 * StrelkaIndelHalfGridSize);
        return prior;
    }

    /// <summary>ln L of the reads over the 11 allele-frequency states of the indel.</summary>
    private static double[] StrelkaIndelLogLikelihoods(
        StrelkaIndelModel model, IReadOnlyList<StrelkaIndelRead> reads, int minFlank, bool isTier2)
    {
        double indelErrorLog = Math.Log(model.IndelError);
        double indelRealLog = Math.Log(1 - model.IndelError);
        double refErrorLog = Math.Log(model.ReferenceError);
        double refRealLog = Math.Log(1 - model.ReferenceError);

        var likelihood = new double[StrelkaIndelStateCount];
        foreach (StrelkaIndelRead read in reads)
        {
            if (!isTier2 && read.IsTier2Only)
            {
                continue;
            }

            double alternate = read.ReferenceLogLikelihood;
            foreach (StrelkaAlternateIndelLikelihood other in StrelkaTopAlternates(read))
            {
                alternate = Math.Max(alternate, other.LogLikelihood);
            }

            double noIndel = StatisticsHelper.LogAddExp(alternate + refRealLog, read.IndelLogLikelihood + indelErrorLog);
            double homIndel = StatisticsHelper.LogAddExp(alternate + refErrorLog, read.IndelLogLikelihood + indelRealLog);
            (double siteLog, double nonSiteLog) = StrelkaSiteLogPriors(model.Options, read, isTier2);

            double Integrated(double onSite) => StatisticsHelper.LogAddExp(onSite + siteLog, nonSiteLog);
            double Mixture(double indelRatio)
            {
                (double logRef, double logIndel) = StrelkaObservedAlleleRatio(model.Indel, read.ReadLength, minFlank, indelRatio);
                return Integrated(StatisticsHelper.LogAddExp(noIndel + logRef, homIndel + logIndel));
            }

            likelihood[0] += Integrated(noIndel);
            likelihood[1] += Integrated(homIndel);
            likelihood[2] += Mixture(0.5);
            for (int i = 0; i < StrelkaIndelHalfGridSize; i++)
            {
                double ratio = (double)(i + 1) / StrelkaFrequencySteps;
                likelihood[StrelkaIndelGenotypeCount + i] += Mixture(ratio);
                likelihood[StrelkaIndelStateCount - 1 - i] += Mixture(1 - ratio);
            }
        }

        return likelihood;
    }

    /// <summary>ln P(read is from the site) and ln [m^n · P(read is not from the site)].</summary>
    private static (double Site, double NonSite) StrelkaSiteLogPriors(
        StrelkaIndelModelOptions options, StrelkaIndelRead read, bool isTier2)
    {
        double sitePrior = 1.0 / (2.0 * options.GenomeSize);
        double match = isTier2 ? options.Tier2NonSiteMatchProbability : options.NonSiteMatchProbability;
        return (Math.Log(sitePrior), Math.Log(match) * read.NonAmbiguousBaseCount + Math.Log(1 - sitePrior));
    }

    /// <summary>
    /// Expected (ln reference, ln indel) read fractions at indel allele ratio <paramref name="indelRatio"/>: the
    /// longer haplotype offers more read start positions that satisfy the breakpoint flank.
    /// </summary>
    private static (double Reference, double Indel) StrelkaObservedAlleleRatio(
        StrelkaIndelAllele indel, int readLength, int minFlank, double indelRatio)
    {
        if (indel.Breakpoint == StrelkaBreakpoint.None)
        {
            int baseExpect = Math.Max(0, readLength + 1 - 2 * minFlank);
            double referenceTerm = (1 - indelRatio) * (baseExpect + Math.Min(indel.DeletedLength, baseExpect));
            double indelTerm = indelRatio * (baseExpect + Math.Min(indel.InsertedSequence.Length, baseExpect));
            if (referenceTerm + indelTerm > 0)
            {
                double probability = indelTerm / (referenceTerm + indelTerm);
                return (Math.Log(1 - probability), Math.Log(probability));
            }
        }

        return (Math.Log(1 - indelRatio), Math.Log(indelRatio));
    }

    /// <summary>The (at most) two highest-likelihood alternate alleles of a read.</summary>
    private static IEnumerable<StrelkaAlternateIndelLikelihood> StrelkaTopAlternates(StrelkaIndelRead read)
        => read.AlternateAlleles is null
            ? Enumerable.Empty<StrelkaAlternateIndelLikelihood>()
            : read.AlternateAlleles.OrderByDescending(a => a.LogLikelihood).Take(2)
                .Select(a => a with { Allele = StrelkaUpperCase(a.Allele) });

    /// <summary>The allele with its inserted bases upper-cased, so that equal alleles compare equal.</summary>
    private static StrelkaIndelAllele StrelkaUpperCase(StrelkaIndelAllele allele)
        => allele with { InsertedSequence = allele.InsertedSequence.ToUpperInvariant() };

    /// <summary>
    /// Multiple-allele filter over tumor plus normal reads: each read's allele posterior (uniform allele prior
    /// against the non-site state) is summed per allele.
    /// </summary>
    private static (bool Rejected, bool Overlap) StrelkaMultipleIndelAlleles(
        StrelkaIndelModel model, StrelkaIndelSite site, bool isTier2)
    {
        var support = new List<(StrelkaIndelAllele? Allele, bool IsReference, double Sum)>
        {
            (model.Indel, false, 0.0),
            (null, true, 0.0),
        };

        foreach (StrelkaIndelRead read in site.NormalReads.Concat(site.TumorReads))
        {
            if (!isTier2 && read.IsTier2Only)
            {
                continue;
            }

            StrelkaAlternateIndelLikelihood[] alternates = StrelkaTopAlternates(read).ToArray();
            (double siteLog, double nonSiteLog) = StrelkaSiteLogPriors(model.Options, read, isTier2);
            double allelePrior = siteLog - Math.Log(2 + alternates.Length);

            double reference = read.ReferenceLogLikelihood + allelePrior;
            double indel = read.IndelLogLikelihood + allelePrior;
            double total = StatisticsHelper.LogAddExp(nonSiteLog, StatisticsHelper.LogAddExp(reference, indel));
            foreach (StrelkaAlternateIndelLikelihood other in alternates)
            {
                total = StatisticsHelper.LogAddExp(total, other.LogLikelihood + allelePrior);
            }

            support[0] = (model.Indel, false, support[0].Sum + Math.Exp(indel - total));
            support[1] = (null, true, support[1].Sum + Math.Exp(reference - total));
            foreach (StrelkaAlternateIndelLikelihood other in alternates)
            {
                double probability = Math.Exp(other.LogLikelihood + allelePrior - total);
                int index = support.FindIndex(2, s => s.Allele == other.Allele);
                if (index < 0)
                {
                    support.Add((other.Allele, false, probability));
                }
                else
                {
                    support[index] = (other.Allele, false, support[index].Sum + probability);
                }
            }
        }

        // Stable order: candidate, reference, then alternates as first seen.
        var ranked = support.OrderByDescending(s => s.Sum).ToList();
        bool IsAlternate((StrelkaIndelAllele? Allele, bool IsReference, double Sum) s)
            => !s.IsReference && s.Allele != model.Indel;

        // Two alternates that cannot exclude one another are assumed to be on one haplotype.
        while (IsAlternate(ranked[0]) && IsAlternate(ranked[1]) &&
               !StrelkaIndelsConflict(ranked[0].Allele!, ranked[1].Allele!))
        {
            ranked.RemoveAt(1);
        }

        if (ranked[0].Allele != model.Indel && ranked[1].Allele != model.Indel)
        {
            return (true, false);
        }

        if (ranked.Count >= 3)
        {
            double top = ranked[0].Sum + ranked[1].Sum;
            if (top / (top + ranked[2].Sum) < StrelkaMinExplainedAlleleFraction)
            {
                return (true, false);
            }
        }

        return (false, !ranked[0].IsReference && !ranked[1].IsReference);
    }

    /// <summary>Strelka <c>is_indel_conflict</c>: the reference ranges, extended by one base, intersect.</summary>
    private static bool StrelkaIndelsConflict(StrelkaIndelAllele first, StrelkaIndelAllele second)
    {
        static (long Begin, long End) Range(StrelkaIndelAllele a) => (
            a.Breakpoint == StrelkaBreakpoint.Right ? long.MinValue : a.Position,
            a.Breakpoint == StrelkaBreakpoint.Left ? long.MaxValue : (long)a.Position + a.DeletedLength + 1);

        (long begin1, long end1) = Range(first);
        (long begin2, long end2) = Range(second);
        return end2 > begin1 && begin2 < end1;
    }

    /// <summary>
    /// Strelka per-read indel error probabilities from the homopolymer context (the original empirical fit
    /// 1 − exp(−(A·x + B·x^C)) for tract length x); non-homopolymer contexts use x = 1.
    /// </summary>
    private static (double Indel, double Reference) StrelkaIndelErrorProbabilities(
        StrelkaIndelAllele indel, StrelkaRepeatContext repeat, StrelkaIndelModelOptions options)
    {
        static double Insertion(int x) => 1 - Math.Exp(-(5.03824e-7 * x + 3.30572e-10 * Math.Pow(x, 6.99777)));
        static double Deletion(int x) => 1 - Math.Exp(
            x > 1 ? -(1.09814e-5 * x + 5.19742e-10 * Math.Pow(x, 6.99256)) : -3.00057e-6);

        if (options.IndelErrorRate is double constant)
        {
            return (constant, constant);
        }

        bool isInsertion = indel.DeletedLength == 0 && indel.InsertedSequence.Length > 0;
        bool isDeletion = indel.DeletedLength > 0 && indel.InsertedSequence.Length == 0;
        if (!isInsertion && !isDeletion)
        {
            double complex = Math.Max(Insertion(1), Deletion(1));
            return (complex, complex);
        }

        int referenceLength = 1;
        int indelLength = 1;
        if (repeat.Unit is { Length: 1 })
        {
            referenceLength = Math.Clamp(repeat.ReferenceCount, 1, StrelkaMaxHomopolymerLength);
            indelLength = Math.Clamp(repeat.IndelCount, 1, StrelkaMaxHomopolymerLength);
        }

        // Outside homopolymer contexts both lengths are 1, so each maximum is the length-1 rate.
        return isInsertion
            ? (Math.Max(Insertion(1), Insertion(referenceLength)), Math.Max(Deletion(1), Deletion(indelLength)))
            : (Math.Max(Deletion(1), Deletion(referenceLength)), Math.Max(Insertion(1), Insertion(indelLength)));
    }

    /// <summary>Repeat unit, reference / indel repeat counts and interrupted homopolymer length of an indel.</summary>
    private static StrelkaRepeatContext StrelkaRepeat(string reference, StrelkaIndelAllele indel)
    {
        int begin = indel.Position;
        int end = indel.Position + indel.DeletedLength;
        int ihp = Math.Max(
            StrelkaInterruptedHomopolymer(reference, begin - 1),
            StrelkaInterruptedHomopolymer(reference, begin));
        if (begin != end)
        {
            ihp = Math.Max(ihp, Math.Max(
                StrelkaInterruptedHomopolymer(reference, end - 1),
                StrelkaInterruptedHomopolymer(reference, end)));
        }

        var none = new StrelkaRepeatContext(null, 0, 0, ihp);
        if (indel.Breakpoint != StrelkaBreakpoint.None)
        {
            return none;
        }

        string deleted = reference.Substring(begin, indel.DeletedLength);
        string inserted = StrelkaUpperCase(indel).InsertedSequence;
        (string Unit, int Count) insertedRepeat = inserted.Length > 0 ? StrelkaRepeatUnit(inserted) : ("", 0);
        (string Unit, int Count) deletedRepeat = deleted.Length > 0 ? StrelkaRepeatUnit(deleted) : ("", 0);
        if (inserted.Length > 0 && deleted.Length > 0 && insertedRepeat.Unit != deletedRepeat.Unit)
        {
            return none;
        }

        string unit = inserted.Length > 0 ? insertedRepeat.Unit : deletedRepeat.Unit;
        bool UnitAt(int start) => string.CompareOrdinal(reference, start, unit, 0, unit.Length) == 0;

        int context = 0;
        for (int i = begin - unit.Length; i >= 0 && UnitAt(i); i -= unit.Length)
        {
            context++;
        }

        for (int i = end; i + unit.Length <= reference.Length && UnitAt(i); i += unit.Length)
        {
            context++;
        }

        return new StrelkaRepeatContext(unit, context + deletedRepeat.Count, context + insertedRepeat.Count, ihp);
    }

    /// <summary>Smallest repeat unit of a sequence and the number of copies.</summary>
    private static (string Unit, int Count) StrelkaRepeatUnit(string sequence)
    {
        for (int length = 1; length < sequence.Length; length++)
        {
            if (sequence.Length % length == 0 &&
                sequence.AsSpan(length).SequenceEqual(sequence.AsSpan(0, sequence.Length - length)))
            {
                return (sequence[..length], sequence.Length / length);
            }
        }

        return (sequence, 1);
    }

    /// <summary>
    /// Longest tract at <paramref name="position"/> of one base allowing a single interrupting base
    /// (Strelka <c>get_interupted_hpol_size</c>); positions outside the window read as N.
    /// </summary>
    private static int StrelkaInterruptedHomopolymer(string reference, int position)
    {
        int Extend(int direction)
        {
            char first = 'N', second = 'N';
            int firstCount = 0, secondCount = 0;
            bool Add(char b)
            {
                if (firstCount == 0)
                {
                    first = b;
                    firstCount = 1;
                }
                else if (first == b)
                {
                    if (secondCount > 1 || first == 'N')
                    {
                        return false;
                    }

                    firstCount++;
                }
                else if (secondCount == 0)
                {
                    second = b;
                    secondCount = 1;
                }
                else if (second == b)
                {
                    if (firstCount > 1 || second == 'N')
                    {
                        return false;
                    }

                    secondCount++;
                }
                else
                {
                    return false;
                }

                return true;
            }

            char Base(int i) => i < 0 || i >= reference.Length ? 'N' : reference[i];
            bool Within(int i) => direction < 0 ? i >= 0 : i < reference.Length;

            // Walk from the position in one direction, then extend from it in the other.
            for (int i = position; Within(i); i += direction)
            {
                if (!Add(Base(i)))
                {
                    break;
                }
            }

            for (int i = position - direction; direction < 0 ? i < reference.Length : i >= 0; i -= direction)
            {
                if (!Add(Base(i)))
                {
                    break;
                }
            }

            return Math.Max(firstCount, secondCount);
        }

        return Math.Max(Extend(-1), Extend(1));
    }

    private static void ValidateStrelkaIndelAllele(StrelkaIndelAllele allele, int referenceLength)
    {
        ArgumentNullException.ThrowIfNull(allele);
        ArgumentNullException.ThrowIfNull(allele.InsertedSequence);
        if (allele.Position < 0 || allele.DeletedLength < 0 ||
            (long)allele.Position + allele.DeletedLength > referenceLength)
        {
            throw new ArgumentOutOfRangeException(nameof(allele), allele, "The allele lies outside the reference window.");
        }

        bool isEmpty = allele.DeletedLength == 0 && allele.InsertedSequence.Length == 0;
        if (isEmpty != (allele.Breakpoint != StrelkaBreakpoint.None))
        {
            throw new ArgumentException(
                "An indel needs deleted or inserted bases; a breakpoint has neither.", nameof(allele));
        }

        foreach (char nucleotide in allele.InsertedSequence)
        {
            StrelkaBaseIndex(nucleotide, nameof(allele));
        }
    }

    private static void ValidateStrelkaIndelReads(
        IReadOnlyList<StrelkaIndelRead> reads, StrelkaIndelAllele indel, int referenceLength, string parameterName)
    {
        if (reads is null)
        {
            throw new ArgumentNullException(parameterName);
        }

        static bool IsLogLikelihood(double value) => double.IsFinite(value) && value <= 0;

        foreach (StrelkaIndelRead read in reads)
        {
            if (read is null)
            {
                throw new ArgumentNullException(parameterName);
            }

            if (!IsLogLikelihood(read.ReferenceLogLikelihood) || !IsLogLikelihood(read.IndelLogLikelihood) ||
                read.ReadLength < 1 || read.NonAmbiguousBaseCount < 0 || read.NonAmbiguousBaseCount > read.ReadLength)
            {
                throw new ArgumentOutOfRangeException(
                    parameterName, read, "Log-likelihoods must be finite and ≤ 0 and 0 ≤ non-N bases ≤ read length.");
            }

            foreach (StrelkaAlternateIndelLikelihood other in read.AlternateAlleles ?? Array.Empty<StrelkaAlternateIndelLikelihood>())
            {
                ValidateStrelkaIndelAllele(other.Allele, referenceLength);
                if (!IsLogLikelihood(other.LogLikelihood))
                {
                    throw new ArgumentOutOfRangeException(parameterName, other, "Log-likelihoods must be finite and ≤ 0.");
                }

                if (StrelkaUpperCase(other.Allele) == StrelkaUpperCase(indel))
                {
                    throw new ArgumentException("An alternate allele equals the candidate indel.", parameterName);
                }
            }
        }
    }

    private static void ValidateStrelkaIndelOptions(StrelkaIndelModelOptions options)
    {
        (bool IsValid, string Message)[] rules =
        {
            (options.GenomeSize >= 1, "GenomeSize must be positive."),
            (options.SomaticPrior > 0 && options.SomaticPrior < 1, "SomaticPrior must be in (0, 1)."),
            (options.NoiseRate > 0 && options.NoiseRate < 1, "NoiseRate must be in (0, 1)."),
            (options.Heterozygosity > 0 && options.Heterozygosity <= StrelkaMaxDiploidTheta,
                "Heterozygosity must be in (0, 0.38068]."),
            (options.NonSiteMatchProbability > 0 && options.NonSiteMatchProbability <= 1,
                "NonSiteMatchProbability must be in (0, 1]."),
            (options.Tier2NonSiteMatchProbability > 0 && options.Tier2NonSiteMatchProbability <= 1,
                "Tier2NonSiteMatchProbability must be in (0, 1]."),
            (options.TumorMinBreakpointFlank >= 0 && options.NormalMinBreakpointFlank >= 0,
                "Breakpoint flanks cannot be negative."),
            (options.IndelErrorRate is null or (> 0 and < 1), "IndelErrorRate must be in (0, 1)."),
        };

        foreach ((bool isValid, string message) in rules)
        {
            if (!isValid)
            {
                throw new ArgumentOutOfRangeException(nameof(options), message);
            }
        }
    }

    #endregion


    #region VarScan 2 somatic model (Koboldt et al. 2012)

    /// <summary>Somatic status of a site, as VarScan 2 <c>somatic</c> reports it.</summary>
    public enum VarScanSomaticStatus
    {
        /// <summary>No variant in either sample (or a variant that is not significant against the baseline error).</summary>
        Reference,
        /// <summary>Variant shared by tumor and normal.</summary>
        Germline,
        /// <summary>Variant gained in the tumor.</summary>
        Somatic,
        /// <summary>Normal heterozygous, one allele lost in the tumor (loss of heterozygosity).</summary>
        Loh,
        /// <summary>Tumor and normal differ in a way that fits none of the other states (e.g. reverse LOH).</summary>
        Unknown,
    }

    /// <summary>Consensus genotype class of one sample at a site.</summary>
    public enum VarScanGenotypeKind
    {
        /// <summary>Homozygous reference.</summary>
        Reference,
        /// <summary>Reference and one variant allele.</summary>
        Heterozygous,
        /// <summary>Variant allele only.</summary>
        Homozygous,
    }

    /// <summary>VarScan consensus genotype: its class and the variant allele (the reference base for <see cref="VarScanGenotypeKind.Reference"/>).</summary>
    public readonly record struct VarScanGenotype(VarScanGenotypeKind Kind, string Allele);

    /// <summary>Reads supporting one allele of one sample.</summary>
    /// <param name="Reads">Number of reads (≥ 0), after the caller's base- and mapping-quality filtering.</param>
    /// <param name="ForwardReads">Reads on the forward strand (0 … <paramref name="Reads"/>); null when strands are not known.</param>
    public readonly record struct VarScanAlleleReads(int Reads, int? ForwardReads = null);

    /// <summary>
    /// One pileup position of a tumor–normal pair. Alleles are keyed by the reference base (ACGT, upper case), a
    /// substituted base, or an indel as VarScan's pileup parser names it: <c>+</c> followed by the inserted bases or
    /// <c>-</c> followed by the deleted bases (e.g. <c>+AG</c>). Read counts are those VarScan keeps after its
    /// base-quality (<c>--min-avg-qual</c>) filter, which the caller applies.
    /// </summary>
    /// <param name="ReferenceBase">Reference base (A, C, G or T).</param>
    /// <param name="Normal">Reads per allele in the normal sample.</param>
    /// <param name="Tumor">Reads per allele in the tumor sample.</param>
    /// <param name="NormalDepth">Pileup depth of the normal (VarScan's coverage test); defaults to the sum of the allele reads.</param>
    /// <param name="TumorDepth">Pileup depth of the tumor; defaults to the sum of the allele reads.</param>
    public sealed record VarScanSomaticSite(
        char ReferenceBase,
        IReadOnlyDictionary<string, VarScanAlleleReads> Normal,
        IReadOnlyDictionary<string, VarScanAlleleReads> Tumor,
        int? NormalDepth = null,
        int? TumorDepth = null);

    /// <summary>Parameters of VarScan 2 <c>somatic</c>, with its defaults.</summary>
    public sealed record VarScanSomaticOptions
    {
        /// <summary>Minimum normal coverage to call a site (<c>--min-coverage-normal</c>).</summary>
        public int MinCoverageNormal { get; init; } = 8;

        /// <summary>Minimum tumor coverage to call a site (<c>--min-coverage-tumor</c>).</summary>
        public int MinCoverageTumor { get; init; } = 6;

        /// <summary>Minimum reads supporting the variant allele (<c>--min-reads2</c>).</summary>
        public int MinReads2 { get; init; } = 2;

        /// <summary>Minimum variant allele frequency (<c>--min-var-freq</c>).</summary>
        public double MinVarFreq { get; init; } = 0.20;

        /// <summary>P-value threshold for a somatic (or germline-confirming) Fisher test (<c>--somatic-p-value</c>).</summary>
        public double SomaticPValue { get; init; } = 0.05;

        /// <summary>P-value threshold applied to a germline call whose tumor–normal difference was not significant (<c>--p-value</c>).</summary>
        public double VariantPValue { get; init; } = 0.99;

        /// <summary>Variant frequency at or above which a genotype is homozygous (<c>--min-freq-for-hom</c>).</summary>
        public double MinFreqForHomozygous { get; init; } = 0.75;

        /// <summary>Fraction of normal cells that are normal (<c>--normal-purity</c>); the normal's minimum variant frequency becomes MinVarFreq / purity.</summary>
        public double NormalPurity { get; init; } = 1.0;

        /// <summary>Fraction of tumor cells in the tumor sample (<c>--tumor-purity</c>); the tumor's minimum variant frequency becomes MinVarFreq · purity.</summary>
        public double TumorPurity { get; init; } = 1.0;
    }

    /// <summary>Result of the VarScan 2 somatic comparison at one site.</summary>
    /// <param name="Site">The compared site.</param>
    /// <param name="Status">Somatic status.</param>
    /// <param name="VariantAllele">Variant allele VarScan reports (empty when the site is reference and no variant read was seen).</param>
    /// <param name="NormalRefReads">Reference reads in the normal.</param>
    /// <param name="NormalVariantReads">Reads of the variant allele in the normal.</param>
    /// <param name="NormalVariantFrequency">Variant allele fraction of the normal.</param>
    /// <param name="NormalGenotype">Normal consensus genotype.</param>
    /// <param name="TumorRefReads">Reference reads in the tumor.</param>
    /// <param name="TumorVariantReads">Reads of the tumor's most frequent variant allele.</param>
    /// <param name="TumorVariantFrequency">Variant allele fraction of the tumor.</param>
    /// <param name="TumorGenotype">Tumor consensus genotype.</param>
    /// <param name="VariantPValue">VarScan <c>variant_p_value</c>: Fisher test of the pooled variant reads against none (1 unless a germline test ran).</param>
    /// <param name="SomaticPValue">VarScan <c>somatic_p_value</c>: one-sided Fisher test of the normal against the tumor counts.</param>
    /// <param name="SomaticScore">VCF <c>SSC</c>: −10·log10(SomaticPValue) capped at 255 for Somatic and LOH (255 when the p-value is 0); the same value for Germline (0 when the p-value is 0); 0 otherwise.</param>
    /// <param name="FailsStrandFilter">VarScan's optional <c>--strand-filter</c>: the tumor variant reads lie on one strand (&lt; 10% or &gt; 90% forward) while the reference reads do not (frequency difference &gt; 0.10). False when strands are not supplied.</param>
    public sealed record VarScanSomaticCall(
        VarScanSomaticSite Site,
        VarScanSomaticStatus Status,
        string VariantAllele,
        int NormalRefReads,
        int NormalVariantReads,
        double NormalVariantFrequency,
        VarScanGenotype NormalGenotype,
        int TumorRefReads,
        int TumorVariantReads,
        double TumorVariantFrequency,
        VarScanGenotype TumorGenotype,
        double VariantPValue,
        double SomaticPValue,
        double SomaticScore,
        bool FailsStrandFilter);

    /// <summary>VarScan <c>getSignificance</c> switches to the left tail when the right-tailed p-value is at least this.</summary>
    private const double VarScanSignificanceThresholdForLeftTail = 0.999;

    /// <summary>
    /// VarScan 2 <c>getSignificance(expReads1, expReads2, obsReads1, obsReads2)</c>: Fisher's exact test of the table
    /// [[exp1, exp2], [obs1, obs2]], right-tailed (more extreme = more observed reads on allele 2 relative to the
    /// first row); when that p-value is ≥ 0.999 the left tail is returned instead. Negative counts are read as 0.
    /// </summary>
    /// <param name="expectedRef">First-row allele-1 reads (the normal's reference reads, or the pooled total).</param>
    /// <param name="expectedAlt">First-row allele-2 reads (the normal's variant reads, or 0).</param>
    /// <param name="observedRef">Second-row allele-1 reads.</param>
    /// <param name="observedAlt">Second-row allele-2 reads.</param>
    /// <returns>The p-value in [0, 1].</returns>
    public static double CalculateVarScanPValue(int expectedRef, int expectedAlt, int observedRef, int observedAlt)
    {
        long a = Math.Max(0, expectedRef), b = Math.Max(0, expectedAlt);
        long c = Math.Max(0, observedRef), d = Math.Max(0, observedAlt);
        long n = a + b + c + d;

        // P(cell a ≥ observed) with the margins fixed = Σ over tables a+i, b−i, c−i, d+i.
        double right = StatisticsHelper.HypergeometricUpperTail(a, n, a + c, a + b);
        if (right < VarScanSignificanceThresholdForLeftTail)
        {
            return right;
        }

        // Left tail P(cell a ≤ observed) = P(cell b ≥ observed b) under the same margins.
        return StatisticsHelper.HypergeometricUpperTail(b, n, b + d, a + b);
    }

    /// <summary>
    /// Calls the somatic status of every site with the VarScan 2 <c>somatic</c> algorithm (Koboldt et al. 2012,
    /// Genome Res 22:568–576; dkoboldt/varscan v2.4.6 <c>Somatic.comparePositions</c>, <c>VarScan.callPosition</c>,
    /// <c>VarScan.getSignificance</c>). Sites without a call (coverage too low, no consensus in either sample) are
    /// omitted, as VarScan prints nothing for them; <see cref="VarScanSomaticStatus.Reference"/> sites are returned. VarScan's
    /// <c>IndelFilter</c> status (a tumor indel against a normal SNV or the reverse) is not offered: the normal consensus
    /// is restricted to the reference and the tumor's variant allele, so the status cannot arise in <c>comparePositions</c>.
    /// </summary>
    /// <param name="sites">Tumor–normal sites.</param>
    /// <param name="options">Parameters; VarScan defaults when null.</param>
    /// <returns>The calls, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="sites"/> or a site is null.</exception>
    /// <exception cref="ArgumentException">A site has an invalid allele key or read count.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is outside its range.</exception>
    public static IReadOnlyList<VarScanSomaticCall> CallSomaticMutationsVarScan(
        IEnumerable<VarScanSomaticSite> sites,
        VarScanSomaticOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(sites);
        options ??= new VarScanSomaticOptions();
        ValidateVarScanOptions(options);

        var calls = new List<VarScanSomaticCall>();
        foreach (VarScanSomaticSite site in sites)
        {
            ArgumentNullException.ThrowIfNull(site);
            if (CallSomaticVarScanCore(site, options) is { } call)
            {
                calls.Add(call);
            }
        }

        return calls;
    }

    /// <summary>
    /// Compares one tumor–normal site with the VarScan 2 <c>somatic</c> algorithm (see
    /// <see cref="CallSomaticMutationsVarScan"/>).
    /// </summary>
    /// <param name="site">The site.</param>
    /// <param name="options">Parameters; VarScan defaults when null.</param>
    /// <returns>The call, or null when VarScan makes none (coverage below the minimum, or no consensus in a sample).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="site"/> is null.</exception>
    /// <exception cref="ArgumentException">The site has an invalid allele key or read count.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is outside its range.</exception>
    public static VarScanSomaticCall? CallSomaticVarScan(VarScanSomaticSite site, VarScanSomaticOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(site);
        options ??= new VarScanSomaticOptions();
        ValidateVarScanOptions(options);
        return CallSomaticVarScanCore(site, options);
    }

    private static void ValidateVarScanOptions(VarScanSomaticOptions options)
    {
        if (options.MinCoverageNormal < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.MinCoverageNormal, "MinCoverageNormal cannot be negative.");
        }

        if (options.MinCoverageTumor < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.MinCoverageTumor, "MinCoverageTumor cannot be negative.");
        }

        if (options.MinReads2 < 1)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.MinReads2, "MinReads2 must be ≥ 1.");
        }

        ArgumentGuard.ThrowIfNotFraction(options.MinVarFreq);
        ArgumentGuard.ThrowIfNotFraction(options.SomaticPValue);
        ArgumentGuard.ThrowIfNotFraction(options.VariantPValue);
        ArgumentGuard.ThrowIfNotFraction(options.MinFreqForHomozygous);
        if (!(options.NormalPurity > 0.0 && options.NormalPurity <= 1.0))
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.NormalPurity, "NormalPurity must be in (0, 1].");
        }

        if (!(options.TumorPurity > 0.0 && options.TumorPurity <= 1.0))
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.TumorPurity, "TumorPurity must be in (0, 1].");
        }
    }

    /// <summary>Consensus of one sample (<c>callPosition</c> in <c>CNS</c> mode) and the counts it reports.</summary>
    private readonly record struct VarScanConsensus(
        bool HasCall,
        VarScanGenotypeKind Kind,
        string Allele,
        int Reads1,
        int Reads2,
        string BestAllele,
        int Reads1Forward,
        int Reads1Reverse,
        int Reads2Forward,
        int Reads2Reverse);

    private static bool IsVarScanIndelAllele(string allele) => allele[0] is '+' or '-';

    private static (int Forward, int Reverse) VarScanStrands(VarScanAlleleReads reads)
        => reads.ForwardReads is { } forward ? (forward, reads.Reads - forward) : (0, 0);

    private static void ValidateVarScanReads(
        IReadOnlyDictionary<string, VarScanAlleleReads> reads, string parameterName)
    {
        if (reads is null)
        {
            throw new ArgumentNullException(parameterName);
        }

        foreach ((string allele, VarScanAlleleReads value) in reads)
        {
            bool snv = allele is { Length: 1 } && allele[0] is 'A' or 'C' or 'G' or 'T';
            bool indel = !string.IsNullOrEmpty(allele) && allele.Length > 1 && IsVarScanIndelAllele(allele)
                && allele.AsSpan(1).IndexOfAnyExcept("ACGT") < 0;
            if (!snv && !indel)
            {
                throw new ArgumentException(
                    $"Allele '{allele}' must be one of A, C, G, T or an indel '+BASES' / '-BASES'.", parameterName);
            }

            if (value.Reads < 0 || (value.ForwardReads is { } forward && (forward < 0 || forward > value.Reads)))
            {
                throw new ArgumentException(
                    $"Read counts of allele '{allele}' must satisfy 0 ≤ forward ≤ reads.", parameterName);
            }
        }
    }

    /// <summary>
    /// VarScan <c>callPosition(..., "CNS", ...)</c> on pre-filtered counts: the most frequent non-reference allele
    /// (ties: the first in ordinal order) is called when it has ≥ minReads2 reads and frequency ≥ minVarFreq, homozygous
    /// when its frequency (of all reads) is ≥ minFreqForHom; otherwise the site is reference if the reference has more
    /// than minReads2 reads, else no call.
    /// </summary>
    private static VarScanConsensus VarScanCallConsensus(
        string reference,
        IReadOnlyDictionary<string, VarScanAlleleReads> reads,
        int minReads2,
        double minVarFreq,
        double minFreqForHom)
    {
        reads.TryGetValue(reference, out VarScanAlleleReads referenceReads);
        (int reads1Forward, int reads1Reverse) = VarScanStrands(referenceReads);
        int reads1 = referenceReads.Reads;
        long total = 0;
        foreach (VarScanAlleleReads value in reads.Values)
        {
            total += value.Reads;
        }

        string best = string.Empty;
        int reads2 = 0, reads2Forward = 0, reads2Reverse = 0;
        bool called = false;
        string callAllele = string.Empty;
        VarScanGenotypeKind callKind = VarScanGenotypeKind.Heterozygous;
        foreach (string allele in reads.Keys.Where(k => k != reference).OrderBy(k => k, StringComparer.Ordinal))
        {
            VarScanAlleleReads alleleReads = reads[allele];
            if (alleleReads.Reads <= reads2)
            {
                continue;
            }

            (reads2Forward, reads2Reverse) = VarScanStrands(alleleReads);
            reads2 = alleleReads.Reads;
            best = allele;
            double frequency = (double)alleleReads.Reads / total;
            if (alleleReads.Reads >= minReads2 && frequency >= minVarFreq)
            {
                called = true;
                callAllele = allele;
                callKind = frequency * 100 >= minFreqForHom * 100
                    ? VarScanGenotypeKind.Homozygous
                    : VarScanGenotypeKind.Heterozygous;
            }
        }

        if (called)
        {
            return new VarScanConsensus(true, callKind, callAllele, reads1, reads2, best,
                reads1Forward, reads1Reverse, reads2Forward, reads2Reverse);
        }

        bool referenceCall = reads1 > 0 && reads1 > minReads2;
        return new VarScanConsensus(referenceCall, VarScanGenotypeKind.Reference, reference, reads1, reads2, best,
            reads1Forward, reads1Reverse, reads2Forward, reads2Reverse);
    }

    private static VarScanSomaticCall? CallSomaticVarScanCore(VarScanSomaticSite site, VarScanSomaticOptions options)
    {
        char referenceBase = char.ToUpperInvariant(site.ReferenceBase);
        if (referenceBase is not ('A' or 'C' or 'G' or 'T'))
        {
            throw new ArgumentException("The reference base must be A, C, G or T.", nameof(site));
        }

        ValidateVarScanReads(site.Normal, nameof(site.Normal));
        ValidateVarScanReads(site.Tumor, nameof(site.Tumor));
        string reference = referenceBase.ToString();

        int normalDepth = site.NormalDepth ?? site.Normal.Values.Sum(v => v.Reads);
        int tumorDepth = site.TumorDepth ?? site.Tumor.Values.Sum(v => v.Reads);
        if (tumorDepth < options.MinCoverageTumor || normalDepth < options.MinCoverageNormal)
        {
            return null;
        }

        double tumorMinVarFreq = options.TumorPurity < 1.0 ? options.MinVarFreq * options.TumorPurity : options.MinVarFreq;
        double normalMinVarFreq = options.NormalPurity < 1.0 ? options.MinVarFreq / options.NormalPurity : options.MinVarFreq;

        VarScanConsensus tumor = VarScanCallConsensus(
            reference, site.Tumor, options.MinReads2, tumorMinVarFreq, options.MinFreqForHomozygous);
        if (!tumor.HasCall)
        {
            return null;
        }

        string tumorAllele2 = tumor.Allele;
        IReadOnlyDictionary<string, VarScanAlleleReads> normalReads = site.Normal;
        if (tumorAllele2 != reference)
        {
            // Only the reference and the tumor's variant allele are considered in the normal.
            normalReads = site.Normal.Where(p => p.Key == reference || p.Key == tumorAllele2)
                .ToDictionary(p => p.Key, p => p.Value);
        }

        VarScanConsensus normal = VarScanCallConsensus(
            reference, normalReads, options.MinReads2, normalMinVarFreq, options.MinFreqForHomozygous);
        if (!normal.HasCall)
        {
            return null;
        }

        int tumorReads1 = tumor.Reads1, tumorReads2 = tumor.Reads2;
        int normalReads1 = normal.Reads1, normalReads2 = normal.Reads2;
        string normalAllele2 = normal.Allele;
        string allele2;
        if (tumorAllele2 != reference)
        {
            allele2 = tumorAllele2;
            normalReads2 = normalReads.TryGetValue(tumorAllele2, out VarScanAlleleReads variantReads) ? variantReads.Reads : 0;
            normalAllele2 = tumorAllele2;
        }
        else if (normalAllele2 != reference)
        {
            allele2 = normalAllele2;
        }
        else
        {
            // Neither consensus holds a variant: VarScan reports the most frequent variant allele seen.
            allele2 = tumor.BestAllele.Length > 0 ? tumor.BestAllele : normal.BestAllele;
        }

        int normalCoverage = normalReads1 + normalReads2;
        int tumorCoverage = tumorReads1 + tumorReads2;
        double normalFreq = (double)normalReads2 / normalCoverage;
        double tumorFreq = (double)tumorReads2 / tumorCoverage;
        double freqDiff = tumorFreq - normalFreq;
        double diffPValue = CalculateVarScanPValue(normalReads1, normalReads2, tumorReads1, tumorReads2);
        double pValue = 1.0;

        VarScanGenotype normalGenotype = new(normal.Kind, normal.Allele);
        VarScanGenotype tumorGenotype = new(tumor.Kind, tumor.Allele);
        bool sameConsensus = normal.Kind == tumor.Kind && normal.Allele == tumor.Allele;
        bool normalIsReference = normal.Kind == VarScanGenotypeKind.Reference;
        bool tumorIsReference = tumor.Kind == VarScanGenotypeKind.Reference;
        bool normalHeterozygous = normal.Kind == VarScanGenotypeKind.Heterozygous;
        bool tumorHeterozygous = tumor.Kind == VarScanGenotypeKind.Heterozygous;
        // VarScan.isHomozygous is also true for the single-letter reference code.
        bool tumorHomozygous = !tumorHeterozygous;

        double PooledGermlineP()
            => CalculateVarScanPValue(
                normalReads1 + tumorReads1 + normalReads2 + tumorReads2, 0,
                normalReads1 + tumorReads1, normalReads2 + tumorReads2);

        VarScanSomaticStatus status;
        if (sameConsensus && (normalIsReference || diffPValue > options.SomaticPValue))
        {
            if (normalIsReference)
            {
                status = VarScanSomaticStatus.Reference;
            }
            else
            {
                pValue = PooledGermlineP();
                if (pValue <= options.SomaticPValue)
                {
                    status = VarScanSomaticStatus.Germline;
                    allele2 = tumorAllele2;
                }
                else
                {
                    status = VarScanSomaticStatus.Reference;
                    allele2 = reference;
                }
            }
        }
        else if (diffPValue <= options.SomaticPValue || normalFreq == 0.0)
        {
            if (normalIsReference && ((tumorHeterozygous && tumorFreq > normalFreq) || tumorHomozygous))
            {
                // Cases 2A (somatic heterozygous) and 2B (somatic homozygous).
                status = VarScanSomaticStatus.Somatic;
                allele2 = tumorAllele2;
            }
            else if (tumorIsReference && normalHeterozygous)
            {
                status = VarScanSomaticStatus.Loh;
                allele2 = normalAllele2;
            }
            else if (normalHeterozygous && tumorHomozygous)
            {
                status = VarScanSomaticStatus.Loh;
                allele2 = tumorAllele2;
            }
            else if (tumorAllele2 == normalAllele2)
            {
                if (normalFreq > options.MinVarFreq)
                {
                    status = VarScanSomaticStatus.Germline;
                }
                else if (freqDiff >= 0.30 && tumorFreq > normalFreq)
                {
                    status = VarScanSomaticStatus.Somatic;
                }
                else if (freqDiff <= -0.30 && tumorFreq < normalFreq)
                {
                    status = VarScanSomaticStatus.Loh;
                }
                else
                {
                    status = VarScanSomaticStatus.Germline;
                    pValue = PooledGermlineP();
                }

                allele2 = tumorAllele2;
            }
            else if (tumorFreq > normalFreq && normalHeterozygous && tumorHeterozygous)
            {
                // Different variant alleles, tumor higher: the normal call is taken as a false positive.
                normalGenotype = new VarScanGenotype(VarScanGenotypeKind.Reference, reference);
                status = VarScanSomaticStatus.Somatic;
                allele2 = tumorAllele2;
            }
            else
            {
                status = VarScanSomaticStatus.Unknown;
                allele2 = tumorAllele2 == reference ? normalAllele2 : tumorAllele2;
            }
        }
        else if (tumorAllele2 == normalAllele2)
        {
            pValue = PooledGermlineP();
            if (pValue <= options.VariantPValue)
            {
                status = VarScanSomaticStatus.Germline;
                allele2 = tumorAllele2;
            }
            else
            {
                status = VarScanSomaticStatus.Reference;
                allele2 = reference;
            }
        }
        else if (normalIsReference)
        {
            status = VarScanSomaticStatus.Reference;
            allele2 = tumorAllele2;
        }
        else if (tumorIsReference)
        {
            status = VarScanSomaticStatus.Reference;
            allele2 = normalAllele2;
        }
        else
        {
            status = VarScanSomaticStatus.Unknown;
            allele2 = normalAllele2 + "/" + tumorAllele2;
        }

        double score = 0.0;
        if (status is VarScanSomaticStatus.Somatic or VarScanSomaticStatus.Loh)
        {
            score = diffPValue == 0.0 ? 255.0 : Math.Min(255.0, -10.0 * Math.Log10(diffPValue));
        }
        else if (status == VarScanSomaticStatus.Germline && diffPValue != 0.0)
        {
            score = Math.Min(255.0, -10.0 * Math.Log10(diffPValue));
        }

        return new VarScanSomaticCall(
            site, status, allele2,
            normalReads1, normalReads2, normalFreq, normalGenotype,
            tumorReads1, tumorReads2, tumorFreq, tumorGenotype,
            pValue, diffPValue, score, VarScanFailsStrandFilter(tumor));
    }

    /// <summary>VarScan <c>--strand-filter</c>: variant reads ≥ 90% (or ≤ 10%) forward and differing from the reference reads' strand fraction by more than 0.10.</summary>
    private static bool VarScanFailsStrandFilter(VarScanConsensus tumor)
    {
        double strandedness1 = 0.50, strandedness2 = 0.50, difference = 0.0;
        if (tumor.Reads1Forward > 0 || tumor.Reads1Reverse > 0)
        {
            strandedness1 = (double)tumor.Reads1Forward / (tumor.Reads1Forward + tumor.Reads1Reverse);
        }

        if (tumor.Reads2Forward > 0 || tumor.Reads2Reverse > 0)
        {
            strandedness2 = (double)tumor.Reads2Forward / (tumor.Reads2Forward + tumor.Reads2Reverse);
            if (tumor.Reads1Forward > 0 || tumor.Reads1Reverse > 0)
            {
                difference = Math.Abs(strandedness1 - strandedness2);
            }
        }

        return difference > 0.10 && (strandedness2 < 0.10 || strandedness2 > 0.90);
    }

    #endregion


    #region Variant Allele Frequency

    /// <summary>
    /// Computes the empirical variant allele frequency (VAF) at a locus as the fraction of covering reads
    /// that support the alternate allele: VAF = altReads / totalReads. This is the model-free allele
    /// fraction derived from per-allele read depths (GATK <c>AD</c> field: alt AD / Σ AD; samtools read
    /// counts), distinct from Mutect2's Bayesian <c>AF</c> estimate (the posterior mean under a flat
    /// Dirichlet prior with base-quality weighting), which is
    /// <see cref="CalculateMutect2AlleleFraction(int, int, int)"/> /
    /// <see cref="Mutect2SomaticCall.TumorAlleleFraction"/>. A site with no coverage
    /// (totalReads == 0) returns 0, since an uncovered site provides no evidence of the allele.
    /// </summary>
    /// <param name="altReads">Reads supporting the alternate allele (≥ 0, ≤ <paramref name="totalReads"/>).</param>
    /// <param name="totalReads">Total covering reads at the locus (≥ 0).</param>
    /// <returns>VAF in [0, 1].</returns>
    /// <exception cref="ArgumentOutOfRangeException">A count is negative, or altReads &gt; totalReads.</exception>
    public static double CalculateVAF(int altReads, int totalReads) => CalculateVaf(altReads, totalReads);

    /// <summary>
    /// Computes the empirical VAF and its Wilson score confidence interval for the underlying allele
    /// proportion. The Wilson score interval (Wilson 1927) for n trials with p̂ = altReads/totalReads is:
    /// <code>
    /// center = (p̂ + z²/(2n)) / (1 + z²/n)
    /// margin = (z / (1 + z²/n)) · √( p̂(1−p̂)/n + z²/(4n²) )
    /// interval = center ± margin
    /// </code>
    /// where z = Φ⁻¹(1 − (1 − confidence)/2) is the standard-normal quantile for the requested confidence
    /// (<see cref="StatisticsHelper.NormalQuantile"/>; z = 1.959963984540054 for 95%), the same z as
    /// <c>scipy.stats.binomtest(k, n).proportion_ci(confidence, method="wilson")</c>, statsmodels
    /// <c>proportion_confint(method="wilson")</c> and R. The
    /// interval is bounded within [0, 1] (no overshoot) and has non-zero width even at p̂ = 0 or 1,
    /// unlike the Wald interval; the lower bound is exactly 0 when altReads = 0 and the upper bound exactly 1 when
    /// altReads = totalReads. Source: Wilson E.B. (1927), JASA 22(158):209–212.
    /// </summary>
    /// <param name="altReads">Reads supporting the alternate allele (≥ 0, ≤ <paramref name="totalReads"/>).</param>
    /// <param name="totalReads">Total covering reads at the locus (&gt; 0 for a defined interval).</param>
    /// <param name="confidence">Two-sided confidence level in (0, 1); default 0.95.</param>
    /// <returns>The VAF point estimate with its Wilson score interval.</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A read count is invalid (see <see cref="CalculateVAF"/>), totalReads == 0, or confidence is outside (0, 1).
    /// </exception>
    public static VafConfidenceInterval CalculateVAFConfidenceInterval(
        int altReads,
        int totalReads,
        double confidence = DefaultVafConfidence)
    {
        double vaf = CalculateVaf(altReads, totalReads);

        if (totalReads == 0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(totalReads), "A confidence interval is undefined with zero coverage.");
        }

        double z = ZScoreFor(confidence);

        double n = totalReads;
        double pHat = vaf;
        double z2 = z * z;
        double denominator = 1.0 + z2 / n;
        double center = (pHat + z2 / (2.0 * n)) / denominator;
        double margin = (z / denominator) * Math.Sqrt(pHat * (1.0 - pHat) / n + z2 / (4.0 * n * n));

        // At p̂ = 0 / p̂ = 1 the bound is exactly 0 / 1 (center = margin algebraically; rounding must not leave
        // 1e-17 residue), as scipy's Wilson interval does; the clamps guard the same drift elsewhere.
        double lower = altReads == 0 ? 0.0 : Math.Max(0.0, center - margin);
        double upper = altReads == totalReads ? 1.0 : Math.Min(1.0, center + margin);

        return new VafConfidenceInterval(vaf, lower, upper, confidence);
    }

    /// <summary>
    /// Adjusts an observed VAF for tumor purity and tumor-segment ploidy, recovering the per-tumour-copy
    /// mutant fraction (multiplicity × cancer cell fraction). Inverting the CNAqc expected-VAF relation
    /// v = (m·π) / (2(1−π) + π·n_tot) gives:
    /// <code>
    /// adjusted = vaf · (2(1−π) + π·ploidy) / π
    /// </code>
    /// where π = purity, ploidy = tumor total copy number n_tot, and the normal contribution is fixed at
    /// 2 (autosomal diploid). For a heterozygous somatic SNV in a diploid tumor (ploidy = 2) this reduces
    /// to adjusted = vaf / (π/2): e.g. observed VAF 0.4 at purity 0.8 ⇒ 1.0. Source: CNAqc
    /// (Genome Biology 2024); Tarabichi et al. (2017), PMC5538405.
    /// </summary>
    /// <param name="vaf">Observed VAF in [0, 1].</param>
    /// <param name="purity">Tumor purity π in (0, 1].</param>
    /// <param name="ploidy">Tumor total copy number n_tot at the locus (&gt; 0); 2 for a diploid segment.</param>
    /// <returns>The purity/ploidy-corrected mutant fraction (multiplicity × CCF).</returns>
    /// <exception cref="ArgumentOutOfRangeException">vaf ∉ [0, 1], purity ∉ (0, 1], or ploidy ≤ 0.</exception>
    public static double AdjustVAFForPurity(double vaf, double purity, double ploidy)
        => AdjustVAFForPurity(vaf, purity, ploidy, NormalDiploidCopyNumber);

    /// <summary>
    /// <see cref="AdjustVAFForPurity(double, double, double)"/> with an explicit copy number of the locus in the
    /// normal cells (CN_n; 1 for the non-pseudoautosomal X and Y of an XY individual, 2 for autosomes):
    /// <code>
    /// adjusted = vaf · (CN_n·(1−π) + π·ploidy) / π
    /// </code>
    /// This is the mutation copy number n_mut = (f/p)·[p·CN_t + CN_n·(1−p)] of McGranahan et al. (2015),
    /// <i>Sci. Transl. Med.</i> 7:283ra54 (also Dentro et al. 2017, with n_tot,n).
    /// </summary>
    /// <param name="vaf">Observed VAF in [0, 1].</param>
    /// <param name="purity">Tumor purity π in (0, 1].</param>
    /// <param name="ploidy">Tumor total copy number n_tot at the locus (&gt; 0).</param>
    /// <param name="normalCopyNumber">Copy number of the locus in normal cells CN_n (&gt; 0).</param>
    /// <returns>The purity/copy-number-corrected mutant copy number (multiplicity × CCF).</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// vaf ∉ [0, 1], purity ∉ (0, 1], or a copy number is not a finite positive number.
    /// </exception>
    public static double AdjustVAFForPurity(double vaf, double purity, double ploidy, double normalCopyNumber)
    {
        if (double.IsNaN(vaf) || vaf < 0.0 || vaf > 1.0)
        {
            throw new ArgumentOutOfRangeException(nameof(vaf), vaf, "VAF must be in the range [0, 1].");
        }

        if (double.IsNaN(purity) || purity <= 0.0 || purity > 1.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(purity), purity, "Purity must be in the range (0, 1]; correction divides by purity.");
        }

        if (!double.IsFinite(ploidy) || ploidy <= 0.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(ploidy), ploidy, "Ploidy (tumor total copy number) must be a finite positive number.");
        }

        if (!double.IsFinite(normalCopyNumber) || normalCopyNumber <= 0.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(normalCopyNumber), normalCopyNumber, "Normal copy number must be a finite positive number.");
        }

        // Average copies per cell CN_n(1−π) + π·ploidy, through the shared diploid-normal mixture; the second
        // term is exactly 0 for CN_n = 2.
        double averageCopiesPerCell = MixtureCopiesPerCell(purity, ploidy)
            - (NormalDiploidCopyNumber - normalCopyNumber) * (1.0 - purity);
        return vaf * averageCopiesPerCell / purity;
    }

    /// <summary>
    /// Estimates tumor purity ρ from the variant allele frequencies of clonal, heterozygous somatic SNVs
    /// at copy-neutral diploid loci. For such a variant (multiplicity m = 1, total copy number n_tot = 2),
    /// the CNAqc expected-VAF relation v = m·π / [2(1−π) + π·n_tot] reduces to v = π/2, so the per-variant
    /// purity is ρ = 2·v (Antonello et al. 2024, <i>Genome Biology</i> 25:38; CNAqc reports purity 60% ⇔ VAF 30%).
    /// The per-variant estimates are aggregated by their median, which is robust to subclonal / outlier VAFs.
    /// A variant with no tumour coverage (totalReads = 0) has no VAF (0/0) and therefore no purity estimate; it is
    /// left out of the median rather than counted as ρ = 0.
    /// </summary>
    /// <param name="variants">Observed clonal heterozygous somatic SNVs (each contributes ρ = 2·VAF).</param>
    /// <returns>Estimated tumor purity ρ ∈ [0, 1].</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// <paramref name="variants"/> is empty or holds no variant with tumour coverage (purity is undefined).
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A variant has invalid read counts, or a VAF &gt; 0.5 (which would imply purity &gt; 1 under the diploid model).
    /// </exception>
    public static double EstimatePurityFromVAF(IEnumerable<VariantObservation> variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        var purities = new List<double>();
        foreach (VariantObservation variant in variants)
        {
            double vaf = CalculateVAF(variant.TumorAltReads, variant.TumorTotalReads);
            if (variant.TumorTotalReads == 0)
            {
                continue; // 0/0: no observation at this site.
            }

            purities.Add(EstimatePurityFromVaf(vaf));
        }

        if (purities.Count == 0)
        {
            throw new ArgumentException(
                "Cannot estimate purity: no variant with tumour coverage.", nameof(variants));
        }

        return StatisticsHelper.Median(purities);
    }

    /// <summary>
    /// Estimates tumor purity ρ from a single clonal heterozygous somatic SNV VAF at a copy-neutral diploid
    /// locus using the closed form ρ = 2·v (the m = 1, n_tot = 2 special case of the CNAqc expected-VAF
    /// relation; Antonello et al. 2024, <i>Genome Biology</i> 25:38).
    /// </summary>
    /// <param name="vaf">Observed VAF v ∈ [0, 0.5] of the clonal heterozygous SNV.</param>
    /// <returns>Estimated tumor purity ρ = 2·v ∈ [0, 1].</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// vaf ∉ [0, 1], or vaf &gt; 0.5 (which would imply purity &gt; 1 under the diploid heterozygous model).
    /// </exception>
    public static double EstimatePurityFromVaf(double vaf)
    {
        if (double.IsNaN(vaf) || vaf < 0.0 || vaf > 1.0)
        {
            throw new ArgumentOutOfRangeException(nameof(vaf), vaf, "VAF must be in the range [0, 1].");
        }

        // ρ = 2·v; a heterozygous SNV in a diploid tumour cannot exceed VAF 0.5, so ρ > 1 is impossible input.
        double purity = HeterozygousDiploidPurityFactor * vaf;
        if (purity > 1.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(vaf), vaf,
                "VAF > 0.5 implies purity > 1 under the heterozygous diploid model; the locus is not copy-neutral diploid heterozygous.");
        }

        return purity;
    }

    /// <summary>
    /// Estimates tumor purity ρ from clonal somatic mutations with known allele-specific copy-number state by
    /// inverting the CNAqc expected-VAF relation v = m·π / [2(1−π) + π·n_tot] for π:
    /// <code>
    /// π = 2·v / [m + v·(2 − n_tot)]
    /// </code>
    /// where m is the mutation multiplicity and n_tot the tumour total copy number (Antonello et al. 2024,
    /// <i>Genome Biology</i> 25:38). With CN_n copies of the locus in normal cells
    /// (<see cref="PurityVariant.NormalCopyNumber"/>, default 2; 1 on the non-PAR X/Y of an XY individual) the
    /// relation v = m·π / [CN_n(1−π) + π·n_tot] inverts to π = CN_n·v / [m + v·(CN_n − n_tot)].
    /// The per-variant estimates are aggregated by their median.
    /// </summary>
    /// <param name="variants">Clonal somatic mutations with VAF, multiplicity m, and tumour total copy number n_tot.</param>
    /// <returns>Estimated tumor purity ρ ∈ [0, 1].</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="variants"/> is empty (purity is undefined).</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A variant has vaf ∉ [0, 1], multiplicity &lt; 1, n_tot &lt; 1, CN_n &lt; 1, multiplicity &gt; n_tot, or yields a purity
    /// outside [0, 1] (beyond a machine-ε rounding tolerance of (n_tot + 4)·ε, which is clamped to 1).
    /// </exception>
    public static double EstimatePurity(IEnumerable<PurityVariant> variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        var purities = new List<double>();
        foreach (PurityVariant variant in variants)
        {
            purities.Add(EstimatePurityFromAlleleSpecificVaf(variant));
        }

        if (purities.Count == 0)
        {
            throw new ArgumentException("Cannot estimate purity from an empty variant set.", nameof(variants));
        }

        return StatisticsHelper.Median(purities);
    }

    /// <summary>
    /// Inverts the CNAqc expected-VAF relation for a single allele-specific variant:
    /// π = 2·v / [m + v·(2 − n_tot)].
    /// </summary>
    private const double PurityInversionMachineEpsilon = 2.220446049250313e-16; // IEEE-754 double machine ε (2^-52)

    private static double EstimatePurityFromAlleleSpecificVaf(in PurityVariant variant)
    {
        if (double.IsNaN(variant.Vaf) || variant.Vaf < 0.0 || variant.Vaf > 1.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(variant), variant.Vaf, "VAF must be in the range [0, 1].");
        }

        if (variant.Multiplicity < 1)
        {
            throw new ArgumentOutOfRangeException(
                nameof(variant), variant.Multiplicity, "Mutation multiplicity m must be at least 1.");
        }

        if (variant.TumorTotalCopyNumber < 1)
        {
            throw new ArgumentOutOfRangeException(
                nameof(variant), variant.TumorTotalCopyNumber, "Tumour total copy number n_tot must be at least 1.");
        }

        // CNAqc expectations_generalised enumerates multiplicities only over 1..Major ≤ n_tot.
        if (variant.Multiplicity > variant.TumorTotalCopyNumber)
        {
            throw new ArgumentOutOfRangeException(
                nameof(variant), variant.Multiplicity,
                "Multiplicity m cannot exceed the tumour total copy number n_tot (CNAqc: m ∈ 1..Major).");
        }

        if (variant.NormalCopyNumber < 1)
        {
            throw new ArgumentOutOfRangeException(
                nameof(variant), variant.NormalCopyNumber, "Normal copy number CN_n must be at least 1.");
        }

        // π = CN_n·v / [m + v(CN_n − n_tot)], the algebraic inverse of v = mπ / [CN_n(1−π) + π·n_tot].
        double denominator = variant.Multiplicity + variant.Vaf * (variant.NormalCopyNumber - variant.TumorTotalCopyNumber);
        if (denominator <= 0.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(variant), variant.Vaf,
                "The (VAF, multiplicity, copy-number) combination does not correspond to a purity in [0, 1].");
        }

        double purity = variant.NormalCopyNumber * variant.Vaf / denominator;

        // An exact clonal peak at π = 1 (v = m/n_tot) can round to 1 + a few ulp; the inversion error is
        // ≤ 0.47·(n_tot + 4)·ε for n_tot ≤ 2000, so accept up to (n_tot + 4)·ε and clamp to 1.
        double tolerance = (variant.TumorTotalCopyNumber + 4) * PurityInversionMachineEpsilon;
        if (purity < 0.0 || purity > 1.0 + tolerance)
        {
            throw new ArgumentOutOfRangeException(
                nameof(variant), variant.Vaf,
                "The (VAF, multiplicity, copy-number) combination yields a purity outside [0, 1].");
        }

        return Math.Min(1.0, purity);
    }

    #endregion


    #region Helpers

    /// <summary>
    /// Maps a two-sided confidence level c ∈ (0, 1) to its standard-normal quantile z = Φ⁻¹(1 − (1 − c)/2),
    /// evaluated as −Φ⁻¹((1 − c)/2) so that levels close to 1 keep their tail precision.
    /// </summary>
    private static double ZScoreFor(double confidence)
    {
        if (double.IsNaN(confidence) || confidence <= 0.0 || confidence >= 1.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(confidence), confidence, "Confidence must be in the open interval (0, 1).");
        }

        return -StatisticsHelper.NormalQuantile((1.0 - confidence) / 2.0);
    }

    /// <summary>
    /// Computes a variant allele frequency f = altReads / totalReads. Returns 0 when there is no coverage
    /// (totalReads == 0) so an uncovered site is treated as the allele being absent.
    /// </summary>
    private static double CalculateVaf(int altReads, int totalReads)
    {
        if (altReads < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(altReads), "Alt read count cannot be negative.");
        }

        if (totalReads < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(totalReads), "Total read count cannot be negative.");
        }

        if (altReads > totalReads)
        {
            throw new ArgumentOutOfRangeException(nameof(altReads), "Alt read count cannot exceed total read count.");
        }

        return totalReads == 0 ? 0.0 : (double)altReads / totalReads;
    }

    #endregion

}
