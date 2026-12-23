namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Tumor Mutational Burden (TMB)

    /// <summary>
    /// FDA-approved tumor-mutational-burden-high (TMB-H) cutoff for pembrolizumab, in mutations per
    /// megabase. A tumor is TMB-High when its TMB is at or above this value (the threshold is inclusive).
    /// Source: Marcus L et al. (2021), FDA Approval Summary: Pembrolizumab for the Treatment of Tumor
    /// Mutational Burden–High Solid Tumors, Clin Cancer Res 27(17):4685–4689 — pembrolizumab approved
    /// (June 16, 2020) for solid tumors with "TMB ≥10 mutations/megabase (mut/Mb)", companion diagnostic
    /// FoundationOne CDx. Value = 10.0 mut/Mb.
    /// </summary>
    public const double TmbHighThreshold = 10.0;

    /// <summary>
    /// TMB-High classification result under the FDA / F1CDx qualitative cutoff (≥ 10 mut/Mb).
    /// The separate three-tier research / clinical-report scheme is <see cref="TmbTier"/>.
    /// Source: Marcus et al. (2021).
    /// </summary>
    public enum TmbStatus
    {
        /// <summary>TMB below the FDA TMB-High cutoff (TMB &lt; 10 mut/Mb).</summary>
        Low,

        /// <summary>TMB at or above the FDA TMB-High cutoff (TMB ≥ 10 mut/Mb).</summary>
        High
    }

    /// <summary>
    /// Computes the tumor mutational burden (TMB) as the number of somatic coding mutations per megabase of
    /// sequenced region: TMB = <paramref name="mutationCount"/> / <paramref name="targetRegionMb"/>, in
    /// mutations/megabase (mut/Mb). Source: Chalmers ZR et al. (2017), Genome Medicine 9:34 — "TMB was
    /// defined as the number of somatic, coding, base substitution, and indel mutations per megabase of
    /// genome examined" (the FoundationOne 315-gene panel denominator is 1.1 Mb of coding genome). The
    /// caller supplies the already-filtered somatic mutation count (germline / known-driver filtering is the
    /// upstream somatic caller's responsibility, per Chalmers 2017's pre-count filtering and ONCO-SOMATIC-001).
    /// </summary>
    /// <param name="mutationCount">Number of counted somatic mutations (≥ 0).</param>
    /// <param name="targetRegionMb">Size of the sequenced coding region in megabases (&gt; 0, finite).</param>
    /// <returns>TMB in mutations per megabase (≥ 0).</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="mutationCount"/> is negative, or <paramref name="targetRegionMb"/> is not a finite
    /// value greater than 0 (TMB is undefined when the megabase denominator is 0).
    /// </exception>
    public static double CalculateTMB(int mutationCount, double targetRegionMb)
    {
        if (mutationCount < 0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(mutationCount), mutationCount, "Mutation count cannot be negative.");
        }

        if (double.IsNaN(targetRegionMb) || double.IsInfinity(targetRegionMb) || targetRegionMb <= 0.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(targetRegionMb), targetRegionMb,
                "Target region size (Mb) must be a finite value greater than 0; TMB is undefined at 0 Mb.");
        }

        // TMB = mutations / megabase (Chalmers et al. 2017).
        return mutationCount / targetRegionMb;
    }

    /// <summary>
    /// Computes TMB from a set of classified somatic calls (e.g. from <see cref="CallSomaticMutations"/>):
    /// counts the calls with <see cref="SomaticStatus.Somatic"/> status and divides by
    /// <paramref name="targetRegionMb"/>. Germline and not-detected calls are excluded.
    /// <see cref="SomaticCall"/> carries no coding / synonymous / driver annotation, so every somatic call
    /// is counted: the caller must pass coding calls only (Chalmers et al. 2017: non-coding alterations are
    /// not counted). For annotated input use
    /// <see cref="CalculateTMB(IEnumerable{TmbVariant}, double, TmbCountingRules)"/>, which applies the
    /// published counting filters.
    /// </summary>
    /// <param name="calls">Classified somatic calls; only <see cref="SomaticStatus.Somatic"/> are counted.</param>
    /// <param name="targetRegionMb">Size of the sequenced coding region in megabases (&gt; 0, finite).</param>
    /// <returns>TMB in mutations per megabase (≥ 0).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="calls"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="targetRegionMb"/> is not finite and &gt; 0.</exception>
    public static double CalculateTMB(IEnumerable<SomaticCall> calls, double targetRegionMb)
    {
        ArgumentNullException.ThrowIfNull(calls);

        int somaticCount = calls.Count(c => c.Status == SomaticStatus.Somatic);
        return CalculateTMB(somaticCount, targetRegionMb);
    }

    /// <summary>
    /// Classifies a TMB value (mut/Mb) as <see cref="TmbStatus.High"/> when it is at or above the FDA
    /// TMB-High cutoff (≥ <see cref="TmbHighThreshold"/> = 10 mut/Mb; the boundary is inclusive), otherwise
    /// <see cref="TmbStatus.Low"/>. Source: Marcus et al. (2021), FDA Approval Summary — pembrolizumab for
    /// "TMB ≥10 mut/Mb" solid tumors (companion diagnostic FoundationOne CDx).
    /// </summary>
    /// <param name="tmb">Tumor mutational burden in mutations per megabase (≥ 0, finite).</param>
    /// <returns><see cref="TmbStatus.High"/> if tmb ≥ 10, else <see cref="TmbStatus.Low"/>.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="tmb"/> is negative or not finite.</exception>
    public static TmbStatus ClassifyTMB(double tmb)
    {
        ThrowIfInvalidTmb(tmb);

        return tmb >= TmbHighThreshold ? TmbStatus.High : TmbStatus.Low;
    }

    private static void ThrowIfInvalidTmb(double tmb)
    {
        if (double.IsNaN(tmb) || double.IsInfinity(tmb) || tmb < 0.0)
        {
            throw new ArgumentOutOfRangeException(nameof(tmb), tmb, "TMB must be a finite value ≥ 0.");
        }
    }

    /// <summary>
    /// Coding-sequence territory (Mb) that FoundationOne CDx divides its counted variants by: 793 kb.
    /// Source: FDA Summary of Safety and Effectiveness Data, PMA P170019/S016.
    /// </summary>
    public const double FoundationOneCdxCodingRegionMb = 0.793;

    /// <summary>
    /// Lower bound (mut/Mb, inclusive) of the Foundation Medicine "TMB-intermediate" report group.
    /// Source: Goodman AM et al. (2017), Mol Cancer Ther 16:2598 — "low (1–5 mutations/mb),
    /// intermediate (6–19 mutations/mb), and high (≥ 20 mutations/mb)".
    /// </summary>
    public const double TmbIntermediateTierThreshold = 6.0;

    /// <summary>
    /// Lower bound (mut/Mb, inclusive) of the Foundation Medicine "TMB-high" report group (≥ 20 mut/Mb).
    /// This is not the FDA cutoff (<see cref="TmbHighThreshold"/>). Source: Goodman et al. (2017).
    /// </summary>
    public const double TmbHighTierThreshold = 20.0;

    /// <summary>Foundation Medicine three-tier TMB group (Goodman et al. 2017).</summary>
    public enum TmbTier
    {
        /// <summary>TMB &lt; 6 mut/Mb (published as 1–5).</summary>
        Low,

        /// <summary>6 ≤ TMB &lt; 20 mut/Mb (published as 6–19).</summary>
        Intermediate,

        /// <summary>TMB ≥ 20 mut/Mb.</summary>
        High
    }

    /// <summary>
    /// Assigns the Foundation Medicine three-tier group: Low (&lt; 6), Intermediate (6 to &lt; 20),
    /// High (≥ 20 mut/Mb). The groups are published for whole mutations/Mb (1–5, 6–19, ≥ 20); a fractional
    /// value belongs to the group whose lower bound it has reached, and 0 is Low.
    /// Source: Goodman et al. (2017), Mol Cancer Ther 16:2598. (Chalmers et al. 2017 designates
    /// "above 20 mutations/Mb" as high; the two differ only at exactly 20.)
    /// </summary>
    /// <param name="tmb">Tumor mutational burden in mutations per megabase (≥ 0, finite).</param>
    /// <returns>The three-tier group.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="tmb"/> is negative or not finite.</exception>
    public static TmbTier ClassifyTmbTier(double tmb)
    {
        ThrowIfInvalidTmb(tmb);

        if (tmb >= TmbHighTierThreshold)
        {
            return TmbTier.High;
        }

        return tmb >= TmbIntermediateTierThreshold ? TmbTier.Intermediate : TmbTier.Low;
    }

    /// <summary>Coding effect of a variant, as far as TMB counting distinguishes it.</summary>
    public enum TmbVariantEffect
    {
        /// <summary>Coding substitution or indel that changes the protein.</summary>
        NonSynonymous,

        /// <summary>Coding synonymous substitution.</summary>
        Synonymous,

        /// <summary>Non-coding alteration; never counted.</summary>
        NonCoding
    }

    /// <summary>An annotated tumor variant, reduced to the features the TMB counting filters need.</summary>
    /// <param name="Effect">Coding effect.</param>
    /// <param name="TumorVaf">Tumor variant allele frequency in [0, 1].</param>
    /// <param name="IsGermline">
    /// Germline by any evidence the caller has: matched normal, somatic-germline-zygosity model, or a
    /// germline database (dbSNP; ExAC count ≥ 2 in Chalmers et al. 2017). Never counted.
    /// </param>
    /// <param name="IsKnownOrLikelyDriver">
    /// Known somatic alteration in COSMIC, truncation in a tumor-suppressor gene, or other known / likely
    /// driver (Chalmers et al. 2017; F1CDx). Excluded when the rules say so.
    /// </param>
    public readonly record struct TmbVariant(
        TmbVariantEffect Effect,
        double TumorVaf,
        bool IsGermline = false,
        bool IsKnownOrLikelyDriver = false);

    /// <summary>
    /// The assay-dependent part of TMB counting. Germline and non-coding variants are excluded under
    /// every rule set.
    /// </summary>
    /// <param name="MinimumVaf">Smallest tumor VAF counted (inclusive), in [0, 1].</param>
    /// <param name="CountSynonymous">Whether synonymous variants are counted.</param>
    /// <param name="ExcludeDrivers">Whether known / likely driver alterations are removed.</param>
    public sealed record TmbCountingRules(double MinimumVaf, bool CountSynonymous, bool ExcludeDrivers)
    {
        /// <summary>
        /// FoundationOne CDx: synonymous and non-synonymous substitutions and indels at VAF ≥ 5%, germline
        /// and known / likely driver variants removed (FDA SSED P170019/S016). Divide by
        /// <see cref="FoundationOneCdxCodingRegionMb"/>.
        /// </summary>
        public static TmbCountingRules FoundationOneCdx { get; } = new(0.05, true, true);

        /// <summary>
        /// Chalmers et al. (2017) Methods: synonymous counted, COSMIC known somatic alterations and
        /// tumor-suppressor truncations removed; no VAF threshold is stated.
        /// </summary>
        public static TmbCountingRules Chalmers2017 { get; } = new(0.0, true, true);

        /// <summary>
        /// Whole-exome convention: non-synonymous substitutions and indels only, drivers kept
        /// (Marcus et al. 2021: "the number of nonsynonymous single nucleotide variants and indels found
        /// in protein coding regions").
        /// </summary>
        public static TmbCountingRules NonSynonymousExome { get; } = new(0.0, false, false);
    }

    /// <summary>
    /// Computes TMB from annotated variants: applies <paramref name="rules"/> (germline and non-coding
    /// variants are always removed), then divides the surviving count by
    /// <paramref name="targetRegionMb"/> via <see cref="CalculateTMB(int, double)"/>.
    /// Sources: Chalmers et al. (2017), Genome Medicine 9:34; FDA SSED PMA P170019/S016;
    /// Marcus et al. (2021).
    /// </summary>
    /// <param name="variants">Annotated tumor variants, one entry per variant.</param>
    /// <param name="targetRegionMb">Size of the sequenced coding region in megabases (&gt; 0, finite).</param>
    /// <param name="rules">Counting rules, e.g. <see cref="TmbCountingRules.FoundationOneCdx"/>.</param>
    /// <returns>TMB in mutations per megabase (≥ 0).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> or <paramref name="rules"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// The region is not finite and &gt; 0, a VAF (of a variant or the rule threshold) is outside [0, 1], or
    /// an effect value is undefined.
    /// </exception>
    public static double CalculateTMB(
        IEnumerable<TmbVariant> variants, double targetRegionMb, TmbCountingRules rules)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentNullException.ThrowIfNull(rules);

        if (!(rules.MinimumVaf >= 0.0 && rules.MinimumVaf <= 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(rules), rules.MinimumVaf, "Minimum VAF must be in [0, 1].");
        }

        int counted = 0;
        foreach (TmbVariant variant in variants)
        {
            if (!(variant.TumorVaf >= 0.0 && variant.TumorVaf <= 1.0))
            {
                throw new ArgumentOutOfRangeException(
                    nameof(variants), variant.TumorVaf, "Tumor VAF must be in [0, 1].");
            }

            if (!Enum.IsDefined(variant.Effect))
            {
                throw new ArgumentOutOfRangeException(
                    nameof(variants), variant.Effect, "Undefined variant effect.");
            }

            bool excluded = variant.IsGermline
                || variant.Effect == TmbVariantEffect.NonCoding
                || variant.TumorVaf < rules.MinimumVaf
                || (!rules.CountSynonymous && variant.Effect == TmbVariantEffect.Synonymous)
                || (rules.ExcludeDrivers && variant.IsKnownOrLikelyDriver);

            if (!excluded)
            {
                counted++;
            }
        }

        return CalculateTMB(counted, targetRegionMb);
    }

    #endregion


    #region Microsatellite Instability (MSI)

    /// <summary>
    /// MSI score cutoff (as a fraction in [0,1]) at or above which a sample is microsatellite-instability-high
    /// (MSI-H). Source: niu-lab/msisensor2 README — "The recommended msi score cutoff value is 20%
    /// (msi high: msi score &gt;= 20%)", where the msi score is "number of msi sites / all valid sites". The
    /// boundary is inclusive. Value = 0.20 (20%).
    /// </summary>
    public const double MsiHighScoreThreshold = 0.20;

    /// <summary>
    /// Minimum number of unstable markers (out of the validated 5-marker reference panel) for a tumor to be
    /// classified MSI-H under the NCI/Bethesda categorical criteria. Source: Boland CR et al. (1998), Cancer
    /// Res 58(22):5248–5257 — a tumor is MSI-H "if two or more of the five markers show instability". Value = 2.
    /// </summary>
    public const int BethesdaMsiHighMarkerCount = 2;

    /// <summary>
    /// Number of unstable markers for MSI-L under the NCI/Bethesda criteria — "only one of the five markers
    /// shows instability". Source: Boland et al. (1998). Value = 1.
    /// </summary>
    public const int BethesdaMsiLowMarkerCount = 1;

    /// <summary>
    /// Microsatellite-instability status of a sample.
    /// <list type="bullet">
    /// <item><description><b>MSS</b> — microsatellite stable.</description></item>
    /// <item><description><b>MSI_Low</b> — low-frequency MSI (Bethesda: exactly 1 of 5 markers unstable).</description></item>
    /// <item><description><b>MSI_High</b> — high-frequency MSI (Bethesda ≥2/5; MSIsensor2 score ≥20%).</description></item>
    /// </list>
    /// Sources: Boland et al. (1998) (categorical MSS/MSI-L/MSI-H); niu-lab/msisensor2 (continuous score ≥20% → MSI-H).
    /// </summary>
    public enum MsiStatus
    {
        /// <summary>Microsatellite stable (no instability above the calling threshold).</summary>
        MSS,

        /// <summary>Low-frequency microsatellite instability (Bethesda: exactly one marker unstable).</summary>
        MSI_Low,

        /// <summary>High-frequency microsatellite instability (Bethesda ≥2/5 markers; MSIsensor2 score ≥20%).</summary>
        MSI_High
    }

    /// <summary>Result of an end-to-end MSI determination over a set of evaluated microsatellite loci.</summary>
    /// <param name="UnstableLoci">Number of loci called unstable (somatic indel in tumor vs normal).</param>
    /// <param name="TotalLoci">Total number of valid evaluated microsatellite loci.</param>
    /// <param name="Score">MSI score = <paramref name="UnstableLoci"/> / <paramref name="TotalLoci"/>, in [0,1].</param>
    /// <param name="Status">MSI-H (score ≥ 20%) or MSS, per the MSIsensor2 continuous-score cutoff.</param>
    public readonly record struct MsiResult(int UnstableLoci, int TotalLoci, double Score, MsiStatus Status);

    /// <summary>
    /// Computes the MSI score as the fraction of unstable microsatellite loci among all valid evaluated loci:
    /// score = <paramref name="unstableLoci"/> / <paramref name="totalLoci"/>. Source: niu-lab/msisensor2 —
    /// "the msi score (number of msi sites / all valid sites)"; Niu et al. (2014), Bioinformatics 30(7):1015 —
    /// the MSI score is the percentage of microsatellite sites with a somatic indel. Returned as a fraction in
    /// [0,1] (multiply by 100 for a percentage).
    /// </summary>
    /// <param name="unstableLoci">Number of loci called unstable (0 ≤ unstableLoci ≤ totalLoci).</param>
    /// <param name="totalLoci">Total number of valid evaluated loci (&gt; 0).</param>
    /// <returns>MSI score in [0,1].</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="totalLoci"/> ≤ 0 (score undefined with no valid loci), <paramref name="unstableLoci"/>
    /// is negative, or <paramref name="unstableLoci"/> &gt; <paramref name="totalLoci"/>.
    /// </exception>
    public static double CalculateMSIScore(int unstableLoci, int totalLoci)
    {
        if (totalLoci <= 0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(totalLoci), totalLoci,
                "Total valid loci must be > 0; the MSI score is undefined with no evaluable loci.");
        }

        if (unstableLoci < 0 || unstableLoci > totalLoci)
        {
            throw new ArgumentOutOfRangeException(
                nameof(unstableLoci), unstableLoci,
                "Unstable loci must satisfy 0 ≤ unstableLoci ≤ totalLoci.");
        }

        // MSI score = unstable loci / valid loci (MSIsensor2; Niu et al. 2014).
        return (double)unstableLoci / totalLoci;
    }

    /// <summary>
    /// Classifies a continuous MSI score (fraction in [0,1]) as <see cref="MsiStatus.MSI_High"/> when it is at
    /// or above the MSIsensor2 cutoff (≥ <see cref="MsiHighScoreThreshold"/> = 20%; boundary inclusive),
    /// otherwise <see cref="MsiStatus.MSS"/>. Source: niu-lab/msisensor2 README — "msi high: msi score &gt;= 20%".
    /// MSIsensor2 defines only a binary MSI-H cutoff on the continuous score, so no MSI-L band is applied here;
    /// MSI-L is a marker-count concept handled by <see cref="ClassifyBethesdaPanel"/>.
    /// </summary>
    /// <param name="score">MSI score as a fraction in [0,1].</param>
    /// <returns><see cref="MsiStatus.MSI_High"/> if score ≥ 0.20, else <see cref="MsiStatus.MSS"/>.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="score"/> is not a finite value in [0,1].</exception>
    public static MsiStatus ClassifyMSIStatus(double score)
    {
        if (double.IsNaN(score) || double.IsInfinity(score) || score < 0.0 || score > 1.0)
        {
            throw new ArgumentOutOfRangeException(nameof(score), score, "MSI score must be a finite value in [0,1].");
        }

        return score >= MsiHighScoreThreshold ? MsiStatus.MSI_High : MsiStatus.MSS;
    }

    /// <summary>
    /// Classifies a sample under the NCI/Bethesda categorical criteria from the number of unstable markers in a
    /// fixed reference panel: <see cref="MsiStatus.MSI_High"/> when ≥ 2 markers are unstable,
    /// <see cref="MsiStatus.MSI_Low"/> when exactly 1 is unstable, and <see cref="MsiStatus.MSS"/> when none is.
    /// Source: Boland CR et al. (1998), Cancer Res 58(22):5248–5257 — MSI-H "if two or more of the five markers
    /// show instability", MSI-L "if only one of the five markers shows instability", MSS otherwise.
    /// </summary>
    /// <param name="unstableMarkers">Number of unstable markers (0 ≤ unstableMarkers ≤ totalMarkers).</param>
    /// <param name="totalMarkers">Total markers evaluated in the panel (&gt; 0; classically 5).</param>
    /// <returns>The Bethesda MSI status.</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="totalMarkers"/> ≤ 0, <paramref name="unstableMarkers"/> negative, or
    /// <paramref name="unstableMarkers"/> &gt; <paramref name="totalMarkers"/>.
    /// </exception>
    public static MsiStatus ClassifyBethesdaPanel(int unstableMarkers, int totalMarkers)
    {
        if (totalMarkers <= 0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(totalMarkers), totalMarkers, "Total markers must be > 0.");
        }

        if (unstableMarkers < 0 || unstableMarkers > totalMarkers)
        {
            throw new ArgumentOutOfRangeException(
                nameof(unstableMarkers), unstableMarkers,
                "Unstable markers must satisfy 0 ≤ unstableMarkers ≤ totalMarkers.");
        }

        // Boland et al. (1998): ≥2 unstable → MSI-H; exactly 1 → MSI-L; 0 → MSS.
        if (unstableMarkers >= BethesdaMsiHighMarkerCount)
        {
            return MsiStatus.MSI_High;
        }

        return unstableMarkers == BethesdaMsiLowMarkerCount ? MsiStatus.MSI_Low : MsiStatus.MSS;
    }

    /// <summary>
    /// End-to-end MSI determination from per-locus stability calls: counts the unstable loci, computes the MSI
    /// score (<see cref="CalculateMSIScore"/>), and classifies it with the MSIsensor2 continuous-score cutoff
    /// (<see cref="ClassifyMSIStatus"/>). Each element of <paramref name="locusUnstableFlags"/> is one valid
    /// evaluated microsatellite locus: <c>true</c> = unstable (somatic indel), <c>false</c> = stable. This
    /// matches the MSIsensor pipeline where per-locus instability (chi-square tumor-vs-normal length
    /// distributions) is determined upstream and the sample score is the fraction of unstable loci
    /// (Niu et al. 2014; niu-lab/msisensor2).
    /// </summary>
    /// <param name="locusUnstableFlags">Per-locus stability flags (one entry per valid evaluated locus).</param>
    /// <returns>The unstable/total counts, the MSI score, and the MSI status.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="locusUnstableFlags"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The sequence is empty (no valid loci to evaluate).</exception>
    public static MsiResult DetectMSI(IEnumerable<bool> locusUnstableFlags)
    {
        ArgumentNullException.ThrowIfNull(locusUnstableFlags);

        int total = 0;
        int unstable = 0;
        foreach (bool isUnstable in locusUnstableFlags)
        {
            total++;
            if (isUnstable)
            {
                unstable++;
            }
        }

        if (total == 0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(locusUnstableFlags), "At least one valid locus is required; the MSI score is undefined for an empty set.");
        }

        double score = CalculateMSIScore(unstable, total);
        return new MsiResult(unstable, total, score, ClassifyMSIStatus(score));
    }

    #endregion

}
