using Seqeron.Genomics.IO;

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
    /// Computes the coding size of a target (the TMB denominator, in Mb) from 0-based half-open (BED)
    /// intervals: the number of positions covered by both <paramref name="targetRegions"/> and
    /// <paramref name="codingRegions"/>, divided by 1,000,000. Each set is treated as a union, so overlapping
    /// targets, overlapping CDS of several transcripts / genes and both strands count a position once.
    /// Source of the denominator definition: Chalmers ZR et al. (2017), Genome Medicine 9:34 — mutations are
    /// counted in "the coding region of targeted genes" per megabase; FDA SSED P170019/S016 (793 kb coding).
    /// </summary>
    /// <param name="targetRegions">Assay target intervals, e.g. from <see cref="BedParser.Parse(string, BedParser.BedFormat)"/>.</param>
    /// <param name="codingRegions">CDS intervals on the same assembly and chromosome naming (names are compared exactly).</param>
    /// <returns>
    /// The coding target size in Mb. It is 0 when the two sets do not overlap (e.g. mismatched chromosome
    /// naming); <see cref="CalculateTMB(int, double)"/> rejects that value.
    /// </returns>
    /// <exception cref="ArgumentNullException">A collection or a chromosome name is null.</exception>
    /// <exception cref="ArgumentException">An interval has a negative start or an end before its start.</exception>
    public static double CalculateCodingTargetSizeMb(
        IEnumerable<BedParser.BedRecord> targetRegions,
        IEnumerable<BedParser.BedRecord> codingRegions)
    {
        ArgumentNullException.ThrowIfNull(targetRegions);
        ArgumentNullException.ThrowIfNull(codingRegions);

        List<BedParser.BedRecord> targets = ValidatedIntervals(targetRegions, nameof(targetRegions));
        List<BedParser.BedRecord> coding = ValidatedIntervals(codingRegions, nameof(codingRegions));

        // |T ∩ C| = |T| + |C| − |T ∪ C|, each term the length of a bedtools-style merge (O(n log n)).
        long codingTargetBases = UnionLength(targets) + UnionLength(coding) - UnionLength(targets.Concat(coding));
        return codingTargetBases / 1_000_000.0;
    }

    private static List<BedParser.BedRecord> ValidatedIntervals(
        IEnumerable<BedParser.BedRecord> intervals, string paramName)
    {
        List<BedParser.BedRecord> list = intervals.ToList();
        foreach (BedParser.BedRecord interval in list)
        {
            if (interval.Chrom is null)
            {
                throw new ArgumentNullException(paramName, "Interval chromosome name is null.");
            }

            if (interval.ChromStart < 0 || interval.ChromEnd < interval.ChromStart)
            {
                throw new ArgumentException(
                    $"Invalid interval {interval.Chrom}:{interval.ChromStart}-{interval.ChromEnd}; " +
                    "0 <= start <= end is required.", paramName);
            }
        }

        return list;
    }

    private static long UnionLength(IEnumerable<BedParser.BedRecord> intervals) =>
        BedParser.MergeOverlapping(intervals).Sum(r => r.Length);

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
    /// Number of markers in the NCI/Bethesda reference panel (BAT-25, BAT-26, D5S346, D2S123, D17S250;
    /// Boland et al. 1998). Larger panels are classified by the fraction of unstable markers.
    /// </summary>
    public const int BethesdaReferencePanelSize = 5;

    /// <summary>
    /// Default fraction of unstable markers at or above which a panel of more than
    /// <see cref="BethesdaReferencePanelSize"/> markers is MSI-H (below it, with at least one unstable marker,
    /// MSI-L). The NCI workshop (Boland et al. 1998) gives "30–40%"; the lower bound 0.30 is the default, as in
    /// e.g. Br J Cancer (2005), doi:10.1038/sj.bjc.6602534 ("instability at 30% or more of the tested
    /// microsatellite loci"). Umar et al. (2004) also report a 40% cut-off (Dietmaier 1997); pass 0.40 for it.
    /// </summary>
    public const double BethesdaLargePanelMsiHighFraction = 0.30;

    /// <summary>
    /// MSI score cutoff (fraction) for paired tumor–normal MSIsensor scores: Niu et al. (2014), Bioinformatics
    /// 30(7):1015–1016 — 70 of 71 MSI samples had a score &gt;3.5 (%) and 165 of 168 MSS samples &lt;3.5.
    /// The boundary is treated as inclusive. Other cohorts use other values (e.g. ≥10% for MSK-IMPACT, Middha
    /// et al. 2017); set <see cref="MsiSensorOptions.MsiHighScoreThreshold"/> accordingly.
    /// </summary>
    public const double MsiSensorPairedScoreThreshold = 0.035;

    /// <summary>
    /// Default cut-off of MSIsensor's tumor-only mode on the mean-normalised entropy of a locus
    /// (<c>comentropyThreshold</c>, <c>-i</c>; niu-lab/msisensor <c>param.cpp</c>). Inclusive.
    /// </summary>
    public const double MsiSensorComentropyThreshold = 0.3;

    /// <summary>
    /// MSIsensor tumor-only mode discards length bins with fewer reads than this before the entropy
    /// (hard-coded <c>tumorDis[i] &lt; 3</c> in niu-lab/msisensor <c>HomoSite::Comentropy</c>).
    /// </summary>
    public const int MsiSensorTumorOnlyMinimumBinReads = 3;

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
    /// <param name="Status">MSI-H or MSS at the cutoff of the producing method (20% MSIsensor2 for <c>DetectMSI</c>; <see cref="MsiSensorOptions.MsiHighScoreThreshold"/> for the paired test).</param>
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

        return MsiStatusAtCutoff(score, MsiHighScoreThreshold);
    }

    // Binary MSI call on a continuous score; every cut-off (MSIsensor2, paired, tumor-only) is inclusive.
    private static MsiStatus MsiStatusAtCutoff(double score, double cutoff) =>
        score >= cutoff ? MsiStatus.MSI_High : MsiStatus.MSS;

    private static void RequireMinimumCoverage(MsiSensorOptions options)
    {
        if (options.MinimumCoverage < 1)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.MinimumCoverage, "MinimumCoverage must be ≥ 1.");
        }
    }

    /// <summary>
    /// Classifies a sample under the NCI/Bethesda categorical criteria. For the reference panel (up to
    /// <see cref="BethesdaReferencePanelSize"/> = 5 markers): <see cref="MsiStatus.MSI_High"/> when ≥ 2 markers
    /// are unstable, <see cref="MsiStatus.MSI_Low"/> when exactly 1 is unstable, and <see cref="MsiStatus.MSS"/>
    /// when none is (Boland CR et al. (1998), Cancer Res 58(22):5248–5257). For panels of more than 5 markers
    /// the criteria are fractional: MSI-H when unstable/total ≥ <paramref name="largePanelMsiHighFraction"/>
    /// (default 30%), MSI-L when some but fewer markers are unstable, MSS when none is.
    /// </summary>
    /// <param name="unstableMarkers">Number of unstable markers (0 ≤ unstableMarkers ≤ totalMarkers).</param>
    /// <param name="totalMarkers">Total markers evaluated in the panel (&gt; 0; classically 5).</param>
    /// <param name="largePanelMsiHighFraction">MSI-H fraction cut-off for panels of more than 5 markers,
    /// in (0,1] (default <see cref="BethesdaLargePanelMsiHighFraction"/>).</param>
    /// <returns>The Bethesda MSI status.</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="totalMarkers"/> ≤ 0, <paramref name="unstableMarkers"/> negative, or
    /// <paramref name="unstableMarkers"/> &gt; <paramref name="totalMarkers"/>, or
    /// <paramref name="largePanelMsiHighFraction"/> outside (0,1].
    /// </exception>
    public static MsiStatus ClassifyBethesdaPanel(
        int unstableMarkers,
        int totalMarkers,
        double largePanelMsiHighFraction = BethesdaLargePanelMsiHighFraction)
    {
        if (!(largePanelMsiHighFraction > 0.0 && largePanelMsiHighFraction <= 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(largePanelMsiHighFraction), largePanelMsiHighFraction, "Fraction must be in (0,1].");
        }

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

        if (unstableMarkers == 0)
        {
            return MsiStatus.MSS;
        }

        // Boland et al. (1998): 5-marker panel by count (≥2 MSI-H, 1 MSI-L); larger panels by fraction (30–40%).
        bool isHigh = totalMarkers > BethesdaReferencePanelSize
            ? (double)unstableMarkers / totalMarkers >= largePanelMsiHighFraction
            : unstableMarkers >= BethesdaMsiHighMarkerCount;

        return isHigh ? MsiStatus.MSI_High : MsiStatus.MSI_Low;
    }

    /// <summary>
    /// End-to-end MSI determination from per-locus stability calls: counts the unstable loci, computes the MSI
    /// score (<see cref="CalculateMSIScore"/>), and classifies it with the MSIsensor2 continuous-score cutoff
    /// (<see cref="ClassifyMSIStatus"/>). Each element of <paramref name="locusUnstableFlags"/> is one valid
    /// evaluated microsatellite locus: <c>true</c> = unstable (somatic indel), <c>false</c> = stable. This
    /// is for flags called elsewhere (e.g. MSIsensor2 tumor-only, whose 20% cut-off is applied here). To call
    /// loci from paired tumor/normal repeat-length histograms with the MSIsensor test, use
    /// <see cref="DetectMSIFromLengthDistributions"/>; without a matched normal,
    /// <see cref="DetectMSITumorOnly"/>.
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

    /// <summary>Multiple-testing correction applied to the per-locus MSIsensor p-values.</summary>
    public enum MsiFdrMethod
    {
        /// <summary>
        /// The MSIsensor rule (<c>Sample::calculateFDR</c>): with p-values sorted ascending, each site is tested
        /// on its own value p·N/rank ≤ threshold (no step-up monotonisation).
        /// </summary>
        MsiSensor,

        /// <summary>Benjamini–Hochberg step-up (<see cref="StatisticsHelper.BenjaminiHochbergAdjust"/>).</summary>
        BenjaminiHochberg
    }

    /// <summary>
    /// Repeat-length histograms of one microsatellite locus. Element i of each list is the number of spanning
    /// reads showing i+1 repeat units (the layout of the MSIsensor <c>_dis</c> output). Lists may have
    /// different lengths; missing elements are zero. <see cref="DetectMSITumorOnly"/> reads only
    /// <paramref name="TumorLengthCounts"/> (pass an empty normal list).
    /// </summary>
    public sealed record MsiLocusHistogram(
        string LocusId,
        IReadOnlyList<int> NormalLengthCounts,
        IReadOnlyList<int> TumorLengthCounts);

    /// <summary>
    /// Parameters of the MSIsensor analyses; defaults are those of <c>msisensor msi</c>. The paired test
    /// (<see cref="DetectMSIFromLengthDistributions"/>) ignores <see cref="ComentropyThreshold"/> and
    /// <see cref="TumorOnlyMsiHighScoreThreshold"/>; <see cref="DetectMSITumorOnly"/> uses those two and
    /// <see cref="MinimumCoverage"/> only.
    /// </summary>
    public sealed record MsiSensorOptions
    {
        /// <summary>Minimum spanning reads required in the tumor, and in the normal when paired (<c>-c</c>; 20 for WXS, 15 for WGS).</summary>
        public int MinimumCoverage { get; init; } = 20;

        /// <summary>Scale the lower-coverage histogram to the higher one before testing (<c>-z 1</c>; default off).</summary>
        public bool NormalizeCoverage { get; init; }

        /// <summary>FDR threshold for calling a site unstable (<c>-f</c>).</summary>
        public double FdrThreshold { get; init; } = 0.05;

        /// <summary>Multiple-testing correction (default: the MSIsensor rule).</summary>
        public MsiFdrMethod FdrMethod { get; init; } = MsiFdrMethod.MsiSensor;

        /// <summary>Score (fraction) at or above which the sample is MSI-H (MSIsensor itself only reports the score).</summary>
        public double MsiHighScoreThreshold { get; init; } = MsiSensorPairedScoreThreshold;

        /// <summary>Tumor-only: a locus is unstable when its mean-normalised entropy is ≥ this value (<c>-i</c>).</summary>
        public double ComentropyThreshold { get; init; } = MsiSensorComentropyThreshold;

        /// <summary>
        /// Tumor-only: score (fraction) at or above which the sample is MSI-H. Null (default) reports no status:
        /// MSIsensor gives no tumor-only cut-off, and the paired and MSIsensor2 cut-offs belong to other scores.
        /// </summary>
        public double? TumorOnlyMsiHighScoreThreshold { get; init; }
    }

    /// <summary>Per-locus result of the paired MSIsensor test.</summary>
    /// <param name="LocusId">Locus identifier.</param>
    /// <param name="NormalCoverage">Total normal spanning reads.</param>
    /// <param name="TumorCoverage">Total tumor spanning reads.</param>
    /// <param name="IsEvaluated">Both coverages reach the minimum; only such loci enter the score.</param>
    /// <param name="Difference">MSIsensor distribution-difference value in [0,1] (NaN if not evaluated).</param>
    /// <param name="ChiSquare">Pearson chi-square of the 2×k table (NaN if not evaluated).</param>
    /// <param name="DegreesOfFreedom">Non-empty length bins − 1 (0 if not evaluated).</param>
    /// <param name="PValue">Upper-tail chi-square p-value (1 if not evaluated or k &lt; 2).</param>
    /// <param name="Fdr">Adjusted p-value under <see cref="MsiSensorOptions.FdrMethod"/> (NaN if not evaluated).</param>
    /// <param name="IsUnstable">Evaluated and <paramref name="Fdr"/> ≤ the FDR threshold (somatic site).</param>
    public sealed record MsiLocusResult(
        string LocusId,
        long NormalCoverage,
        long TumorCoverage,
        bool IsEvaluated,
        double Difference,
        double ChiSquare,
        int DegreesOfFreedom,
        double PValue,
        double Fdr,
        bool IsUnstable);

    /// <summary>Sample-level summary and per-locus results (input order) of the paired MSIsensor analysis.</summary>
    public sealed record MsiSensorResult(MsiResult Summary, IReadOnlyList<MsiLocusResult> Loci);

    /// <summary>Per-locus result of the MSIsensor tumor-only analysis.</summary>
    /// <param name="LocusId">Locus identifier.</param>
    /// <param name="TumorCoverage">Total tumor spanning reads (all bins).</param>
    /// <param name="IsEvaluated">The coverage reaches the minimum; only such loci enter the score.</param>
    /// <param name="RetainedBins">Length bins with ≥ <see cref="MsiSensorTumorOnlyMinimumBinReads"/> reads (0 if not evaluated).</param>
    /// <param name="NormalizedEntropy">Shannon entropy (nats) of the retained bins divided by their number (NaN if not evaluated).</param>
    /// <param name="IsUnstable">Evaluated and <paramref name="NormalizedEntropy"/> ≥ the entropy threshold.</param>
    public sealed record MsiTumorOnlyLocusResult(
        string LocusId,
        long TumorCoverage,
        bool IsEvaluated,
        int RetainedBins,
        double NormalizedEntropy,
        bool IsUnstable);

    /// <summary>Result of the MSIsensor tumor-only analysis, per-locus results in input order.</summary>
    /// <param name="UnstableLoci">Evaluated loci called unstable.</param>
    /// <param name="TotalLoci">Evaluated loci.</param>
    /// <param name="Score">Unstable / evaluated, in [0,1].</param>
    /// <param name="Status">Set only when <see cref="MsiSensorOptions.TumorOnlyMsiHighScoreThreshold"/> is given.</param>
    /// <param name="Loci">Per-locus results.</param>
    public sealed record MsiTumorOnlyResult(
        int UnstableLoci,
        int TotalLoci,
        double Score,
        MsiStatus? Status,
        IReadOnlyList<MsiTumorOnlyLocusResult> Loci);

    /// <summary>
    /// Tumor-only MSI detection from per-locus repeat-length histograms with the entropy mode of MSIsensor
    /// (niu-lab/msisensor <c>HomoSite::DisTumorSomatic</c> and <c>Comentropy</c>, run when <c>msisensor msi</c>
    /// gets <c>-t</c> without <c>-n</c>). For each locus with enough tumor reads, bins with fewer than 3 reads
    /// are dropped, the Shannon entropy (natural log) of the remaining k bins is divided by k, and the locus is
    /// unstable when that value is ≥ <see cref="MsiSensorOptions.ComentropyThreshold"/> (0.3). No test or FDR
    /// correction is applied; the score is unstable / evaluated loci.
    /// Because the value is at most ln(k)/k, at the default threshold only loci with 2–5 retained bins can be
    /// called (ln 6 / 6 = 0.2986); this is MSIsensor's behaviour. This is not MSIsensor2 and not MSIsensor-pro.
    /// Site selection (MSIsensor analyses homopolymers of 10–50 and microsatellites of 5–40 repeat units) is
    /// the caller's: every supplied locus is analysed.
    /// </summary>
    /// <param name="loci">One histogram per microsatellite locus; only the tumor counts are read.</param>
    /// <param name="options">Parameters; MSIsensor defaults when null.</param>
    /// <returns>Unstable/evaluated counts, score, optional status, and per-locus results.</returns>
    /// <exception cref="ArgumentNullException">The sequence, a locus or a tumor histogram is null.</exception>
    /// <exception cref="ArgumentException">A read count is negative.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// An option is out of range, or no locus reaches the minimum coverage (the score is undefined).
    /// </exception>
    public static MsiTumorOnlyResult DetectMSITumorOnly(
        IEnumerable<MsiLocusHistogram> loci, MsiSensorOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(loci);
        options ??= new MsiSensorOptions();
        RequireMinimumCoverage(options);
        if (!(options.ComentropyThreshold >= 0.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(options), options.ComentropyThreshold, "ComentropyThreshold must be ≥ 0.");
        }

        if (options.TumorOnlyMsiHighScoreThreshold is { } cutoff && !(cutoff >= 0.0 && cutoff <= 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(options), cutoff, "TumorOnlyMsiHighScoreThreshold must be in [0,1].");
        }

        var results = loci.Select(locus => TestMsiLocusTumorOnly(locus, options)).ToArray();
        int evaluated = results.Count(r => r.IsEvaluated);
        if (evaluated == 0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(loci), "No locus has sufficient coverage; the MSI score is undefined.");
        }

        int unstable = results.Count(r => r.IsUnstable);
        double score = CalculateMSIScore(unstable, evaluated);
        MsiStatus? status = null;
        if (options.TumorOnlyMsiHighScoreThreshold is { } threshold)
        {
            status = MsiStatusAtCutoff(score, threshold);
        }

        return new MsiTumorOnlyResult(unstable, evaluated, score, status, results);
    }

    // MSIsensor HomoSite::DisTumorSomatic + Comentropy: coverage over all bins, then entropy over bins with
    // at least 3 reads, divided by the number of such bins.
    private static MsiTumorOnlyLocusResult TestMsiLocusTumorOnly(MsiLocusHistogram locus, MsiSensorOptions options)
    {
        ArgumentNullException.ThrowIfNull(locus);
        ArgumentNullException.ThrowIfNull(locus.TumorLengthCounts);

        double[] tumor = ToBins(locus.TumorLengthCounts, locus.TumorLengthCounts.Count, out long coverage);
        if (coverage < options.MinimumCoverage)
        {
            return new MsiTumorOnlyLocusResult(locus.LocusId, coverage, false, 0, double.NaN, false);
        }

        double[] retained = tumor.Where(c => c >= MsiSensorTumorOnlyMinimumBinReads).ToArray();
        // MSIsensor Comentropy: natural-log Shannon entropy of the retained bins, divided by their number.
        double entropy = retained.Length == 0
            ? 0.0
            : StatisticsHelper.ShannonIndexOfWeights(retained) / retained.Length;

        return new MsiTumorOnlyLocusResult(
            locus.LocusId, coverage, true, retained.Length, entropy, entropy >= options.ComentropyThreshold);
    }

    /// <summary>
    /// Paired tumor–normal MSI detection from per-locus repeat-length histograms with the MSIsensor method
    /// (Niu et al. 2014; niu-lab/msisensor <c>homo.cpp</c>, <c>chi.cpp</c>, <c>sample.cpp</c>): loci with enough
    /// spanning reads in both samples are compared by Pearson's chi-square test on the 2×k table (k = non-empty
    /// length bins, df = k − 1; p = 1 if k = 1 or the statistic is 0), p-values are FDR-corrected over the
    /// evaluated loci, and the MSI score is unstable / evaluated loci.
    /// The p-value is the exact chi-square upper tail; MSIsensor's own approximate integral differs (it floors
    /// at 1e-14 and reports 1e-14 also for some near-zero statistics with many bins).
    /// </summary>
    /// <param name="loci">One histogram pair per microsatellite locus.</param>
    /// <param name="options">Parameters; MSIsensor defaults when null.</param>
    /// <returns>Score, MSI status at <see cref="MsiSensorOptions.MsiHighScoreThreshold"/>, and per-locus results.</returns>
    /// <exception cref="ArgumentNullException">The sequence, a locus or a histogram is null.</exception>
    /// <exception cref="ArgumentException">A read count is negative.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// An option is out of range, or no locus reaches the minimum coverage (the score is undefined).
    /// </exception>
    public static MsiSensorResult DetectMSIFromLengthDistributions(
        IEnumerable<MsiLocusHistogram> loci, MsiSensorOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(loci);
        options ??= new MsiSensorOptions();
        RequireMinimumCoverage(options);
        if (!(options.FdrThreshold >= 0.0 && options.FdrThreshold <= 1.0))
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.FdrThreshold, "FdrThreshold must be in [0,1].");
        }

        if (!(options.MsiHighScoreThreshold >= 0.0 && options.MsiHighScoreThreshold <= 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(options), options.MsiHighScoreThreshold, "MsiHighScoreThreshold must be in [0,1].");
        }

        var results = loci.Select(locus => TestMsiLocus(locus, options)).ToArray();
        int[] evaluated = Enumerable.Range(0, results.Length).Where(i => results[i].IsEvaluated).ToArray();
        if (evaluated.Length == 0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(loci), "No locus has sufficient coverage; the MSI score is undefined.");
        }

        double[] pValues = evaluated.Select(i => results[i].PValue).ToArray();
        double[] fdr = options.FdrMethod == MsiFdrMethod.BenjaminiHochberg
            ? StatisticsHelper.BenjaminiHochbergAdjust(pValues)
            : MsiSensorFdr(pValues);

        int unstable = 0;
        for (int k = 0; k < evaluated.Length; k++)
        {
            bool isUnstable = fdr[k] <= options.FdrThreshold;
            results[evaluated[k]] = results[evaluated[k]] with { Fdr = fdr[k], IsUnstable = isUnstable };
            if (isUnstable)
            {
                unstable++;
            }
        }

        double score = CalculateMSIScore(unstable, evaluated.Length);
        MsiStatus status = MsiStatusAtCutoff(score, options.MsiHighScoreThreshold);
        return new MsiSensorResult(new MsiResult(unstable, evaluated.Length, score, status), results);
    }

    /// <summary>Parameters of MANTIS (<c>mantis.py</c> defaults; Kautto et al. 2017).</summary>
    public sealed record MantisOptions
    {
        /// <summary>Minimum reads in each of the normal and the tumor after filtering for a locus to count (<c>--mlc</c>).</summary>
        public int MinLocusCoverage { get; init; } = 30;

        /// <summary>A repeat count is kept when the normal or the tumor has at least this many reads on it (<c>--mrr</c>).</summary>
        public int MinRepeatReads { get; init; } = 3;

        /// <summary>Repeat counts farther than this many standard deviations from the sample's mean are outliers (<c>--sd</c>).</summary>
        public double StandardDeviations { get; init; } = 3.0;

        /// <summary>Step-wise difference (DIF) at or above which the sample is unstable.</summary>
        public double DifferenceThreshold { get; init; } = 0.4;

        /// <summary>Euclidean distance (EUC) at or above which the sample is unstable.</summary>
        public double DistanceThreshold { get; init; } = 0.187;

        /// <summary>Cosine dissimilarity (COS) at or above which the sample is unstable.</summary>
        public double DissimilarityThreshold { get; init; } = 0.07;
    }

    /// <summary>Per-locus MANTIS metrics, on the repeat-count fractions after filtering.</summary>
    /// <param name="LocusId">Locus identifier.</param>
    /// <param name="NormalReads">Normal reads left after filtering.</param>
    /// <param name="TumorReads">Tumor reads left after filtering.</param>
    /// <param name="Difference">Step-wise difference Σ|t_k − n_k|.</param>
    /// <param name="Distance">Euclidean distance √Σ(t_k − n_k)².</param>
    /// <param name="Dissimilarity">Cosine dissimilarity 1 − n·t / (|n||t|).</param>
    public sealed record MantisLocusResult(
        string LocusId, long NormalReads, long TumorReads, double Difference, double Distance, double Dissimilarity);

    /// <summary>MANTIS sample result: the three metrics averaged over the loci that passed the filters.</summary>
    /// <param name="Difference">Average step-wise difference (DIF), the metric the authors recommend.</param>
    /// <param name="Distance">Average Euclidean distance (EUC).</param>
    /// <param name="Dissimilarity">Average cosine dissimilarity (COS).</param>
    /// <param name="Status">MSI_High when <paramref name="Difference"/> is at or above its threshold, else MSS.</param>
    /// <param name="DistanceUnstable">EUC at or above its threshold.</param>
    /// <param name="DissimilarityUnstable">COS at or above its threshold.</param>
    /// <param name="Loci">Per-locus metrics of the loci that passed the filters, in input order.</param>
    public sealed record MantisResult(
        double Difference,
        double Distance,
        double Dissimilarity,
        MsiStatus Status,
        bool DistanceUnstable,
        bool DissimilarityUnstable,
        IReadOnlyList<MantisLocusResult> Loci);

    /// <summary>
    /// MANTIS (Kautto et al. 2017, Oncotarget 8:7452; OSU-SRLab/MANTIS <c>kmer_count_filter.py</c> and
    /// <c>calculate_instability.py</c>) on per-locus repeat-count histograms of a tumor–normal pair. Per locus:
    /// (1) in each sample, repeat counts outside [floor(μ − s·σ), ceil(μ + s·σ)] of that sample's read distribution
    /// (population σ) are dropped; (2) a repeat count with fewer than <see cref="MantisOptions.MinRepeatReads"/> reads
    /// in both samples is dropped; (3) the locus is dropped unless both samples keep ≥
    /// <see cref="MantisOptions.MinLocusCoverage"/> reads; (4) counts become fractions of the kept reads and the
    /// step-wise difference, Euclidean distance and cosine dissimilarity of the two fraction vectors are taken.
    /// The sample values are the means over loci; the sample is unstable when a mean reaches its threshold
    /// (defaults 0.4 / 0.187 / 0.07), the DIF call being the one the authors recommend. Read extraction from BAM
    /// files is the caller's (IO-BAM-001).
    /// </summary>
    /// <param name="loci">One histogram pair per locus (element i = reads with i + 1 repeat units).</param>
    /// <param name="options">Parameters; MANTIS defaults when null.</param>
    /// <returns>The averaged metrics, the status and the per-locus metrics.</returns>
    /// <exception cref="ArgumentNullException">The sequence, a locus or a histogram is null.</exception>
    /// <exception cref="ArgumentException">A read count is negative.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is outside its range, or no locus passes the filters.</exception>
    public static MantisResult DetectMSIMantis(IEnumerable<MsiLocusHistogram> loci, MantisOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(loci);
        options ??= new MantisOptions();
        if (options.MinLocusCoverage < 1)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.MinLocusCoverage, "MinLocusCoverage must be ≥ 1.");
        }

        if (options.MinRepeatReads < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.MinRepeatReads, "MinRepeatReads cannot be negative.");
        }

        if (!(options.StandardDeviations >= 0.0) || double.IsInfinity(options.StandardDeviations))
        {
            throw new ArgumentOutOfRangeException(
                nameof(options), options.StandardDeviations, "StandardDeviations must be finite and ≥ 0.");
        }

        ArgumentGuard.ThrowIfNotNonNegative(options.DifferenceThreshold);
        ArgumentGuard.ThrowIfNotNonNegative(options.DistanceThreshold);
        ArgumentGuard.ThrowIfNotNonNegative(options.DissimilarityThreshold);

        var results = new List<MantisLocusResult>();
        foreach (MsiLocusHistogram locus in loci)
        {
            ArgumentNullException.ThrowIfNull(locus);
            ArgumentNullException.ThrowIfNull(locus.NormalLengthCounts);
            ArgumentNullException.ThrowIfNull(locus.TumorLengthCounts);

            int bins = Math.Max(locus.NormalLengthCounts.Count, locus.TumorLengthCounts.Count);
            double[] normal = ToBins(locus.NormalLengthCounts, bins, out _);
            double[] tumor = ToBins(locus.TumorLengthCounts, bins, out _);
            MantisDropOutliers(normal, options.StandardDeviations);
            MantisDropOutliers(tumor, options.StandardDeviations);
            for (int k = 0; k < bins; k++)
            {
                if (normal[k] < options.MinRepeatReads && tumor[k] < options.MinRepeatReads)
                {
                    normal[k] = 0.0;
                    tumor[k] = 0.0;
                }
            }

            double normalReads = normal.Sum(), tumorReads = tumor.Sum();
            if (normalReads < options.MinLocusCoverage || tumorReads < options.MinLocusCoverage)
            {
                continue;
            }

            double difference = 0.0, squared = 0.0, dot = 0.0, normalNorm = 0.0, tumorNorm = 0.0;
            for (int k = 0; k < bins; k++)
            {
                double n = normal[k] / normalReads, tf = tumor[k] / tumorReads;
                difference += Math.Abs(tf - n);
                squared += (tf - n) * (tf - n);
                dot += n * tf;
                normalNorm += n * n;
                tumorNorm += tf * tf;
            }

            double magnitudes = Math.Sqrt(normalNorm) * Math.Sqrt(tumorNorm);
            double dissimilarity = magnitudes == 0.0 ? 0.0 : 1.0 - dot / magnitudes;
            results.Add(new MantisLocusResult(
                locus.LocusId, (long)normalReads, (long)tumorReads, difference, Math.Sqrt(squared), dissimilarity));
        }

        if (results.Count == 0)
        {
            throw new ArgumentOutOfRangeException(nameof(loci), "No locus passes the MANTIS filters; the metrics are undefined.");
        }

        double meanDifference = results.Average(r => r.Difference);
        double meanDistance = results.Average(r => r.Distance);
        double meanDissimilarity = results.Average(r => r.Dissimilarity);
        return new MantisResult(
            meanDifference,
            meanDistance,
            meanDissimilarity,
            MsiStatusAtCutoff(meanDifference, options.DifferenceThreshold),
            meanDistance >= options.DistanceThreshold,
            meanDissimilarity >= options.DissimilarityThreshold,
            results);
    }

    // MANTIS Locus.subset_outlier_filter: keep the repeat counts k with floor(μ − s·σ) ≤ k ≤ ceil(μ + s·σ), μ and σ
    // (population) taken over the reads of the sample; an empty sample stays empty. Bin i is repeat count i + 1.
    private static void MantisDropOutliers(double[] counts, double standardDeviations)
    {
        double total = counts.Sum();
        if (total == 0.0)
        {
            return;
        }

        double mean = 0.0;
        for (int i = 0; i < counts.Length; i++)
        {
            mean += counts[i] * (i + 1);
        }

        mean /= total;
        double variance = 0.0;
        for (int i = 0; i < counts.Length; i++)
        {
            double deviation = i + 1 - mean;
            variance += counts[i] * deviation * deviation;
        }

        double std = Math.Sqrt(variance / total);
        double low = Math.Floor(mean - standardDeviations * std);
        double high = Math.Ceiling(mean + standardDeviations * std);
        for (int i = 0; i < counts.Length; i++)
        {
            if (i + 1 < low || i + 1 > high)
            {
                counts[i] = 0.0;
            }
        }
    }

    // MSIsensor Sample::calculateFDR: FDR = p · N / rank over the p-values sorted ascending (stable for ties).
    private static double[] MsiSensorFdr(double[] pValues)
    {
        var fdr = new double[pValues.Length];
        int rank = 1;
        foreach (int i in Enumerable.Range(0, pValues.Length).OrderBy(i => pValues[i]))
        {
            fdr[i] = pValues[i] * pValues.Length / rank++;
        }

        return fdr;
    }

    // MSIsensor HomoSite::DisGenotyping for one site, without the sample-level FDR step.
    private static MsiLocusResult TestMsiLocus(MsiLocusHistogram locus, MsiSensorOptions options)
    {
        ArgumentNullException.ThrowIfNull(locus);
        ArgumentNullException.ThrowIfNull(locus.NormalLengthCounts);
        ArgumentNullException.ThrowIfNull(locus.TumorLengthCounts);

        int bins = Math.Max(locus.NormalLengthCounts.Count, locus.TumorLengthCounts.Count);
        double[] normal = ToBins(locus.NormalLengthCounts, bins, out long normalCoverage);
        double[] tumor = ToBins(locus.TumorLengthCounts, bins, out long tumorCoverage);

        if (normalCoverage < options.MinimumCoverage || tumorCoverage < options.MinimumCoverage)
        {
            return new MsiLocusResult(
                locus.LocusId, normalCoverage, tumorCoverage, false, double.NaN, double.NaN, 0, 1.0, double.NaN, false);
        }

        // The difference value is computed on the raw counts, before any coverage normalisation.
        double difference = MsiSensorDistributionDifference(normal, normalCoverage, tumor, tumorCoverage);

        double sumNormal = normalCoverage;
        double sumTumor = tumorCoverage;
        if (options.NormalizeCoverage)
        {
            // chi.cpp -z 1: scale the smaller sample up; counts are truncated to integers as in MSIsensor.
            double[] smaller = sumNormal > sumTumor ? tumor : normal;
            double ratio = sumNormal > sumTumor ? sumNormal / sumTumor : sumTumor / sumNormal;
            for (int i = 0; i < bins; i++)
            {
                smaller[i] = Math.Truncate(smaller[i] * ratio);
            }

            sumNormal = normal.Sum();
            sumTumor = tumor.Sum();
        }

        double total = sumNormal + sumTumor;
        double chiSquare = 0.0;
        int nonEmptyBins = 0;
        for (int i = 0; i < bins; i++)
        {
            double column = normal[i] + tumor[i];
            if (column <= 0.0)
            {
                continue;
            }

            nonEmptyBins++;
            double expectedNormal = column * sumNormal / total;
            double expectedTumor = column * sumTumor / total;
            chiSquare += (normal[i] - expectedNormal) * (normal[i] - expectedNormal) / expectedNormal;
            chiSquare += (tumor[i] - expectedTumor) * (tumor[i] - expectedTumor) / expectedTumor;
        }

        int degreesOfFreedom = nonEmptyBins - 1;
        double pValue = degreesOfFreedom == 0 || chiSquare == 0.0
            ? 1.0
            : StatisticsHelper.RegularizedGammaQ(degreesOfFreedom / 2.0, chiSquare / 2.0);

        return new MsiLocusResult(
            locus.LocusId, normalCoverage, tumorCoverage, true, difference,
            chiSquare, degreesOfFreedom, pValue, double.NaN, false);
    }

    private static double[] ToBins(IReadOnlyList<int> counts, int bins, out long coverage)
    {
        var values = new double[bins];
        coverage = 0;
        for (int i = 0; i < counts.Count; i++)
        {
            if (counts[i] < 0)
            {
                throw new ArgumentException("Read counts cannot be negative.", nameof(counts));
            }

            values[i] = counts[i];
            coverage += counts[i];
        }

        return values;
    }

    // MSIsensor HomoSite::DistanceBetweenTwo: (area under max − area under min) / area under max of the two
    // frequency distributions (trapezoids between adjacent bins, with a trailing zero).
    private static double MsiSensorDistributionDifference(
        double[] normal, long normalCoverage, double[] tumor, long tumorCoverage)
    {
        double areaMin = 0.0, areaMax = 0.0;
        double previousMin = 0.0, previousMax = 0.0;
        for (int i = 0; i <= normal.Length; i++)
        {
            double n = i < normal.Length ? normal[i] / normalCoverage : 0.0;
            double t = i < tumor.Length ? tumor[i] / tumorCoverage : 0.0;
            double min = Math.Min(n, t), max = Math.Max(n, t);
            if (i > 0)
            {
                areaMin += previousMin + min;
                areaMax += previousMax + max;
            }

            previousMin = min;
            previousMax = max;
        }

        return (areaMax - areaMin) / areaMax;
    }

    #endregion

}
