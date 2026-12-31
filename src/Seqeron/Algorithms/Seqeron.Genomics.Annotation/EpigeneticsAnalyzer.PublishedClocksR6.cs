// Further published epigenetic clocks of the biolearn 0.10.1 / pyaging 0.6.6 catalogues (audit R6-A5):
//   gestational / paediatric age (Bohlin 2017, Knight 2016, Lee 2019 x3, Mayne 2016), mortality / pace (Zhang 2017 score,
//   DunedinPoAm38, HRSInCHPhenoAge, Ying 2022 AdaptAge / CausAge / DamAge), mitotic and stochastic clocks (EpiTOC1, EpiTOC2,
//   MiAge, StocH / StocP / StocZ), DNAmClockCortical (Shireby 2020) and Zhang 2019 BLUP.
// Tables: Data/published_clock_coefficients_r6.csv, published_mitotic_clock_parameters.csv, zhang_blup_coefficients.csv.gz,
//   published_clock_reference_means_r6.csv, published_clock_r6_*_medians.csv; provenance, sha256, cross-checks and licences in
//   Data/published_clock_coefficients_r6.LICENSE.md. Oracles (B15.md F233-F235): biolearn 0.10.1 ModelGallery, pyaging 0.6.6,
//   the authors' R code (pred.R, PoAmProjector, CorticalClock.r, EpiMitClocks, meffonym miage).

using System.Globalization;
using System.IO.Compression;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

public static partial class EpigeneticsAnalyzer
{
    private const string PublishedClockR6CoefficientsResource = "Seqeron.Genomics.Annotation.Data.published_clock_coefficients_r6.csv";
    private const string PublishedClockR6ReferenceMeansResource = "Seqeron.Genomics.Annotation.Data.published_clock_reference_means_r6.csv";
    private const string MitoticClockParametersResource = "Seqeron.Genomics.Annotation.Data.published_mitotic_clock_parameters.csv";
    private const string ZhangBlupResource = "Seqeron.Genomics.Annotation.Data.zhang_blup_coefficients.csv.gz";
    private const string PublishedClockR6450kMediansResource = "Seqeron.Genomics.Annotation.Data.published_clock_r6_450k_medians.csv";
    private const string PublishedClockR6EpicMediansResource = "Seqeron.Genomics.Annotation.Data.published_clock_r6_epic_medians.csv";
    private const string PublishedClockR6b450kMediansResource = "Seqeron.Genomics.Annotation.Data.published_clock_r6b_450k_medians.csv";
    private const string PublishedClockR6bEpicMediansResource = "Seqeron.Genomics.Annotation.Data.published_clock_r6b_epic_medians.csv";

    private static readonly Lazy<IReadOnlyDictionary<string, PublishedLinearClock>> PublishedClockR6Tables =
        new(() => LoadPublishedClockTables(PublishedClockR6CoefficientsResource));

    private static readonly Lazy<IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>>> PublishedClockR6ReferenceMeans = new(() =>
    {
        var result = new Dictionary<string, Dictionary<string, double>>(StringComparer.Ordinal);
        foreach (string line in ReadEmbeddedLines(PublishedClockR6ReferenceMeansResource))
        {
            if (line.Length == 0 || line[0] == '#' || line.StartsWith("clock,", StringComparison.Ordinal))
                continue;
            string[] f = line.Split(',');
            if (!result.TryGetValue(f[0], out var table))
                result[f[0]] = table = new Dictionary<string, double>(StringComparer.Ordinal);
            table[f[1]] = double.Parse(f[2], CultureInfo.InvariantCulture);
        }

        return result.ToDictionary(kv => kv.Key, kv => (IReadOnlyDictionary<string, double>)kv.Value.AsReadOnly(), StringComparer.Ordinal).AsReadOnly();
    });

    private static readonly Lazy<IReadOnlyDictionary<string, double>> ExtendedClock450kMedians = new(() =>
    {
        var table = new Dictionary<string, double>(PublishedClock450kMediansTable.Value, StringComparer.Ordinal);
        foreach (var (cpg, median) in LoadClockMedians(PublishedClockR6450kMediansResource))
            table[cpg] = median;
        foreach (var (cpg, median) in LoadClockMedians(PublishedClockR6b450kMediansResource))
            table[cpg] = median;
        return table;
    });

    private static readonly Lazy<IReadOnlyDictionary<string, double>> ExtendedClockEpicMedians = new(() =>
    {
        var table = new Dictionary<string, double>(ExtendedClock450kMedians.Value, StringComparer.Ordinal);
        foreach (var (cpg, median) in PublishedClockEpicCompletedMediansTable.Value)
            table[cpg] = median;
        foreach (var (cpg, median) in LoadClockMedians(PublishedClockR6EpicMediansResource))
            table[cpg] = median;
        foreach (var (cpg, median) in LoadClockMedians(PublishedClockR6bEpicMediansResource))
            table[cpg] = median;
        return table;
    });

    /// <summary>
    /// Sesame blood-median reference vector for the CpGs of <b>every</b> embedded published clock (the 1,400 CpGs of
    /// <see cref="GetPublishedClockReferenceMedians"/> plus 5,889 CpGs of the clocks of <see cref="FurtherPublishedClock"/> and the mitotic
    /// clocks and 18,986 of AltumAge and GP-age; <c>Blood$median</c> of sesameData v1.17.1 <c>HM450.imputationDefault</c> / <c>EPIC.imputationDefault</c>, rounded to 3 decimals —
    /// biolearn's default imputation reference). For <see cref="ClockReferencePlatform.Epic"/> the CpGs that are on the 450K array only take their 450K median.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="platform"/> is not a defined value.</exception>
    public static IReadOnlyDictionary<string, double> GetExtendedClockReferenceMedians(ClockReferencePlatform platform) => platform switch
    {
        ClockReferencePlatform.Hm450 => ExtendedClock450kMedians.Value,
        ClockReferencePlatform.Epic => ExtendedClockEpicMedians.Value,
        _ => throw new ArgumentOutOfRangeException(nameof(platform), platform, "Unknown reference platform.")
    };

    /// <summary>The linear published clocks added by audit R6-A5 (see <see cref="CalculateFurtherClock"/> for the output of each).</summary>
    public enum FurtherPublishedClock
    {
        /// <summary>Bohlin 2017 (Genome Biol 17:207), cord blood gestational age in <b>days</b>: 277.2421 + Σ coef · β over 251 CpGs.</summary>
        Bohlin,
        /// <summary>Knight 2016 (Genome Biol 17:206), cord blood gestational age in weeks: 41.72579759 + Σ coef · β over 148 CpGs.</summary>
        Knight,
        /// <summary>Lee 2019 (Aging 11:4238) placental gestational age, "control" model (546 CpGs), weeks.</summary>
        LeeControl,
        /// <summary>Lee 2019 placental gestational age, "robust placental clock" (558 CpGs), weeks.</summary>
        LeeRobust,
        /// <summary>Lee 2019 placental gestational age, "refined robust placental clock" (395 CpGs), weeks.</summary>
        LeeRefinedRobust,
        /// <summary>Mayne 2016 (Epigenomics 9:279) placental gestational age: 24.99026 + Σ coef · β over 62 CpGs, weeks.</summary>
        Mayne,
        /// <summary>Zhang 2017 (Nat Commun 8:14617) DNAm mortality risk score: Σ coef · β over 10 CpGs (no intercept; dimensionless risk score).</summary>
        ZhangMortality,
        /// <summary>DunedinPoAm38 (Belsky 2020, eLife 9:e54870), pace of ageing in years per year: −0.0692980470852994 + Σ coef · β over 46 CpGs. Default reference = the authors' Dunedin model means.</summary>
        DunedinPoAm38,
        /// <summary>HRSInCHPhenoAge (Higgins-Chen 2022, Nat Aging 2:644): 52.833408 + Σ coef · β over 959 CpGs, years.</summary>
        HrsInChPhenoAge,
        /// <summary>Ying 2022 AdaptAge (bioRxiv 2022.10.07.511382): −511.9742762 + Σ coef · β over 999 CpGs (adaptive-CpG age, years).</summary>
        YingAdaptAge,
        /// <summary>Ying 2022 CausAge: 86.80816381 + Σ coef · β over 585 CpGs (causal-CpG age, years).</summary>
        YingCausAge,
        /// <summary>Ying 2022 DamAge: 543.4315887 + Σ coef · β over 1,089 CpGs (damaging-CpG age, years).</summary>
        YingDamAge,
        /// <summary>EpiTOC1 (Yang 2016, Genome Biol 17:205): the mean β over its 385 PRC2-target CpGs (a proxy of stem-cell divisions; see <see cref="ClockMissingCpGHandling.Skip"/>).</summary>
        EpiToc1,
        /// <summary>StocH (Tong 2024, Nat Aging 4:1773): 59.8015666314217 + Σ coef · β over 353 CpGs, years.</summary>
        StocH,
        /// <summary>StocP: 92.8310813279039 + Σ coef · β over 513 CpGs, years.</summary>
        StocP,
        /// <summary>StocZ: 64.8077188694894 + Σ coef · β over 514 CpGs (mortality-related stochastic clock, years).</summary>
        StocZ,
        /// <summary>DNAmClockCortical (Shireby 2020, Brain 143:3763): <see cref="HorvathAntiTransform"/>(0.577682570446177 + Σ coef · β) over 347 CpGs, cortex age in years. Default reference = the authors' cortical reference means.</summary>
        DnamClockCortical,
    }

    private static string ClockKey(FurtherPublishedClock clock) => clock switch
    {
        FurtherPublishedClock.Bohlin => "bohlin",
        FurtherPublishedClock.Knight => "knight",
        FurtherPublishedClock.LeeControl => "lee_control",
        FurtherPublishedClock.LeeRobust => "lee_robust",
        FurtherPublishedClock.LeeRefinedRobust => "lee_refined_robust",
        FurtherPublishedClock.Mayne => "mayne",
        FurtherPublishedClock.ZhangMortality => "zhang_mortality",
        FurtherPublishedClock.DunedinPoAm38 => "dunedinpoam38",
        FurtherPublishedClock.HrsInChPhenoAge => "hrsinch_phenoage",
        FurtherPublishedClock.YingAdaptAge => "ying_adaptage",
        FurtherPublishedClock.YingCausAge => "ying_causage",
        FurtherPublishedClock.YingDamAge => "ying_damage",
        FurtherPublishedClock.EpiToc1 => "epitoc1",
        FurtherPublishedClock.StocH => "stoch",
        FurtherPublishedClock.StocP => "stocp",
        FurtherPublishedClock.StocZ => "stocz",
        FurtherPublishedClock.DnamClockCortical => "dnamclockcortical",
        _ => throw new ArgumentOutOfRangeException(nameof(clock), clock, "Unknown clock."),
    };

    /// <summary>The CpG coefficients of a <see cref="FurtherPublishedClock"/> (without the intercept).</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="clock"/> is not a defined value.</exception>
    public static IReadOnlyDictionary<string, double> GetFurtherClockCoefficients(FurtherPublishedClock clock) =>
        PublishedClockR6Tables.Value[ClockKey(clock)].Coefficients;

    /// <summary>The intercept of a <see cref="FurtherPublishedClock"/> (0 where the model has none).</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="clock"/> is not a defined value.</exception>
    public static double GetFurtherClockIntercept(FurtherPublishedClock clock) => PublishedClockR6Tables.Value[ClockKey(clock)].Intercept;

    private static IReadOnlyDictionary<string, double> DefaultFurtherClockReference(string key, ClockReferencePlatform platform) =>
        PublishedClockR6ReferenceMeans.Value.TryGetValue(key, out var own) ? own : GetExtendedClockReferenceMedians(platform);

    /// <summary>
    /// Estimates a <see cref="FurtherPublishedClock"/> from β-values: Σ coef_i · β_i + intercept (the unit is in the enum documentation),
    /// followed by <see cref="HorvathAntiTransform"/> for <see cref="FurtherPublishedClock.DnamClockCortical"/>.
    /// </summary>
    /// <remarks>
    /// Missing (absent or NaN) clock CpGs are imputed by default with the Sesame blood medians
    /// (<see cref="GetExtendedClockReferenceMedians"/>, biolearn's default), except for DunedinPoAm38 and DNAmClockCortical whose
    /// default is the reference shipped with the authors' tool (the Dunedin model means of <c>PoAmProjector</c>, the cortical
    /// reference betas of <c>CorticalClock.r</c>). For <see cref="FurtherPublishedClock.EpiToc1"/>,
    /// <see cref="ClockMissingCpGHandling.Skip"/> averages the CpGs that have a value, as the authors' <c>epiTOC1</c> does
    /// (<c>colMeans(na.rm = TRUE)</c>); for the other clocks Skip is the partial sum (β = 0).
    /// </remarks>
    /// <param name="clock">The clock.</param>
    /// <param name="methylationAtClockCpGs">β-values (0..1) keyed by CpG identifier.</param>
    /// <param name="missingHandling">Treatment of missing clock CpGs.</param>
    /// <param name="referenceMeans">Reference β per CpG for imputation (overrides the default).</param>
    /// <param name="referencePlatform">Array platform selecting the default Sesame reference.</param>
    /// <exception cref="ArgumentException">A clock CpG is missing and cannot be resolved.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="clock"/> is not a defined value.</exception>
    public static double CalculateFurtherClock(
        FurtherPublishedClock clock,
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450)
    {
        string key = ClockKey(clock);
        var table = PublishedClockR6Tables.Value[key];
        if (clock == FurtherPublishedClock.EpiToc1 && missingHandling == ClockMissingCpGHandling.Skip)
        {
            ArgumentNullException.ThrowIfNull(methylationAtClockCpGs);
            var present = table.Coefficients.Keys
                .Where(c => methylationAtClockCpGs.TryGetValue(c, out double b) && !double.IsNaN(b))
                .Select(c => methylationAtClockCpGs[c]).ToArray();
            return present.Length == 0 ? double.NaN : NumPyReductions.Mean(present);
        }

        double linear = ClockLinearPredictor(
            methylationAtClockCpGs, table.Coefficients, table.Intercept, missingHandling,
            referenceMeans ?? DefaultFurtherClockReference(key, referencePlatform));
        return clock == FurtherPublishedClock.DnamClockCortical ? HorvathAntiTransform(linear) : linear;
    }

    #region Mitotic clocks (EpiTOC2, MiAge)

    private sealed record MitoticParameters(
        IReadOnlyList<(string Cpg, double Delta, double Beta0)> EpiToc2,
        IReadOnlyList<(string Cpg, double B, double C, double D)> MiAge);

    private static readonly Lazy<MitoticParameters> MitoticTables = new(() =>
    {
        var e = new List<(string, double, double)>();
        var m = new List<(string, double, double, double)>();
        foreach (string line in ReadEmbeddedLines(MitoticClockParametersResource))
        {
            if (line.Length == 0 || line[0] == '#' || line.StartsWith("clock,", StringComparison.Ordinal))
                continue;
            string[] f = line.Split(',');
            double P(int i) => double.Parse(f[i], CultureInfo.InvariantCulture);
            if (f[0] == "epitoc2") e.Add((f[1], P(2), P(3)));
            else m.Add((f[1], P(2), P(3), P(4)));
        }

        return new MitoticParameters(e, m);
    });

    /// <summary>The 163 EpiTOC2 CpGs with the estimated de novo methylation rate δ per cell division and the initial methylation β0 (Teschendorff 2020, Genome Med 12:56).</summary>
    public static IReadOnlyList<(string Cpg, double Delta, double Beta0)> EpiToc2Parameters => MitoticTables.Value.EpiToc2;

    /// <summary>The 268 MiAge CpGs with b (fidelity of methylation maintenance), c = a / (1 − b) and d = E(X₁) − c (Youn &amp; Wang 2018, Epigenetics 13:192).</summary>
    public static IReadOnlyList<(string Cpg, double B, double C, double D)> MiAgeParameters => MitoticTables.Value.MiAge;

    private static IReadOnlyDictionary<string, double> CompleteMitoticProfile(
        IReadOnlyDictionary<string, double> methylation,
        IEnumerable<string> cpgs,
        ClockMissingCpGHandling missingHandling,
        IReadOnlyDictionary<string, double>? referenceMeans,
        ClockReferencePlatform platform)
    {
        ArgumentNullException.ThrowIfNull(methylation);
        if (!Enum.IsDefined(missingHandling))
            throw new ArgumentOutOfRangeException(nameof(missingHandling), missingHandling, "Unknown missing-CpG handling.");
        var reference = referenceMeans ?? GetExtendedClockReferenceMedians(platform);
        var values = new Dictionary<string, double>(StringComparer.Ordinal);
        List<string>? unresolved = null;
        foreach (string cpg in cpgs)
        {
            if (methylation.TryGetValue(cpg, out double beta) && !double.IsNaN(beta))
                values[cpg] = beta;
            else if (missingHandling == ClockMissingCpGHandling.ImputeReferenceMeans && reference.TryGetValue(cpg, out beta))
                values[cpg] = beta;
            else if (missingHandling != ClockMissingCpGHandling.Skip)
                (unresolved ??= []).Add(cpg);
        }

        if (unresolved is not null)
            throw new ArgumentException(
                $"{unresolved.Count} clock CpGs have no methylation value" +
                (missingHandling == ClockMissingCpGHandling.Throw ? "" : " and no reference mean") + ", e.g. " +
                string.Join(", ", unresolved.Take(5)) + ".", nameof(methylation));
        return values;
    }

    /// <summary>
    /// <b>EpiTOC2</b> total number of stem-cell divisions (Teschendorff 2020, Genome Med 12:56):
    /// TNSC = 2 · mean over the CpGs of (β − β0) / (δ · (1 − β0)) with the 163 (δ, β0) pairs of the authors' package
    /// (<c>EpiMitClocks::epiTOC2</c>).
    /// </summary>
    /// <remarks>
    /// Missing CpGs: ImputeReferenceMeans (default, as biolearn's gallery) replaces them with the Sesame medians, Throw rejects, and Skip
    /// averages over the CpGs that have a value, exactly the authors' <c>colMeans(..., na.rm = TRUE)</c>. Equals biolearn
    /// <c>EpiTOC2Model</c> when no value is missing.
    /// </remarks>
    /// <param name="methylationAtClockCpGs">β-values keyed by CpG identifier.</param>
    /// <param name="missingHandling">Treatment of missing CpGs.</param>
    /// <param name="referenceMeans">Reference β per CpG for imputation.</param>
    /// <param name="referencePlatform">Array platform selecting the default Sesame reference.</param>
    /// <returns>The TNSC (NaN when no CpG has a value).</returns>
    /// <exception cref="ArgumentException">A CpG is missing and cannot be resolved.</exception>
    public static double CalculateEpiToc2(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450)
    {
        var parameters = MitoticTables.Value.EpiToc2;
        var values = CompleteMitoticProfile(methylationAtClockCpGs, parameters.Select(p => p.Cpg), missingHandling, referenceMeans, referencePlatform);
        var terms = parameters.Where(p => values.ContainsKey(p.Cpg))
            .Select(p => (values[p.Cpg] - p.Beta0) / (p.Delta * (1.0 - p.Beta0))).ToArray();
        return terms.Length == 0 ? double.NaN : 2.0 * NumPyReductions.Mean(terms);
    }

    /// <summary>
    /// <b>MiAge</b> mitotic age, the number of cell divisions (Youn &amp; Wang 2018, Epigenetics 13:192): the n in [10, 10000] that
    /// minimises Σᵢ (cᵢ + bᵢ^(n−1) · dᵢ − βᵢ)² over the 268 CpGs (the authors' <c>optim</c> with several starting points; here a grid of
    /// 10 cell divisions followed by Brent's method in the best cell, to 1e-8).
    /// </summary>
    /// <remarks>
    /// Missing CpGs: ImputeReferenceMeans (default, as biolearn's gallery) replaces them with the Sesame medians, Throw rejects, and Skip
    /// leaves them out of the sum of squares (the authors' <c>na.rm = TRUE</c>, pyaging).
    /// </remarks>
    /// <param name="methylationAtClockCpGs">β-values keyed by CpG identifier.</param>
    /// <param name="missingHandling">Treatment of missing CpGs.</param>
    /// <param name="referenceMeans">Reference β per CpG for imputation.</param>
    /// <param name="referencePlatform">Array platform selecting the default Sesame reference.</param>
    /// <returns>Mitotic age (cell divisions); NaN when no CpG has a value.</returns>
    /// <exception cref="ArgumentException">A CpG is missing and cannot be resolved.</exception>
    public static double CalculateMiAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450)
    {
        const double MinAge = 10, MaxAge = 10000, Step = 10;
        var parameters = MitoticTables.Value.MiAge;
        var values = CompleteMitoticProfile(methylationAtClockCpGs, parameters.Select(p => p.Cpg), missingHandling, referenceMeans, referencePlatform);
        var used = parameters.Where(p => values.ContainsKey(p.Cpg)).Select(p => (p.B, p.C, p.D, Beta: values[p.Cpg])).ToArray();
        if (used.Length == 0)
            return double.NaN;

        double Objective(double n)
        {
            double sum = 0;
            foreach (var (b, c, d, beta) in used)
            {
                double e = c + Math.Pow(b, n - 1) * d - beta;
                sum += e * e;
            }

            return sum;
        }

        double bestAge = MinAge, bestValue = Objective(MinAge);
        for (double n = MinAge + Step; n <= MaxAge; n += Step)
        {
            double v = Objective(n);
            if (v < bestValue)
            {
                bestValue = v;
                bestAge = n;
            }
        }

        double refined = StatisticsHelper.MinimizeBrentR(Objective, Math.Max(MinAge, bestAge - Step), Math.Min(MaxAge, bestAge + Step), 1e-8);
        return Objective(refined) <= bestValue ? refined : bestAge;
    }

    #endregion

    #region Zhang 2019 BLUP

    private static readonly Lazy<PublishedLinearClock> ZhangBlupTable = new(() =>
    {
        var coefficients = new Dictionary<string, double>(320000, StringComparer.Ordinal);
        double intercept = 0;
        foreach (string line in ReadEmbeddedLines(ZhangBlupResource, gzip: true))
        {
            if (line.Length == 0 || line[0] == '#')
                continue;
            int comma = line.IndexOf(',');
            double value = double.Parse(line.AsSpan(comma + 1), CultureInfo.InvariantCulture);
            if (line.AsSpan(0, comma).SequenceEqual(InterceptTerm))
                intercept = value;
            else
                coefficients.Add(line[..comma], value);
        }

        return new PublishedLinearClock(intercept, coefficients.AsReadOnly());
    });

    /// <summary>The 319,607 CpG coefficients of the Zhang (2019) BLUP age predictor (Genome Med 11:54; the authors' <c>blup.coef</c>, CC BY 4.0).</summary>
    public static IReadOnlyDictionary<string, double> ZhangBlupCoefficients => ZhangBlupTable.Value.Coefficients;

    /// <summary>Intercept of the Zhang (2019) BLUP predictor (91.15396).</summary>
    public static double ZhangBlupIntercept => ZhangBlupTable.Value.Intercept;

    /// <summary>
    /// DNAm age of a cohort by the <b>Zhang et al. (2019)</b> BLUP predictor (319,607 CpGs), the authors' <c>pred.R</c> with <c>blup.coef</c>:
    /// the same procedure as <see cref="CalculateZhangElasticNetAges"/> (probe-mean imputation, per-sample standardisation over all
    /// CpGs) with 91.15396 + Σ coef · z.
    /// </summary>
    /// <param name="samples">One CpG → β map per sample (at least one), each over the whole array.</param>
    /// <param name="missingHandling"><see cref="ClockMissingCpGHandling.Skip"/> (default, the authors' script) or <see cref="ClockMissingCpGHandling.Throw"/>.</param>
    /// <returns>One age per sample; NaN for a sample whose standard deviation is 0.</returns>
    /// <exception cref="ArgumentException">See <see cref="CalculateZhangElasticNetAges"/>.</exception>
    public static IReadOnlyList<double> CalculateZhangBlupAges(
        IReadOnlyList<IReadOnlyDictionary<string, double>> samples,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.Skip) =>
        ZhangCohortPredictor(ZhangBlupTable.Value, samples, missingHandling);

    #endregion

    #region DunedinPoAm38 (PoAmProjector)

    /// <summary>
    /// <b>DunedinPoAm38</b> pace of ageing of a cohort as the authors' <c>PoAmProjector</c> (Belsky 2020, eLife 9:e54870; R package
    /// <c>danbelsky/DunedinPoAm38</c>, GPL-2): fewer than <paramref name="proportionOfProbesRequired"/> of the 46 probes present in the data
    /// gives NaN for all samples; a sample with too many missing probes gives NaN; a probe missing in fewer samples than the proportion is
    /// set to the cohort mean, in more samples to the Dunedin model mean for all samples; score = −0.0692980470852994 + Σ weight · β.
    /// There is no quantile normalisation (unlike <see cref="CalculateDunedinPace(IReadOnlyList{IReadOnlyDictionary{string,double}},double)"/>).
    /// </summary>
    /// <param name="samples">One probe → β map per sample (at least one); a probe key present in any sample counts as a row of the matrix.</param>
    /// <param name="proportionOfProbesRequired">Required proportion (0, 1], default 0.8.</param>
    /// <returns>One score per sample (NaN = NA).</returns>
    /// <exception cref="ArgumentException"><paramref name="samples"/> is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="proportionOfProbesRequired"/> is not in (0, 1].</exception>
    public static IReadOnlyList<double> CalculateDunedinPoAm38(
        IReadOnlyList<IReadOnlyDictionary<string, double>> samples,
        double proportionOfProbesRequired = 0.8)
    {
        ArgumentNullException.ThrowIfNull(samples);
        if (samples.Count == 0)
            throw new ArgumentException("At least one sample is required.", nameof(samples));
        if (!(proportionOfProbesRequired > 0 && proportionOfProbesRequired <= 1))
            throw new ArgumentOutOfRangeException(nameof(proportionOfProbesRequired), proportionOfProbesRequired, "Must be in (0, 1].");
        foreach (var sample in samples)
            ArgumentNullException.ThrowIfNull(sample);

        var table = PublishedClockR6Tables.Value["dunedinpoam38"];
        var means = PublishedClockR6ReferenceMeans.Value["dunedinpoam38"];
        string[] probes = table.Coefficients.Keys.ToArray();
        var scores = Enumerable.Repeat(double.NaN, samples.Count).ToArray();

        double overlap = probes.Count(p => samples.Any(s => s.ContainsKey(p))) / (double)probes.Length;
        if (overlap < proportionOfProbesRequired)
            return scores;

        double Value(int sample, string probe) => samples[sample].TryGetValue(probe, out double b) ? b : double.NaN;
        var kept = Enumerable.Range(0, samples.Count)
            .Where(s => !(1.0 - probes.Count(p => double.IsNaN(Value(s, p))) / (double)probes.Length < proportionOfProbesRequired))
            .ToList();
        if (kept.Count == 0)
            return scores;

        foreach (int s in kept)
            scores[s] = table.Intercept;
        foreach (string probe in probes)
        {
            double present = kept.Count(s => !double.IsNaN(Value(s, probe))) / (double)kept.Count;
            double fill = double.NaN;
            if (present < 1 && present >= proportionOfProbesRequired)
                fill = kept.Where(s => !double.IsNaN(Value(s, probe))).Select(s => Value(s, probe)).Average();
            bool replaceAll = present < proportionOfProbesRequired;
            foreach (int s in kept)
            {
                double beta = replaceAll ? means[probe] : Value(s, probe);
                if (double.IsNaN(beta))
                    beta = fill;
                scores[s] += table.Coefficients[probe] * beta;
            }
        }

        return scores;
    }

    #endregion
}
