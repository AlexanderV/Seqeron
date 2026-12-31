// Further published epigenetic clocks with embedded coefficient tables (audit R5-A7):
//   Hannum 2013, Weidner 2014, Vidal-Bralo 2016, Lin 2016, PedBE (McEwen 2019), DNAm telomere length (Lu 2019),
//   Zhang 2019 elastic net, GrimAge (Lu 2019) / GrimAge2 (Lu 2022) and DunedinPACE (Belsky 2022).
// Tables: Data/published_clock_coefficients.csv, Data/grimage_coefficients.csv, Data/dunedinpace_*.csv(.gz); provenance, sha256,
//   cross-checks and licences in Data/published_clock_coefficients.LICENSE.md.
// Reference implementations used as oracles (see B15.md F182-F184): biolearn 0.10.1, pyaging 0.6.6, the authors' pred.R of Zhang 2019,
//   the official DunedinPACE R package (PACEProjector, preprocessCore 1.68.0 built from source).

using System.Globalization;
using System.IO.Compression;

namespace Seqeron.Genomics.Annotation;

public static partial class EpigeneticsAnalyzer
{
    #region Embedded tables

    private const string PublishedClockCoefficientsResource = "Seqeron.Genomics.Annotation.Data.published_clock_coefficients.csv";
    private const string PublishedClock450kMediansResource = "Seqeron.Genomics.Annotation.Data.published_clock_450k_medians.csv";
    private const string PublishedClockEpicMediansResource = "Seqeron.Genomics.Annotation.Data.published_clock_epic_medians.csv";
    private const string GrimAgeCoefficientsResource = "Seqeron.Genomics.Annotation.Data.grimage_coefficients.csv";
    private const string DunedinPaceModelResource = "Seqeron.Genomics.Annotation.Data.dunedinpace_model.csv";
    private const string DunedinPaceGoldResource = "Seqeron.Genomics.Annotation.Data.dunedinpace_gold_standard_means.csv.gz";

    private const string InterceptTerm = "(Intercept)";

    private sealed record PublishedLinearClock(double Intercept, IReadOnlyDictionary<string, double> Coefficients);

    private static readonly Lazy<IReadOnlyDictionary<string, PublishedLinearClock>> PublishedClockTables =
        new(() => LoadPublishedClockTables(PublishedClockCoefficientsResource));

    private static readonly Lazy<IReadOnlyDictionary<string, double>> PublishedClock450kMediansTable =
        new(() => LoadClockMedians(PublishedClock450kMediansResource));

    private static readonly Lazy<IReadOnlyDictionary<string, double>> PublishedClockEpicCompletedMediansTable =
        new(() =>
        {
            var table = new Dictionary<string, double>(PublishedClock450kMediansTable.Value, StringComparer.Ordinal);
            foreach (var (cpg, median) in LoadClockMedians(PublishedClockEpicMediansResource))
                table[cpg] = median;
            return table;
        });

    private static IReadOnlyDictionary<string, PublishedLinearClock> LoadPublishedClockTables(string resource)
    {
        var tables = new Dictionary<string, (double Intercept, Dictionary<string, double> Coefficients)>(StringComparer.Ordinal);
        foreach (string line in ReadEmbeddedLines(resource))
        {
            if (line.Length == 0 || line[0] == '#' || line.StartsWith("clock,", StringComparison.Ordinal))
                continue;
            string[] fields = line.Split(',');
            if (!tables.TryGetValue(fields[0], out var table))
                tables[fields[0]] = table = (0.0, new Dictionary<string, double>(StringComparer.Ordinal));
            double value = double.Parse(fields[2], CultureInfo.InvariantCulture);
            if (fields[1] == InterceptTerm)
                tables[fields[0]] = (value, table.Coefficients);
            else
                table.Coefficients.Add(fields[1], value);
        }

        return tables.ToDictionary(
            kv => kv.Key,
            kv => new PublishedLinearClock(kv.Value.Intercept, kv.Value.Coefficients.AsReadOnly()),
            StringComparer.Ordinal).AsReadOnly();
    }

    private static IEnumerable<string> ReadEmbeddedLines(string resourceName, bool gzip = false)
    {
        Stream stream = gzip ? EmbeddedResource.OpenGzip(typeof(EpigeneticsAnalyzer), resourceName) : EmbeddedResource.Open(typeof(EpigeneticsAnalyzer), resourceName);
        using (stream)
        using (var reader = new StreamReader(stream))
        {
            while (reader.ReadLine() is { } line)
                yield return line;
        }
    }

    /// <summary>
    /// Sesame blood-median reference vector for the CpGs of the further published clocks of this file (Hannum, Weidner,
    /// Vidal-Bralo, Lin, PedBE, DNAmTL, GrimAge V1/V2; 1,400 CpGs): <c>Blood$median</c> of sesameData v1.17.1
    /// <c>HM450.imputationDefault</c> / <c>EPIC.imputationDefault</c>, rounded to 3 decimals — the default imputation
    /// reference of biolearn for every one of these clocks. For <see cref="ClockReferencePlatform.Epic"/> the 9 CpGs that
    /// are on the 450K array only take their 450K median (as <see cref="GetClockReferenceMedians"/>).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="platform"/> is not a defined value.</exception>
    public static IReadOnlyDictionary<string, double> GetPublishedClockReferenceMedians(ClockReferencePlatform platform) => platform switch
    {
        ClockReferencePlatform.Hm450 => PublishedClock450kMediansTable.Value,
        ClockReferencePlatform.Epic => PublishedClockEpicCompletedMediansTable.Value,
        _ => throw new ArgumentOutOfRangeException(nameof(platform), platform, "Unknown reference platform.")
    };

    #endregion

    #region Published linear clocks

    /// <summary>Intercept of the Hannum (2013) clock: Supplementary Table S3 lists 71 coefficients and no intercept.</summary>
    public const double HannumIntercept = 0.0;

    /// <summary>Intercept of the Weidner (2014) 3-CpG model: age = 38.0 − 26.4 α − 23.7 β + 164.7 γ.</summary>
    public const double WeidnerIntercept = 38.0;

    /// <summary>Intercept of the Vidal-Bralo (2016) 8-CpG model (Table 2).</summary>
    public const double VidalBraloIntercept = 84.7;

    /// <summary>Intercept of the Lin (2016) 99-CpG model.</summary>
    public const double LinIntercept = 12.2169841;

    /// <summary>Intercept of the PedBE (McEwen 2019) clock, from the authors' <c>datcoefInteresting94.csv</c> (not the rounded −2.1).</summary>
    public const double PedBeIntercept = -2.09734933574694;

    /// <summary>Intercept of the DNAm telomere-length estimator (Lu 2019), in kilobases.</summary>
    public const double DnamTelomereLengthIntercept = 7.924780053;

    /// <summary>Intercept of the Zhang (2019) elastic-net predictor (authors' <c>en.coef</c>).</summary>
    public const double ZhangElasticNetIntercept = 65.79295;

    /// <summary>The 71 CpG coefficients of the Hannum (2013) blood clock (Mol Cell 49:359, Supplementary Table S3, sheet Model_PrimaryData).</summary>
    public static IReadOnlyDictionary<string, double> HannumCoefficients => PublishedClockTables.Value["hannum"].Coefficients;

    /// <summary>The 3 CpG coefficients of the Weidner (2014) model (Genome Biol 15:R24); the third is the array probe cg17861230 (see <see cref="CalculateWeidnerAge"/>).</summary>
    public static IReadOnlyDictionary<string, double> WeidnerCoefficients => PublishedClockTables.Value["weidner"].Coefficients;

    /// <summary>The 8 CpG coefficients of the Vidal-Bralo (2016) model (Front Genet 7:126, Table 2).</summary>
    public static IReadOnlyDictionary<string, double> VidalBraloCoefficients => PublishedClockTables.Value["vidal_bralo"].Coefficients;

    /// <summary>The 99 CpG coefficients of the Lin (2016) model (Aging 8:394, Supplementary Table 1).</summary>
    public static IReadOnlyDictionary<string, double> LinCoefficients => PublishedClockTables.Value["lin"].Coefficients;

    /// <summary>The 94 CpG coefficients of the PedBE clock (McEwen 2019).</summary>
    public static IReadOnlyDictionary<string, double> PedBeCoefficients => PublishedClockTables.Value["pedbe"].Coefficients;

    /// <summary>The 140 CpG coefficients of the DNAm telomere-length estimator DNAmTL (Lu 2019, Aging 11:5895).</summary>
    public static IReadOnlyDictionary<string, double> DnamTelomereLengthCoefficients => PublishedClockTables.Value["dnamtl"].Coefficients;

    /// <summary>The 514 CpG coefficients of the Zhang (2019) elastic-net age predictor (Genome Med 11:54).</summary>
    public static IReadOnlyDictionary<string, double> ZhangElasticNetCoefficients => PublishedClockTables.Value["zhang_en"].Coefficients;

    private static double PublishedLinearPredictor(
        string clock,
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling,
        IReadOnlyDictionary<string, double>? referenceMeans,
        ClockReferencePlatform referencePlatform)
    {
        var table = PublishedClockTables.Value[clock];
        return ClockLinearPredictor(
            methylationAtClockCpGs, table.Coefficients, table.Intercept, missingHandling,
            referenceMeans ?? GetPublishedClockReferenceMedians(referencePlatform));
    }

    /// <summary>
    /// DNAm age of the <b>Hannum et al. (2013)</b> 71-CpG blood clock: age = Σ coef_i · β_i (Mol Cell 49:359,
    /// Supplementary Table S3, sheet <c>Model_PrimaryData</c>; no intercept, no age transform).
    /// </summary>
    /// <remarks>
    /// Missing (absent or NaN) clock CpGs: by default imputed with the Sesame blood medians
    /// (<see cref="GetPublishedClockReferenceMedians"/>), as biolearn does; see <see cref="ClockMissingCpGHandling"/> for the other options.
    /// </remarks>
    /// <param name="methylationAtClockCpGs">β-values (0..1) keyed by CpG identifier.</param>
    /// <param name="missingHandling">Treatment of missing clock CpGs.</param>
    /// <param name="referenceMeans">Reference mean β per CpG for imputation (default: Sesame medians of <paramref name="referencePlatform"/>).</param>
    /// <param name="referencePlatform">Array platform selecting the default reference.</param>
    /// <returns>Estimated age in years.</returns>
    public static double CalculateHannumAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450) =>
        PublishedLinearPredictor("hannum", methylationAtClockCpGs, missingHandling, referenceMeans, referencePlatform);

    /// <summary>
    /// DNAm age of the <b>Weidner et al. (2014)</b> 3-CpG model: age = 38.0 − 26.4·β(cg02228185) − 23.7·β(cg25809905) + 164.7·β(cg17861230)
    /// (Genome Biol 15:R24, Results).
    /// </summary>
    /// <remarks>
    /// The published equation was fitted on <b>pyrosequencing</b> β-values; its third site (γ) is a CpG
    /// <i>upstream</i> of the array probe cg17861230 that correlated better with age. Using the array probe, as every
    /// array implementation (biolearn, pyaging) does, is an approximation of the assay and not the published measurement.
    /// Missing CpGs: see <see cref="CalculateHannumAge"/>.
    /// </remarks>
    /// <inheritdoc cref="CalculateHannumAge" path="/param"/>
    public static double CalculateWeidnerAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450) =>
        PublishedLinearPredictor("weidner", methylationAtClockCpGs, missingHandling, referenceMeans, referencePlatform);

    /// <summary>
    /// DNAm age of the <b>Vidal-Bralo et al. (2016)</b> 8-CpG blood model: age = 84.7 + Σ B_i · β_i (Front Genet 7:126, Table 2,
    /// multiple linear regression calibrated on the training set; no transform). Missing CpGs: see <see cref="CalculateHannumAge"/>.
    /// </summary>
    /// <inheritdoc cref="CalculateHannumAge" path="/param"/>
    public static double CalculateVidalBraloAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450) =>
        PublishedLinearPredictor("vidal_bralo", methylationAtClockCpGs, missingHandling, referenceMeans, referencePlatform);

    /// <summary>
    /// DNAm age of the <b>Lin et al. (2016)</b> 99-CpG blood model: age = 12.2169841 + Σ coef_i · β_i (Aging 8:394, Supplementary
    /// Table 1; no transform). Missing CpGs: see <see cref="CalculateHannumAge"/>.
    /// </summary>
    /// <inheritdoc cref="CalculateHannumAge" path="/param"/>
    public static double CalculateLinAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450) =>
        PublishedLinearPredictor("lin", methylationAtClockCpGs, missingHandling, referenceMeans, referencePlatform);

    /// <summary>
    /// DNAm age of the <b>PedBE</b> pediatric buccal clock (McEwen et al. 2019, PNAS): age =
    /// <see cref="HorvathAntiTransform"/>(<see cref="PedBeIntercept"/> + Σ coef_i · β_i) over 94 CpGs, adult.age = 20
    /// (the authors' <c>PedBE.Md</c> script). The intercept is the full-precision value of <c>datcoefInteresting94.csv</c>,
    /// not the rounded −2.1 that biolearn applies (a shift of 21 · 0.00265 · exp(x) years for a negative predictor, about 0.01 years on the oracle profiles). Missing CpGs: see <see cref="CalculateHannumAge"/>.
    /// </summary>
    /// <inheritdoc cref="CalculateHannumAge" path="/param"/>
    public static double CalculatePedBeAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450) =>
        HorvathAntiTransform(PublishedLinearPredictor("pedbe", methylationAtClockCpGs, missingHandling, referenceMeans, referencePlatform));

    /// <summary>
    /// <b>DNAm telomere length</b> (DNAmTL, Lu et al. 2019, Aging 11:5895): 7.924780053 + Σ coef_i · β_i over 140 CpGs, in kilobases
    /// (no transform). Missing CpGs: see <see cref="CalculateHannumAge"/>.
    /// </summary>
    /// <inheritdoc cref="CalculateHannumAge" path="/param"/>
    public static double CalculateDnamTelomereLength(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450) =>
        PublishedLinearPredictor("dnamtl", methylationAtClockCpGs, missingHandling, referenceMeans, referencePlatform);

    #endregion

    #region Zhang 2019 elastic net

    /// <summary>
    /// DNAm age of one sample by the <b>Zhang et al. (2019)</b> elastic-net predictor (<see cref="CalculateZhangElasticNetAges"/> with one sample).
    /// </summary>
    /// <param name="arrayProfile">The β-values of the <b>whole array</b> (CpG → β); NaN marks a missing value.</param>
    /// <param name="missingHandling"><see cref="ClockMissingCpGHandling.Skip"/> (default, the authors' script) or <see cref="ClockMissingCpGHandling.Throw"/>.</param>
    /// <returns>Estimated age in years.</returns>
    /// <exception cref="ArgumentException">See <see cref="CalculateZhangElasticNetAges"/>.</exception>
    public static double CalculateZhangElasticNetAge(
        IReadOnlyDictionary<string, double> arrayProfile,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.Skip)
    {
        ArgumentNullException.ThrowIfNull(arrayProfile);
        return CalculateZhangElasticNetAges([arrayProfile], missingHandling)[0];
    }

    /// <summary>
    /// DNAm age of a cohort by the <b>Zhang et al. (2019)</b> elastic-net predictor (Genome Med 11:54), exactly the authors' <c>pred.R</c>.
    /// </summary>
    /// <remarks>
    /// Steps of <c>pred.R</c>: (1) a missing β (NaN or absent) takes the mean of that CpG over the samples that have it, and a CpG
    /// missing in every sample is dropped; (2) each sample is <b>standardised over all its CpGs</b> (<c>scale</c>: minus the mean, divided by
    /// the sample standard deviation with n − 1); (3) age = 65.79295 + Σ coef_i · z_i over the 514 elastic-net CpGs found in the data.
    /// The standardisation uses every probe of the profile, so the result depends on the array content: pass the whole array
    /// (450K / EPIC), not only the 514 clock CpGs (a profile of only the clock CpGs gives a different, non-published number).
    /// A clock CpG that is not in the data is skipped (the script's <c>intersect</c>; a partial sum) unless
    /// <see cref="ClockMissingCpGHandling.Throw"/> is requested; <see cref="ClockMissingCpGHandling.ImputeReferenceMeans"/> is not
    /// defined for this clock (the reference tool has no such step) and is rejected.
    /// </remarks>
    /// <param name="samples">One CpG → β map per sample (at least one), each over the whole array.</param>
    /// <param name="missingHandling"><see cref="ClockMissingCpGHandling.Skip"/> or <see cref="ClockMissingCpGHandling.Throw"/>.</param>
    /// <returns>One age per sample in input order; NaN for a sample whose standardised profile is undefined (standard deviation 0).</returns>
    /// <exception cref="ArgumentException"><paramref name="samples"/> is empty, a value is infinite, fewer than two CpGs remain,
    /// <paramref name="missingHandling"/> is ImputeReferenceMeans, or Throw is requested and a clock CpG is missing.</exception>
    public static IReadOnlyList<double> CalculateZhangElasticNetAges(
        IReadOnlyList<IReadOnlyDictionary<string, double>> samples,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.Skip) =>
        ZhangCohortPredictor(PublishedClockTables.Value["zhang_en"], samples, missingHandling);

    // pred.R of Zhang 2019 for a coefficient table (elastic net: 514 CpGs; BLUP: 319,607 CpGs).
    private static IReadOnlyList<double> ZhangCohortPredictor(
        PublishedLinearClock table,
        IReadOnlyList<IReadOnlyDictionary<string, double>> samples,
        ClockMissingCpGHandling missingHandling)
    {
        ArgumentNullException.ThrowIfNull(samples);
        if (samples.Count == 0)
            throw new ArgumentException("At least one sample is required.", nameof(samples));
        if (missingHandling is not (ClockMissingCpGHandling.Skip or ClockMissingCpGHandling.Throw))
            throw new ArgumentException(
                "The Zhang elastic net has no reference-mean imputation; use Skip (the authors' script) or Throw.", nameof(missingHandling));
        foreach (var sample in samples)
            ArgumentNullException.ThrowIfNull(sample);

        // CpGs in first-seen order over the samples (R: the columns of the matrix).
        var column = new Dictionary<string, int>(StringComparer.Ordinal);
        var probes = new List<string>();
        foreach (var sample in samples)
        {
            foreach (var cpg in sample.Keys)
            {
                if (column.TryAdd(cpg, probes.Count))
                    probes.Add(cpg);
            }
        }

        // pred.R: replace NA by the probe mean over the individuals that have it; drop a probe that is NA in all.
        var kept = new List<int>(probes.Count);
        var cohortMean = new double[probes.Count];
        for (int p = 0; p < probes.Count; p++)
        {
            double sum = 0;
            int n = 0;
            foreach (var sample in samples)
            {
                if (sample.TryGetValue(probes[p], out double beta) && !double.IsNaN(beta))
                {
                    if (double.IsInfinity(beta))
                        throw new ArgumentException($"Methylation value of {probes[p]} is infinite.", nameof(samples));
                    sum += beta;
                    n++;
                }
            }

            if (n > 0)
            {
                cohortMean[p] = sum / n;
                kept.Add(p);
            }
        }

        if (kept.Count < 2)
            throw new ArgumentException("At least two CpGs with a value are required to standardise a profile.", nameof(samples));

        var clockColumns = new List<(int Position, double Coefficient)>(table.Coefficients.Count);
        var keptPosition = new Dictionary<string, int>(kept.Count, StringComparer.Ordinal);
        for (int k = 0; k < kept.Count; k++)
            keptPosition[probes[kept[k]]] = k;
        List<string>? absent = null;
        foreach (var (cpg, coefficient) in table.Coefficients)
        {
            if (keptPosition.TryGetValue(cpg, out int position))
                clockColumns.Add((position, coefficient));
            else
                (absent ??= []).Add(cpg);
        }

        if (absent is not null && missingHandling == ClockMissingCpGHandling.Throw)
            throw new ArgumentException(
                $"{absent.Count} of {table.Coefficients.Count} clock CpGs have no methylation value, e.g. " +
                string.Join(", ", absent.Take(5)) + ".", nameof(samples));

        var ages = new double[samples.Count];
        var values = new double[kept.Count];
        for (int s = 0; s < samples.Count; s++)
        {
            for (int k = 0; k < kept.Count; k++)
            {
                int p = kept[k];
                values[k] = samples[s].TryGetValue(probes[p], out double beta) && !double.IsNaN(beta) ? beta : cohortMean[p];
            }

            // R scale(): subtract the mean, divide by sqrt(sum(centred^2) / (n - 1)).
            double mean = NumPyReductions.Mean(values);
            var centred = new double[values.Length];
            for (int k = 0; k < values.Length; k++)
                centred[k] = values[k] - mean;
            var squares = new double[centred.Length];
            for (int k = 0; k < squares.Length; k++)
                squares[k] = centred[k] * centred[k];
            double sd = Math.Sqrt(NumPyReductions.Sum(squares) / (centred.Length - 1));

            double predicted = table.Intercept;
            foreach (var (position, coefficient) in clockColumns)
                predicted += coefficient * (centred[position] / sd);
            ages[s] = predicted;
        }

        return ages;
    }

    #endregion

    #region GrimAge / GrimAge2

    /// <summary>Version of the GrimAge mortality clock.</summary>
    public enum GrimAgeVersion
    {
        /// <summary>GrimAge (Lu et al. 2019, Aging 11:303): 7 plasma-protein surrogates and pack-years.</summary>
        V1 = 1,

        /// <summary>GrimAge2 (Lu et al. 2022, Aging 14:9484): V1 plus the surrogates of log C-reactive protein and log HbA1c.</summary>
        V2 = 2,
    }

    /// <summary>Result of <see cref="CalculateGrimAge"/>.</summary>
    /// <param name="DnamGrimAge">DNAmGrimAge in years: (COX − m_cox) / sd_cox · sd_age + m_age.</param>
    /// <param name="CoxScore">The linear Cox predictor COX = Σ weight · (surrogate, age, female).</param>
    /// <param name="Surrogates">The DNAm surrogate values (DNAmADM, DNAmB2M, DNAmCystatinC, DNAmGDF15, DNAmLeptin, DNAmPACKYRS, DNAmPAI1, DNAmTIMP1 and, in V2, DNAmlogA1C, DNAmlogCRP).</param>
    public readonly record struct GrimAgeResult(double DnamGrimAge, double CoxScore, IReadOnlyDictionary<string, double> Surrogates);

    private sealed record GrimAgeTables(
        IReadOnlyDictionary<string, IReadOnlyList<(string Term, double Coefficient)>> Surrogates,
        IReadOnlyList<(string Term, double Coefficient)> Cox,
        double MeanAge, double SdAge, double MeanCox, double SdCox);

    private static readonly Lazy<IReadOnlyDictionary<GrimAgeVersion, GrimAgeTables>> GrimAgeTablesByVersion =
        new(LoadGrimAgeTables);

    private static IReadOnlyDictionary<GrimAgeVersion, GrimAgeTables> LoadGrimAgeTables()
    {
        var sections = new Dictionary<(string Version, string Section), List<(string Term, double Coefficient)>>();
        foreach (string line in ReadEmbeddedLines(GrimAgeCoefficientsResource))
        {
            if (line.Length == 0 || line[0] == '#' || line.StartsWith("version,", StringComparison.Ordinal))
                continue;
            string[] f = line.Split(',');
            var key = (f[0], f[1]);
            if (!sections.TryGetValue(key, out var list))
                sections[key] = list = [];
            list.Add((f[2], double.Parse(f[3], CultureInfo.InvariantCulture)));
        }

        var result = new Dictionary<GrimAgeVersion, GrimAgeTables>();
        foreach (var (tag, version) in new[] { ("v1", GrimAgeVersion.V1), ("v2", GrimAgeVersion.V2) })
        {
            var surrogates = new Dictionary<string, IReadOnlyList<(string, double)>>(StringComparer.Ordinal);
            foreach (var ((v, section), terms) in sections)
            {
                if (v == tag && section.StartsWith("DNAm", StringComparison.Ordinal))
                    surrogates[section] = terms;
            }

            var transform = sections[(tag, "transform")].ToDictionary(t => t.Term, t => t.Coefficient, StringComparer.Ordinal);
            result[version] = new GrimAgeTables(
                surrogates.AsReadOnly(), sections[(tag, "COX")],
                transform["m_age"], transform["sd_age"], transform["m_cox"], transform["sd_cox"]);
        }

        return result.AsReadOnly();
    }

    /// <summary>The DNAm surrogate models of <paramref name="version"/>: surrogate → (term, coefficient) list; terms are CpG ids, <c>Intercept</c> and <c>Age</c>.</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="version"/> is not a defined value.</exception>
    public static IReadOnlyDictionary<string, IReadOnlyList<(string Term, double Coefficient)>> GetGrimAgeSurrogateModels(GrimAgeVersion version)
    {
        if (!Enum.IsDefined(version))
            throw new ArgumentOutOfRangeException(nameof(version), version, "Unknown GrimAge version.");
        return GrimAgeTablesByVersion.Value[version].Surrogates;
    }

    /// <summary>
    /// DNAmGrimAge (Lu et al. 2019) or GrimAge2 (Lu et al. 2022) of one sample.
    /// </summary>
    /// <remarks>
    /// Stage 1: every DNAm surrogate = Σ weight · (1, age, CpG β) over its CpGs (DNAmGDF15, DNAmB2M, DNAmCystatinC, DNAmTIMP1,
    /// DNAmADM, DNAmPAI1, DNAmLeptin, DNAmPACKYRS; V2 adds DNAmlogCRP and DNAmlogA1C). Stage 2: COX = Σ weight · (surrogates, age, female).
    /// DNAmGrimAge = (COX − m_cox) / sd_cox · sd_age + m_age (the calibration constants of the published model). Tables:
    /// biolearn 0.10.1, cross-checked with pyaging (F184). Missing (absent or NaN) CpGs: by default imputed with the Sesame blood medians
    /// (<see cref="GetPublishedClockReferenceMedians"/>), as biolearn does.
    /// <para>Licence note: GrimAge is a Clock Foundation / UCLA clock; for commercial use see <c>Data/published_clock_coefficients.LICENSE.md</c>.</para>
    /// </remarks>
    /// <param name="methylationAtClockCpGs">β-values (0..1) keyed by CpG identifier.</param>
    /// <param name="chronologicalAge">Chronological age in years (an input of the model).</param>
    /// <param name="isFemale">Sex (an input of the model).</param>
    /// <param name="version">GrimAge (V1) or GrimAge2 (V2, default).</param>
    /// <param name="missingHandling">Treatment of missing CpGs.</param>
    /// <param name="referenceMeans">Reference mean β per CpG (default: Sesame medians of <paramref name="referencePlatform"/>).</param>
    /// <param name="referencePlatform">Array platform of the default reference.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="version"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException"><paramref name="chronologicalAge"/> is not finite, or a CpG is missing and cannot be imputed.</exception>
    public static GrimAgeResult CalculateGrimAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        double chronologicalAge,
        bool isFemale,
        GrimAgeVersion version = GrimAgeVersion.V2,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null,
        ClockReferencePlatform referencePlatform = ClockReferencePlatform.Hm450)
    {
        ArgumentNullException.ThrowIfNull(methylationAtClockCpGs);
        ArgumentGuard.ThrowIfNotFinite(chronologicalAge);
        if (!Enum.IsDefined(version))
            throw new ArgumentOutOfRangeException(nameof(version), version, "Unknown GrimAge version.");

        var tables = GrimAgeTablesByVersion.Value[version];
        var reference = referenceMeans ?? GetPublishedClockReferenceMedians(referencePlatform);
        double female = isFemale ? 1.0 : 0.0;

        var surrogates = new Dictionary<string, double>(tables.Surrogates.Count, StringComparer.Ordinal);
        foreach (var (name, terms) in tables.Surrogates)
        {
            double covariates = 0;
            var cpgWeights = new Dictionary<string, double>(terms.Count, StringComparer.Ordinal);
            foreach (var (term, weight) in terms)
            {
                switch (term)
                {
                    case "Intercept": covariates += weight; break;
                    case "Age": covariates += weight * chronologicalAge; break;
                    case "Female": covariates += weight * female; break;
                    default: cpgWeights.Add(term, weight); break;
                }
            }

            surrogates[name] = ClockLinearPredictor(methylationAtClockCpGs, cpgWeights, covariates, missingHandling, reference);
        }

        double cox = 0;
        foreach (var (term, weight) in tables.Cox)
        {
            cox += weight * term switch
            {
                "Age" => chronologicalAge,
                "Female" => female,
                _ => surrogates[term],
            };
        }

        double grimAge = (cox - tables.MeanCox) / tables.SdCox * tables.SdAge + tables.MeanAge;
        return new GrimAgeResult(grimAge, cox, surrogates.AsReadOnly());
    }

    /// <summary>
    /// AgeAccelGrim: the residuals of DNAmGrimAge regressed on chronological age over the cohort (ordinary least squares with intercept;
    /// biolearn <c>GrimageModel</c>, <c>AgeAccelGrim = DNAmGrimAge − fitted</c>).
    /// </summary>
    /// <exception cref="ArgumentException">The lists differ in length, have fewer than two samples, or all ages are equal.</exception>
    public static IReadOnlyList<double> CalculateGrimAgeAcceleration(
        IReadOnlyList<double> chronologicalAges, IReadOnlyList<double> grimAges)
    {
        ArgumentNullException.ThrowIfNull(chronologicalAges);
        ArgumentNullException.ThrowIfNull(grimAges);
        if (chronologicalAges.Count != grimAges.Count)
            throw new ArgumentException("Ages and GrimAge values must have the same length.", nameof(grimAges));
        if (chronologicalAges.Count < 2)
            throw new ArgumentException("At least two samples are required.", nameof(grimAges));

        double meanX = NumPyReductions.Mean(chronologicalAges.ToArray());
        double meanY = NumPyReductions.Mean(grimAges.ToArray());
        double sxx = 0, sxy = 0;
        for (int i = 0; i < chronologicalAges.Count; i++)
        {
            double dx = chronologicalAges[i] - meanX;
            sxx += dx * dx;
            sxy += dx * (grimAges[i] - meanY);
        }

        if (sxx == 0)
            throw new ArgumentException("The chronological ages are all equal; the regression is undefined.", nameof(chronologicalAges));
        double slope = sxy / sxx;
        double intercept = meanY - slope * meanX;
        return chronologicalAges.Select((x, i) => grimAges[i] - (intercept + slope * x)).ToArray();
    }

    #endregion

    #region DunedinPACE

    private sealed record DunedinPaceModel(
        double Intercept,
        string[] ModelProbes, double[] Weights, IReadOnlyDictionary<string, double> ModelMeans,
        string[] GoldProbes, double[] GoldMeans, IReadOnlyDictionary<string, double> GoldMeanByProbe);

    private static readonly Lazy<DunedinPaceModel> DunedinPaceData = new(LoadDunedinPace);

    private static DunedinPaceModel LoadDunedinPace()
    {
        double intercept = 0;
        var probes = new List<string>();
        var weights = new List<double>();
        var means = new Dictionary<string, double>(StringComparer.Ordinal);
        foreach (string line in ReadEmbeddedLines(DunedinPaceModelResource))
        {
            if (line.Length == 0 || line[0] == '#' || line.StartsWith("probe,", StringComparison.Ordinal))
                continue;
            string[] f = line.Split(',');
            if (f[0] == InterceptTerm)
            {
                intercept = double.Parse(f[1], CultureInfo.InvariantCulture);
                continue;
            }

            probes.Add(f[0]);
            weights.Add(double.Parse(f[1], CultureInfo.InvariantCulture));
            means[f[0]] = double.Parse(f[2], CultureInfo.InvariantCulture);
        }

        var goldProbes = new List<string>(20000);
        var goldMeans = new List<double>(20000);
        var goldByProbe = new Dictionary<string, double>(20000, StringComparer.Ordinal);
        foreach (string line in ReadEmbeddedLines(DunedinPaceGoldResource, gzip: true))
        {
            if (line.Length == 0 || line.StartsWith("probe,", StringComparison.Ordinal))
                continue;
            int comma = line.IndexOf(',');
            double mean = double.Parse(line.AsSpan(comma + 1), NumberStyles.Float, CultureInfo.InvariantCulture);
            goldProbes.Add(line[..comma]);
            goldMeans.Add(mean);
            goldByProbe[line[..comma]] = mean;
        }

        return new DunedinPaceModel(
            intercept, probes.ToArray(), weights.ToArray(), means.AsReadOnly(),
            goldProbes.ToArray(), goldMeans.ToArray(), goldByProbe.AsReadOnly());
    }

    /// <summary>The 173 CpG weights of DunedinPACE (Belsky et al. 2022, eLife 11:e73420; official package <c>mPACE_Models</c>).</summary>
    public static IReadOnlyDictionary<string, double> DunedinPaceCoefficients => DunedinPaceCoefficientTable.Value;

    private static readonly Lazy<IReadOnlyDictionary<string, double>> DunedinPaceCoefficientTable = new(() =>
    {
        var model = DunedinPaceData.Value;
        var weights = new Dictionary<string, double>(model.ModelProbes.Length, StringComparer.Ordinal);
        for (int i = 0; i < model.ModelProbes.Length; i++)
            weights[model.ModelProbes[i]] = model.Weights[i];
        return weights.AsReadOnly();
    });

    /// <summary>Intercept of DunedinPACE (−1.9498585554021499).</summary>
    public const double DunedinPaceIntercept = -1.9498585554021499;

    /// <summary>The 20,000 gold-standard probe means (the quantile-normalisation target) of DunedinPACE, keyed by probe.</summary>
    public static IReadOnlyDictionary<string, double> DunedinPaceGoldStandardMeans => DunedinPaceData.Value.GoldMeanByProbe;

    /// <summary>
    /// DunedinPACE (pace of aging; Belsky et al. 2022) of a cohort of samples: the official <c>PACEProjector</c> of the R package
    /// <c>danbelsky/DunedinPACE</c>.
    /// </summary>
    /// <remarks>
    /// Per the package: (1) the cohort needs at least <paramref name="proportionOfProbesRequired"/> of the 173 model probes and of the 20,000
    /// gold-standard probes (else all scores are NaN); probes of the gold standard that the data lack are added with their gold-standard mean;
    /// (2) a sample with less than that fraction of non-missing probes is removed (NaN); (3) a probe missing in some samples but present in
    /// at least that fraction takes the cohort mean, a probe present in fewer takes the Dunedin-cohort mean of the model
    /// (<c>model_means</c>, defined for the 173 model probes only — for another probe the package gets NA, which this method reproduces as NaN);
    /// (4) every sample is quantile-normalised to the gold-standard means (<c>preprocessCore::normalize.quantiles.use.target</c>,
    /// <see cref="QuantileNormalization.NormalizeToTarget"/>); (5) pace = −1.9498585554021499 + Σ weight · normalised β. If a probe id carries
    /// an EPICv2 replicate suffix (<c>TC</c> / <c>BC</c> in the id, e.g. <c>cg00000029_TC21</c>) the replicates of a CpG are averaged and the
    /// required proportion becomes 0.7, as in the package. Because of (3) and (4) the score depends on the cohort: run whole cohorts together.
    /// </remarks>
    /// <param name="samples">One probe → β map per sample (at least one); NaN marks a missing value.</param>
    /// <param name="proportionOfProbesRequired">Minimum fraction of probes required (package default 0.8).</param>
    /// <returns>One DunedinPACE per sample in input order (NaN where the package returns NA).</returns>
    /// <exception cref="ArgumentException"><paramref name="samples"/> is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="proportionOfProbesRequired"/> is not in (0, 1].</exception>
    public static IReadOnlyList<double> CalculateDunedinPace(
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

        var model = DunedinPaceData.Value;
        int sampleCount = samples.Count;

        // Rows of the beta matrix (union of the probe ids) and their values per sample; EPICv2 replicates are averaged.
        var rowIndex = new Dictionary<string, int>(StringComparer.Ordinal);
        var rowNames = new List<string>();
        foreach (var sample in samples)
        {
            foreach (var probe in sample.Keys)
            {
                if (rowIndex.TryAdd(probe, rowNames.Count))
                    rowNames.Add(probe);
            }
        }

        bool epicV2 = rowNames.Any(r => r.Contains("TC", StringComparison.Ordinal) || r.Contains("BC", StringComparison.Ordinal));
        double required = epicV2 ? 0.7 : proportionOfProbesRequired;
        var rows = new Dictionary<string, double[]>(StringComparer.Ordinal);
        if (epicV2)
        {
            var groups = rowNames.GroupBy(r => r.Split('_')[0], StringComparer.Ordinal);
            foreach (var group in groups)
            {
                var members = group.ToList();
                var values = new double[sampleCount];
                for (int s = 0; s < sampleCount; s++)
                {
                    if (members.Count == 1)
                    {
                        values[s] = samples[s].TryGetValue(members[0], out double b) ? b : double.NaN;
                        continue;
                    }

                    double sum = 0;
                    int n = 0;
                    foreach (var member in members)
                    {
                        if (samples[s].TryGetValue(member, out double b) && !double.IsNaN(b))
                        {
                            sum += b;
                            n++;
                        }
                    }

                    values[s] = n == 0 ? double.NaN : sum / n;
                }

                rows[group.Key] = values;
            }
        }
        else
        {
            foreach (var probe in rowNames)
            {
                var values = new double[sampleCount];
                for (int s = 0; s < sampleCount; s++)
                    values[s] = samples[s].TryGetValue(probe, out double b) ? b : double.NaN;
                rows[probe] = values;
            }
        }

        var scores = new double[sampleCount];
        Array.Fill(scores, double.NaN);

        int modelOverlap = model.ModelProbes.Count(rows.ContainsKey);
        int goldOverlap = model.GoldProbes.Count(rows.ContainsKey);
        if ((double)modelOverlap / model.ModelProbes.Length < required || (double)goldOverlap / model.GoldProbes.Length < required)
            return scores;

        // Matrix of the gold-standard probes (rows) x samples; absent probes carry their gold-standard mean.
        int rowCount = model.GoldProbes.Length;
        var matrix = new double[rowCount][];
        for (int r = 0; r < rowCount; r++)
        {
            if (rows.TryGetValue(model.GoldProbes[r], out var values))
            {
                matrix[r] = (double[])values.Clone();
            }
            else
            {
                matrix[r] = new double[sampleCount];
                Array.Fill(matrix[r], model.GoldMeans[r]);
            }
        }

        // Samples with too many missing probes are removed.
        var active = new List<int>(sampleCount);
        for (int s = 0; s < sampleCount; s++)
        {
            int present = 0;
            for (int r = 0; r < rowCount; r++)
            {
                if (!double.IsNaN(matrix[r][s]))
                    present++;
            }

            if (1.0 - (double)(rowCount - present) / rowCount >= required)
                active.Add(s);
        }

        if (active.Count == 0)
            return scores;

        // Probe-level missingness among the remaining samples.
        for (int r = 0; r < rowCount; r++)
        {
            int present = 0;
            double sum = 0;
            foreach (int s in active)
            {
                if (!double.IsNaN(matrix[r][s]))
                {
                    present++;
                    sum += matrix[r][s];
                }
            }

            double fraction = (double)present / active.Count;
            if (fraction < 1 && fraction >= required)
            {
                double mean = sum / present;
                foreach (int s in active)
                {
                    if (double.IsNaN(matrix[r][s]))
                        matrix[r][s] = mean;
                }
            }
            else if (fraction < required)
            {
                // PACEProjector: model_means[[model]][probe] — NA for a probe that is not a model probe.
                double replacement = model.ModelMeans.TryGetValue(model.GoldProbes[r], out double m) ? m : double.NaN;
                foreach (int s in active)
                    matrix[r][s] = replacement;
            }
        }

        var modelRow = new int[model.ModelProbes.Length];
        var goldRow = new Dictionary<string, int>(rowCount, StringComparer.Ordinal);
        for (int r = 0; r < rowCount; r++)
            goldRow[model.GoldProbes[r]] = r;
        for (int i = 0; i < modelRow.Length; i++)
            modelRow[i] = goldRow[model.ModelProbes[i]];

        foreach (int s in active)
        {
            var column = new double[rowCount];
            for (int r = 0; r < rowCount; r++)
                column[r] = matrix[r][s];
            double[] normalised = QuantileNormalization.NormalizeToTarget(column, model.GoldMeans);
            double score = model.Intercept;
            for (int i = 0; i < modelRow.Length; i++)
                score += model.Weights[i] * normalised[modelRow[i]];
            scores[s] = score;
        }

        return scores;
    }

    /// <summary>DunedinPACE of one sample (a cohort of one); see <see cref="CalculateDunedinPace(IReadOnlyList{IReadOnlyDictionary{string,double}},double)"/>.</summary>
    public static double CalculateDunedinPace(IReadOnlyDictionary<string, double> sample, double proportionOfProbesRequired = 0.8)
    {
        ArgumentNullException.ThrowIfNull(sample);
        return CalculateDunedinPace([sample], proportionOfProbesRequired)[0];
    }

    #endregion
}
