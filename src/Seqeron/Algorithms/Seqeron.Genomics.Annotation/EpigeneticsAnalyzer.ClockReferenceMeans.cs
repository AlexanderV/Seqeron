// Reference means for imputing missing clock CpGs.
// Source: biolearn 0.9.1 (BSD-3) data/sesame_450k_median.csv, which is round(Blood$median, 3) of sesameData v1.17.1
//   HM450.imputationDefault (ExperimentHub EH8067, Zhou Lab; 2,000 blood samples per probe) — the default imputation reference of every biolearn
//   clock without an explicit override (model_gallery.py: global_default = "sesame_450k", hybrid_impute,
//   threshold 0.8). Only the 1,119 CpGs of the three embedded clocks are bundled; provenance, sha256 and licence in
//   Data/sesame_450k_clock_medians.LICENSE.md. Upstream pipeline: SeSAMe, Zhou W et al. (2018) NAR 46(20):e123.

using System.Globalization;

namespace Seqeron.Genomics.Annotation;

public static partial class EpigeneticsAnalyzer
{
    private const string Sesame450kClockMediansResourceName =
        "Seqeron.Genomics.Annotation.Data.sesame_450k_clock_medians.csv";

    private static readonly Lazy<IReadOnlyDictionary<string, double>> Sesame450kClockMediansTable =
        new(LoadSesame450kClockMedians);

    /// <summary>
    /// Sesame 450K per-probe β medians for the CpGs of the three embedded clocks (Horvath 2013 multi-tissue,
    /// Horvath 2018 skin &amp; blood, Levine 2018 PhenoAge; 1,119 distinct probes) — the reference vector biolearn 0.9.1
    /// uses by default to impute clock CpGs that were not measured (<c>data/sesame_450k_median.csv</c>, copied
    /// verbatim; see <c>Data/sesame_450k_clock_medians.LICENSE.md</c>). It is the default reference of
    /// <see cref="CalculateSkinBloodAge"/> and <see cref="CalculatePhenoAge"/> under
    /// <see cref="ClockMissingCpGHandling.ImputeReferenceMeans"/>, and can be passed as <c>referenceMeans</c> to
    /// <see cref="CalculateEpigeneticAge(IReadOnlyDictionary{string,double},ClockMissingCpGHandling,IReadOnlyDictionary{string,double})"/>
    /// to impute the Horvath 2013 clock the way biolearn does (instead of the clock's own
    /// <see cref="HorvathMultiTissueGoldStandard"/>).
    /// </summary>
    /// <remarks>
    /// These medians are a tool-default reference of the biolearn/SeSAMe ecosystem, not values published in the
    /// clock papers; the clock authors publish only the Horvath 2013 gold standard. Origin (traced 2026-12-26):
    /// biolearn's file is the <c>median</c> column of the <c>Blood</c> table of the Bioconductor ExperimentHub
    /// resource <c>HM450.imputationDefault</c> (package sesameData v1.17.1, EH8067; per probe <c>mean, median, cnt,
    /// sd</c> over cnt = 2000 blood arrays, Artistic-2.0) rounded to 3 decimals: 486,425 of 486,425 non-NaN rows
    /// equal (the two <c>ctl_*</c> rows are NaN in both). They are therefore peripheral-blood medians on the 450K
    /// platform; the sibling EPIC table (same sampling, 866,553 probes) differs on the clock CpGs by 0.020 on
    /// average (max 0.357), so pass it as <c>referenceMeans</c> for EPIC data if that matters.
    /// </remarks>
    public static IReadOnlyDictionary<string, double> Sesame450kClockMedians => Sesame450kClockMediansTable.Value;

    private static IReadOnlyDictionary<string, double> LoadSesame450kClockMedians()
    {
        using Stream stream = typeof(EpigeneticsAnalyzer).Assembly
            .GetManifestResourceStream(Sesame450kClockMediansResourceName)
            ?? throw new InvalidOperationException(
                $"Embedded resource '{Sesame450kClockMediansResourceName}' was not found.");

        var table = new Dictionary<string, double>(1200, StringComparer.Ordinal);
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0 || line[0] == '#' || line.StartsWith("Probe_ID", StringComparison.Ordinal))
                continue;
            int comma = line.IndexOf(',');
            table[line[..comma]] = double.Parse(line[(comma + 1)..], CultureInfo.InvariantCulture);
        }

        return table;
    }

    /// <summary>
    /// Cohort imputation of a multi-sample methylation matrix for a clock: a CpG measured in at least
    /// <paramref name="threshold"/> of the samples has its missing values replaced by the CpG's mean over the
    /// samples that have it; every other required CpG (absent, or measured in fewer samples) is replaced in all
    /// samples by <paramref name="referenceMeans"/>. Equals <c>biolearn.imputation.hybrid_impute</c> (biolearn 0.9.1).
    /// </summary>
    /// <remarks>
    /// A value is "measured" when the sample's map contains the CpG and it is not NaN. Unlike biolearn, which
    /// returns every row of the matrix, only the <paramref name="requiredCpGs"/> are returned (a clock ignores the
    /// rest); the returned maps can be fed to <see cref="CalculateSkinBloodAge"/>, <see cref="CalculatePhenoAge"/> or
    /// <see cref="CalculateEpigeneticAge(IReadOnlyDictionary{string,double},ClockMissingCpGHandling,IReadOnlyDictionary{string,double})"/>.
    /// </remarks>
    /// <param name="samples">One CpG → β map per sample (at least one).</param>
    /// <param name="referenceMeans">Reference means (e.g. <see cref="Sesame450kClockMedians"/>).</param>
    /// <param name="requiredCpGs">CpGs to complete (e.g. <c>HorvathSkinBloodCoefficients.Keys</c>).</param>
    /// <param name="threshold">Minimum observed fraction (0, 1] to use the cohort mean (biolearn default 0.8).</param>
    /// <returns>One complete CpG → β map (over <paramref name="requiredCpGs"/>) per sample, in input order.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="samples"/> is empty, or a CpG needing the reference has no reference mean.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="threshold"/> is not in (0, 1].</exception>
    public static IReadOnlyList<IReadOnlyDictionary<string, double>> HybridImputeClockMatrix(
        IReadOnlyList<IReadOnlyDictionary<string, double>> samples,
        IReadOnlyDictionary<string, double> referenceMeans,
        IEnumerable<string> requiredCpGs,
        double threshold = 0.8)
    {
        ArgumentNullException.ThrowIfNull(samples);
        ArgumentNullException.ThrowIfNull(referenceMeans);
        ArgumentNullException.ThrowIfNull(requiredCpGs);
        if (samples.Count == 0)
            throw new ArgumentException("At least one sample is required.", nameof(samples));
        if (!(threshold > 0.0 && threshold <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(threshold), threshold, "Threshold must be in (0, 1].");

        var result = new Dictionary<string, double>[samples.Count];
        for (int s = 0; s < result.Length; s++)
            result[s] = new Dictionary<string, double>(StringComparer.Ordinal);

        List<string>? unresolved = null;
        foreach (string cpg in requiredCpGs.Distinct(StringComparer.Ordinal))
        {
            int observed = 0;
            double sum = 0.0;
            foreach (var sample in samples)
            {
                if (sample.TryGetValue(cpg, out double beta) && !double.IsNaN(beta))
                {
                    observed++;
                    sum += beta;
                }
            }

            bool useCohortMean = observed > 0 && (double)observed / samples.Count >= threshold;
            double fill;
            if (useCohortMean)
            {
                fill = sum / observed;
            }
            else if (!referenceMeans.TryGetValue(cpg, out fill))
            {
                (unresolved ??= []).Add(cpg);
                continue;
            }

            for (int s = 0; s < samples.Count; s++)
            {
                double value = fill;
                if (useCohortMean && samples[s].TryGetValue(cpg, out double beta) && !double.IsNaN(beta))
                    value = beta;
                result[s][cpg] = value;
            }
        }

        if (unresolved is not null)
            throw new ArgumentException(
                $"{unresolved.Count} CpGs are below the observed-fraction threshold or absent and have no reference mean, e.g. " +
                string.Join(", ", unresolved.Take(5)) + ".",
                nameof(referenceMeans));

        return result;
    }
}
