using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// Rank-based differential splicing test (SUPPA2 diffSplice --method classical; Trincado et al. 2018, Genome Biology 19:40; MIT, see Data/TranscriptomeAnalyzer.LICENSE.md).
public static partial class TranscriptomeAnalyzer
{
    /// <summary>Result of the rank test of one event.</summary>
    /// <param name="EventId">Event identifier as given.</param>
    /// <param name="DeltaPSI">Mean (or median) PSI of condition 2 minus that of condition 1, over the replicates with a value.</param>
    /// <param name="PValue">Two-sided p-value; NaN when the event is not testable.</param>
    /// <param name="AdjustedPValue">Benjamini-Hochberg adjusted p-value over all tested events.</param>
    public readonly record struct SplicingRankTestResult(string EventId, double DeltaPSI, double PValue, double AdjustedPValue);

    /// <summary>
    /// Tests every event on its own for a difference in PSI between two conditions (SUPPA2 <c>diffSplice</c>, classical method):
    /// Mann-Whitney U test, or Wilcoxon signed-rank test for paired replicates.
    /// </summary>
    /// <param name="events">Per event, its PSI in every replicate of the two conditions; NaN marks a missing value.</param>
    /// <param name="paired">Replicate k of condition 1 and replicate k of condition 2 belong together.</param>
    /// <param name="useMedian">ΔPSI from medians instead of means.</param>
    /// <param name="maximumMissingFraction">Largest fraction of missing values allowed in a condition; an event with more is not
    /// tested. By default no value may be missing.</param>
    /// <returns>One result per event, in input order.</returns>
    /// <remarks>
    /// <para>Uses <see cref="StatisticsHelper.MannWhitneyUTest"/> and <see cref="StatisticsHelper.WilcoxonSignedRankTest"/> with
    /// their automatic choice of the exact distribution. Unlike <see cref="TestDifferentialSplicing"/>, the test needs neither
    /// expression values nor other events, but many replicates: with 3 against 3 the smallest p-value is 0.1, and paired
    /// tests need 6 pairs for p &lt; 0.05. An event with the same PSI everywhere gets p = 1.</para>
    /// <para>SUPPA also counts the untestable events, with p = 1, in the multiple-testing correction; here they are left
    /// out.</para>
    /// </remarks>
    /// <exception cref="ArgumentException">A condition has no replicate, or paired conditions differ in size.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A PSI or the missing fraction is outside [0, 1].</exception>
    public static IReadOnlyList<SplicingRankTestResult> TestDifferentialSplicingByRank(
        IEnumerable<(string EventId, IReadOnlyList<double> Psi1, IReadOnlyList<double> Psi2)> events,
        bool paired = false,
        bool useMedian = false,
        double maximumMissingFraction = 0)
    {
        ArgumentNullException.ThrowIfNull(events);
        if (maximumMissingFraction is not (>= 0 and <= 1))
            throw new ArgumentOutOfRangeException(
                nameof(maximumMissingFraction), maximumMissingFraction, "The fraction must be between 0 and 1.");

        var tested = new List<(string EventId, double DeltaPsi, double PValue)>();
        foreach (var (eventId, psi1, psi2) in events)
        {
            RequirePsiReplicates(eventId, psi1, nameof(events));
            RequirePsiReplicates(eventId, psi2, nameof(events));
            if (paired && psi1.Count != psi2.Count)
                throw new ArgumentException($"Event '{eventId}' has unpaired replicates.", nameof(events));

            var present1 = psi1.Where(p => !double.IsNaN(p)).ToList();
            var present2 = psi2.Where(p => !double.IsNaN(p)).ToList();
            if (Math.Max(MissingFraction(present1, psi1), MissingFraction(present2, psi2)) > maximumMissingFraction
                || present1.Count == 0 || present2.Count == 0)
            {
                tested.Add((eventId, double.NaN, double.NaN));
                continue;
            }

            tested.Add((
                eventId,
                useMedian
                    ? StatisticsHelper.Median(present2) - StatisticsHelper.Median(present1)
                    : present2.Average() - present1.Average(),
                paired ? PairedPValue(psi1, psi2) : StatisticsHelper.MannWhitneyUTest(present1, present2).PValue));
        }

        double[] adjusted = StatisticsHelper.BenjaminiHochbergAdjust(tested.ConvertAll(t => t.PValue), ignoreNaN: true);
        return tested.Select((t, i) => new SplicingRankTestResult(t.EventId, t.DeltaPsi, t.PValue, adjusted[i])).ToList();
    }

    private static double PairedPValue(IReadOnlyList<double> psi1, IReadOnlyList<double> psi2)
    {
        var complete = psi1.Zip(psi2).Where(p => !double.IsNaN(p.First) && !double.IsNaN(p.Second)).ToList();
        return complete.Count == 0
            ? double.NaN
            : StatisticsHelper.WilcoxonSignedRankTest(
                complete.ConvertAll(p => p.First), complete.ConvertAll(p => p.Second)).PValue;
    }

    private static double MissingFraction(List<double> present, IReadOnlyList<double> all) =>
        (double)(all.Count - present.Count) / all.Count;

    private static void RequirePsiReplicates(string eventId, IReadOnlyList<double> psi, string parameterName)
    {
        if (psi is null || psi.Count == 0)
            throw new ArgumentException($"Event '{eventId}' needs at least one replicate per condition.", parameterName);
        foreach (double value in psi)
            RequirePsi(value, parameterName);
    }
}
