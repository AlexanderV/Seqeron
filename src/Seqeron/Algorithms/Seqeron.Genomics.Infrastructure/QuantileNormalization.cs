namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// Quantile normalisation (Bolstad, Irizarry, Åstrand &amp; Speed 2003, Bioinformatics 19:185): gives all samples the same
/// distribution, the mean of the sorted samples.
/// </summary>
public static class QuantileNormalization
{
    // Observed values needed before a sample with gaps defines a quantile function (limma refuses fewer).
    private const int MinObservedValuesWithGaps = 2;

    /// <summary>
    /// Replaces every value by the mean, over the samples, of the values of the same rank.
    /// </summary>
    /// <param name="samples">One value vector per sample; all must have the same length. NaN marks a missing value.</param>
    /// <param name="averageTiedQuantiles">Equal values of one sample get the mean of the reference quantiles of their ranks (Python
    /// <c>qnorm</c>); by default the quantile at the mean of their ranks (<c>preprocessCore</c>, <c>limma</c>).</param>
    /// <returns>One new vector per sample with the original positions kept. Missing values stay NaN.</returns>
    /// <remarks>
    /// The n observed values of a sample with gaps are spread evenly over the N ranks by linear interpolation, both when the reference
    /// is built and when it is read back. The values of a rank are summed in the 80-bit accumulator of <c>preprocessCore</c>
    /// (<see cref="StatisticsHelper.ExtendedPrecisionSum"/>), so without gaps and with the default rule for ties the result is bit-identical to it.
    /// </remarks>
    /// <exception cref="ArgumentException">
    /// The samples differ in length, or a sample with missing values has fewer than two observed values.
    /// </exception>
    public static IReadOnlyList<double[]> Normalize(IReadOnlyList<double[]> samples, bool averageTiedQuantiles = false)
    {
        ArgumentNullException.ThrowIfNull(samples);
        if (samples.Count == 0) return [];
        int length = samples[0].Length;
        if (samples.Any(v => v.Length != length))
            throw new ArgumentException("All samples must have the same length.", nameof(samples));
        // A single sample is its own reference (limma returns it unchanged as well).
        if (length == 0 || samples.Count == 1) return samples.Select(v => (double[])v.Clone()).ToList();

        // Observed positions of each sample in ascending order of their value.
        int[][] orders = samples.Select(ObservedPositionsByValue).ToArray();
        if (orders.Any(o => o.Length < length && o.Length < MinObservedValuesWithGaps))
        {
            throw new ArgumentException(
                $"A sample with missing values needs at least {MinObservedValuesWithGaps} observed values.", nameof(samples));
        }

        double[][] sorted = samples.Select((v, s) => Array.ConvertAll(orders[s], position => v[position])).ToArray();
        var reference = new double[length];
        var ofRank = new double[samples.Count];
        for (int rank = 0; rank < length; rank++)
        {
            for (int s = 0; s < ofRank.Length; s++)
                ofRank[s] = InterpolateAt(sorted[s], RescaleRank(rank, length, sorted[s].Length));
            reference[rank] = StatisticsHelper.ExtendedPrecisionSum(ofRank) / ofRank.Length;
        }

        return samples.Select((v, s) => AssignReferenceQuantiles(v, orders[s], reference, averageTiedQuantiles)).ToList();
    }

    /// <summary>
    /// Quantile-normalises ONE sample to a given target distribution: <c>preprocessCore::normalize.quantiles.use.target</c>
    /// (qnorm.c <c>using_target</c>, one column).
    /// </summary>
    /// <param name="sample">The values; NaN marks a missing value (kept NaN in the result).</param>
    /// <param name="target">Target distribution; sorted internally, NaN entries are ignored (as <c>qnorm_c_using_target</c>).</param>
    /// <returns>A new vector, original positions kept. Equal values get the target quantile at the mean of their ranks
    /// (0.5 · (t[⌊r⌋] + t[⌊r⌋+1]) for a half rank, as <c>using_target</c>); when the numbers of values and target
    /// values differ the target is read by linear interpolation at (rank − 1) / (n − 1) · (T − 1).</returns>
    /// <exception cref="ArgumentException">The target is empty, or a sample with missing values has fewer than two observed values.</exception>
    public static double[] NormalizeToTarget(IReadOnlyList<double> sample, IReadOnlyList<double> target)
    {
        ArgumentNullException.ThrowIfNull(sample);
        ArgumentNullException.ThrowIfNull(target);
        double[] sortedTarget = target.Where(t => !double.IsNaN(t)).Order().ToArray();
        if (sortedTarget.Length == 0)
            throw new ArgumentException("The target distribution has no non-missing value.", nameof(target));

        double[] values = sample.ToArray();
        int[] order = ObservedPositionsByValue(values);
        if (order.Length == 0) return values;
        if (order.Length < values.Length && order.Length < MinObservedValuesWithGaps)
            throw new ArgumentException(
                $"A sample with missing values needs at least {MinObservedValuesWithGaps} observed values.", nameof(sample));
        return AssignReferenceQuantiles(values, order, sortedTarget, averageTiedQuantiles: false);
    }

    private static int[] ObservedPositionsByValue(double[] sample) =>
        Enumerable.Range(0, sample.Length)
            .Where(position => !double.IsNaN(sample[position]))
            .OrderBy(position => sample[position])
            .ToArray();

    private static double[] AssignReferenceQuantiles(double[] sample, int[] order, double[] reference, bool averageTiedQuantiles)
    {
        double QuantileAtRank(double rank) => InterpolateAt(reference, RescaleRank(rank, order.Length, reference.Length));

        var normalized = new double[sample.Length];
        Array.Fill(normalized, double.NaN);

        int first = 0;
        while (first < order.Length)
        {
            int last = first;
            while (last + 1 < order.Length && sample[order[last + 1]] == sample[order[first]])
                last++;

            double quantile;
            if (averageTiedQuantiles)
            {
                double sum = 0;
                for (int rank = first; rank <= last; rank++)
                    sum += QuantileAtRank(rank);
                quantile = sum / (last - first + 1);
            }
            else
            {
                quantile = QuantileAtRank((first + last) / 2.0);
            }

            for (int rank = first; rank <= last; rank++)
                normalized[order[rank]] = quantile;

            first = last + 1;
        }

        return normalized;
    }

    /// <summary>Maps a 0-based rank among <paramref name="fromCount"/> values onto the ranks of <paramref name="toCount"/> values.</summary>
    private static double RescaleRank(double rank, int fromCount, int toCount) =>
        fromCount == toCount ? rank : rank * (toCount - 1) / (fromCount - 1);

    /// <summary>Linear interpolation of <paramref name="values"/> at a fractional index.</summary>
    private static double InterpolateAt(double[] values, double index)
    {
        int lower = (int)index;
        double fraction = index - lower;
        return fraction == 0
            ? values[lower]
            : (1 - fraction) * values[lower] + fraction * values[lower + 1];
    }
}
