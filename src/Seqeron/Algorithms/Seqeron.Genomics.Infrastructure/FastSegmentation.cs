namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// <b>fastseg</b> (Klambauer, Unterthiner, Hochreiter; Bioconductor package <c>fastseg</c> 1.48.0, LGPL (&gt;= 2.0)): the Cyber-T-like
/// local-t-statistic breakpoint detection of <c>segmentGeneral</c> (<c>R/fastseg.R</c>, C++ <c>src/segment.cpp</c> for type 1 and
/// <c>src/segmentCyberT.cpp</c> for type 2) and the merging of the resulting pieces, as used by methylKit <c>methSeg</c>.
/// </summary>
/// <remarks>
/// Written anew in C# from the published R and C++ source (read, not copied). The tail probability of the t distribution is the
/// library's <see cref="StatisticsHelper"/> (R <c>pt(q, df, lower.tail = FALSE, log.p = TRUE)</c>); beyond the range where the tail
/// underflows a double the leading term of the asymptotic expansion is used (R evaluates the log tail directly).
/// Positions are 1-based as in R. The experimental <c>squashing</c> option of fastseg is commented out in the C++ source and has no effect.
/// </remarks>
public static class FastSegmentation
{
    /// <summary>A segment: 1-based inclusive row range with the mean and median of the values in it.</summary>
    public sealed record Segment(int Start, int End, double Mean, double Median);

    /// <summary>Result of <see cref="SegmentGeneral"/>: <c>finalSegments</c> (after merging) and <c>unmergedSegments</c>.</summary>
    public sealed record Result(IReadOnlyList<Segment> FinalSegments, IReadOnlyList<Segment> UnmergedSegments);

    private const double Eps1 = 1e-15;

    /// <summary>
    /// fastseg <c>segmentGeneral</c> of one numeric vector. Non-finite values: ±Inf are replaced by the largest / smallest finite
    /// value, NaN by the median (R messages "Detected infinite values"). The default limit (<c>maxInt = 40</c>) is that of
    /// <c>fastseg()</c>, which is what methylKit calls (<c>segmentGeneral</c> itself defaults to 10).
    /// </summary>
    /// <param name="x">The values in genomic order.</param>
    /// <param name="type">1 (default) or 2 (<c>segmentCyberT</c>).</param>
    /// <param name="alpha">A fraction in (0, 1): breakpoints are positions whose statistic exceeds the (1 − alpha) quantile; or an integer ≥ 1: the alpha strongest.</param>
    /// <param name="segMedianT">Median thresholds for amplification / loss merging; null = median ± 1.5·sd; one value v = (|v|, −|v|); (0, 0) = no merging.</param>
    /// <param name="minSeg">Minimum segment size (at least 2).</param>
    /// <param name="eps">Smallest difference of neighbours worth testing; null = the 0.75 quantile of |diff(x)| (R: argument missing).</param>
    /// <param name="delta">Number of consecutive non-improving window sizes tolerated.</param>
    /// <param name="maxInt">Largest half-window (at least minSeg + 5).</param>
    /// <param name="cyberWeight">Weight of the global variance prior (0 or more).</param>
    /// <exception cref="ArgumentException">Fewer than 2 finite values, an invalid type or alpha.</exception>
    public static Result SegmentGeneral(
        IReadOnlyList<double> x, int type = 1, double alpha = 0.05, IReadOnlyList<double>? segMedianT = null, int minSeg = 4,
        double? eps = null, int delta = 5, int maxInt = 40, double cyberWeight = 10)
    {
        ArgumentNullException.ThrowIfNull(x);
        if (type != 1 && type != 2) throw new ArgumentException("\"type\" must be 1 or 2!", nameof(type));
        double[] v = ReplaceNonFinite(x);
        int m = v.Length;
        if (m < 2) throw new ArgumentException("Segmentation needs at least two values.", nameof(x));

        double[] thresholds;
        if (segMedianT is null)
        {
            double median = StatisticsHelper.Median(v);
            double sd = Math.Sqrt(StatisticsHelper.RSampleVariance(v));
            thresholds = [median + 1.5 * sd, median - 1.5 * sd];
        }
        else
        {
            thresholds = segMedianT.Count == 1 ? [Math.Abs(segMedianT[0]), -Math.Abs(segMedianT[0])] : [segMedianT[0], segMedianT[1]];
        }

        if (minSeg < 2) minSeg = 2;
        if (maxInt < minSeg + 5) maxInt = minSeg + 5;
        if (cyberWeight < 0) cyberWeight = 0;
        double epsilon = eps ?? StatisticsHelper.SampleQuantileType7(Enumerable.Range(0, m - 1).Select(i => Math.Abs(v[i + 1] - v[i])).ToArray(), 0.75);

        double[] stat = type == 1
            ? Statistic(v, epsilon, delta, maxInt, minSeg, cyberWeight)
            : StatisticCyberT(v, epsilon, 3, delta, maxInt, minSeg, cyberWeight);

        List<int> breakpoints;   // 1-based
        if (alpha >= 1)
        {
            int count = (int)alpha;
            if (count > m) throw new ArgumentException("alpha exceeds the number of positions.", nameof(alpha));
            breakpoints = Enumerable.Range(0, m).OrderByDescending(i => stat[i]).Take(count).Select(i => i + 1).OrderBy(i => i).ToList();
        }
        else if (alpha > 0 && alpha < 1)
        {
            double threshold = StatisticsHelper.SampleQuantileType7(stat, 1 - alpha);
            breakpoints = Enumerable.Range(0, m).Where(i => stat[i] > threshold).Select(i => i + 1).ToList();
        }
        else
        {
            throw new ArgumentException("Alpha must be either between 0 and 1 or an integer greater than 1.", nameof(alpha));
        }

        var bounds = new List<int> { 0 };
        bounds.AddRange(breakpoints);
        bounds.Add(m);
        var unmerged = new List<Segment>();
        for (int i = 1; i < bounds.Count; i++)
            unmerged.Add(Summarise(v, bounds[i - 1] + 1, bounds[i]));

        IEnumerable<(int Start, int End)> kept;
        if (thresholds.All(t => t == 0))
        {
            kept = unmerged.Where(s => s.End - s.Start + 1 >= minSeg).Select(s => (s.Start, s.End));
        }
        else
        {
            var amplified = Reduce(unmerged.Where(s => s.Median > thresholds[0]).Select(s => (s.Start, s.End)));
            var lost = Reduce(unmerged.Where(s => s.Median < thresholds[1]).Select(s => (s.Start, s.End)));
            kept = amplified.Concat(lost).OrderBy(r => r.Start).ThenBy(r => r.End).Where(r => r.End - r.Start + 1 >= minSeg);
        }

        var ranges = kept.ToList();
        var all = new List<(int Start, int End)>(ranges);
        int next = 1;
        foreach (var r in ranges.OrderBy(r => r.Start).ThenBy(r => r.End))
        {
            if (r.Start > next) all.Add((next, r.Start - 1));
            next = Math.Max(next, r.End + 1);
        }

        if (next <= m) all.Add((next, m));
        var final = all.OrderBy(r => r.Start).ThenBy(r => r.End).Select(r => Summarise(v, r.Start, r.End)).ToList();
        return new Result(final, unmerged);
    }

    private static double[] ReplaceNonFinite(IReadOnlyList<double> x)
    {
        var v = x.ToArray();
        if (v.Any(d => !double.IsFinite(d)))
        {
            var finite = v.Where(double.IsFinite).ToArray();
            if (finite.Length == 0) throw new ArgumentException("No finite value to segment.", nameof(x));
            double max = finite.Max(), min = finite.Min();
            for (int i = 0; i < v.Length; i++)
            {
                if (double.IsPositiveInfinity(v[i])) v[i] = max;
                else if (double.IsNegativeInfinity(v[i])) v[i] = min;
            }

            double globalMedian = StatisticsHelper.Median(finite);
            for (int i = 0; i < v.Length; i++)
                if (double.IsNaN(v[i])) v[i] = globalMedian;
        }

        return v;
    }

    private static Segment Summarise(double[] v, int start, int end)
    {
        var part = new double[end - start + 1];
        Array.Copy(v, start - 1, part, 0, part.Length);
        return new Segment(start, end, StatisticsHelper.RMean(part), StatisticsHelper.Median(part));
    }

    // IRanges::reduce: merge overlapping and adjacent ranges.
    private static List<(int Start, int End)> Reduce(IEnumerable<(int Start, int End)> ranges)
    {
        var merged = new List<(int Start, int End)>();
        foreach (var r in ranges.OrderBy(r => r.Start).ThenBy(r => r.End))
        {
            if (merged.Count > 0 && r.Start <= merged[^1].End + 1)
                merged[^1] = (merged[^1].Start, Math.Max(merged[^1].End, r.End));
            else
                merged.Add(r);
        }

        return merged;
    }

    private readonly record struct Moments(double[] Sum, double[] SumSquares, double GlobalMean, double GlobalVariance);

    private static Moments ComputeMoments(double[] x)
    {
        int n = x.Length;
        var sum = new double[n];
        var sumSq = new double[n];
        sum[0] = x[0];
        sumSq[0] = x[0] * x[0];
        double mean = 0, m2 = 0;
        for (int i = 0; i < n; i++)
        {
            double diff = x[i] - mean;
            mean += diff / (i + 1);
            m2 += diff * (x[i] - mean);
            if (i > 0)
            {
                sum[i] = sum[i - 1] + x[i];
                sumSq[i] = sumSq[i - 1] + x[i] * x[i];
            }
        }

        double variance = m2 / (n - 1);
        if (variance < Eps1) variance = Eps1;
        return new Moments(sum, sumSq, mean, variance);
    }

    // segment.cpp: the best (largest) -log P over window sizes j for a breakpoint after position i (0-based), then local maxima.
    private static double[] Statistic(double[] x, double eps, int delta, int maxInt, int minSeg, double cyberWeight)
    {
        int n = x.Length;
        if (cyberWeight < 0.01) cyberWeight = 0.01;
        var (ps, pss, _, gv) = ComputeMoments(x);
        var pValue = new double[n];
        for (int i = 0; i < n - 1; i++)
        {
            if (Math.Abs(x[i + 1] - x[i]) > eps && i > minSeg && i < n - minSeg - 1)
            {
                int j = minSeg, d = 0;
                double maxP = 0, oldP = 0;
                while (d <= delta && j <= maxInt && i + j + 1 < n && i - j - 1 >= 0)
                {
                    double nn = j + cyberWeight - 1.0;
                    double meanLeft = (ps[i] - ps[i - j - 1]) / (j + 1);
                    double varLeft = (pss[i] - pss[i - j - 1]) - (j + 1) * meanLeft * meanLeft;
                    varLeft = (varLeft + cyberWeight * gv) / nn;
                    double meanRight = (ps[i + j + 1] - ps[i]) / (j + 1);
                    double varRight = (pss[i + j + 1] - pss[i]) - (j + 1) * meanRight * meanRight;
                    varRight = (varRight + cyberWeight * gv) / nn;
                    double stat = Math.Abs(meanLeft - meanRight) / Math.Sqrt(varLeft / (nn + 1.0) + varRight / (nn + 1.0) + Eps1);
                    double a = varLeft / (nn + 1.0), b = varRight / (nn + 1.0);
                    double dof = (a + b) * (a + b) / (a * a / nn + b * b / nn);
                    double p = -LogUpperTail(stat, dof);
                    if (p > maxP) maxP = p;
                    if (p > oldP) d = 0; else d++;
                    oldP = p;
                    j++;
                }

                pValue[i] = maxP;
            }
        }

        var saved = new double[n];
        if (minSeg > 2)
        {
            int ll = minSeg / 2;
            for (int i = 0; i < n; i++)
            {
                saved[i] = pValue[i];
                if (i - ll > 0 && i + ll < n)
                {
                    for (int j = 1; j <= ll; j++)
                        if (pValue[i - j] > saved[i] || pValue[i + j] > saved[i]) saved[i] = 0;
                }
            }
        }
        else
        {
            Array.Copy(pValue, saved, n);
        }

        return saved;
    }

    // segmentCyberT.cpp (the statistic returned to R is savedStatistic; the histogram output is not used by segmentGeneral).
    private static double[] StatisticCyberT(double[] x, double eps, int maxSd, int delta, int maxInt, int minSeg, double cyberWeight)
    {
        int n = x.Length;
        if (cyberWeight < 0.01) cyberWeight = 0.01;
        var (ps, pss, globalMean, gv) = ComputeMoments(x);
        double limit = globalMean + maxSd * Math.Sqrt(gv);
        var pValue = new double[n];
        for (int i = 0; i < n; i++)
        {
            if (Math.Abs(x[i]) > eps && i > minSeg && i < n - minSeg - 1)
            {
                int j = minSeg - 1, d = 0;
                double maxP = 0, oldP = 0;
                while (d <= delta && j <= maxInt && i + j + 1 < n && i - j - 1 >= 0)
                {
                    double nn = j + cyberWeight;
                    double meanLeft = (ps[i] - ps[i - j - 1]) / (j + 1);
                    if (Math.Abs(meanLeft) < limit) meanLeft = Eps1;
                    double varLeft = (pss[i] - pss[i - j - 1]) - (j + 1) * meanLeft * meanLeft;
                    varLeft = (varLeft + cyberWeight * gv) / (nn - 1.0);
                    double meanRight = (ps[i + j] - ps[i]) / j;
                    if (Math.Abs(meanRight) < limit) meanRight = Eps1;
                    double varRight = (pss[i + j] - pss[i]) - j * meanRight * meanRight;
                    varRight = (varRight + cyberWeight * gv) / (nn - 2.0);
                    double statLeft = Math.Abs(meanLeft - meanRight) / Math.Sqrt(varLeft / (nn + 1.0) + varRight / nn + Eps1);

                    meanLeft = (ps[i - 1] - ps[i - j - 1]) / j;
                    if (Math.Abs(meanLeft) < limit) meanLeft = Eps1;
                    varLeft = (pss[i - 1] - pss[i - j - 1]) - j * meanLeft * meanLeft;
                    varLeft = (varLeft + cyberWeight * gv) / (nn - 2.0);
                    meanRight = (ps[i + j] - ps[i - 1]) / (j + 1);
                    if (Math.Abs(meanRight) < limit) meanRight = Eps1;
                    varRight = (pss[i + j] - pss[i - 1]) - (j + 1) * meanRight * meanRight;
                    varRight = (varRight + cyberWeight * gv) / (nn - 1.0);
                    double statRight = Math.Abs(meanLeft - meanRight) / Math.Sqrt(varLeft / nn + varRight / (nn + 1) + Eps1);

                    double stat = statLeft > statRight ? statLeft : statRight;
                    double a = varLeft / (nn - 1.0), b = varRight / (nn - 1.0);
                    double dof = (a + b) * (a + b) / (a * a / nn + b * b / nn);
                    double p = -LogUpperTail(stat, dof);
                    if (p > maxP) maxP = p;
                    if (p > oldP) d = 0; else d++;
                    oldP = p;
                    j++;
                }

                pValue[i] = maxP;
            }
        }

        var saved = new double[n];
        int ll = minSeg / 2;
        for (int i = 0; i < n - 1; i++)
        {
            saved[i] = pValue[i];
            if (i - ll > 0 && i + ll < n)
            {
                for (int j = 1; j <= ll; j++)
                    if (pValue[i - j] > saved[i] || pValue[i + j] > saved[i]) saved[i] = 0;
            }
        }

        return saved;
    }

    /// <summary>R <c>pt(q, df, lower.tail = FALSE, log.p = TRUE)</c> for q ≥ 0 (NaN for NaN arguments).</summary>
    private static double LogUpperTail(double q, double df)
    {
        if (double.IsNaN(q) || double.IsNaN(df) || !(df > 0) || double.IsInfinity(df)) return double.NaN;
        if (double.IsPositiveInfinity(q)) return double.NegativeInfinity;
        double tail = StatisticsHelper.StudentTSurvival(q, df);
        if (q > 0 && tail > 1e-250)
            return Math.Log(tail);
        // far tail (or q = 0): leading asymptotic term  P(T > q) ≈ Γ((ν+1)/2) / (√(νπ) Γ(ν/2)) · ν^((ν+1)/2) q^−ν / ν
        if (q == 0) return Math.Log(0.5);
        double logC = StatisticsHelper.LogGamma((df + 1) / 2) - 0.5 * Math.Log(df * Math.PI) - StatisticsHelper.LogGamma(df / 2);
        return logC + (df + 1) / 2 * Math.Log(df) - df * Math.Log(q) - Math.Log(df);
    }
}
