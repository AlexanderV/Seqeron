using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// Likelihood-ratio test for differential splicing from junction read counts with replicates: the hierarchical model of
// Shen et al. 2014, PNAS 111:E5593 (rMATS), written from the paper alone. No rMATS code was used or consulted (its licence is
// non-commercial). How the likelihood is maximised is this file's own, because the paper leaves it to a supplement.
public static partial class TranscriptomeAnalyzer
{
    private const double DefaultPsiDifferenceThreshold = 0.05; // the threshold used throughout Shen et al. 2014

    /// <summary>Read counts of one event in the replicates of two conditions.</summary>
    /// <param name="EventId">Event identifier.</param>
    /// <param name="Inclusion1">Reads specific to the inclusion form, per replicate of condition 1.</param>
    /// <param name="Skipping1">Reads specific to the skipping form, per replicate of condition 1.</param>
    /// <param name="Inclusion2">Inclusion reads of condition 2.</param>
    /// <param name="Skipping2">Skipping reads of condition 2.</param>
    /// <param name="InclusionLength">Effective length of the inclusion form: the number of positions its reads can have.</param>
    /// <param name="SkippingLength">Effective length of the skipping form.</param>
    public readonly record struct SplicingReadCounts(
        string EventId,
        IReadOnlyList<int> Inclusion1,
        IReadOnlyList<int> Skipping1,
        IReadOnlyList<int> Inclusion2,
        IReadOnlyList<int> Skipping2,
        double InclusionLength = 1,
        double SkippingLength = 1);

    /// <summary>Result of the likelihood-ratio test of one event. All values are NaN when a condition has no reads.</summary>
    /// <param name="EventId">Event identifier as given.</param>
    /// <param name="PSI1">Maximum-likelihood group mean of condition 1 (inverse logit of the mean logit).</param>
    /// <param name="PSI2">The same for condition 2.</param>
    /// <param name="StandardDeviation1">Standard deviation of logit PSI between the replicates of condition 1.</param>
    /// <param name="StandardDeviation2">The same for condition 2.</param>
    /// <param name="Correlation">Correlation of logit PSI between paired replicates; NaN when unpaired or not estimable.</param>
    /// <param name="LikelihoodRatio">Twice the difference of the maximum log-likelihoods without and with the null hypothesis.</param>
    /// <param name="PValue">Upper tail of χ² with one degree of freedom; 1 when |ΔPSI| does not exceed the threshold.</param>
    /// <param name="AdjustedPValue">Benjamini-Hochberg adjusted p-value over all tested events.</param>
    public readonly record struct SplicingLikelihoodRatioResult(
        string EventId,
        double PSI1,
        double PSI2,
        double StandardDeviation1,
        double StandardDeviation2,
        double Correlation,
        double LikelihoodRatio,
        double PValue,
        double AdjustedPValue)
    {
        /// <summary>PSI of condition 2 minus PSI of condition 1.</summary>
        public double DeltaPSI => PSI2 - PSI1;
    }

    /// <summary>
    /// Tests every event for a difference in PSI larger than a threshold, from its read counts in the replicates of two
    /// conditions (hierarchical model of Shen et al. 2014, PNAS 111:E5593).
    /// </summary>
    /// <param name="events">Read counts, one inclusion and one skipping count per replicate.</param>
    /// <param name="threshold">c in the null hypothesis |PSI1 − PSI2| ≤ c; 0 tests for equality.</param>
    /// <param name="paired">Replicate k of condition 1 and replicate k of condition 2 belong together.</param>
    /// <returns>One result per event, in input order.</returns>
    /// <remarks>
    /// <para>Model: the inclusion count of a replicate is binomial with success probability
    /// f(ψ) = l_I ψ / (l_I ψ + l_S (1 − ψ)), and logit(ψ) of the replicates is normal around the logit of the group mean, with
    /// one variance per condition. Paired replicates follow a bivariate normal distribution with a correlation. The replicate
    /// values are integrated out numerically, and the group means and (co)variances are those of maximum likelihood.</para>
    /// <para>Because logit f(ψ) = logit ψ + ln(l_I / l_S), this is a logistic mixed model with an offset. A replicate without
    /// reads carries no information. With reads in fewer than two replicates a variance cannot be estimated and is taken
    /// as 0, so one replicate against one is a plain binomial test, as for pooled data in the paper. Estimated standard
    /// deviations are limited to 25 on the logit scale and group means to ±30.</para>
    /// <para>The χ² distribution is the large-sample one. Variances from few replicates are estimated too small, so p-values are
    /// then too small for a true difference of exactly the threshold.</para>
    /// <para>The values are not those of the rMATS program, whose fitting procedure and defaults differ.</para>
    /// </remarks>
    /// <exception cref="ArgumentException">An event has no replicate, or its count lists differ in length.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A count is negative, a length is not positive and finite, or the threshold is
    /// outside [0, 1).</exception>
    public static IReadOnlyList<SplicingLikelihoodRatioResult> TestDifferentialSplicingByLikelihoodRatio(
        IEnumerable<SplicingReadCounts> events,
        double threshold = DefaultPsiDifferenceThreshold,
        bool paired = false)
    {
        ArgumentNullException.ThrowIfNull(events);
        if (threshold is not (>= 0 and < 1))
            throw new ArgumentOutOfRangeException(nameof(threshold), threshold, "The threshold must lie in [0, 1).");

        var counts = events.ToList();
        foreach (var e in counts)
            ValidateReadCounts(e, paired, nameof(events));

        var results = counts.AsParallel().AsOrdered().Select(e => new SplicingCountModel(e, paired).Test(threshold)).ToList();
        double[] adjusted = StatisticsHelper.BenjaminiHochbergAdjust(results.ConvertAll(r => r.PValue), ignoreNaN: true);
        return results.Select((r, i) => r with { AdjustedPValue = adjusted[i] }).ToList();
    }

    private static void ValidateReadCounts(SplicingReadCounts e, bool paired, string parameterName)
    {
        foreach (var (inclusion, skipping) in new[] { (e.Inclusion1, e.Skipping1), (e.Inclusion2, e.Skipping2) })
        {
            if (inclusion is null || skipping is null || inclusion.Count == 0 || inclusion.Count != skipping.Count)
                throw new ArgumentException(
                    $"Event '{e.EventId}' needs one inclusion and one skipping count per replicate, and at least one replicate.",
                    parameterName);
            if (inclusion.Concat(skipping).Any(c => c < 0))
                throw new ArgumentOutOfRangeException(parameterName, $"Event '{e.EventId}' has a negative read count.");
        }

        if (paired && e.Inclusion1.Count != e.Inclusion2.Count)
            throw new ArgumentException($"Event '{e.EventId}' has unpaired replicates.", parameterName);
        if (!(double.IsFinite(e.InclusionLength / e.SkippingLength) && e.InclusionLength > 0 && e.SkippingLength > 0))
            throw new ArgumentOutOfRangeException(parameterName, $"Event '{e.EventId}' has an invalid effective length.");
    }

    /// <summary>
    /// Likelihood of the counts of one event. Replicate values are written x1 = μ1 + a·u, x2 = μ2 + b·u + d·v with independent
    /// standard normal u, v, so σ1 = |a|, σ2² = b² + d² and any covariance, singular ones included, is an ordinary point.
    /// </summary>
    private sealed class SplicingCountModel
    {
        private const double MaxLogitMean = 30;
        private const double MaxLogitSd = 25;

        // Parameters of both the free and the restricted fit; the latter uses Mean1 for the position along the boundary.
        private const int Mean1 = 0, Mean2 = 1, A = 2, B = 3, D = 4, ParameterCount = 5;

        private readonly string _eventId;
        private readonly bool _paired;
        private readonly List<(Counts First, Counts Second)> _pairs = [];
        private readonly Counts[] _group1, _group2;
        private readonly bool _variable1, _variable2, _correlated;

        public SplicingCountModel(SplicingReadCounts e, bool paired)
        {
            _eventId = e.EventId;
            _paired = paired;
            double offset = Math.Log(e.InclusionLength / e.SkippingLength);
            var all1 = e.Inclusion1.Zip(e.Skipping1, (i, s) => new Counts(i, s, offset)).ToArray();
            var all2 = e.Inclusion2.Zip(e.Skipping2, (i, s) => new Counts(i, s, offset)).ToArray();
            _group1 = Array.FindAll(all1, c => c.Total > 0);
            _group2 = Array.FindAll(all2, c => c.Total > 0);
            _variable1 = _group1.Length > 1;
            _variable2 = _group2.Length > 1;
            if (paired)
            {
                _pairs = all1.Zip(all2).Where(p => p.First.Total + p.Second.Total > 0).ToList();
                _correlated = _variable1 && _variable2 && _pairs.Count(p => p.First.Total > 0 && p.Second.Total > 0) > 1;
            }
        }

        public SplicingLikelihoodRatioResult Test(double threshold)
        {
            if (_group1.Length == 0 || _group2.Length == 0)
                return new SplicingLikelihoodRatioResult(_eventId, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN,
                    double.NaN, double.NaN, double.NaN);

            var modes = StartingPoints().ConvertAll(s => Maximize(FreeLogLikelihood, s));
            var best = modes.MaxBy(m => m.Value);
            double ratio = 0;
            if (Math.Abs(PsiDifference(best.X)) > threshold)
            {
                var restricted = MaximizeRestricted(best.X, threshold);
                double nullMaximum = modes.Where(m => Math.Abs(PsiDifference(m.X)) <= threshold)
                    .Select(m => m.Value).Append(restricted.Value).Max();

                // The restricted fit is also a point of the free model and may lie near a mode missed before.
                var restart = Maximize(FreeLogLikelihood, restricted.X);
                if (restart.Value > best.Value)
                    best = restart;
                ratio = Math.Abs(PsiDifference(best.X)) > threshold ? Math.Max(0, 2 * (best.Value - nullMaximum)) : 0;
            }

            var (a, b, d) = Deviations(best.X);
            // Deviations scales b and d, whose norm can then round to one unit above the largest deviation allowed.
            double norm = Math.Sqrt(b * b + d * d);
            double sd1 = ReportedSd(a);
            double sd2 = ReportedSd(Math.Min(norm, MaxLogitSd));
            return new SplicingLikelihoodRatioResult(
                _eventId,
                Psi(best.X[Mean1]),
                Psi(best.X[Mean2]),
                sd1,
                sd2,
                _correlated && sd1 > 0 && sd2 > 0 ? Math.Sign(best.X[A]) * b / norm : double.NaN,
                ratio,
                StatisticsHelper.Erfc(Math.Sqrt(ratio / 2)), // upper tail of χ² with 1 df
                double.NaN);
        }

        /// <summary>A variance estimated as 0 is approached, not reached; anything this small has no effect on the likelihood.</summary>
        private static double ReportedSd(double value) => Math.Abs(value) < 1e-5 ? 0 : Math.Abs(value);

        private static double Psi(double mean) => StatisticsHelper.Sigmoid(Limit(mean, MaxLogitMean).Value);

        private static double PsiDifference(double[] x) => Psi(x[Mean2]) - Psi(x[Mean1]);

        private List<double[]> StartingPoints()
        {
            var (mean1, sd1) = LogitMoments(_group1);
            var (mean2, sd2) = LogitMoments(_group2);
            var starts = new List<double[]>();
            foreach (double factor in new[] { 1.0, 0.2 })
            {
                double a = _variable1 ? factor * sd1 : 0, second = _variable2 ? factor * sd2 : 0;
                foreach (double correlation in _correlated ? [0.1, LogitCorrelation()] : new[] { 0.0 })
                    starts.Add([mean1, mean2, a, correlation * second, Math.Sqrt(1 - correlation * correlation) * second]);
            }

            return starts;
        }

        private static (double Mean, double Sd) LogitMoments(Counts[] group)
        {
            double[] logits = Array.ConvertAll(group, c => c.RoughLogit);
            return (logits.Average(), Math.Max(0.2, Math.Sqrt(StatisticsHelper.PopulationVariance(logits))));
        }

        private double LogitCorrelation()
        {
            var complete = _pairs.FindAll(p => p.First.Total > 0 && p.Second.Total > 0);
            double r = StatisticsHelper.PearsonCorrelation(
                complete.ConvertAll(p => p.First.RoughLogit), complete.ConvertAll(p => p.Second.RoughLogit));
            return double.IsNaN(r) ? 0.5 : Math.Clamp(r, -0.95, 0.95);
        }

        /// <summary>Highest likelihood on the boundary |PSI1 − PSI2| = threshold; the result is a point of the free model.</summary>
        private (double Value, double[] X) MaximizeRestricted(double[] free, double threshold)
        {
            int side = Math.Sign(PsiDifference(free));
            double gap = Math.Abs(free[Mean2] - free[Mean1]);
            var starts = new List<(int Side, double[] X)> { (side, free) };

            // The restriction can also be met by a larger variance in one condition.
            if (_variable1)
                starts.Add((side, With(free, A, Math.CopySign(Math.Abs(free[A]) + gap, free[A]))));
            if (_variable2)
                starts.Add((side, With(free, D, Math.CopySign(Math.Abs(free[D]) + gap, free[D]))));
            // With pairs also by the largest variance and a correlation near ±1, a maximum that the other starts do not lead to.
            foreach (double correlation in _correlated ? [-0.99, 0.99] : Array.Empty<double>())
            {
                starts.Add((side, [free[Mean1], free[Mean2], Math.Max(1, Math.Abs(free[A])), correlation * MaxLogitSd,
                    Math.Sqrt(1 - correlation * correlation) * MaxLogitSd]));
            }

            if (threshold > 0)
                starts.Add((-side, free));

            (double Value, double[] X) best = (double.NegativeInfinity, free);
            foreach (var (direction, start) in starts)
            {
                double OnBoundary(double[] x, double[] gradient)
                {
                    var (position, slope) = Limit(x[Mean1], MaxLogitMean);
                    var (mean1, slope1, mean2, slope2) = Boundary(position, direction * threshold);
                    double value = LogLikelihood(mean1, mean2, x, gradient);
                    gradient[Mean1] = slope * (gradient[Mean1] * slope1 + gradient[Mean2] * slope2);
                    gradient[Mean2] = 0;
                    return value;
                }

                var ignored = new double[ParameterCount];
                double low = Math.Min(free[Mean1], free[Mean2]) - 1, step = (gap + 2) / 12;
                double[] first = Enumerable.Range(0, 13).Select(i => With(start, Mean1, low + i * step))
                    .MaxBy(x => OnBoundary(x, ignored))!;
                var (value, found) = Maximize(OnBoundary, first);
                if (value > best.Value)
                {
                    var (mean1, _, mean2, _) = Boundary(Limit(found[Mean1], MaxLogitMean).Value, direction * threshold);
                    best = (value, [Unlimit(mean1), Unlimit(mean2), found[A], found[B], found[D]]);
                }
            }

            return best;
        }

        /// <summary>
        /// Logit means with PSI2 − PSI1 = <paramref name="difference"/> and their derivatives. Position t gives
        /// PSI = (1 − c)·σ(t) in the lower condition and c + (1 − c)·σ(t) in the higher one, c = |difference|.
        /// </summary>
        private static (double Mean1, double Slope1, double Mean2, double Slope2) Boundary(double t, double difference)
        {
            if (difference == 0)
                return (t, 1, t, 1);
            double c = Math.Abs(difference), q = StatisticsHelper.Sigmoid(t), r = StatisticsHelper.Sigmoid(-t);
            double Slope(double psi, double rest) => (1 - c) * q * r / (psi * rest);
            double lowPsi = (1 - c) * q, lowRest = c + (1 - c) * r, highPsi = c + (1 - c) * q, highRest = (1 - c) * r;
            var low = (Math.Log(lowPsi / lowRest), Slope(lowPsi, lowRest));
            var high = (Math.Log(highPsi / highRest), Slope(highPsi, highRest));
            return difference > 0 ? (low.Item1, low.Item2, high.Item1, high.Item2) : (high.Item1, high.Item2, low.Item1, low.Item2);
        }

        private static double[] With(double[] x, int index, double value)
        {
            var copy = (double[])x.Clone();
            copy[index] = value;
            return copy;
        }

        /// <summary>Smoothly limits a parameter to (−limit, limit).</summary>
        private static (double Value, double Slope) Limit(double x, double limit)
        {
            double t = Math.Tanh(x / limit);
            return (limit * t, 1 - t * t);
        }

        /// <summary>
        /// Standard deviations of the two conditions as (a) and (b, d), cut off at the largest one allowed. Beyond it the likelihood
        /// is constant in the size but not in the ratio of b and d, so that the correlation can still be fitted there.
        /// </summary>
        private static (double A, double B, double D) Deviations(double[] x)
        {
            double factor = Math.Min(1, MaxLogitSd / Math.Sqrt(x[B] * x[B] + x[D] * x[D]));
            return (Math.Clamp(x[A], -MaxLogitSd, MaxLogitSd), factor * x[B], factor * x[D]);
        }

        /// <summary>Inverse of <see cref="Limit"/> for a group mean.</summary>
        private static double Unlimit(double mean) =>
            MaxLogitMean * Math.Atanh(Math.Clamp(mean / MaxLogitMean, -1 + 1e-9, 1 - 1e-9));

        private double FreeLogLikelihood(double[] x, double[] gradient)
        {
            var (mean1, slope1) = Limit(x[Mean1], MaxLogitMean);
            var (mean2, slope2) = Limit(x[Mean2], MaxLogitMean);
            double value = LogLikelihood(mean1, mean2, x, gradient);
            gradient[Mean1] *= slope1;
            gradient[Mean2] *= slope2;
            return value;
        }

        /// <summary>Log-likelihood at two group means and the (co)variance parameters of <paramref name="x"/>.</summary>
        private double LogLikelihood(double mean1, double mean2, double[] x, double[] gradient)
        {
            var (a, b, d) = Deviations(x);

            Array.Clear(gradient);
            double value = 0;
            if (_paired)
            {
                foreach (var (first, second) in _pairs)
                    value += PairLogLikelihood(first, second, mean1, mean2, a, b, d, gradient);
            }
            else
            {
                foreach (var counts in _group1)
                    value += SingleLogLikelihood(counts, mean1, a, gradient, Mean1, A);
                foreach (var counts in _group2)
                    value += SingleLogLikelihood(counts, mean2, d, gradient, Mean2, D);
            }

            double sd2 = Math.Sqrt(x[B] * x[B] + x[D] * x[D]);
            if (sd2 > MaxLogitSd)
            {
                // Only the part of the gradient across (b, d) is left.
                double across = (x[D] * gradient[B] - x[B] * gradient[D]) * MaxLogitSd / (sd2 * sd2 * sd2);
                gradient[B] = across * x[D];
                gradient[D] = -across * x[B];
            }

            gradient[A] *= _variable1 && Math.Abs(x[A]) <= MaxLogitSd ? 1 : 0;
            gradient[B] *= _correlated ? 1 : 0;
            gradient[D] *= _variable2 ? 1 : 0;
            return value;
        }

        private static double SingleLogLikelihood(
            Counts counts, double mean, double sd, double[] gradient, int meanIndex, int sdIndex)
        {
            var m = Marginal(counts, mean, sd);
            gradient[meanIndex] += m.Slope;
            gradient[sdIndex] += m.SdSlope;
            return m.Value;
        }

        private static double PairLogLikelihood(
            Counts first, Counts second, double mean1, double mean2, double a, double b, double d, double[] gradient)
        {
            if (first.Total == 0 || second.Total == 0)
            {
                // Only the marginal distribution of the other replicate matters.
                if (second.Total == 0)
                    return SingleLogLikelihood(first, mean1, a, gradient, Mean1, A);
                double sd = Math.Sqrt(b * b + d * d);
                var m = Marginal(second, mean2, sd);
                gradient[Mean2] += m.Slope;
                gradient[B] += sd == 0 ? 0 : m.SdSlope * b / sd;
                gradient[D] += sd == 0 ? 0 : m.SdSlope * d / sd;
                return m.Value;
            }

            var average = new double[ParameterCount];
            var nodes = new NodeScale(Center(first, mean1, a), Math.Abs(a), Center(second, mean2, b), Math.Abs(b));
            var (value, total) = IntegrateNormal(nodes, u =>
            {
                var one = first.LogLikelihood(mean1 + a * u);
                var two = Marginal(second, mean2 + b * u, d);
                return (one.Value + two.Value, a * one.Slope + b * two.Slope, a * a * one.Curvature + b * b * two.Curvature,
                    one.Slope, two.Slope, two.SdSlope);
            }, (u, weight, node) =>
            {
                average[Mean1] += weight * node.Item4;
                average[A] += weight * node.Item4 * u;
                average[Mean2] += weight * node.Item5;
                average[B] += weight * node.Item5 * u;
                average[D] += weight * node.Item6;
            });
            for (int i = 0; i < ParameterCount; i++)
                gradient[i] += average[i] / total;
            return value;
        }

        /// <summary>The u at which mean + sd·u is the logit PSI that the counts suggest.</summary>
        private static double Center(Counts counts, double mean, double sd) => sd == 0 ? 0 : (counts.RoughLogit - mean) / sd;

        /// <summary>
        /// ln ∫ L(mean + sd·u) φ(u) du of one replicate, its first and second derivative in the mean, and its derivative in sd.
        /// </summary>
        private static (double Value, double Slope, double Curvature, double SdSlope) Marginal(Counts counts, double mean, double sd)
        {
            if (sd == 0 || counts.Total == 0)
            {
                var (v, s, c) = counts.LogLikelihood(mean);
                return (v, s, c, 0);
            }

            double slope = 0, square = 0, sdSlope = 0;
            var (value, total) = IntegrateNormal(new NodeScale(Center(counts, mean, sd), Math.Abs(sd)), u =>
            {
                var l = counts.LogLikelihood(mean + sd * u);
                return (l.Value, sd * l.Slope, sd * sd * l.Curvature, l.Slope, l.Curvature, 0);
            }, (u, weight, node) =>
            {
                slope += weight * node.Item4;
                square += weight * (node.Item4 * node.Item4 + node.Item5);
                sdSlope += weight * node.Item4 * u;
            });
            slope /= total;
            return (value, slope, square / total - slope * slope, sdSlope / total);
        }

        /// <summary>
        /// ln ∫ exp(g(u)) φ(u) du for a concave g, by the trapezoidal rule around the maximum; <paramref name="visit"/> gets every
        /// node with its weight; divided by the returned sum of the weights, the weights are those of the density. The rule
        /// converges exponentially for an analytic integrand that vanishes at both ends. The node positions follow
        /// <see cref="NodeScale"/>, so that a large variance does not need many nodes.
        /// </summary>
        /// <param name="nodes">Places at which g changes faster than the normal density.</param>
        /// <param name="evaluate">g, its first two derivatives, and values passed on to <paramref name="visit"/>.</param>
        private static (double Value, double TotalWeight) IntegrateNormal(
            NodeScale nodes,
            Func<double, (double Value, double Slope, double Curvature, double, double, double)> evaluate,
            Action<double, double, (double, double, double, double, double, double)> visit)
        {
            const double negligible = 32; // e⁻³² of the peak

            // The maximum solves u = g'(u). g' decreases, so u lies between 0 and g'(0): Newton's method inside this bracket,
            // with a bisection whenever a step is not much smaller than the one before.
            double mode = 0, previous = double.PositiveInfinity;
            var peak = evaluate(0);
            double low = Math.Min(0, peak.Slope), high = Math.Max(0, peak.Slope);
            for (int i = 0; i < 200; i++)
            {
                double slope = peak.Slope - mode, width = 1 / Math.Sqrt(1 - peak.Curvature);
                if (slope > 0) low = mode; else high = mode;
                double next = mode + slope * width * width;
                if (!(next >= low && next <= high && Math.Abs(next - mode) <= previous / 2))
                    next = (low + high) / 2;
                previous = Math.Abs(next - mode);
                mode = next;
                peak = evaluate(mode);
                if (previous < 1e-3 * width)
                    break;
            }

            nodes = nodes.ForPeak(1 / Math.Sqrt(1 - peak.Curvature));
            double height = peak.Value - mode * mode / 2;
            double total = 1 / nodes.Slope(mode);
            visit(mode, total, peak);
            foreach (int direction in new[] { -1, 1 })
            {
                double drop = 0, u = mode;
                while (drop <= negligible)
                {
                    u = nodes.Next(u, direction);
                    var node = evaluate(u);
                    drop = height - (node.Value - u * u / 2);
                    double weight = Math.Exp(-drop) / nodes.Slope(u);
                    total += weight;
                    visit(u, weight, node);
                }
            }

            return (height + Math.Log(total / Math.Sqrt(2 * Math.PI)), total);
        }

        /// <summary>
        /// Positions of integration nodes: neighbours differ by 1 in s(u) = Density·u + Σ NodesPerWidth·asinh(z), where z is the distance to
        /// a centre in units of Width logits. At a centre, where a binomial likelihood changes over about one logit, the step is
        /// 0.42 logits or less; far from it, where the likelihood is log-linear, the step grows to that of the normal density.
        /// </summary>
        /// <param name="Center1">First centre.</param>
        /// <param name="Scale1">Logits per unit of u at the first centre.</param>
        /// <param name="Center2">Second centre.</param>
        /// <param name="Scale2">Logits per unit of u at the second centre; 0 without one.</param>
        /// <param name="Density">Nodes per unit of u far from the centres.</param>
        private readonly record struct NodeScale(double Center1, double Scale1, double Center2 = 0, double Scale2 = 0, double Density = 0)
        {
            private const double Width = 3, NodesPerWidth = Width / 0.42;

            /// <summary>Steps of 0.7 times the width of the peak; a centre matters when such a step is too long for it.</summary>
            public NodeScale ForPeak(double width)
            {
                double step = 0.7 * width, limit = Width / NodesPerWidth;
                double Relevant(double scale) => scale * step > limit ? scale : 0;
                return this with { Density = 1 / step, Scale1 = Relevant(Scale1), Scale2 = Relevant(Scale2) };
            }

            public double Slope(double u) => Density + Slope(u, Center1, Scale1) + Slope(u, Center2, Scale2);

            private static double Slope(double u, double center, double scale)
            {
                if (scale == 0)
                    return 0;
                double z = (u - center) * scale / Width;
                return NodesPerWidth * scale / Width / Math.Sqrt(1 + z * z);
            }

            private double Position(double u) => Density * u
                + NodesPerWidth * (Math.Asinh((u - Center1) * Scale1 / Width) + Math.Asinh((u - Center2) * Scale2 / Width));

            /// <summary>The node after <paramref name="u"/>, by Newton's method inside a bracket.</summary>
            public double Next(double u, int direction)
            {
                if (Scale1 == 0 && Scale2 == 0)
                    return u + direction / Density;
                double target = Position(u) + direction, inner = u, outer = u + direction / Density;
                double next = u + direction / Slope(u + direction / (2 * Slope(u)));
                for (int i = 0; i < 100; i++)
                {
                    double error = Position(next) - target;
                    if (error * direction > 0) outer = next; else inner = next;
                    next -= error / Slope(next);
                    if ((next - inner) * direction < 0 || (outer - next) * direction < 0)
                        next = (inner + outer) / 2;
                    else if (Math.Abs(error) < 1e-6) // the next error is of the order of its square
                        break;
                }

                return next;
            }
        }

        /// <summary>Quasi-Newton (BFGS) maximisation; the gradient is written to the second argument of the function.</summary>
        private static (double Value, double[] X) Maximize(Func<double[], double[], double> function, double[] start)
        {
            const int maximumIterations = 200;
            const double gradientTolerance = 1e-7, valueTolerance = 1e-9, rounding = 1e-15, longestStep = 2;

            int n = start.Length;
            var x = (double[])start.Clone();
            var gradient = new double[n];
            double value = function(x, gradient);
            var inverse = new double[n, n];
            bool fresh = true;
            for (int iteration = 0; iteration < maximumIterations && gradient.Max(Math.Abs) > gradientTolerance; iteration++)
            {
                if (fresh)
                {
                    Array.Clear(inverse);
                    for (int i = 0; i < n; i++)
                        inverse[i, i] = 1;
                }

                var direction = Multiply(inverse, gradient);
                double slope = Dot(direction, gradient);
                double scale = Math.Min(1, longestStep / direction.Max(Math.Abs));
                double[] next = x, nextGradient = gradient;
                double nextValue = double.NegativeInfinity;
                for (int halving = 0; halving < 60; halving++, scale /= 2)
                {
                    next = x.Zip(direction, (p, q) => p + scale * q).ToArray();
                    nextGradient = new double[n];
                    nextValue = function(next, nextGradient);
                    if (nextValue >= value + 1e-4 * scale * slope)
                        break;
                    nextValue = double.NegativeInfinity;
                }

                if (double.IsNegativeInfinity(nextValue) || nextValue - value <= valueTolerance + rounding * Math.Abs(value))
                {
                    if (nextValue > value)
                        (value, x, gradient) = (nextValue, next, nextGradient);
                    if (fresh)
                        break;
                    fresh = true; // once more from the steepest direction
                    continue;
                }

                double[] moved = next.Zip(x, (p, q) => p - q).ToArray();
                double[] change = gradient.Zip(nextGradient, (p, q) => p - q).ToArray();
                double curvature = Dot(moved, change);
                if (curvature > 0)
                {
                    if (fresh)
                    {
                        for (int i = 0; i < n; i++)
                            inverse[i, i] = curvature / Dot(change, change);
                    }

                    var product = Multiply(inverse, change);
                    double factor = (1 + Dot(change, product) / curvature) / curvature;
                    for (int i = 0; i < n; i++)
                    {
                        for (int j = 0; j < n; j++)
                            inverse[i, j] += factor * moved[i] * moved[j]
                                - (product[i] * moved[j] + moved[i] * product[j]) / curvature;
                    }
                }

                fresh = curvature <= 0;
                (value, x, gradient) = (nextValue, next, nextGradient);
            }

            return (value, x);
        }

        /// <summary>Counts of one replicate; the offset is ln(inclusion length / skipping length).</summary>
        private readonly record struct Counts(int Inclusion, int Skipping, double Offset)
        {
            public double Total => (double)Inclusion + Skipping;

            /// <summary>Logit PSI kept finite by half a read on either side.</summary>
            public double RoughLogit => Math.Log((Inclusion + 0.5) / (Skipping + 0.5)) - Offset;

            /// <summary>Binomial log-likelihood without its constant, and its derivatives, at a logit PSI.</summary>
            public (double Value, double Slope, double Curvature) LogLikelihood(double logitPsi)
            {
                double eta = logitPsi + Offset;
                double odds = Math.Exp(-Math.Abs(eta));       // of the less likely outcome
                double rare = odds / (1 + odds), common = 1 / (1 + odds);
                var (p, q) = eta >= 0 ? (common, rare) : (rare, common);
                double value = -Total * Math.Log(1 + odds) - (eta >= 0 ? Skipping * eta : Inclusion * -eta);
                return (value, Inclusion * q - Skipping * p, -Total * p * q);
            }
        }
    }
}
