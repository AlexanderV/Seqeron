#pragma warning disable S3398 // the statistics functions mirror the reference's Fortran subroutines, which are file-level
using System.Collections.Concurrent;

namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// Circular binary segmentation (CBS) of copy-number log ratios — Olshen, Venkatraman, Lucito &amp; Wigler (2004),
/// Biostatistics 5:557–572, with the faster hybrid p-value and the permutation boundary of Venkatraman &amp; Olshen
/// (2007), Bioinformatics 23:657–663. Port of <c>segment()</c> of the Bioconductor package DNAcopy 1.88.0
/// (<c>R/segment.R</c>, <c>R/changepoints.R</c>, <c>src/changepoints.f</c>, <c>cbststats.f</c>,
/// <c>changepoints-wtd.f</c>, <c>cbsWtstats.f</c>, <c>tailprobs.f</c>, <c>getbdry.f</c>, <c>prune.f</c>,
/// <c>smoothCNA.f</c>; GPL (≥ 2)) for log-ratio and binary data, and of <c>segments.p()</c>
/// (<c>R/segmentp.R</c>, <c>src/segmentp.f</c>, <c>btailp</c> of <c>tailprobs.f</c>), including R's random number
/// stream, so that the same data, parameters and seed give the change points of
/// <c>set.seed(seed); segment(CNA(...))</c> and the values of a following <c>segments.p()</c>.
/// </summary>
/// <remarks>
/// <para>
/// Each chromosome is split recursively: the arc (i, j] of the current segment that maximises the two-sample
/// t statistic against the rest of the segment (the segment is treated as a circle) is found, its significance is
/// assessed by permutation (full permutation, or for segments longer than <see cref="Options.NMin"/> the hybrid
/// of the Siegmund tail approximation for long arcs and permutation of arcs of at most <see cref="Options.KMax"/>
/// probes, both with the sequential stopping boundary), and each of the up to two ends of a significant arc is
/// kept only if it passes a permutation t-test ("edge effect" removal).
/// </para>
/// <para>
/// One deliberate difference from DNAcopy: <see cref="UndoMethod.Prune"/> returns the best single change point
/// when one change point already satisfies the pruning criterion; DNAcopy 1.88.0 <c>prune.f</c> then returns the
/// last change point it enumerated (it reads the combination work array instead of the best set).
/// Binary data (<see cref="ProbeDataType.Binary"/>) is stricter than DNAcopy: values other than 0 and 1,
/// probe weights (the reference's weighted routine silently ignores the data type) and smoothing are rejected.
/// </para>
/// </remarks>
public static class CircularBinarySegmentation
{
    private const int NGrid = 100;
    private const double Tolerance = 1e-6;

    // The reference's Fortran writes these constants as default (single precision) REAL literals.
    private const double Shrink = 0.99999f;
    private const double SmallStatisticRoot = 0.1f;
    private const double ResidualGuard = 0.0001f;
    private const double BoundaryStepUp = 1.1f;
    private const double SqrtTwoPiSingle = 2.506628275f;
    private static readonly double Log2SinglePrecision = MathF.Log(2f);

    // R all.equal(diff(range(x)), 0): sqrt(.Machine$double.eps).
    private const double ConstantRangeTolerance = 1.4901161193847656e-8;

    private static readonly ConcurrentDictionary<(double Eta, int Permutations, int MaxOnes), int[]> Boundaries = new();

    /// <summary>P-value method (DNAcopy <c>p.method</c>).</summary>
    public enum PValueMethod
    {
        /// <summary>Tail approximation for long arcs plus permutation of short arcs (segments longer than nmin).</summary>
        Hybrid,

        /// <summary>Full permutation reference distribution.</summary>
        Permutation
    }

    /// <summary>Type of the probe values (DNAcopy <c>CNA(data.type=)</c>).</summary>
    public enum ProbeDataType
    {
        /// <summary>Copy-number log ratios.</summary>
        LogRatio,

        /// <summary>0/1 indicators, e.g. loss of heterozygosity per marker; segment means are proportions.</summary>
        Binary
    }

    /// <summary>Parameters of DNAcopy <c>segments.p()</c> (same defaults).</summary>
    public sealed record SegmentPValueOptions
    {
        /// <summary>The confidence level of the change-point limits is 1 − alpha (<c>alpha</c>).</summary>
        public double Alpha { get; init; } = 0.05;

        /// <summary>Number of grid points of the tail-probability integral (<c>ngrid</c>).</summary>
        public int GridPoints { get; init; } = 100;

        /// <summary>Convergence tolerance of Siegmund's ν function (<c>tol</c>).</summary>
        public double Tolerance { get; init; } = 1e-6;

        /// <summary>The change point is re-estimated within ± this many probes (<c>search.range</c>).</summary>
        public int SearchRange { get; init; } = 100;

        /// <summary>Number of permutations of the confidence limits (<c>nperm</c>).</summary>
        public int Permutations { get; init; } = 1000;
    }

    /// <summary>
    /// DNAcopy <c>segments.p()</c> result for the change point at the right end of a segment (<c>bstat</c>,
    /// <c>pval</c>, <c>lcl</c>, <c>ucl</c>).
    /// </summary>
    /// <param name="Statistic">
    /// Maximal binary-segmentation statistic of the two adjacent segments; NaN (as is the p-value, and both limits
    /// are the change point itself) when neither segment has any variation, where DNAcopy stops with an error.
    /// </param>
    /// <param name="PValue">
    /// Siegmund's tail approximation, capped at 1; approximate (values above 0.1 can have large error) and NaN when
    /// undefined (two or three probes, or no variation within the two segments).
    /// </param>
    /// <param name="LowerIndex">
    /// Lower confidence limit of the change point: 0-based index, in the chromosome's value list, of the last probe
    /// of the left segment.
    /// </param>
    /// <param name="UpperIndex">Upper confidence limit, as <paramref name="LowerIndex"/>.</param>
    public readonly record struct ChangePointEstimate(double Statistic, double PValue, int LowerIndex, int UpperIndex);

    /// <summary>Removal of change points after segmentation (DNAcopy <c>undo.splits</c>).</summary>
    public enum UndoMethod
    {
        /// <summary>Keep all change points.</summary>
        None,

        /// <summary>Fewest change points whose residual sum of squares is within (1 + UndoPrune) of the full model.</summary>
        Prune,

        /// <summary>Remove splits whose segment medians differ by less than UndoSd trimmed standard deviations.</summary>
        SdUndo
    }

    /// <summary>Parameters of DNAcopy <c>segment()</c> (same defaults) plus the RNG seed and <c>smooth.CNA</c>.</summary>
    public sealed record Options
    {
        /// <summary>Significance level for accepting a change point (<c>alpha</c>).</summary>
        public double Alpha { get; init; } = 0.01;

        /// <summary>Number of permutations (<c>nperm</c>).</summary>
        public int Permutations { get; init; } = 10000;

        /// <summary>P-value method (<c>p.method</c>).</summary>
        public PValueMethod Method { get; init; } = PValueMethod.Hybrid;

        /// <summary>Minimum number of probes of a changed arc, 2..5 (<c>min.width</c>).</summary>
        public int MinWidth { get; init; } = 2;

        /// <summary>Largest arc permuted by the hybrid method (<c>kmax</c>).</summary>
        public int KMax { get; init; } = 25;

        /// <summary>Segment length above which the hybrid method is used (<c>nmin</c> ≥ 4·kmax).</summary>
        public int NMin { get; init; } = 200;

        /// <summary>Probability of early stopping when the null hypothesis is false (<c>eta</c>).</summary>
        public double Eta { get; init; } = 0.05;

        /// <summary>Trim of the trimmed variance of successive differences (<c>trim</c>).</summary>
        public double Trim { get; init; } = 0.025;

        /// <summary>Change-point removal method (<c>undo.splits</c>).</summary>
        public UndoMethod Undo { get; init; } = UndoMethod.None;

        /// <summary>Proportional increase in residual sum of squares allowed by pruning (<c>undo.prune</c>).</summary>
        public double UndoPrune { get; init; } = 0.05;

        /// <summary>Number of trimmed standard deviations for <see cref="UndoMethod.SdUndo"/> (<c>undo.SD</c>).</summary>
        public double UndoSd { get; init; } = 3;

        /// <summary>
        /// Seed of R's default generator, as <c>set.seed(seed)</c> before <c>segment()</c>. The default is the seed
        /// CNVkit sets before calling DNAcopy (<c>cnvlib/segmentation/cbs.py</c>, <c>set.seed(0xA5EED)</c>).
        /// </summary>
        public int Seed { get; init; } = 0xA5EED;

        /// <summary>Pull single-probe outliers towards their neighbourhood first (DNAcopy <c>smooth.CNA</c>).</summary>
        public bool SmoothOutliers { get; init; }

        /// <summary>Neighbourhood half-width of <c>smooth.CNA</c> (<c>smooth.region</c>).</summary>
        public int SmoothRegion { get; init; } = 10;

        /// <summary>Outlier distance in trimmed SDs (<c>outlier.SD.scale</c>).</summary>
        public double OutlierSdScale { get; init; } = 4;

        /// <summary>Distance from the neighbourhood median an outlier is moved to, in trimmed SDs (<c>smooth.SD.scale</c>).</summary>
        public double SmoothSdScale { get; init; } = 2;

        /// <summary>Type of the probe values (<c>data.type</c>).</summary>
        public ProbeDataType DataType { get; init; } = ProbeDataType.LogRatio;

        /// <summary>
        /// When set, each segment followed by another one carries the <c>segments.p()</c> estimate of that change
        /// point (<see cref="Segment.ChangePoint"/>). The permutations continue the random number stream of the
        /// segmentation, as <c>set.seed(seed); segments.p(segment(...))</c> does.
        /// </summary>
        public SegmentPValueOptions? PValues { get; init; }
    }

    /// <summary>A segment of one chromosome.</summary>
    /// <param name="Start">0-based index of the first probe in the chromosome's value list.</param>
    /// <param name="Count">Number of probes (<c>num.mark</c>).</param>
    /// <param name="Mean">
    /// Segment mean, weighted when weights are given (<c>seg.mean</c>, not rounded to 4 decimals as DNAcopy prints it).
    /// </param>
    public readonly record struct Segment(int Start, int Count, double Mean)
    {
        /// <summary>
        /// Estimate for the change point after this segment; null for the last segment of a chromosome and when
        /// <see cref="Options.PValues"/> is not set.
        /// </summary>
        public ChangePointEstimate? ChangePoint { get; init; }
    }

    /// <summary>
    /// Segments each chromosome's log ratios. Chromosomes are processed in the given order with one random
    /// number stream, as <c>segment()</c> processes the chromosomes of one sample.
    /// </summary>
    /// <param name="chromosomes">Finite log ratios of each chromosome, in position order.</param>
    /// <param name="weights">Optional positive probe weights with the same shape (weighted CBS).</param>
    /// <param name="options">Parameters; defaults are those of DNAcopy <c>segment()</c>.</param>
    /// <returns>For each chromosome its segments in order (empty for an empty chromosome).</returns>
    /// <exception cref="ArgumentNullException">An input list is null.</exception>
    /// <exception cref="ArgumentException">A value is not finite, a weight is not positive or the shapes differ.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A parameter is outside its range.</exception>
    public static IReadOnlyList<IReadOnlyList<Segment>> SegmentChromosomes(
        IReadOnlyList<IReadOnlyList<double>> chromosomes,
        IReadOnlyList<IReadOnlyList<double>>? weights = null,
        Options? options = null)
    {
        ArgumentNullException.ThrowIfNull(chromosomes);
        options ??= new Options();
        Validate(options);

        if (weights is not null && weights.Count != chromosomes.Count)
            throw new ArgumentException("There must be one weight list per chromosome.", nameof(weights));

        var data = new double[chromosomes.Count][];
        var probeWeights = weights is null ? null : new double[chromosomes.Count][];
        for (int c = 0; c < chromosomes.Count; c++)
        {
            ArgumentNullException.ThrowIfNull(chromosomes[c]);
            data[c] = chromosomes[c].ToArray();
            if (!Array.TrueForAll(data[c], double.IsFinite))
                throw new ArgumentException("Log ratios must be finite.", nameof(chromosomes));

            if (probeWeights is null)
                continue;
            ArgumentNullException.ThrowIfNull(weights![c]);
            probeWeights[c] = weights[c].ToArray();
            if (probeWeights[c].Length != data[c].Length)
                throw new ArgumentException("Each weight list must have the length of its chromosome.", nameof(weights));
            if (!Array.TrueForAll(probeWeights[c], w => double.IsFinite(w) && w > 0))
                throw new ArgumentException("All weights must be positive.", nameof(weights));
        }

        if (options.DataType == ProbeDataType.Binary)
        {
            if (weights is not null)
                throw new ArgumentException("Binary data cannot be weighted.", nameof(weights));
            if (data.Any(d => !Array.TrueForAll(d, v => v is 0 or 1)))
                throw new ArgumentException("Binary data must be 0 or 1.", nameof(chromosomes));
        }

        double trimmedSd = options.SmoothOutliers || options.Undo == UndoMethod.SdUndo
            ? Math.Sqrt(TrimmedVariance(data.SelectMany(x => x).ToArray(), options.Trim))
            : 0;

        if (options.SmoothOutliers)
        {
            for (int c = 0; c < data.Length; c++)
                data[c] = Smooth(data[c], options.SmoothRegion, options.OutlierSdScale * trimmedSd, options.SmoothSdScale * trimmedSd);
            // segment() computes its trimmed SD from the data it receives, i.e. the smoothed data.
            if (options.Undo == UndoMethod.SdUndo)
                trimmedSd = Math.Sqrt(TrimmedVariance(data.SelectMany(x => x).ToArray(), options.Trim));
        }

        var run = new Run(options);
        var result = new Segment[data.Length][];
        for (int c = 0; c < data.Length; c++)
            result[c] = run.ChangePoints(data[c], probeWeights?[c], trimmedSd);

        // segments.p() runs after all chromosomes are segmented, on the (smoothed) data.
        if (options.PValues is { } inference)
        {
            for (int c = 0; c < data.Length; c++)
                run.EstimateChangePoints(data[c], result[c], inference);
        }

        return result;
    }

    private static void Validate(Options options)
    {
        var o = options;
        if (!(o.Alpha > 0 && o.Alpha < 1))
            throw new ArgumentOutOfRangeException(nameof(options), o.Alpha, "alpha must be in (0, 1).");
        if (o.Permutations < 1 || o.Permutations > 1_000_000)
            throw new ArgumentOutOfRangeException(nameof(options), o.Permutations, "nperm must be in [1, 1000000].");
        if (o.MinWidth < 2 || o.MinWidth > 5)
            throw new ArgumentOutOfRangeException(nameof(options), o.MinWidth, "minimum segment width should be between 2 and 5.");
        if (o.KMax < 1)
            throw new ArgumentOutOfRangeException(nameof(options), o.KMax, "kmax must be positive.");
        if (o.NMin < 4L * o.KMax)
            throw new ArgumentOutOfRangeException(nameof(options), o.NMin, "nmin should be >= 4*kmax.");
        if (!(o.Eta > 0 && o.Eta < 1))
            throw new ArgumentOutOfRangeException(nameof(options), o.Eta, "eta must be in (0, 1).");
        if (!(o.Trim >= 0 && o.Trim < 0.5))
            throw new ArgumentOutOfRangeException(nameof(options), o.Trim, "trim must be in [0, 0.5).");
        if (!Enum.IsDefined(o.Method) || !Enum.IsDefined(o.Undo))
            throw new ArgumentOutOfRangeException(nameof(options), "Unknown p-value or undo method.");
        if (!(o.UndoPrune >= 0) || !(o.UndoSd >= 0))
            throw new ArgumentOutOfRangeException(nameof(options), "undo.prune and undo.SD must be non-negative.");
        if (o.SmoothRegion < 1 || !(o.OutlierSdScale >= 0) || !(o.SmoothSdScale >= 0))
            throw new ArgumentOutOfRangeException(nameof(options), "Smoothing parameters must be non-negative (smooth.region positive).");
        if (!Enum.IsDefined(o.DataType))
            throw new ArgumentOutOfRangeException(nameof(options), o.DataType, "Unknown data type.");
        if (o.DataType == ProbeDataType.Binary && o.SmoothOutliers)
            throw new ArgumentException("Binary data are not smoothed.", nameof(options));
        if (o.PValues is not { } p)
            return;
        if (!(p.Alpha > 0 && p.Alpha < 1))
            throw new ArgumentOutOfRangeException(nameof(options), p.Alpha, "segments.p alpha must be in (0, 1).");
        if (p.GridPoints < 1 || p.GridPoints > 1_000_000)
            throw new ArgumentOutOfRangeException(nameof(options), p.GridPoints, "ngrid must be in [1, 1000000].");
        if (!(p.Tolerance > 0))
            throw new ArgumentOutOfRangeException(nameof(options), p.Tolerance, "tol must be positive.");
        if (p.SearchRange < 0)
            throw new ArgumentOutOfRangeException(nameof(options), p.SearchRange, "search.range must be non-negative.");
        if (p.Permutations < 1 || p.Permutations > 1_000_000)
            throw new ArgumentOutOfRangeException(nameof(options), p.Permutations, "nperm must be in [1, 1000000].");
    }

    /// <summary>State of one <c>segment()</c> call: parameters, boundary and the random number stream.</summary>
    private sealed class Run
    {
        private readonly Options _o;
        private readonly RDefaultRandom _random;
        private int[]? _boundary;

        public Run(Options options)
        {
            _o = options;
            _random = new RDefaultRandom(options.Seed);
        }

        // 1-based sbdry(k).
        private int Boundary(int k)
        {
            if (_boundary is null)
            {
                int maxOnes = (int)Math.Floor(_o.Permutations * _o.Alpha) + 1;
                _boundary = Boundaries.GetOrAdd((_o.Eta, _o.Permutations, maxOnes), key => SequentialBoundary(key.Eta, key.Permutations, key.MaxOnes));
            }

            return _boundary[k - 1];
        }

        /// <summary>changepoints.R: recursive splitting of one chromosome.</summary>
        public Segment[] ChangePoints(double[] data, double[]? weights, double trimmedSd)
        {
            int n = data.Length;
            if (n == 0)
                return Array.Empty<Segment>();

            var segmentEnds = new List<int> { 0, n };
            var changeLocations = new List<int>();
            while (segmentEnds.Count > 1)
            {
                int low = segmentEnds[^2];
                int current = segmentEnds[^1] - low;
                int[] split = current >= 2 * _o.MinWidth
                    ? FindChangePoints(data, weights, low, current)
                    : Array.Empty<int>();

                if (split.Length == 0)
                {
                    changeLocations.Add(segmentEnds[^1]);
                    segmentEnds.RemoveAt(segmentEnds.Count - 1);
                }
                else
                {
                    segmentEnds.InsertRange(segmentEnds.Count - 1, split.Select(p => low + p));
                }
            }

            changeLocations.Reverse();
            var lengths = new List<int>(changeLocations.Count);
            for (int i = 0, previous = 0; i < changeLocations.Count; previous = changeLocations[i], i++)
                lengths.Add(changeLocations[i] - previous);

            if (lengths.Count > 1)
            {
                if (_o.Undo == UndoMethod.Prune)
                    lengths = Prune(data, lengths, _o.UndoPrune);
                else if (_o.Undo == UndoMethod.SdUndo)
                    lengths = SdUndo(data, lengths, trimmedSd * _o.UndoSd);
            }

            var segments = new Segment[lengths.Count];
            for (int i = 0, start = 0; i < lengths.Count; start += lengths[i], i++)
                segments[i] = new Segment(start, lengths[i], Mean(data, weights, start, lengths[i]));
            return segments;
        }

        /// <summary>segmentp.R / segmentp.f: statistic, p-value and limits of each change point of a chromosome.</summary>
        public void EstimateChangePoints(double[] data, Segment[] segments, SegmentPValueOptions options)
        {
            if (segments.Length < 2)
                return;

            // segments.p() takes residuals from the segment means of the output table, rounded to 4 decimals.
            var residuals = new double[data.Length];
            foreach (var segment in segments)
            {
                double mean = RoundToFourDecimals(segment.Mean);
                for (int i = segment.Start; i < segment.Start + segment.Count; i++)
                    residuals[i] = data[i] - mean;
            }

            for (int i = 0; i < segments.Length - 1; i++)
            {
                int low = segments[i].Start;
                int k = segments[i].Count;
                int n = k + segments[i + 1].Count;
                segments[i] = segments[i] with
                {
                    ChangePoint = Estimate(data.AsSpan(low, n), residuals.AsSpan(low, n), low, k, options)
                };
            }
        }

        private ChangePointEstimate Estimate(
            ReadOnlySpan<double> segment, ReadOnlySpan<double> residuals, int low, int k, SegmentPValueOptions options)
        {
            int n = segment.Length;
            double average = StatisticsHelper.ExtendedPrecisionMean(segment);
            double sd = Math.Sqrt(StatisticsHelper.ExtendedPrecisionVariance(residuals));
            // No variation within either segment: the standardisation is undefined (DNAcopy stops with an error).
            if (!(sd > 0))
                return new ChangePointEstimate(double.NaN, double.NaN, low + k - 1, low + k - 1);

            var x = new double[n + 1];
            for (int i = 1; i <= n; i++)
                x[i] = (segment[i - 1] - average) / sd;

            // btmax: arcs [1, i] with 2 <= i <= n - 2.
            double sum = x[1], best = 0;
            for (int i = 2; i <= n - 2; i++)
            {
                sum += x[i];
                double value = n * (sum * sum) / ((double)i * (n - i));
                if (best < value)
                    best = value;
            }

            double statistic = Math.Sqrt(best);
            double pValue = BinaryTailProbability(statistic, n, options.GridPoints, options.Tolerance);
            if (pValue > 1)
                pValue = 1;

            // bsegci: permute left and right of the change point and relocate the maximum within the search range.
            int searchLow = (int)Math.Max(2, (long)k - options.SearchRange);
            int searchHigh = (int)Math.Min(n - 2, (long)k + options.SearchRange);
            // R sum(): extended precision.
            double sumK = StatisticsHelper.ExtendedPrecisionSum(x.AsSpan(1, k));

            // n / (i (n - i)), 0 for i = n.
            var factor = new double[n + 1];
            for (int i = 1; i < n; i++)
                factor[i] = n / ((double)i * (n - i));

            var permuted = new double[n + 1];
            var locations = new int[options.Permutations];
            for (int permutation = 0; permutation < locations.Length; permutation++)
            {
                PermuteBlock(x, permuted, 0, k);
                PermuteBlock(x, permuted, k, n - k);
                locations[permutation] = Relocate(permuted, factor, k, sumK, searchLow, searchHigh);
            }

            Array.Sort(locations);
            int lower = QuantileTypeOne(locations, options.Alpha / 2);
            int upper = QuantileTypeOne(locations, 1 - options.Alpha / 2);
            return new ChangePointEstimate(statistic, pValue, low + lower - 1, low + upper - 1);
        }

        // btmxci: location of the maximal two-sample statistic near the change point k.
        private static int Relocate(double[] x, double[] factor, int k, double sumK, int searchLow, int searchHigh)
        {
            double best = factor[k] * (sumK * sumK);
            int location = k;
            double sum = sumK;
            for (int i = k - 1; i >= searchLow; i--)
            {
                sum -= x[i + 1];
                double value = factor[i] * (sum * sum);
                if (best < value)
                {
                    best = value;
                    location = i;
                }
            }

            sum = sumK;
            for (int i = k + 1; i <= searchHigh; i++)
            {
                sum += x[i];
                double value = factor[i] * (sum * sum);
                if (best < value)
                {
                    best = value;
                    location = i;
                }
            }

            return location;
        }

        // xperm on x[offset+1 .. offset+length] into px.
        private void PermuteBlock(double[] x, double[] px, int offset, int length)
        {
            Array.Copy(x, offset + 1, px, offset + 1, length);
            for (int i = length; i >= 1; i--)
            {
                int j = (int)(_random.NextUniform() * i) + 1;
                (px[offset + i], px[offset + j]) = (px[offset + j], px[offset + i]);
            }
        }

        // R quantile(type = 1): the inverse of the empirical distribution function.
        private static int QuantileTypeOne(int[] sorted, double probability)
        {
            double position = sorted.Length * probability;
            int below = (int)Math.Floor(position);
            int index = position > below ? below + 1 : below;
            return sorted[Math.Clamp(index, 1, sorted.Length) - 1];
        }

        // R round(x, 4): the closer of the two 4-decimal neighbours, ties to the even one.
        private static double RoundToFourDecimals(double value)
        {
            double scaled = 10000.0 * value;
            double floor = Math.Floor(scaled);
            double below = floor / 10000.0, above = Math.Ceiling(scaled) / 10000.0;
            return above - value < value - below || (above - value == value - below && floor % 2 != 0) ? above : below;
        }

        private static double Mean(double[] data, double[]? weights, int start, int count)
        {
            if (weights is null)
                return StatisticsHelper.ExtendedPrecisionMean(data.AsSpan(start, count));

            var products = new double[count];
            for (int i = 0; i < count; i++)
                products[i] = data[start + i] * weights[start + i];
            return StatisticsHelper.ExtendedPrecisionSum(products) / StatisticsHelper.ExtendedPrecisionSum(weights.AsSpan(start, count));
        }

        // Change points of data[low .. low+n), 1-based relative positions.
        private int[] FindChangePoints(double[] data, double[]? weights, int low, int n)
        {
            var segment = data.AsSpan(low, n);
            double min = segment[0], max = segment[0];
            foreach (double v in segment)
            {
                if (v < min) min = v;
                if (v > max) max = v;
            }

            if (max - min <= ConstantRangeTolerance)
                return Array.Empty<int>();

            bool hybrid = _o.Method == PValueMethod.Hybrid && _o.NMin < n;
            double delta = hybrid ? (_o.KMax + 1.0) / n : 0;

            return weights is null
                ? Unweighted(segment, hybrid, delta)
                : Weighted(segment, weights.AsSpan(low, n), hybrid);
        }

        // changepoints.f fndcpt.
        private int[] Unweighted(ReadOnlySpan<double> segment, bool hybrid, double delta)
        {
            int n = segment.Length;
            double average = StatisticsHelper.ExtendedPrecisionMean(segment);
            var x = new double[n + 1];
            var squares = new double[n];
            for (int i = 1; i <= n; i++)
            {
                x[i] = segment[i - 1] - average;
                squares[i - 1] = x[i] * x[i];
            }

            double tss = StatisticsHelper.ExtendedPrecisionSum(squares);
            var sx = new double[n + 1];
            var px = new double[n + 1];

            bool binary = _o.DataType == ProbeDataType.Binary;
            double statistic = MaxStatistic(n, x, sx, ref tss, _o.MinWidth, binary, out int first, out int second);
            double root = Math.Sqrt(statistic);
            double threshold = statistic * Shrink;

            if (root <= SmallStatisticRoot)
                return Array.Empty<int>();

            int arc = Math.Min(second - first, n - second + first);
            if (!(root >= 7.0 && arc >= 10))
            {
                int rejections = 0;
                int allowed;
                if (hybrid)
                {
                    double tail = TailProbability(root, delta, n);
                    if (tail > _o.Alpha)
                        return Array.Empty<int>();
                    allowed = (int)((_o.Alpha - tail) * _o.Permutations);
                }
                else
                {
                    allowed = (int)(_o.Alpha * _o.Permutations);
                }

                int k = allowed * (allowed + 1) / 2 + 1;
                for (int permutation = 1; permutation <= _o.Permutations; permutation++)
                {
                    Permute(n, x, px);
                    double permuted = hybrid
                        ? MaxShortArcStatistic(n, _o.KMax, tss, px, sx, _o.MinWidth, binary)
                        : PermutedMaxStatistic(n, ref tss, px, sx, _o.MinWidth, binary);
                    if (threshold <= permuted)
                    {
                        rejections++;
                        k++;
                    }

                    if (rejections > allowed)
                        return Array.Empty<int>();
                    if (permutation >= Boundary(k))
                        break;
                }
            }

            if (second == n)
                return new[] { first };
            if (first == 0)
                return new[] { second };

            var result = new List<int>(2);
            if (EdgePValue(first, second - first, second, x, 0, px) <= _o.Alpha)
                result.Add(first);
            if (EdgePValue(second - first, n - second, n - first, x, first, px) <= _o.Alpha)
                result.Add(second);
            return result.ToArray();
        }

        // changepoints-wtd.f wfindcpt.
        private int[] Weighted(ReadOnlySpan<double> segment, ReadOnlySpan<double> segmentWeights, bool hybrid)
        {
            int n = segment.Length;
            var wts = new double[n + 1];
            var rwts = new double[n + 1];
            var cwts = new double[n + 1];
            var products = new double[n];
            for (int i = 1; i <= n; i++)
            {
                wts[i] = segmentWeights[i - 1];
                rwts[i] = Math.Sqrt(wts[i]);
                products[i - 1] = segment[i - 1] * wts[i];
            }

            double total = StatisticsHelper.ExtendedPrecisionSum(segmentWeights);
            // R cumsum accumulates in long double; only the rounded prefix sums are used.
            var prefix = StatisticsHelper.ExtendedPrecisionCumulativeSum(segmentWeights);
            double rootTotal = Math.Sqrt(total);
            for (int i = 1; i <= n; i++)
                cwts[i] = prefix[i - 1] / rootTotal;

            double average = StatisticsHelper.ExtendedPrecisionSum(products) / total;
            var x = new double[n + 1];
            var squares = new double[n];
            for (int i = 1; i <= n; i++)
            {
                x[i] = segment[i - 1] - average;
                squares[i - 1] = wts[i] * (x[i] * x[i]);
            }

            double tss = StatisticsHelper.ExtendedPrecisionSum(squares);
            var sx = new double[n + 1];
            var px = new double[n + 1];

            double statistic = WeightedMaxStatistic(n, x, wts, ref tss, sx, cwts, _o.MinWidth, out int first, out int second);
            double root = Math.Sqrt(statistic);
            double threshold = statistic * Shrink;

            if (root <= SmallStatisticRoot)
                return Array.Empty<int>();

            int arc = Math.Min(second - first, n - second + first);
            if (!(root >= 7.0 && arc >= 10))
            {
                int rejections = 0;
                int allowed;
                double[]? minArcWeights = null;
                if (hybrid)
                {
                    minArcWeights = MinimumArcWeights(n, cwts, _o.KMax, out double delta);
                    double tail = TailProbability(root, delta, n);
                    if (tail > _o.Alpha)
                        return Array.Empty<int>();
                    allowed = (int)((_o.Alpha - tail) * _o.Permutations);
                }
                else
                {
                    allowed = (int)(_o.Alpha * _o.Permutations);
                }

                int k = allowed * (allowed + 1) / 2 + 1;
                for (int permutation = 1; permutation <= _o.Permutations; permutation++)
                {
                    WeightedPermute(n, x, px, rwts);
                    double permuted = hybrid
                        ? WeightedMaxShortArcStatistic(n, _o.KMax, px, wts, sx, cwts, minArcWeights!, _o.MinWidth)
                        : WeightedPermutedMaxStatistic(n, px, wts, sx, cwts, _o.MinWidth);
                    if (threshold <= permuted)
                    {
                        rejections++;
                        k++;
                    }

                    if (rejections > allowed)
                        return Array.Empty<int>();
                    if (permutation >= Boundary(k))
                        break;
                }
            }

            if (second == n)
                return new[] { first };
            if (first == 0)
                return new[] { second };

            var result = new List<int>(2);
            if (WeightedEdgePValue(first, second - first, second, x, 0, px, wts, rwts) <= _o.Alpha)
                result.Add(first);
            if (WeightedEdgePValue(second - first, n - second, n - first, x, first, px, wts, rwts) <= _o.Alpha)
                result.Add(second);
            return result.ToArray();
        }

        // changepoints.f xperm.
        private void Permute(int n, double[] x, double[] px)
        {
            Array.Copy(x, px, n + 1);
            for (int i = n; i >= 1; i--)
            {
                int j = (int)(_random.NextUniform() * i) + 1;
                (px[i], px[j]) = (px[j], px[i]);
            }
        }

        // changepoints-wtd.f wxperm.
        private void WeightedPermute(int n, double[] x, double[] px, double[] rwts)
        {
            for (int i = 1; i <= n; i++)
                px[i] = x[i] * rwts[i];
            for (int i = n; i >= 1; i--)
            {
                int j = (int)(_random.NextUniform() * i) + 1;
                double value = px[i];
                px[i] = px[j] / rwts[i];
                px[j] = value;
            }
        }

        // changepoints.f tpermp on x[offset+1 .. offset+n] split into n1 and n2 probes.
        private double EdgePValue(int n1, int n2, int n, double[] x, int offset, double[] px)
        {
            if (n1 == 1 || n2 == 1)
                return 1.0;

            double rn1 = n1, rn2 = n2, rn = rn1 + rn2;
            double sum1 = 0, tss = 0;
            for (int i = 1; i <= n1; i++)
            {
                px[i] = x[offset + i];
                sum1 += x[offset + i];
                tss += x[offset + i] * x[offset + i];
            }

            double sum2 = 0;
            for (int i = n1 + 1; i <= n; i++)
            {
                px[i] = x[offset + i];
                sum2 += x[offset + i];
                tss += x[offset + i] * x[offset + i];
            }

            double mean = (sum1 + sum2) / rn;
            tss -= rn * (mean * mean);
            int m1;
            double rm1, observed, t;
            if (n1 <= n2)
            {
                m1 = n1;
                rm1 = rn1;
                observed = Shrink * Math.Abs(sum1 / rn1 - mean);
                t = observed * observed * rn1 * rn / rn2;
            }
            else
            {
                m1 = n2;
                rm1 = rn2;
                observed = Shrink * Math.Abs(sum2 / rn2 - mean);
                t = observed * observed * rn2 * rn / rn1;
            }

            int rejections = 0;
            t /= (tss - t) / (rn - 2.0);
            if (!(t > 25 && m1 >= 10))
            {
                for (int permutation = 0; permutation < _o.Permutations; permutation++)
                {
                    double sum = 0;
                    for (int i = n; i >= n - m1 + 1; i--)
                    {
                        int j = (int)(_random.NextUniform() * i) + 1;
                        (px[i], px[j]) = (px[j], px[i]);
                        sum += px[i];
                    }

                    if (observed <= Math.Abs(sum / rm1 - mean))
                        rejections++;
                }
            }

            return (double)rejections / _o.Permutations;
        }

        // changepoints-wtd.f wtpermp.
        private double WeightedEdgePValue(int n1, int n2, int n, double[] x, int offset, double[] px, double[] wts, double[] rwts)
        {
            if (n1 == 1 || n2 == 1)
                return 1.0;

            double sum1 = 0, tss = 0, rn1 = 0;
            for (int i = 1; i <= n1; i++)
            {
                double xi = x[offset + i], wi = wts[offset + i];
                px[i] = xi * rwts[offset + i];
                sum1 += wi * xi;
                tss += wi * (xi * xi);
                rn1 += wi;
            }

            double sum2 = 0, rn2 = 0;
            for (int i = n1 + 1; i <= n; i++)
            {
                double xi = x[offset + i], wi = wts[offset + i];
                px[i] = xi; // as in the reference, the second part is not rescaled
                sum2 += wi * xi;
                tss += wi * (xi * xi);
                rn2 += wi;
            }

            double rn = rn1 + rn2;
            double mean = (sum1 + sum2) / rn;
            tss -= rn * (mean * mean);
            int m1;
            double rm1, observed, t;
            if (n1 <= n2)
            {
                m1 = n1;
                rm1 = rn1;
                observed = Shrink * Math.Abs(sum1 / rn1 - mean);
                t = observed * observed * rn1 * rn / rn2;
            }
            else
            {
                m1 = n2;
                rm1 = rn2;
                observed = Shrink * Math.Abs(sum2 / rn2 - mean);
                t = observed * observed * rn2 * rn / rn1;
            }

            int rejections = 0;
            t /= (tss - t) / (n - 2.0);
            if (!(t > 25 && m1 >= 10))
            {
                for (int permutation = 0; permutation < _o.Permutations; permutation++)
                {
                    double sum = 0;
                    for (int i = n; i >= n - m1 + 1; i--)
                    {
                        int j = (int)(_random.NextUniform() * i) + 1;
                        (px[i], px[j]) = (px[j], px[i]);
                        sum += px[i] * rwts[offset + i];
                    }

                    if (observed <= Math.Abs(sum / rm1 - mean))
                        rejections++;
                }
            }

            return (double)rejections / _o.Permutations;
        }
    }

    #region Unweighted statistics (cbststats.f)

    /// <summary>Blocks of about √n probes with the extrema of their partial sums (1-based, as the Fortran).</summary>
    private sealed class Blocks
    {
        public readonly int Count;
        public readonly int[] End;
        public readonly double[] Max, Min;
        public readonly int[] ArgMax, ArgMin;
        public double GlobalMin, GlobalMax;
        public int GlobalArgMin, GlobalArgMax;

        public Blocks(int n, int count)
        {
            Count = count;
            End = new int[count + 1];
            Max = new double[count + 1];
            Min = new double[count + 1];
            ArgMax = new int[count + 1];
            ArgMin = new int[count + 1];
            for (int i = 1; i <= count; i++)
                End[i] = Nint((double)n * ((double)i / count));
        }

        public int Start(int block) => block == 1 ? 1 : End[block - 1] + 1;

        // Partial sums of values (weighted when wts is given) into sx, with block and global extrema.
        public void Accumulate(int n, double[] values, double[]? wts, double[] sx)
        {
            int low = 1;
            double sum = 0;
            GlobalMin = 0;
            GlobalMax = 0;
            GlobalArgMin = n;
            GlobalArgMax = n;
            for (int j = 1; j <= Count; j++)
            {
                sx[low] = sum + (wts is null ? values[low] : values[low] * wts[low]);
                double min = sx[low], max = sx[low];
                int argMin = low, argMax = low;
                for (int i = low + 1; i <= End[j]; i++)
                {
                    sx[i] = sx[i - 1] + (wts is null ? values[i] : values[i] * wts[i]);
                    if (sx[i] < min) { min = sx[i]; argMin = i; }
                    if (sx[i] > max) { max = sx[i]; argMax = i; }
                }

                ArgMin[j] = argMin;
                ArgMax[j] = argMax;
                Min[j] = min;
                Max[j] = max;
                if (min < GlobalMin) { GlobalMin = min; GlobalArgMin = argMin; }
                if (max > GlobalMax) { GlobalMax = max; GlobalArgMax = argMax; }
                sum = sx[End[j]];
                low = End[j] + 1;
            }
        }
    }

    private static int Nint(double value) => (int)Math.Round(value, MidpointRounding.AwayFromZero);

    private static Blocks SquareRootBlocks(int n) => new(n, n >= 50 ? Nint(Math.Sqrt(n)) : 1);

    // tmaxo: maximal statistic over all arcs of the observed data and the arc achieving it.
    private static double MaxStatistic(int n, double[] x, double[] sx, ref double tss, int al0, bool binary, out int first, out int second)
    {
        double bss = MaxBetweenSumOfSquares(n, x, sx, al0, binary, constantIsZero: true, out first, out second);
        return Studentize(bss, ref tss, n, binary);
    }

    // tmaxp: the same maximum for permuted data.
    private static double PermutedMaxStatistic(int n, ref double tss, double[] px, double[] sx, int al0, bool binary)
    {
        double bss = MaxBetweenSumOfSquares(n, px, sx, al0, binary, constantIsZero: false, out _, out _);
        return Studentize(bss, ref tss, n, binary);
    }

    // Log ratios: divide by the residual variance. Binary data (ibin): divide by the null variance tss / n.
    // As in the reference, a degenerate total sum of squares is replaced and stays replaced.
    private static double Studentize(double bss, ref double tss, int n, bool binary)
    {
        if (binary)
        {
            if (tss <= ResidualGuard)
                tss = 1.0;
            return bss / (tss / n);
        }

        if (tss <= bss + ResidualGuard)
            tss = bss + 1.0;
        return bss / ((tss - bss) / (n - 2.0));
    }

    // (maximal partial-sum difference)², with the continuity correction of 0.5 for binary data (ibin).
    private static double SquaredDifference(double difference, bool binary)
    {
        if (binary)
            difference -= 0.5;
        return difference * difference;
    }

    private static double MaxBetweenSumOfSquares(
        int n, double[] x, double[] sx, int al0, bool binary, bool constantIsZero, out int tmaxi, out int tmaxj)
    {
        double rn = n;
        var blocks = SquareRootBlocks(n);
        int nb = blocks.Count;
        blocks.Accumulate(n, x, null, sx);

        double psdiff = blocks.GlobalMax - blocks.GlobalMin;
        double rj = Math.Abs(blocks.GlobalArgMax - blocks.GlobalArgMin);
        double bssmax = rn / (rj * (rn - rj)) * SquaredDifference(psdiff, binary);
        tmaxi = Math.Min(blocks.GlobalArgMax, blocks.GlobalArgMin);
        tmaxj = Math.Max(blocks.GlobalArgMax, blocks.GlobalArgMin);
        if (constantIsZero && psdiff <= 0)
            return 0;

        int nb2 = nb * (nb + 1) / 2;
        var bound = new double[nb2 + 1];
        var sortKey = new double[nb2 + 1];
        var blockI = new int[nb2 + 1];
        var blockJ = new int[nb2 + 1];
        var order = new int[nb2 + 1];
        var arcLength = new int[nb2 + 1];

        double rnov2 = rn / 2;
        int l = 0;
        int nal0 = n - al0;
        for (int i = 1; i <= nb; i++)
        {
            for (int j = i; j <= nb; j++)
            {
                int ilo = blocks.Start(i), ihi = blocks.End[i];
                int jlo = blocks.Start(j), jhi = blocks.End[j];
                int alenhi = Math.Min(jhi - ilo, nal0);
                double rjhi = alenhi;
                int alenlo = i == j ? 1 : jlo - ihi;
                if (alenlo < al0) alenlo = al0;
                double sij1 = Math.Abs(blocks.Max[j] - blocks.Min[i]);
                double sij2 = Math.Abs(blocks.Max[i] - blocks.Min[j]);
                double sijmx = Math.Max(sij1, sij2);
                double rjlo = alenlo;
                double limit = rn / Math.Min(rjlo * (rn - rjlo), rjhi * (rn - rjhi)) * SquaredDifference(sijmx, binary);
                if (!(bssmax <= limit))
                    continue;

                l++;
                order[l] = l;
                blockI[l] = i;
                blockJ[l] = j;
                bound[l] = limit;
                double sij;
                if (sij1 > sij2)
                {
                    arcLength[l] = Math.Abs(blocks.ArgMax[j] - blocks.ArgMin[i]);
                    sij = sij1;
                }
                else
                {
                    arcLength[l] = Math.Abs(blocks.ArgMin[j] - blocks.ArgMax[i]);
                    sij = sij2;
                }

                double length = arcLength[l];
                sortKey[l] = rn / (length * (rn - length)) * SquaredDifference(sij, binary);
            }
        }

        SortWithIndex(sortKey, order, l);

        for (int position = l; position >= 1; position--)
        {
            int k = order[position];
            if (!(bssmax <= bound[k]))
                continue;

            int bi = blockI[k], bj = blockJ[k];
            int alenmax = arcLength[k];
            int ilo = blocks.Start(bi), ihi = blocks.End[bi];
            int jlo = blocks.Start(bj), jhi = blocks.End[bj];
            int alenhi = Math.Min(jhi - ilo, nal0);
            double rjhi = alenhi;
            int alenlo = bi == bj ? 1 : jlo - ihi;
            if (alenlo < al0) alenlo = al0;
            double rjlo = alenlo;

            if (alenmax > n - alenmax) alenmax = n - alenmax;

            if (rjlo <= rnov2 && alenlo <= alenmax)
            {
                for (int i2j = alenlo; i2j <= alenmax; i2j++)
                    ScanArcLength(i2j, ilo, ihi, jlo, jhi, sx, rn, binary, ref bssmax, ref tmaxi, ref tmaxj);
            }

            alenmax = n - alenmax;
            if (rjhi >= rnov2 && alenhi >= alenmax)
            {
                for (int i2j = alenhi; i2j >= alenmax; i2j--)
                    ScanArcLength(i2j, ilo, ihi, jlo, jhi, sx, rn, binary, ref bssmax, ref tmaxi, ref tmaxj);
            }
        }

        return bssmax;
    }

    private static void ScanArcLength(
        int i2j, int ilo, int ihi, int jlo, int jhi, double[] sx, double rn, bool binary, ref double bssmax, ref int tmaxi, ref int tmaxj)
    {
        int ixlo = Math.Max(0, jlo - ilo - i2j);
        int ixhi = Math.Max(0, ihi + i2j - jhi);
        double max = 0;
        int argument = 0;
        for (int i = ilo + ixlo; i <= ihi - ixhi; i++)
        {
            double difference = Math.Abs(sx[i + i2j] - sx[i]);
            if (max < difference)
            {
                max = difference;
                argument = i;
            }
        }

        double rj = i2j;
        double bss = rn / (rj * (rn - rj)) * SquaredDifference(max, binary);
        if (bss > bssmax)
        {
            bssmax = bss;
            tmaxi = argument;
            tmaxj = argument + i2j;
        }
    }

    // htmaxp: maximum over arcs of at most k probes, for the hybrid permutation.
    private static double MaxShortArcStatistic(int n, int k, double tss, double[] px, double[] sx, int al0, bool binary)
    {
        double rn = n;
        int nb = (int)(rn / k);
        var blocks = new Blocks(n, nb);
        blocks.Accumulate(n, px, null, sx);
        double max = 0;

        double Arc(double difference, int length)
        {
            double rj = length;
            return rn / (rj * (rn - rj)) * SquaredDifference(difference, binary);
        }

        for (int j = 1; j <= nb; j++)
        {
            int length = Math.Abs(blocks.ArgMin[j] - blocks.ArgMax[j]);
            if (length <= k && length >= al0)
            {
                double bss = Arc(blocks.Max[j] - blocks.Min[j], length);
                if (max < bss) max = bss;
            }
        }

        // Arcs within a block.
        void Within(int block, int ilo, int ihi)
        {
            double difference = blocks.Max[block] - blocks.Min[block];
            for (int j = al0; j <= k; j++)
            {
                if (Arc(difference, j) < max) return;
                double sxmx = 0;
                for (int i = ilo; i <= ihi - j; i++)
                {
                    double d = Math.Abs(sx[i + j] - sx[i]);
                    if (sxmx < d) sxmx = d;
                }

                double bss = Arc(sxmx, j);
                if (max < bss) max = bss;
            }
        }

        Within(1, 1, blocks.End[1]);

        // Minor arcs spanning the end (n).
        double spanning = Math.Max(Math.Abs(blocks.Max[1] - blocks.Min[nb]), Math.Abs(blocks.Max[nb] - blocks.Min[1]));
        for (int j = al0; j <= k; j++)
        {
            if (Arc(spanning, j) < max) break;
            double sxmx = 0;
            int nmj = n - j;
            for (int i = 1; i <= j; i++)
            {
                double d = Math.Abs(sx[i + nmj] - sx[i]);
                if (sxmx < d) sxmx = d;
            }

            double bss = Arc(sxmx, j);
            if (max < bss) max = bss;
        }

        for (int l = 2; l <= nb; l++)
        {
            int ilo = blocks.End[l - 1] + 1;
            Within(l, ilo, blocks.End[l]);
            double across = Math.Max(Math.Abs(blocks.Max[l] - blocks.Min[l - 1]), Math.Abs(blocks.Max[l - 1] - blocks.Min[l]));
            for (int j = al0; j <= k; j++)
            {
                if (Arc(across, j) < max) break;
                double sxmx = 0;
                for (int i = ilo - j; i <= ilo - 1; i++)
                {
                    double d = Math.Abs(sx[i + j] - sx[i]);
                    if (sxmx < d) sxmx = d;
                }

                double bss = Arc(sxmx, j);
                if (max < bss) max = bss;
            }
        }

        if (binary)
        {
            if (tss <= 0.0001)
                tss = 1.0;
            return max / (tss / rn);
        }

        if (tss <= max + 0.0001)
            tss = max + 1.0;
        return max / ((tss - max) / (rn - 2.0));
    }

    #endregion

    #region Weighted statistics (cbsWtstats.f)

    private static double WeightedMaxStatistic(
        int n, double[] x, double[] wts, ref double tss, double[] sx, double[] cwts, int al0, out int first, out int second)
    {
        var blocks = SquareRootBlocks(n);
        blocks.Accumulate(n, x, wts, sx);
        first = 0;
        second = 0;
        double bss = 0;
        if (blocks.GlobalMax - blocks.GlobalMin > 0)
            bss = WeightedSearch(n, blocks, sx, cwts, al0, out first, out second);
        if (tss <= bss + ResidualGuard)
            tss = bss + 1.0;
        return bss / ((tss - bss) / (n - 2.0));
    }

    private static double WeightedPermutedMaxStatistic(int n, double[] px, double[] wts, double[] sx, double[] cwts, int al0)
    {
        var blocks = SquareRootBlocks(n);
        blocks.Accumulate(n, px, wts, sx);
        double ssq = 0;
        for (int i = 1; i <= n; i++)
            ssq += px[i] * px[i] * wts[i];
        double ratio = sx[n] / cwts[n];
        double tss = ssq - ratio * ratio;
        double bss = WeightedSearch(n, blocks, sx, cwts, al0, out _, out _);
        if (tss <= bss + ResidualGuard)
            tss = bss + 1.0;
        return bss / ((tss - bss) / (n - 2.0));
    }

    private static double WeightedSearch(int n, Blocks blocks, double[] sx, double[] cwts, int al0, out int tmaxi, out int tmaxj)
    {
        int nb = blocks.Count;
        double psdiff = blocks.GlobalMax - blocks.GlobalMin;
        double psrn = cwts[n];
        double psrj = Math.Abs(cwts[blocks.GlobalArgMax] - cwts[blocks.GlobalArgMin]);
        double bssmax = psdiff * psdiff / (psrj * (psrn - psrj));
        tmaxi = Math.Min(blocks.GlobalArgMax, blocks.GlobalArgMin);
        tmaxj = Math.Max(blocks.GlobalArgMax, blocks.GlobalArgMin);

        int nb2 = nb * (nb + 1) / 2;
        var bound = new double[nb2 + 1];
        var sortKey = new double[nb2 + 1];
        var blockI = new int[nb2 + 1];
        var blockJ = new int[nb2 + 1];
        var order = new int[nb2 + 1];
        var arcWeight = new double[nb2 + 1];

        double psrnov2 = psrn / 2;
        int l = 0;
        int nal0 = n - al0;
        for (int i = 1; i <= nb; i++)
        {
            for (int j = i; j <= nb; j++)
            {
                int ilo = blocks.Start(i), ihi = blocks.End[i];
                int jlo = blocks.Start(j), jhi = blocks.End[j];
                double awthi = cwts[jhi] - cwts[ilo];
                if (jhi - ilo > nal0)
                {
                    awthi = 0;
                    for (int k = 1; k <= al0; k++)
                        awthi = Math.Max(awthi, cwts[nal0 + k] - cwts[k]);
                }

                double awtlo;
                if (i == j)
                {
                    awtlo = cwts[ilo + al0] - cwts[ilo];
                    for (int k = ilo + 1; k <= ihi - al0; k++)
                        awtlo = Math.Min(awtlo, cwts[k + al0] - cwts[k]);
                }
                else if (i + 1 == j)
                {
                    awtlo = cwts[jlo] - cwts[jlo - al0];
                    for (int k = jlo - al0 + 1; k <= ihi; k++)
                        awtlo = Math.Min(awtlo, cwts[k + al0] - cwts[k]);
                }
                else
                {
                    awtlo = cwts[jlo] - cwts[ihi];
                }

                double sij1 = Math.Abs(blocks.Max[j] - blocks.Min[i]);
                double sij2 = Math.Abs(blocks.Max[i] - blocks.Min[j]);
                double sijmx = Math.Max(sij1, sij2);
                double limit = sijmx * sijmx / Math.Min(awtlo * (psrn - awtlo), awthi * (psrn - awthi));
                if (!(bssmax <= limit))
                    continue;

                l++;
                order[l] = l;
                blockI[l] = i;
                blockJ[l] = j;
                bound[l] = limit;
                double sij;
                if (sij1 > sij2)
                {
                    arcWeight[l] = Math.Abs(cwts[blocks.ArgMax[j]] - cwts[blocks.ArgMin[i]]);
                    sij = sij1;
                }
                else
                {
                    arcWeight[l] = Math.Abs(cwts[blocks.ArgMin[j]] - cwts[blocks.ArgMax[i]]);
                    sij = sij2;
                }

                sortKey[l] = sij * sij / (arcWeight[l] * (psrn - arcWeight[l]));
            }
        }

        SortWithIndex(sortKey, order, l);

        for (int position = l; position >= 1; position--)
        {
            int k = order[position];
            if (!(bssmax <= bound[k]))
                continue;

            int bi = blockI[k], bj = blockJ[k];
            double awtmax = arcWeight[k];
            int ilo = blocks.Start(bi), ihi = blocks.End[bi];
            int jlo = blocks.Start(bj), jhi = blocks.End[bj];
            double awthi = cwts[jhi] - cwts[ilo];
            double awtlo = bi == bj ? 0 : cwts[jlo] - cwts[ihi];

            if (awtmax > psrn - awtmax) awtmax = psrn - awtmax;

            if (awtlo <= psrnov2)
            {
                int ihi1 = bi == bj ? ihi - al0 : ihi;
                for (int i = ihi1; i >= ilo; i--)
                {
                    for (int j = Math.Max(i + al0, jlo); j <= jhi; j++)
                    {
                        double weight = cwts[j] - cwts[i];
                        if (weight <= awtmax)
                        {
                            double difference = sx[j] - sx[i];
                            double bss = difference * difference / (weight * (psrn - weight));
                            if (bss > bssmax)
                            {
                                bssmax = bss;
                                tmaxi = i;
                                tmaxj = j;
                            }
                        }
                    }
                }
            }

            awtmax = psrn - awtmax;
            if (awthi >= psrnov2)
            {
                for (int i = ilo; i <= ihi; i++)
                {
                    int jhi1 = bi == 1 && bj == nb ? Math.Min(jhi, jhi - al0 + i) : jhi;
                    for (int j = jhi1; j >= jlo; j--)
                    {
                        double weight = cwts[j] - cwts[i];
                        if (weight >= awtmax)
                        {
                            double difference = sx[j] - sx[i];
                            double bss = difference * difference / (weight * (psrn - weight));
                            if (bss > bssmax)
                            {
                                bssmax = bss;
                                tmaxi = i;
                                tmaxj = j;
                            }
                        }
                    }
                }
            }
        }

        return bssmax;
    }

    private static double WeightedMaxShortArcStatistic(
        int n, int k, double[] px, double[] wts, double[] sx, double[] cwts, double[] mncwt, int al0)
    {
        int nb = (int)((double)n / k);
        var blocks = new Blocks(n, nb);
        blocks.Accumulate(n, px, wts, sx);
        double ssq = 0;
        for (int i = 1; i <= n; i++)
            ssq += wts[i] * (px[i] * px[i]);
        double rn = cwts[n];
        double max = 0;

        void Arc(int from, int to)
        {
            double rj = cwts[to] - cwts[from];
            double difference = sx[to] - sx[from];
            double bss = difference * difference / (rj * (rn - rj));
            if (bss > max) max = bss;
        }

        for (int j = 1; j <= nb; j++)
        {
            int length = Math.Abs(blocks.ArgMin[j] - blocks.ArgMax[j]);
            if (length <= k && length >= al0)
            {
                double rj = Math.Abs(cwts[blocks.ArgMax[j]] - cwts[blocks.ArgMin[j]]);
                double difference = blocks.Max[j] - blocks.Min[j];
                double bss = difference * difference / (rj * (rn - rj));
                if (max < bss) max = bss;
            }
        }

        double ratio = sx[n] / rn;
        double tss = ssq - ratio * ratio;

        bool Bounded(double differenceSquared, int length) => differenceSquared / (mncwt[length] * (rn - mncwt[length])) < max;

        void Within(int block, int ilo, int ihi)
        {
            double difference = blocks.Max[block] - blocks.Min[block];
            for (int j = al0; j <= k; j++)
            {
                if (Bounded(difference * difference, j)) return;
                for (int i = ilo; i <= ihi - j; i++)
                    Arc(i, i + j);
            }
        }

        Within(1, 1, blocks.End[1]);

        double spanning = Math.Max(Math.Abs(blocks.Max[1] - blocks.Min[nb]), Math.Abs(blocks.Max[nb] - blocks.Min[1]));
        for (int j = al0; j <= k; j++)
        {
            if (Bounded(spanning * spanning, j)) break;
            for (int i = 1; i <= j; i++)
                Arc(i, i + n - j);
        }

        for (int l = 2; l <= nb; l++)
        {
            int ilo = blocks.End[l - 1] + 1;
            Within(l, ilo, blocks.End[l]);
            double across = Math.Max(Math.Abs(blocks.Max[l] - blocks.Min[l - 1]), Math.Abs(blocks.Max[l - 1] - blocks.Min[l]));
            for (int j = al0; j <= k; j++)
            {
                if (Bounded(across * across, j)) break;
                for (int i = ilo - j; i <= ilo - 1; i++)
                    Arc(i, i + j);
            }
        }

        if (tss <= max + 0.0001)
            tss = max + 1.0;
        return max / ((tss - max) / (n - 2.0));
    }

    // getmncwt: smallest weight of an arc of j probes (or of its complement), j = 1..k, and delta for k+1.
    private static double[] MinimumArcWeights(int n, double[] cwts, int k, out double delta)
    {
        double rn = cwts[n];
        var minimum = new double[k + 1];
        for (int j = 1; j <= k; j++)
            minimum[j] = Smallest(j);
        delta = Smallest(k + 1) / cwts[n];
        return minimum;

        double Smallest(int j)
        {
            double value = cwts[j];
            int nmj = n - j;
            for (int i = 1; i <= nmj; i++)
                value = Math.Min(value, cwts[i + j] - cwts[i]);
            for (int i = 1; i <= j; i++)
                value = Math.Min(value, rn - (cwts[i + nmj] - cwts[i]));
            return value;
        }
    }

    #endregion

    #region Tail probability (tailprobs.f)

    // tailp: two-sided tail approximation of the CBS statistic (Siegmund 1988; Yao 1989).
    private static double TailProbability(double b, double delta, int m)
    {
        double step = (0.5 - delta) / NGrid;
        double scaled = b / Math.Sqrt(m);
        double lower = 0.5 - step;
        double t = 0.5 - 0.5 * step;
        double sum = 0;
        for (int i = 0; i < NGrid; i++)
        {
            lower += step;
            t += step;
            double x = scaled / Math.Sqrt(t * (1 - t));
            double nu = Nu(x, Tolerance);
            sum += nu * nu * IntegralOfInverseSquare(lower, step);
        }

        double tail = 9.973557e-2 * (b * b * b) * Math.Exp(-(b * b) / 2) * sum;
        return 2.0 * tail;
    }

    // btailp: tail approximation of the binary-segmentation statistic (Siegmund 1986, p. 387).
    private static double BinaryTailProbability(double b, int m, int gridPoints, double tolerance)
    {
        double lower = b * Math.Sqrt(1.0 / (m - 2) - 1.0 / m);
        double upper = b * Math.Sqrt(1.0 / 2 - 1.0 / m);
        double step = (upper - lower) / gridPoints;

        double x = lower;
        double previous = Nu(x + b * b / (m * x), tolerance) / x;
        double sum = 0;
        for (int i = 0; i < gridPoints; i++)
        {
            x += step;
            double current = Nu(x + b * b / (m * x), tolerance) / x;
            sum += (current + previous) * step;
            previous = current;
        }

        double integral = b * Math.Exp(-(b * b) / 2) * sum / SqrtTwoPiSingle;
        return integral + 2 * (1.0 - 0.5 * StatisticsHelper.Erfc(-b / Math.Sqrt(2)));
    }

    // Integral of 1/(t(1-t))^2 from x to x+a.
    private static double IntegralOfInverseSquare(double x, double a)
    {
        double y = x + a - 0.5;
        double value = 8.0 * y / (1.0 - 4.0 * (y * y)) + 2.0 * Math.Log((1.0 + 2.0 * y) / (1.0 - 2.0 * y));
        y = x - 0.5;
        return value - 8.0 * y / (1.0 - 4.0 * (y * y)) - 2.0 * Math.Log((1.0 + 2.0 * y) / (1.0 - 2.0 * y));
    }

    private static double Nu(double x, double tolerance)
    {
        if (!(x > 0.01))
            return Math.Exp(-0.583 * x);

        double current = Math.Log(2.0) - 2 * Math.Log(x);
        double previous = current;
        int k = 2;
        double dk = 0;

        void Add(int terms)
        {
            for (int i = 0; i < terms; i++)
            {
                dk += 1;
                double xk = -x * Math.Sqrt(dk) / 2.0;
                current -= 2.0 * (0.5 * StatisticsHelper.Erfc(-xk / Math.Sqrt(2))) / dk;
            }
        }

        Add(k);
        while (Math.Abs((current - previous) / current) > tolerance)
        {
            previous = current;
            Add(k);
            k *= 2;
        }

        return Math.Exp(current);
    }

    #endregion

    #region Sequential boundary (getbdry.f)

    /// <summary>
    /// DNAcopy <c>getbdry(eta, nperm, max.ones)</c>: the sequential stopping boundary of the permutation test;
    /// entry j(j−1)/2 + i (1-based) is the number of permutations after which the test rejects the null when
    /// fewer than i of them exceeded the observed statistic and at most j − 1 are allowed.
    /// </summary>
    /// <param name="eta">Probability of early stopping when the null hypothesis is false, in (0, 1).</param>
    /// <param name="nperm">Number of permutations.</param>
    /// <param name="maxOnes">Largest number of exceedances + 1, in [1, nperm].</param>
    /// <returns>The maxOnes(maxOnes+1)/2 boundary entries.</returns>
    public static int[] SequentialBoundary(double eta, int nperm, int maxOnes)
    {
        if (!(eta > 0 && eta < 1))
            throw new ArgumentOutOfRangeException(nameof(eta), eta, "eta must be in (0, 1).");
        ArgumentOutOfRangeException.ThrowIfLessThan(nperm, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxOnes, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(maxOnes, nperm);

        var boundary = new int[(long)maxOnes * (maxOnes + 1) / 2];
        static double LogChoose(int n, int k) => StatisticsHelper.LogChooseAccurate(n, k);

        // phyper(k, ones, nperm - ones, draws): P(X <= k) of the hypergeometric distribution.
        double Cdf(int k, int ones, int draws)
        {
            int lowest = Math.Max(0, draws - (nperm - ones));
            if (k >= Math.Min(ones, draws))
                return 1.0;
            if (k < lowest)
                return 0.0;

            double term = Math.Exp(LogChoose(ones, k) + LogChoose(nperm - ones, draws - k) - LogChoose(nperm, draws));
            double sum = term;
            // Terms are summed downwards from k; stop once they no longer change the sum (they decrease
            // monotonically below the mode).
            for (int x = k; x > lowest; x--)
            {
                double next = term * x * (nperm - ones - draws + x) / ((double)(ones - x + 1) * (draws - x + 1));
                sum += next;
                if (next < term && next < 1e-18 * sum)
                    break;
                term = next;
            }

            return sum;
        }

        // etabdry: entry k+1 is the first draw after entry k at which P(X <= k) <= level. The reference scans all
        // draws; the distribution function decreases with the number of draws, so a binary search finds the same one.
        // Entries for which there is no such draw keep their values from earlier calls, as in etabdry.
        void Fill(double level, int ones, Span<int> target)
        {
            int previous = 0;
            for (int k = 0; k < ones; k++)
            {
                int low = previous + 1, high = nperm + 1;
                while (low < high)
                {
                    int middle = low + (high - low) / 2;
                    if (Cdf(k, ones, middle) <= level) high = middle;
                    else low = middle + 1;
                }

                if (low > nperm)
                    return;
                target[k] = previous = low;
            }
        }

        double Exceed(int ones, ReadOnlySpan<int> b)
        {
            double total = LogChoose(nperm, ones);
            double p = Math.Exp(LogChoose(nperm - b[0], ones) - total);
            if (ones >= 2)
                p += Math.Exp(Math.Log(b[0]) + LogChoose(nperm - b[1], ones - 1) - total);

            if (ones >= 3)
            {
                double n1 = b[0], n2 = b[1];
                double rest = LogChoose(nperm - b[2], ones - 2);
                p += Math.Exp(Math.Log(n1) + Math.Log(n1 - 1.0) - Log2SinglePrecision + rest - total)
                     + Math.Exp(Math.Log(n1) + Math.Log(n2 - n1) + rest - total);
            }

            for (int i = 4; i <= ones; i++)
            {
                int n1 = b[i - 4];
                double n2 = b[i - 3], n3 = b[i - 2];
                double rest = LogChoose(nperm - b[i - 1], ones - i + 1);
                p += Math.Exp(LogChoose(n1, i - 1) + rest - total)
                     + Math.Exp(LogChoose(n1, i - 2) + Math.Log(n3 - n1) + rest - total)
                     + Math.Exp(LogChoose(n1, i - 3) + Math.Log(n2 - n1) + Math.Log(n3 - n2) + rest - total)
                     + Math.Exp(LogChoose(n1, i - 3) + Math.Log(n2 - n1) - Log2SinglePrecision + Math.Log(n2 - n1 - 1.0) + rest - total);
            }

            return p;
        }

        const double SearchTolerance = 1e-2;
        boundary[0] = nperm - (int)(nperm * eta);
        double eta0 = eta;
        int offset = 1;
        for (int j = 2; j <= maxOnes; j++)
        {
            Span<int> row = boundary.AsSpan(offset, j);
            double high = eta0 * BoundaryStepUp;
            Fill(high, j, row);
            double pHigh = Exceed(j, row);
            double low = eta0 * 0.25;
            Fill(low, j, row);
            double pLow = Exceed(j, row);
            // The reference's secant iteration; the guard only ends a numerically stalled search.
            for (int iteration = 0; (high - low) / low > SearchTolerance && iteration < 100_000; iteration++)
            {
                eta0 = low + (high - low) * (eta - pLow) / (pHigh - pLow);
                Fill(eta0, j, row);
                double p = Exceed(j, row);
                if (p > eta)
                {
                    high = eta0;
                    pHigh = p;
                }
                else
                {
                    low = eta0;
                    pLow = p;
                }
            }

            offset += j;
        }

        return boundary;
    }

    #endregion

    #region Undo splits and smoothing

    // changepoints.R trimmed.variance.
    private static double TrimmedVariance(double[] data, double trim)
    {
        int n = data.Length;
        if (n < 2)
            return 0;

        var differences = new double[n - 1];
        for (int i = 0; i < n - 1; i++)
            differences[i] = Math.Abs(data[i + 1] - data[i]);
        Array.Sort(differences);

        int keep = (int)Math.Round((1 - 2 * trim) * (n - 1), MidpointRounding.ToEven);
        if (keep == 0)
            return 0;

        var terms = new double[keep];
        for (int i = 0; i < keep; i++)
            terms[i] = differences[i] * differences[i] / (2 * keep);
        return InflationFactor(trim) * StatisticsHelper.ExtendedPrecisionSum(terms);
    }

    // changepoints.R inflfact: 1 / E[Z^2 | |Z| <= a] by the midpoint rule on 10000 intervals.
    private static double InflationFactor(double trim)
    {
        if (trim == 0)
            return 1.0;

        double a = StatisticsHelper.NormalQuantile(1 - trim);
        const int Points = 10001;
        var terms = new double[Points - 1];
        double by = 2 * a / (Points - 1);
        for (int i = 0; i < Points - 1; i++)
        {
            // R seq(-a, a, length.out = 10001)
            double left = i == 0 ? -a : -a + i * by;
            double right = i == Points - 2 ? a : -a + (i + 1) * by;
            double mid = (left + right) / 2;
            double density = Math.Exp(-0.5 * mid * mid) / Math.Sqrt(2 * Math.PI);
            terms[i] = mid * mid * density / (1 - 2 * trim);
        }

        return 1 / (StatisticsHelper.ExtendedPrecisionSum(terms) * (2 * a / 10000));
    }

    // prune.f, with the reference's defect for a single sufficient change point corrected (see class remarks).
    private static List<int> Prune(double[] data, List<int> lengths, double cutoff)
    {
        int segments = lengths.Count;
        double ssq = 0;
        foreach (double v in data)
            ssq += v * v;

        var sums = new double[segments + 1];
        var sizes = new int[segments + 1];
        for (int i = 1, k = 0; i <= segments; i++)
        {
            sizes[i] = lengths[i - 1];
            for (int j = 0; j < sizes[i]; j++)
                sums[i] += data[k++];
        }

        double Explained(int[] loc, int count)
        {
            double total = 0;
            for (int j = 1; j <= count + 1; j++)
            {
                int from = j == 1 ? 1 : loc[j - 1] + 1;
                int to = j == count + 1 ? segments : loc[j];
                double segmentSum = 0;
                int size = 0;
                for (int i = from; i <= to; i++)
                {
                    segmentSum += sums[i];
                    size += sizes[i];
                }

                total += segmentSum * segmentSum / size;
            }

            return total;
        }

        int changes = segments - 1;
        var current = new int[changes + 1];
        var best = new int[changes + 1];
        for (int i = 1; i <= changes; i++)
        {
            current[i] = i;
            best[i] = i;
        }

        double full = ssq - Explained(current, changes);
        for (int j = changes - 1; j >= 1; j--)
        {
            int nmr = changes - j;
            var candidate = new int[changes + 1];
            for (int i = 1; i <= j; i++)
            {
                current[i] = i;
                candidate[i] = i;
            }

            double smallest = ssq - Explained(current, j);
            bool more = true;
            while (more)
            {
                // combn (AS 88): the next combination of j of the changes.
                int i = j;
                while (current[i] == nmr + i)
                    i--;
                current[i]++;
                for (int m = i + 1; m <= j; m++)
                    current[m] = current[m - 1] + 1;
                if (current[1] == nmr + 1)
                    more = false;

                double residual = ssq - Explained(current, j);
                if (residual <= smallest)
                {
                    smallest = residual;
                    Array.Copy(current, candidate, j + 1);
                }
            }

            if (smallest / full > 1 + cutoff)
                return LengthsFromChanges(lengths, best, j + 1);

            Array.Copy(candidate, best, j + 1);
        }

        // Every smaller model passed: one change point suffices (or there was only one to begin with).
        return LengthsFromChanges(lengths, best, 1);
    }

    private static List<int> LengthsFromChanges(List<int> lengths, int[] kept, int count)
    {
        var result = new List<int>(count + 1);
        int previous = 0;
        for (int c = 1; c <= count + 1; c++)
        {
            int to = c == count + 1 ? lengths.Count : kept[c];
            int size = 0;
            for (int i = previous; i < to; i++)
                size += lengths[i];
            result.Add(size);
            previous = to;
        }

        return result;
    }

    // changepoints.R changepoints.sdundo.
    private static List<int> SdUndo(double[] data, List<int> lengths, double threshold)
    {
        var ends = new List<int>();
        int total = 0;
        foreach (int length in lengths)
        {
            total += length;
            ends.Add(total);
        }

        while (ends.Count > 1)
        {
            var medians = new double[ends.Count];
            for (int i = 0, start = 0; i < ends.Count; start = ends[i], i++)
                medians[i] = StatisticsHelper.Median(new ArraySegment<double>(data, start, ends[i] - start));

            var differences = new double[ends.Count - 1];
            for (int i = 0; i < differences.Length; i++)
                differences[i] = Math.Abs(medians[i + 1] - medians[i]);

            double smallest = differences.Min();
            if (!(smallest < threshold))
                break;

            // All ties are removed together (which(adsegmed == min(adsegmed))).
            for (int i = differences.Length - 1; i >= 0; i--)
            {
                if (differences[i] == smallest)
                    ends.RemoveAt(i);
            }
        }

        var result = new List<int>(ends.Count);
        for (int i = 0, previous = 0; i < ends.Count; previous = ends[i], i++)
            result.Add(ends[i] - previous);
        return result;
    }

    // smoothCNA.f smoothLR for one chromosome.
    private static double[] Smooth(double[] data, int region, double outlierSd, double smoothSd)
    {
        int n = data.Length;
        var smoothed = (double[])data.Clone();
        for (int i = 0; i < n; i++)
        {
            int low = Math.Max(0, i - region);
            int high = (int)Math.Min(n - 1L, (long)i + region);
            double above = 100 * outlierSd, below = 100 * outlierSd;
            bool near = false;
            for (int j = low; j <= high; j++)
            {
                if (j == i) continue;
                double distance = data[i] - data[j];
                if (Math.Abs(distance) <= outlierSd)
                {
                    near = true;
                    break;
                }

                if (distance < above) above = distance;
                if (-distance < below) below = -distance;
            }

            if (near || (above <= 0 && below <= 0))
                continue;

            double median = StatisticsHelper.Median(new ArraySegment<double>(data, low, high - low + 1));
            if (above > 0) smoothed[i] = median + smoothSd;
            if (below > 0) smoothed[i] = median - smoothSd;
        }

        return smoothed;
    }

    #endregion

    #region R qsort4 (R src/main/qsort-body.c, R_qsort_I)

    // Sorts v[1..n] increasingly, permuting index[] with it. Singleton's CACM 347 quicksort as in R, so that tied
    // block bounds are visited in the reference's order. The states are the labels of qsort-body.c.
    private static void SortWithIndex(double[] v, int[] index, int count)
    {
        Span<int> il = stackalloc int[40];
        Span<int> iu = stackalloc int[40];
        double r = 0.375;
        int i = 1, j = count, m = 1;
        var state = SortState.Start;
        while (true)
        {
            switch (state)
            {
                case SortState.Start: // L10
                    if (i < j)
                    {
                        if (r < 0.5898437) r += 0.0390625;
                        else r -= 0.21875;
                        state = SortState.Partition;
                    }
                    else
                    {
                        state = SortState.Pop;
                    }

                    break;

                case SortState.Pop: // L80
                    if (m == 1) return;
                    i = il[m];
                    j = iu[m];
                    m--;
                    state = SortState.Dispatch;
                    break;

                case SortState.Partition: // L20
                    {
                        var (l, k) = Partition(v, index, i, j, i + (int)((j - i) * r));
                        m++;
                        if (l - i <= j - k)
                        {
                            il[m] = k;
                            iu[m] = j;
                            j = l;
                        }
                        else
                        {
                            il[m] = i;
                            iu[m] = l;
                            i = k;
                        }

                        state = SortState.Dispatch;
                        break;
                    }

                default: // L90: partition long ranges, insertion-sort short ones
                    if (j - i > 10)
                    {
                        state = SortState.Partition;
                    }
                    else if (i == 1)
                    {
                        state = SortState.Start;
                    }
                    else
                    {
                        InsertionSort(v, index, i - 1, j);
                        i = j;
                        state = SortState.Pop;
                    }

                    break;
            }
        }
    }

    private enum SortState
    {
        Start,
        Pop,
        Partition,
        Dispatch
    }

    // One partitioning step of v[i..j] about v[ij]; returns the bounds (l, k) of the two parts.
    private static (int L, int K) Partition(double[] v, int[] index, int i, int j, int ij)
    {
        int k = i;
        double vt = v[ij];
        if (v[i] > vt)
        {
            Swap(v, index, ij, i);
            vt = v[ij];
        }

        int l = j;
        if (v[j] < vt)
        {
            Swap(v, index, ij, j);
            vt = v[ij];
            if (v[i] > vt)
            {
                Swap(v, index, ij, i);
                vt = v[ij];
            }
        }

        while (true)
        {
            do l--; while (v[l] > vt);
            do k++; while (v[k] < vt);
            if (k > l) return (l, k);
            Swap(v, index, l, k);
        }
    }

    // Inserts v[i+1..j] into the sorted run; v[i] (the element before the range) is the sentinel.
    private static void InsertionSort(double[] v, int[] index, int i, int j)
    {
        while (true)
        {
            ++i;
            if (i == j) return;
            int it = index[i + 1];
            double vt = v[i + 1];
            if (v[i] <= vt) continue;

            int k = i;
            do
            {
                index[k + 1] = index[k];
                v[k + 1] = v[k];
                --k;
            }
            while (vt < v[k]);

            index[k + 1] = it;
            v[k + 1] = vt;
        }
    }

    private static void Swap(double[] v, int[] index, int a, int b)
    {
        (v[a], v[b]) = (v[b], v[a]);
        (index[a], index[b]) = (index[b], index[a]);
    }

    #endregion
}
