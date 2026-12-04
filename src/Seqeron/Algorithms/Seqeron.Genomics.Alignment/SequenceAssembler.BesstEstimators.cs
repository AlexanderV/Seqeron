using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

// ─────────────────────────────────────────────────────────────────────────────────────────────
// ASSEMBLY-SCAFFOLD-001 R2-WP7 (A19-16): the two BESST estimators that the GapEst ML gap (EstimateGapSize) lacked.
//   (a) stddev_given_d  — mathstats 0.2.6.5 normaldist/truncatedskewed/param_est.py (stddev_given_d; Sahlin et al. 2014,
//       BMC Bioinformatics 15:281, supplement: variance = b/g − (a/g)²).
//   (b) library insert-size estimation — BESST 2.2.8 BESST/libmetrics.py (AdjustInsertsizeDist, get_metrics outlier loop,
//       getdistr) and mathstats normal.py MaxObsDistr.
// Both transcribed from the authors' code (read, not executed); the arithmetic here is an independent re-derivation.
// ─────────────────────────────────────────────────────────────────────────────────────────────
public static partial class SequenceAssembler
{
    /// <summary>
    /// Standard deviation of the observed distance o = o<sub>1</sub> + o<sub>2</sub> of a spanning pair given the gap d
    /// (BESST <c>stddev_given_d</c>, <c>param_est.py</c>; used there as the expected σ of the observations when scoring a
    /// scaffold edge). Under the GapEst model (see <see cref="EstimateGapSize"/>) o has density N(o + d; μ, σ²)·w(o)/G(d);
    /// the result is √(E[X²] − E[X]²) of X = o + d. As in BESST the three linear pieces of the weight w are integrated on
    /// [d+2r−1, min(c<sub>min</sub>+d+r, μ+5σ)], [·, min(c<sub>max</sub>+d+r, μ+5σ)] and [·, min(c<sub>min</sub>+c<sub>max</sub>+d+1, μ+5σ)]
    /// (normal mass beyond 5σ is dropped). The moments are evaluated in closed form with a centred (numerically stable)
    /// formulation instead of the source's un-centred antiderivatives, which overflow for small σ/μ.
    /// </summary>
    /// <returns>The standard deviation; 0 when the variance is negative or not a number (BESST returns 0 there too).</returns>
    /// <exception cref="ArgumentOutOfRangeException">σ ≤ 0, μ ≤ 0, r &lt; 1 or a contig shorter than r.</exception>
    public static double GapObservationStdDev(double insertMean, double insertStdDev, int readLength, int contig1Length, int contig2Length, double gap)
    {
        if (!(insertMean > 0) || !double.IsFinite(insertMean))
            throw new ArgumentOutOfRangeException(nameof(insertMean), insertMean, "Insert mean must be positive.");
        if (!(insertStdDev > 0) || !double.IsFinite(insertStdDev))
            throw new ArgumentOutOfRangeException(nameof(insertStdDev), insertStdDev, "Insert standard deviation must be positive.");
        ArgumentOutOfRangeException.ThrowIfLessThan(readLength, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(contig1Length, readLength);
        ArgumentOutOfRangeException.ThrowIfLessThan(contig2Length, readLength);
        if (!double.IsFinite(gap))
            throw new ArgumentOutOfRangeException(nameof(gap), gap, "Gap must be finite.");

        double mu = insertMean, s = insertStdDev, d = gap, r = readLength;
        double cMin = Math.Min(contig1Length, contig2Length), cMax = Math.Max(contig1Length, contig2Length);
        double limit = mu + 5 * s;
        double x1 = d + 2 * r - 1;
        double x2 = Math.Min(cMin + d + r, limit);
        double x3 = Math.Min(cMax + d + r, limit);
        double x4 = Math.Min(cMin + cMax + d + 1, limit);

        // Weight w(o) in u = x − μ:  w = α + β·x with (α, β) per piece; A = α + βμ is the weight at u = 0.
        double g = 0, m1 = 0, m2 = 0; // ∫ w, ∫ u·w, ∫ u²·w (times N)
        void Piece(double lo, double hi, double alpha, double beta)
        {
            double a = alpha + beta * mu, b = beta;
            double z0 = (lo - mu) / s, z1 = (hi - mu) / s;
            double p0 = Math.Exp(-0.5 * z0 * z0) / Math.Sqrt(2 * Math.PI), p1 = Math.Exp(-0.5 * z1 * z1) / Math.Sqrt(2 * Math.PI);
            double dPhi = StatisticsHelper.NormalCDFAccurate(z1) - StatisticsHelper.NormalCDFAccurate(z0);
            double u0 = dPhi;                                         // ∫ N
            double u1 = s * (p0 - p1);                                // ∫ u N
            double u2 = s * s * (dPhi + z0 * p0 - z1 * p1);           // ∫ u² N
            double u3 = s * s * s * ((z0 * z0 + 2) * p0 - (z1 * z1 + 2) * p1); // ∫ u³ N
            g += a * u0 + b * u1;
            m1 += a * u1 + b * u2;
            m2 += a * u2 + b * u3;
        }

        Piece(x1, x2, -(d + 2 * r - 1), 1);                       // rising: w = x − d − (2r−1)
        Piece(x2, x3, cMin - r + 1, 0);                           // plateau
        Piece(x3, x4, cMin + cMax + 1 + d, -1);                   // falling: w = (c_min + c_max + 1 + d) − x

        double mean = m1 / g;
        double var = m2 / g - mean * mean;
        return var < 0 || double.IsNaN(var) ? 0.0 : Math.Sqrt(var);
    }

    /// <summary>Result of <see cref="EstimateInsertSize(IEnumerable{int}, IReadOnlyList{int}?, int, int)"/>.</summary>
    /// <param name="Mean">Mean of the library after outlier removal and the contig-length bias adjustment (BESST <c>mu_adj</c>).</param>
    /// <param name="StdDev">Standard deviation (population form) of the adjusted distribution (<c>sigma_adj</c>).</param>
    /// <param name="Skewness">Skewness of the adjusted distribution (<c>skew_adj</c>).</param>
    /// <param name="UnadjustedMean">Mean after outlier removal, before the bias adjustment.</param>
    /// <param name="UnadjustedStdDev">Sample standard deviation (n − 1) after outlier removal.</param>
    /// <param name="UnadjustedSkewness">Skewness (m<sub>3</sub>/σ³, n denominator) after outlier removal.</param>
    /// <param name="Median">Median of the adjusted distribution (<c>median_adj</c>).</param>
    /// <param name="Mode">Mode of the adjusted distribution: the median over 21 window sizes of the centre of the fullest window (<c>mode_adj</c>).</param>
    /// <param name="LogNormal">True when BESST fits the log-normal (<c>skew_adj &gt; 0.5</c> and <c>ln(median) &gt; ln(mode)</c>).</param>
    /// <param name="LogNormalMu">ln(median) when <paramref name="LogNormal"/>, else 0.</param>
    /// <param name="LogNormalSigma">√(ln(median) − ln(mode)) when <paramref name="LogNormal"/>, else 0.</param>
    /// <param name="Observations">Number of insert sizes given.</param>
    /// <param name="Retained">Number kept by the outlier filter.</param>
    public readonly record struct InsertSizeEstimate(
        double Mean, double StdDev, double Skewness, double UnadjustedMean, double UnadjustedStdDev, double UnadjustedSkewness,
        double Median, double Mode, bool LogNormal, double LogNormalMu, double LogNormalSigma, int Observations, int Retained);

    /// <summary>
    /// Library insert-size estimate of BESST 2.2.8 (<c>libmetrics.get_metrics</c> / <c>getdistr</c>) from the template lengths
    /// of uniquely, properly mapped pairs: (1) <b>tail trimming</b>: repeat { remove every observation farther than
    /// k·s from the mean, k = 1.5·<c>MaxObsDistr</c>(n, 0.95) (normal quantile of the 0.95-probability-of-no-false-outlier
    /// level, Abramowitz &amp; Stegun 26.2.23 as in the source); recompute mean and sample sd } until nothing is removed;
    /// (2) <b>bias adjustment</b> (<c>getdistr</c>): every observation of size i gets weight 1/max(S<sub>i</sub> − (i−1)·N<sub>i</sub>, 10000)
    /// where N<sub>i</sub>, S<sub>i</sub> are the number and total length of the (up to 1000 longest) contigs not shorter than i — the
    /// chance to observe an insert of that size — and the weighted histogram gives mean, population sd, skewness, median and
    /// the windowed mode; (3) <b>log-normal decision</b>: if the adjusted skewness &gt; 0.5 and ln(median) &gt; ln(mode) the library is
    /// log-normal with μ = ln(median), σ = √(ln(median) − ln(mode)) (the input of BESST's log-normal gap estimator).
    /// </summary>
    /// <remarks>
    /// Port notes (source quirks kept): the running contig sum is reduced by the contig length held at the start of the pass
    /// (<c>current_smallest_contig</c>, stale inside the inner loop) and the table is shifted by one (index i holds the count for i − 1);
    /// observations above min(max insert + 1, longest of the retained contigs) get no weight. Without <paramref name="contigLengths"/>
    /// every observation has weight 1 (the weights are constant when all contigs are long). The mapping-orientation rules of BESST
    /// (insert = |tlen| for FR, |tlen| + 2·read length for RF) belong to the caller. BESST exits when ≤ 1000 observations exist; here
    /// <paramref name="minObservations"/> (default 1000) plays that role.
    /// </remarks>
    /// <param name="observedInserts">Insert sizes (≥ 0) of the mapped pairs.</param>
    /// <param name="contigLengths">Lengths of all contigs of the assembly (the 1000 longest are used), or null.</param>
    /// <param name="minObservations">Minimum number of observations (≥ 3); BESST requires more than 1000.</param>
    /// <param name="maxContigs">Number of longest contigs used for the bias weights (BESST: 1000).</param>
    /// <exception cref="ArgumentNullException"><paramref name="observedInserts"/> is null.</exception>
    /// <exception cref="ArgumentException">Too few observations, a negative observation or contig length, or all observations lie beyond the usable range.</exception>
    public static InsertSizeEstimate EstimateInsertSize(
        IEnumerable<int> observedInserts, IReadOnlyList<int>? contigLengths = null, int minObservations = 1000, int maxContigs = 1000)
    {
        ArgumentNullException.ThrowIfNull(observedInserts);
        ArgumentOutOfRangeException.ThrowIfLessThan(minObservations, 3);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxContigs, 1);
        var all = observedInserts.ToList();
        if (all.Count < minObservations)
            throw new ArgumentException($"At least {minObservations} observations are required (got {all.Count}).", nameof(observedInserts));
        if (all.Any(x => x < 0))
            throw new ArgumentException("Insert sizes must be non-negative.", nameof(observedInserts));

        // (1) iterative removal of extreme observations
        var ins = all;
        (double mean, double sd) = MeanSampleSd(ins);
        bool extreme = true;
        while (extreme)
        {
            double k = 1.5 * MaxObsDistr(ins.Count, 0.95);
            var kept = ins.Where(x => x < mean + k * sd && x > mean - k * sd).ToList();
            extreme = kept.Count < ins.Count;
            if (kept.Count < 2)
                throw new ArgumentException("Outlier removal left fewer than two observations.", nameof(observedInserts));
            (mean, sd) = MeanSampleSd(kept);
            ins = kept;
        }

        double n = ins.Count;
        double skew = ins.Sum(x => Math.Pow(x - mean, 3)) / n / (sd * sd * sd);

        // (2) getdistr: contig-length bias weights
        int maxInsert = ins.Max();
        var adj = new double[maxInsert + 1];
        int upper;
        (int Count, double Sum)[] larger;
        if (contigLengths is { Count: > 0 })
        {
            if (contigLengths.Any(c => c < 0))
                throw new ArgumentException("Contig lengths must be non-negative.", nameof(contigLengths));
            var largest = contigLengths.OrderByDescending(c => c).Take(maxContigs).OrderBy(c => c).ToArray();
            long curSum = largest.Sum(c => (long)c);
            int curNr = largest.Length;
            upper = Math.Min(maxInsert + 1, largest[^1]);
            larger = new (int, double)[upper + 1];
            larger[0] = (curNr, curSum);
            int curSmall = largest[0], idx = 0;
            for (int isize = 0; isize < upper; isize++)
            {
                if (isize > curSmall)
                {
                    while (isize > largest[idx]) { idx++; curNr--; curSum -= curSmall; }
                    larger[isize + 1] = (curNr, curSum);
                    curSmall = largest[idx];
                }
                else
                {
                    larger[isize + 1] = (curNr, curSum);
                }
            }
        }
        else
        {
            upper = maxInsert + 1;
            larger = Array.Empty<(int, double)>();
        }

        foreach (int obs in ins)
        {
            if (obs > upper) continue;
            if (larger.Length == 0) { adj[obs] += 1.0; continue; }
            var (nr, sum) = larger[obs];
            adj[obs] += 1.0 / Math.Max(sum - (obs - 1.0) * nr, 10000.0);
        }

        double tot = adj.Sum();
        if (!(tot > 0))
            throw new ArgumentException("No observation lies inside the usable insert range of the contigs.", nameof(observedInserts));
        double cum = 0, half = tot / 2.0;
        int cur = 0;
        while (cum <= half) { cum += adj[cur]; cur++; }
        int median = cur;

        var modes = new List<int>();
        for (int chunk = 1; chunk < 102; chunk += 5)
        {
            int best = 0; double bestVal = double.NegativeInfinity;
            int nChunks = (adj.Length + chunk - 1) / chunk;
            for (int c = 0; c < nChunks; c++)
            {
                double sum = 0;
                for (int j = c * chunk; j < Math.Min(adj.Length, (c + 1) * chunk); j++) sum += adj[j];
                if (sum > bestVal) { bestVal = sum; best = c; }
            }
            modes.Add((int)((best + 0.5) * chunk));
        }
        modes.Sort();
        int mode = modes[modes.Count / 2];

        double mu = 0;
        for (int i = 0; i < adj.Length; i++) mu += i * adj[i];
        mu /= tot;
        double var = 0, m3 = 0;
        for (int i = 0; i < adj.Length; i++) { double dx = i - mu; var += dx * dx * adj[i]; m3 += dx * dx * dx * adj[i]; }
        double sigma = Math.Sqrt(var / tot);
        double skewAdj = m3 / tot / (sigma * sigma * sigma);

        bool ln = skewAdj > 0.5 && mode > 0 && Math.Log(median) > Math.Log(mode);
        double lnMu = ln ? Math.Log(median) : 0, lnSigma = ln ? Math.Sqrt(lnMu - Math.Log(mode)) : 0;
        return new InsertSizeEstimate(mu, sigma, skewAdj, mean, sd, skew, median, mode, ln, lnMu, lnSigma, all.Count, ins.Count);
    }

    private static (double Mean, double SampleSd) MeanSampleSd(IReadOnlyList<int> xs)
    {
        double n = xs.Count, m = xs.Sum(x => (double)x) / n;
        double ss = 0;
        foreach (int x in xs) ss += (x - m) * (x - m);
        return (m, Math.Sqrt(ss / (n - 1)));
    }

    /// <summary>mathstats <c>MaxObsDistr(n, prob)</c>: k with P(no false outlier among n) = prob, A&amp;S 26.2.23 normal-quantile approximation (|error| &lt; 4.5e-4).</summary>
    private static double MaxObsDistr(int n, double prob)
    {
        static double Rational(double t)
        {
            double num = (0.010328 * t + 0.802853) * t + 2.515517;
            double den = ((0.001308 * t + 0.189269) * t + 1.432788) * t + 1.0;
            return t - num / den;
        }
        double p = 1 - Math.Pow(prob, 1.0 / n);
        double q = 1 - p;
        return q < 0.5 ? -Rational(Math.Sqrt(-2.0 * Math.Log(q))) : Rational(Math.Sqrt(-2.0 * Math.Log(1.0 - q)));
    }
}
