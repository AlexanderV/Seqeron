namespace Seqeron.Genomics.Alignment;

/// <summary>The NLopt x-tolerance test (<c>nlopt_stop_x</c>) of the coverage-model fit. It depends on the NLopt a SPAdes build links, and on a likelihood with flat directions it can change the fitted bound.</summary>
public enum SpadesNloptStopRule
{
    /// <summary>The NLopt bundled with the SPAdes v3.15.5 sources (<c>assembler/ext/src/nlopt</c>): every component of the simplex radius is small relative to the centroid.</summary>
    Bundled = 0,

    /// <summary>The default: the system NLopt 2.7.1 that distribution builds link (Debian / Ubuntu <c>spades</c> 3.15.5): the L1 norm of the radius is small relative to the L1 norm of the centroid.</summary>
    System27 = 1,
}

public static partial class SequenceAssembler
{
    #region SPAdes k-mer coverage model (GenomicInfoFiller / KMerCoverageModel::Fit)

    /// <summary>Outcome of the SPAdes k-mer coverage model (<c>GenomicInfoFiller::run</c>, <c>GenomicInfo</c>).</summary>
    /// <param name="Fitted">The model could be evaluated; <c>false</c> = the reference stops with <c>CHECK_FATAL_ERROR</c>
    /// ("Invalid kmer coverage histogram", histogram of at most 10 coverage values) or an NLopt failure (the assembly methods then throw
    /// <see cref="InvalidOperationException"/>), or the EM did not settle within 1000 iterations (the reference has no cap).</param>
    /// <param name="Converged"><c>KMerCoverageModel::converged()</c> after the threshold search.</param>
    /// <param name="EcBound"><c>ginfo.ec_bound</c> = <c>GetErrorThreshold()</c> (the <c>cb auto</c>/<c>icb auto</c> bound), 0 when not fitted.</param>
    /// <param name="TrustedBound"><c>ginfo.trusted_bound</c> (0 unless <c>kcm.use_coverage_threshold</c>).</param>
    /// <param name="EstimatedMean"><c>ginfo.estimated_mean</c> = fitted mean coverage when converged, otherwise 0.</param>
    /// <param name="LowThreshold"><c>GetLowThreshold()</c>.</param>
    /// <param name="GenomeSize"><c>GetGenomeSize()</c> (repeats ignored).</param>
    /// <param name="MeanCoverage">Skew-normal mean of the fit (<c>GetMeanCoverage()</c>), also when not converged.</param>
    /// <param name="SdCoverage"><c>GetSdCoverage()</c>.</param>
    public sealed record SpadesCoverageFit(
        bool Fitted, bool Converged, double EcBound, double TrustedBound, double EstimatedMean,
        int LowThreshold, long GenomeSize, double MeanCoverage, double SdCoverage)
    {
        /// <summary>The "model did not run" value (all bounds 0, as <c>GenomicInfo</c> defaults).</summary>
        public static SpadesCoverageFit NotFitted { get; } = new(false, false, 0, 0, 0, 0, 0, 0, 0);
    }

    /// <summary>
    /// K-mer coverage histogram of <c>PHMCoverageFiller</c> (<c>construction.cpp</c>): element <c>c - 1</c> is the number of distinct (k+1)-mers
    /// that occur <c>c</c> times in the reads, each canonical (k+1)-mer record counted twice (<c>kmer_per_record = 2</c> because the graph index is invertable);
    /// trusted-contig-only (k+1)-mers (coverage 0) are not counted.
    /// </summary>
    public static IReadOnlyList<long> SpadesKmerCoverageHistogram(IReadOnlyList<string> reads, int k)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentOutOfRangeException.ThrowIfNegative(k);
        var folded = new List<string>(reads.Count);
        int longest = 0;
        foreach (string? read in reads)
        {
            folded.Add(SpadesLongestValidRead(read));
            longest = Math.Max(longest, folded[^1].Length);
        }
        if (k >= longest)
            return new List<long>(); // no (k+1)-mer exists (and k + 1 would overflow near int.MaxValue)
        return BuildSpadesHistogram(CountCanonicalKPlusOneMers(folded, k));
    }

    private static List<long> BuildSpadesHistogram(KPlusOneMers counts)
    {
        var hist = new List<long>();
        for (int i = 0; i < counts.Count; i++)
        {
            long c = counts.CountOf(i);
            if (c <= 0) continue;
            while (hist.Count < c) hist.Add(0);
            hist[(int)c - 1] += 2;
        }

        return hist;
    }

    /// <summary>
    /// <c>coverage_model::KMerCoverageModel::Fit</c> (ablab/spades v3.15.5 <c>common/modules/coverage_model/kmer_coverage_model.cpp</c>) plus the value mapping of
    /// <c>GenomicInfoFiller::run</c>: smoothed-histogram valley (<c>math::Smooth3RS3R</c>, Tukey 3RS3R), first maximum and median refinement, MAD-based start values,
    /// then an EM loop whose M step is NLopt <c>LN_NELDERMEAD</c> (<c>nldrmd.c</c>, ported below: same simplex construction, reflect/expand/contract/shrink with
    /// the pointer tie-break by simplex row, <c>ftol_rel = xtol_rel = 1e-8</c>, <c>maxeval = 5·6·it</c> on all but the last EM iteration) on the mixture of a Pareto-type
    /// error component and up to <c>MaxCopy = 10</c> copy-number skew-normal components with zeta-distributed weights. The histogram is indexed from coverage 1
    /// (<c>cov[i]</c> = number of k-mers with coverage <c>i + 1</c>).
    /// </summary>
    /// <param name="histogram">k-mer coverage histogram (see <see cref="SpadesKmerCoverageHistogram"/>).</param>
    /// <param name="probabilityThreshold"><c>kmer_coverage_model.probability_threshold</c> 0.05.</param>
    /// <param name="strongProbabilityThreshold"><c>kmer_coverage_model.strong_probability_threshold</c> 0.999.</param>
    /// <param name="useCoverageThreshold"><c>kmer_coverage_model.use_coverage_threshold</c> (false by default): also derive <c>trusted_bound</c>.</param>
    /// <param name="coverageThreshold"><c>kmer_coverage_model.coverage_threshold</c> (10.0): the user value (0 = use the model's low threshold when converged).</param>
    /// <param name="averageReadLength">Average read length <c>ds.aRL</c> (used only with <paramref name="useCoverageThreshold"/>).</param>
    /// <param name="maxReadLength">Maximum read length <c>ds.no_merge_RL</c> (used when <c>aRL ≤ k</c>).</param>
    /// <param name="k">Graph k (used with <paramref name="useCoverageThreshold"/>).</param>
    /// <param name="stopRule">Which NLopt's x-tolerance test ends a Nelder-Mead step.</param>
    public static SpadesCoverageFit FitSpadesKmerCoverageModel(
        IReadOnlyList<long> histogram, double probabilityThreshold = 0.05, double strongProbabilityThreshold = 0.999,
        bool useCoverageThreshold = false, double coverageThreshold = 10.0, double averageReadLength = 0, int maxReadLength = 0, int k = 0,
        SpadesNloptStopRule stopRule = SpadesNloptStopRule.System27)
        => FitSpadesKmerCoverageModel(histogram, probabilityThreshold, strongProbabilityThreshold, useCoverageThreshold, coverageThreshold,
            averageReadLength, maxReadLength, k, stopRule, out _);

    /// <summary>The fit with <paramref name="referenceAborts"/>: <c>spades-core</c> terminates with an error on this histogram (see <see cref="SpadesKmerModel.Fit"/>).</summary>
    private static SpadesCoverageFit FitSpadesKmerCoverageModel(
        IReadOnlyList<long> histogram, double probabilityThreshold, double strongProbabilityThreshold, bool useCoverageThreshold, double coverageThreshold,
        double averageReadLength, int maxReadLength, int k, SpadesNloptStopRule stopRule, out bool referenceAborts)
    {
        ArgumentNullException.ThrowIfNull(histogram);
        var model = SpadesKmerModel.Fit(histogram.Select(h => (ulong)Math.Max(0, h)).ToArray(), probabilityThreshold, strongProbabilityThreshold, stopRule, out referenceAborts);
        if (model == null)
            return SpadesCoverageFit.NotFitted;

        double trusted = 0;
        if (useCoverageThreshold)
        {
            double arl = XMath.Gr(averageReadLength, k) ? averageReadLength : maxReadLength;
            double coef = (arl - k) / arl;
            trusted = model.Converged && coverageThreshold == 0.0 ? (double)model.LowThreshold : coverageThreshold * coef;
        }

        return new SpadesCoverageFit(true, model.Converged, model.ErrorThreshold, trusted,
            model.Converged ? model.MeanCoverage : 0.0, (int)model.LowThreshold, (long)model.GenomeSize, model.MeanCoverage, model.SdCoverage);
    }

    private sealed class SpadesKmerModel
    {
        private const int MaxCopy = 10;
        internal const int SpadesMinHistogramSizeExclusive = 10;        // KMerCoverageModel::Fit: CHECK_FATAL_ERROR(cov_.size() > 10, ...)
        private const int MaxEmIterations = 1000;
        public bool Converged;
        public ulong ErrorThreshold, LowThreshold, GenomeSize;
        public double MeanCoverage, SdCoverage;

        // ------------------------------------------------------------ math::Smooth3RS3R (smooth.hpp), unsigned wrap-around as size_t
        private static ulong MedianOf3(ulong u, ulong v, ulong w)
        {
            if ((u <= v && v <= w) || (u >= v && v >= w)) return v;
            if ((u <= w && w <= v) || (u >= w && w >= v)) return w;
            return u;
        }

        private static int IndexOfMedianOf3(ulong u, ulong v, ulong w)
        {
            if ((u <= v && v <= w) || (u >= v && v >= w)) return 0;
            if ((u <= w && w <= v) || (u >= w && w >= v)) return 1;
            return -1;
        }

        private enum EndRule { No, Copy, Tukey }

        private static bool SmoothEndStep(ulong[] x, ulong[] y, int n, EndRule rule)
        {
            switch (rule)
            {
                case EndRule.Copy:
                    y[0] = x[0];
                    y[n - 1] = x[n - 1];
                    return false;
                case EndRule.Tukey:
                {
                    unchecked
                    {
                        bool chg = false;
                        y[0] = MedianOf3(3 * y[1] - 2 * y[2], x[0], y[1]);
                        chg = chg || y[0] != x[0];
                        y[n - 1] = MedianOf3(y[n - 2], x[n - 1], 3 * y[n - 2] - 2 * y[n - 3]);
                        chg = chg || y[n - 1] != x[n - 1];
                        return chg;
                    }
                }
                default:
                    return false;
            }
        }

        private static bool Smooth3(ulong[] x, ulong[] y, int n, EndRule rule)
        {
            bool chg = false;
            for (int i = 1; i < n - 1; i++)
            {
                int j = IndexOfMedianOf3(x[i - 1], x[i], x[i + 1]);
                y[i] = x[i + j];
                chg = chg || j != 0;
            }

            chg |= SmoothEndStep(x, y, n, rule);
            return chg;
        }

        private static void Smooth3R(ulong[] x, ulong[] y, ulong[] z, int n, EndRule rule)
        {
            bool chg = Smooth3(x, y, n, EndRule.Copy);
            while (chg)
            {
                chg = Smooth3(y, z, n, EndRule.No);
                if (chg)
                    for (int i = 1; i < n - 1; i++) y[i] = z[i];
            }

            SmoothEndStep(x, y, n, rule);
        }

        private static bool SplitTest(ulong[] x, int i)
        {
            if (x[i] != x[i + 1]) return false;
            if ((x[i - 1] <= x[i] && x[i + 1] <= x[i + 2]) || (x[i - 1] >= x[i] && x[i + 1] >= x[i + 2])) return false;
            return true;
        }

        private static bool SmoothSplit3(ulong[] x, ulong[] y, int n)
        {
            bool chg = false;
            for (int i = 0; i < n; i++) y[i] = x[i];
            unchecked
            {
                for (int i = 2; i < n - 3; i++)
                {
                    if (!SplitTest(x, i)) continue;
                    int j;
                    if (-1 < (j = IndexOfMedianOf3(x[i], x[i - 1], 3 * x[i - 1] - 2 * x[i - 2])))
                    {
                        y[i] = j == 0 ? x[i - 1] : 3 * x[i - 1] - 2 * x[i - 2];
                        chg = y[i] != x[i];
                    }

                    if (-1 < (j = IndexOfMedianOf3(x[i + 1], x[i + 2], 3 * x[i + 2] - 2 * x[i + 3])))
                    {
                        y[i + 1] = j == 0 ? x[i + 2] : 3 * x[i + 2] - 2 * x[i + 3];
                        chg = y[i + 1] != x[i + 1];
                    }
                }
            }

            return chg;
        }

        private static ulong[] Smooth3RS3R(ulong[] x)
        {
            int n = x.Length;
            var y = new ulong[n];
            var z = new ulong[n];
            var w = new ulong[n];
            Smooth3R(x, y, z, n, EndRule.Tukey);
            bool chg = SmoothSplit3(y, z, n);
            if (chg) Smooth3R(z, y, w, n, EndRule.Tukey);
            return y;
        }

        // ------------------------------------------------------------ densities
        private static double DZeta(double x, double p) => Math.Pow(x, -p - 1) / SpadesBoostMath.Zeta(p + 1);

        private static double Perr(long i, double scale, double shape)
            => Math.Pow(1 + shape * (double)(i - 1) / scale, -1.0 / shape) - Math.Pow(1 + shape * (double)i / scale, -1.0 / shape);

        /// <summary>Boost <c>skew_normal</c> pdf: exp(-z²/2) / (√(2π) ω) · erfc(-α z / √2).</summary>
        private static double Pgood(long i, double zp, double u, double sd, double shape, double[] mix)
        {
            double res = 0;
            for (int copy = 0; copy < MaxCopy; copy++)
            {
                double location = (copy + 1) * u, scale = sd * Math.Sqrt(copy + 1), t = (i - location) / scale;
                // pdf <= 2 · density / scale: a term bounded by less than half an ulp of the sum cannot change it, so its erfc is not evaluated
                double bound = mix[copy] * (2 * Math.Exp(-t * t / 2) / (Math.Sqrt(2 * Math.PI) * scale));
                if (bound <= res * 4e-17 && res > 0 && double.IsFinite(shape)) continue;
                res += mix[copy] * SpadesBoostMath.SkewNormalPdf(i, location, scale, shape);
            }
            return res;
        }

        // the bins are independent of each other (their sum is taken afterwards, in order), so the densities are evaluated in parallel
        private static void ForEachBin(int n, Action<int> bin)
        {
            if (n < 12)
                for (int i = 0; i < n; i++) bin(i);
            else
                Parallel.For(0, n, bin);
        }

        private static double[] EStep(double[] x, double p, int n)
        {
            double zp = x[0], shape = x[1], u = x[2], sd = x[3], scale = x[4], shape2 = x[5];
            var res = new double[n];
            var mix = new double[MaxCopy];
            for (int c = 0; c < MaxCopy; c++) mix[c] = DZeta(c + 1, zp);
            ForEachBin(n, i =>
            {
                double pe = p * Perr(i + 1, scale, shape);
                res[i] = pe / (pe + (1 - p) * Pgood(i + 1, zp, u, sd, shape2, mix));
                if (!double.IsFinite(res[i])) res[i] = 1.0;
            });
            return res;
        }

        /// <summary><c>CovModelLogLikeEM</c> (to be maximised).</summary>
        private static double LogLikeEm(double[] x, ulong[] cov, double[] z)
        {
            double zp = x[0], shape = x[1], u = x[2], sd = x[3], scale = x[4], shape2 = x[5];
            if (zp <= 1 || shape <= 0 || sd <= 0 || u <= 0 || scale <= 0 || !double.IsFinite(zp) || !double.IsFinite(shape)
                || !double.IsFinite(sd) || !double.IsFinite(u) || !double.IsFinite(scale) || !double.IsFinite(shape2))
                return double.NegativeInfinity;

            var probs = new double[cov.Length];
            for (int i = 0; i < probs.Length; i++)
                if (cov[i] != 0)
                    probs[i] += z[i] * Math.Log(Perr(i + 1, scale, shape));
            var mix = new double[MaxCopy];
            for (int c = 0; c < MaxCopy; c++) mix[c] = DZeta(c + 1, zp);
            ForEachBin(probs.Length, i =>
            {
                if (cov[i] == 0) return;
                double val = Math.Log(Pgood(i + 1, zp, u, sd, shape2, mix));
                if (!double.IsFinite(val)) val = -1000.0;
                probs[i] += (1 - z[i]) * val;
            });

            double res = 0;
            for (int i = 0; i < probs.Length; i++) res += (double)cov[i] * probs[i];
            return res;
        }

        // ------------------------------------------------------------ NLopt LN_NELDERMEAD (nldrmd.c) minimising -f
        private static bool RelStop(double vold, double vnew, double reltol)
        {
            if (double.IsInfinity(vold)) return false;
            return Math.Abs(vnew - vold) < 0 || Math.Abs(vnew - vold) < reltol * (Math.Abs(vnew) + Math.Abs(vold)) * 0.5 || (reltol > 0 && vnew == vold);
        }

        // nlopt_stop_x (util/stop.c) of the two NLopt versions
        private static bool StopX(double[] c, double[] xcur, double tol, SpadesNloptStopRule stopRule)
        {
            if (stopRule == SpadesNloptStopRule.System27)
            {
                double difference = 0, norm = 0;
                for (int j = 0; j < c.Length; j++)
                {
                    difference += Math.Abs(c[j] - xcur[j]);
                    norm += Math.Abs(c[j]);
                }

                return difference < tol * norm;
            }

            for (int j = 0; j < c.Length; j++)
                if (!RelStop(xcur[j], c[j], tol)) return false;
            return true;
        }

        private static bool Close(double a, double b) => Math.Abs(a - b) <= 1e-13 * (Math.Abs(a) + Math.Abs(b));

        private static bool Reflect(int n, double[] xnew, double[] c, double scale, double[] xold)
        {
            bool equalc = true, equalold = true;
            for (int i = 0; i < n; i++)
            {
                double newx = c[i] + scale * (c[i] - xold[i]);
                equalc = equalc && Close(newx, c[i]);
                equalold = equalold && Close(newx, xold[i]);
                xnew[i] = newx;
            }

            return !(equalc || equalold);
        }

        /// <summary>Minimise <paramref name="f"/> by the NLopt simplex; <paramref name="x"/> in/out; <c>false</c> when NLopt returns <c>NLOPT_FAILURE</c> (the C++ binding throws).</summary>
        private static bool NelderMead(Func<double[], double> f, double[] x, int maxEval, SpadesNloptStopRule stopRule)
        {
            const double alpha = 1, beta = 0.5, gamm = 2, delta = 0.5, tol = 1e-8;
            int n = x.Length;
            int nevals = 0;
            double minf = f(x);
            nevals++;
            if (maxEval > 0 && nevals >= maxEval) return true;

            // default initial step (nlopt_set_default_initial_step with infinite bounds): |x_i| or 1 if 0
            var xstep = new double[n];
            for (int i = 0; i < n; i++)
            {
                double step = x[i];
                if (double.IsInfinity(step) || step == 0) step = 1;
                xstep[i] = step;
            }

            var pts = new double[n + 1][]; // [0] = f, [1..n] = x
            for (int r = 0; r <= n; r++) pts[r] = new double[n + 1];
            pts[0][0] = minf;
            Array.Copy(x, 0, pts[0], 1, n);
            bool done = false;
            bool Check(double[] xc, double fc)
            {
                nevals++;
                if (fc <= minf)
                {
                    minf = fc;
                    Array.Copy(xc, x, n);
                }

                return maxEval > 0 && nevals >= maxEval;
            }

            for (int i = 0; i < n && !done; i++)
            {
                var pt = pts[i + 1];
                Array.Copy(x, 0, pt, 1, n); // x is overwritten by Check (memcpy(x, xc)) exactly as nldrmd.c does
                pt[1 + i] += xstep[i];
                if (Close(pt[1 + i], x[i])) return false;
                var xi = new double[n];
                Array.Copy(pt, 1, xi, 0, n);
                pt[0] = f(xi);
                if (Check(xi, pt[0])) done = true;
            }

            if (done) return true;

            var c = new double[n];
            var xcur = new double[n];
            while (true)
            {
                // red-black tree order: (f, row address)
                var order = Enumerable.Range(0, n + 1).ToList();
                order.Sort((a, b) =>
                {
                    if (pts[a][0] < pts[b][0]) return -1;
                    if (pts[a][0] > pts[b][0]) return 1;
                    return a.CompareTo(b);
                });
                int low = order[0], high = order[n], pred = order[n - 1];
                double fl = pts[low][0], fh = pts[high][0];
                if (RelStop(fh, fl, tol)) return true;

                Array.Clear(c);
                for (int r = 0; r <= n; r++)
                    if (r != high)
                        for (int j = 0; j < n; j++) c[j] += pts[r][1 + j];
                for (int j = 0; j < n; j++) c[j] *= 1.0 / n;
                Array.Clear(xcur);
                for (int r = 0; r <= n; r++)
                    for (int j = 0; j < n; j++)
                    {
                        double dx = Math.Abs(pts[r][1 + j] - c[j]);
                        if (dx > xcur[j]) xcur[j] = dx;
                    }

                for (int j = 0; j < n; j++) xcur[j] += c[j];
                if (StopX(c, xcur, tol, stopRule)) return true;

                var xh = new double[n];
                Array.Copy(pts[high], 1, xh, 0, n);
                if (!Reflect(n, xcur, c, alpha, xh)) return true;
                double fr = f(xcur);
                if (Check(xcur, fr)) return true;

                if (fr < fl)
                {
                    var xe = new double[n];
                    if (!Reflect(n, xe, c, gamm, xh)) return true;
                    fh = f(xe);
                    if (Check(xe, fh)) return true;
                    if (fh >= fr)
                    {
                        fh = fr;
                        Array.Copy(xcur, xe, n);
                    }

                    Array.Copy(xe, 0, pts[high], 1, n);
                }
                else if (fr < pts[pred][0])
                {
                    Array.Copy(xcur, 0, pts[high], 1, n);
                    fh = fr;
                }
                else
                {
                    if (!Reflect(n, xcur, c, fh <= fr ? -beta : beta, xh)) return true;
                    double fc = f(xcur);
                    if (Check(xcur, fc)) return true;
                    if (fc < fr && fc < fh)
                    {
                        Array.Copy(xcur, 0, pts[high], 1, n);
                        fh = fc;
                    }
                    else
                    {
                        var xl = new double[n];
                        Array.Copy(pts[low], 1, xl, 0, n);
                        for (int r = 0; r <= n; r++)
                        {
                            if (r == low) continue;
                            var xp = new double[n];
                            Array.Copy(pts[r], 1, xp, 0, n);
                            if (!Reflect(n, xp, xl, -delta, xp)) return true;
                            Array.Copy(xp, 0, pts[r], 1, n);
                            pts[r][0] = f(xp);
                            if (Check(xp, pts[r][0])) return true;
                        }

                        continue;
                    }
                }

                pts[high][0] = fh;
            }
        }

        // ------------------------------------------------------------ KMerCoverageModel::Fit
        // null = not fitted; referenceAborts: the reference ends with an error there (CHECK_FATAL_ERROR(cov_.size() > 10), or the exception nlopt::opt::optimize
        // throws on NLOPT_FAILURE, which Fit does not catch), as opposed to the EM cap below, where the reference would keep running
        public static SpadesKmerModel? Fit(ulong[] cov, double probThr, double strongThr, SpadesNloptStopRule stopRule, out bool referenceAborts)
        {
            int n = cov.Length;
            referenceAborts = n <= SpadesMinHistogramSizeExclusive;
            if (referenceAborts) return null;
            ulong[] scov = Smooth3RS3R(cov);
            ulong valleyVal = scov[0];
            int idx = 1;
            while (idx < n && scov[idx] < valleyVal)
            {
                valleyVal = scov[idx];
                idx++;
            }

            idx--;
            long valley = idx;
            long maxCov = valley + 1;
            // a valley in the last bin: the reference reads cov_[MaxCov_] one past the end and continues; the value reaches only the running maximum
            // and tmadcov (madcov > tmadcov / 2 cannot hold for the single term), so 0 stands for it (F2701)
            ulong AtMaxCov() => maxCov < n ? cov[maxCov] : 0;
            ulong maxHist = AtMaxCov();
            for (long i = valley + 1; i < n; i++)
                if (cov[i] > maxHist)
                {
                    maxHist = cov[i];
                    maxCov = i;
                }

            long secondValley = Math.Min(2 * maxCov - valley, n);
            ulong afterValley = 0;
            for (long i = valley + 1; i < secondValley; i++) afterValley += cov[i];
            ulong ccov = 0;
            for (long i = valley + 1; i < secondValley; i++)
            {
                if (ccov > afterValley / 2)
                {
                    maxCov = Math.Max(i, maxCov);
                    break;
                }

                ccov += cov[i];
            }

            var mvals = new ulong[1 + maxCov - valley];
            mvals[0] = AtMaxCov();
            ulong tmad = mvals[0];
            for (long i = 1; i < Math.Min(maxCov - valley, n - maxCov); i++)
            {
                mvals[i] = cov[maxCov + i] + cov[maxCov - i];
                tmad += mvals[i];
            }

            ulong madcov = 0;
            double covSd = Math.Sqrt(5.0 * maxCov);
            for (long i = 0; i < maxCov - valley; i++)
            {
                if (madcov > tmad / 2)
                {
                    covSd = i;
                    break;
                }

                madcov += mvals[i];
            }

            covSd *= 1.4826;

            ulong before = 0, total = 0;
            for (int i = 0; i < n; i++)
            {
                if (i <= valley) before += cov[i];
                total += cov[i];
            }

            double errorProb = (double)before / (double)total;
            errorProb = Math.Min(1 - 1e-3, errorProb);
            errorProb = Math.Max(1e-3, errorProb);

            var x = new[] { 3.0, 3.0, (double)maxCov, covSd, 1.0, 0.0 };
            double prevErrProb = 2;
            const double errProbThr = 1e-8;
            var good = new ulong[Math.Min(n, 5 * MaxCopy * (int)maxCov / 4)];
            Array.Copy(cov, good, good.Length);
            var model = new SpadesKmerModel { Converged = true };
            int it = 1;
            while (Math.Abs(prevErrProb - errorProb) > errProbThr)
            {
                // the reference loop has no bound; a histogram on which the EM would never settle (SPAdes would not terminate) is reported as "not fitted"
                if (it > MaxEmIterations) return null;
                double[] z = EStep(x, errorProb, good.Length);
                prevErrProb = errorProb;
                errorProb = 0;
                for (int i = 0; i < good.Length; i++) errorProb += z[i] * (double)good[i];
                errorProb /= (double)total;
                bool lastIter = Math.Abs(prevErrProb - errorProb) <= errProbThr;
                double[] zz = z;
                if (!NelderMead(xx => -LogLikeEm(xx, good, zz), x, lastIter ? 0 : 5 * 6 * it, stopRule))
                {
                    referenceAborts = true;
                    return null;
                }
                it++;
            }

            double dl = x[5] / Math.Sqrt(1 + x[5] * x[5]);
            model.MeanCoverage = x[2] + x[3] * dl * Math.Sqrt(2 / Math.PI);
            model.SdCoverage = x[3] * Math.Sqrt(1 - 2 * dl * dl / Math.PI);
            foreach (double xi in x)
                if (!double.IsFinite(xi)) model.Converged = false;
            if (!double.IsFinite(errorProb)) model.Converged = false;

            model.ErrorThreshold = 0;
            if (model.Converged && valley > x[2] && x[2] > 2)
                valley = SpadesRound(x[2] / 2.0);
            if (model.Converged)
            {
                double[] z = EStep(x, errorProb, good.Length);
                model.Converged = false;
                for (int i = 0; i < z.Length; i++)
                {
                    if (z[i] > strongThr)
                        model.LowThreshold = (ulong)Math.Min(i + 1, valley);
                    else if (z[i] < probThr)
                    {
                        model.ErrorThreshold = (ulong)Math.Max(i + 1, valley);
                        model.Converged = true;
                        break;
                    }
                }
            }

            if (model.Converged)
            {
                model.ErrorThreshold = valley < model.MeanCoverage
                    ? Math.Min((ulong)valley + (ulong)(model.MeanCoverage - valley) / 2, model.ErrorThreshold)
                    : (ulong)valley;
            }
            else
            {
                model.ErrorThreshold = (ulong)valley;
                model.LowThreshold = 1;
            }

            ulong genome = 0;
            for (long i = (long)model.ErrorThreshold - 1; i >= 0 && i < good.Length; i++) genome += good[i];
            model.GenomeSize = genome / 2;
            return model;
        }
    }

    #endregion
}
