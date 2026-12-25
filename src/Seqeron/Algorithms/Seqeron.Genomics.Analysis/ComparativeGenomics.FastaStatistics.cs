namespace Seqeron.Genomics.Analysis;

// FASTA36 statistics (E() estimation from the scores of a library search), shared by the FASTA-family searches of
// COMPGEN-COMPARE-001 (Tettelin 2005: ssearch, fasta and tfasty).
//
// Derived from FASTA 36.3.8i (github.com/wrpearson/fasta36, tag v36.3.8i_14-Nov-2020), files src/scaleswn.c, src/alt_parms.h,
// src/mrandom.c and src/compacc2.c.
// Copyright (c) 1996, 1997, 1998, 1999, 2002, 2014, 2015 by William R. Pearson and The Rector & Visitors of the University of
// Virginia. Licensed under the Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0); distributed on an
// "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND. Changes from the original: rewritten in C#; only the
// statistics methods the default -z 1 reaches are kept (length regression, censored / uncensored maximum likelihood,
// unscaled mean / variance, Altschul-Gish parameters).
public static partial class ComparativeGenomics
{
    /// <summary>One library (or shuffled) score with the length of the library sequence.</summary>
    internal struct FastaScore
    {
        public int Score;
        public int Length;
    }

    /// <summary>FASTA's <c>zsflag</c> values: the statistics method that was actually used.</summary>
    internal enum FastaStatisticsMethod
    {
        /// <summary>Mean and variance without length correction (AVE_STATS).</summary>
        Unscaled = 0,

        /// <summary>Scores regressed against ln(library sequence length) (REG_STATS, <c>-z 1</c>).</summary>
        Regression = 1,

        /// <summary>Maximum-likelihood extreme-value fit (MLE_STATS).</summary>
        MaximumLikelihood = 2,

        /// <summary>Altschul-Gish pre-computed lambda / K (AG_STATS).</summary>
        AltschulGish = 3,
    }

    /// <summary>Gap-independent constants of a scoring matrix used by the statistics.</summary>
    /// <param name="UngappedLambda">Ungapped Karlin-Altschul lambda of an average query against an average library.</param>
    /// <param name="UngappedK">Ungapped K of the same.</param>
    /// <param name="IsDna">DNA / RNA comparison (affects the high-score clip and the E() database size).</param>
    /// <param name="AltschulParameters">Gapped (gap, extend, lambda, K, H) rows of <c>alt_parms.h</c> for the matrix.</param>
    internal sealed record FastaStatisticsMatrix(
        double UngappedLambda,
        double UngappedK,
        bool IsDna,
        IReadOnlyList<(int Gap, int Extend, double Lambda, double K, double H)> AltschulParameters);

    /// <summary>FASTA's random number generator (Park-Miller minimal standard, mrandom.c).</summary>
    internal sealed class FastaRandom(int seed)
    {
        private int _seed = seed;

        /// <summary>A number in [0, n).</summary>
        public int Next(int n)
        {
            int test = 16807 * (_seed % 127773) - 2836 * (_seed / 127773);
            _seed = test > 0 ? test : test + 2147483647;
            return (int)((uint)_seed % (uint)n);
        }

        /// <summary>
        /// Codon shuffle (compacc2.c <c>shuffle3</c>, used for translated libraries) of <paramref name="from"/> into
        /// <paramref name="to"/>, which has two more bytes. The exchanges are shifted by one byte against the codons, as in
        /// FASTA: the last one reaches past the sequence, so what <paramref name="to"/> keeps there from earlier shuffles (0
        /// at first) enters the shuffled sequence.
        /// </summary>
        public void ShuffleCodons(ReadOnlySpan<byte> from, Span<byte> to)
        {
            int n = from.Length;
            from.CopyTo(to);
            for (int i = n / 3; i > 0; i--)
            {
                int j = Next(i) * 3;
                for (int k = 0; k < 3; k++) (to[j + k], to[i * 3 - 1 + k]) = (to[i * 3 - 1 + k], to[j + k]);
            }

            to[n] = 0;
        }

        /// <summary>Uniform shuffle of <paramref name="from"/> into <paramref name="to"/> (compacc2.c <c>shuffle</c>).</summary>
        public void Shuffle(ReadOnlySpan<byte> from, Span<byte> to)
        {
            from.CopyTo(to);
            for (int i = from.Length; i > 0; i--)
            {
                int j = Next(i);
                (to[j], to[i - 1]) = (to[i - 1], to[j]);
            }
        }
    }

    /// <summary>A fitted FASTA score distribution (scaleswn.c <c>process_hist</c> and the <c>find_z*</c> functions).</summary>
    internal sealed class FastaStatistics
    {
        private const int LengthBins = 200;             // MAX_LLEN
        private const int MinLength = 10;               // LENGTH_CUTOFF
        private const double LnFactor = 10.0;           // LN_FACT
        private const double EulerGamma = 0.57721566490153286060;
        private const double PiOverSqrt6 = 1.28254983016186409554;
        private const double Ln2 = 0.69314718055994530942;
        private const double MaxZ = 400.0;              // ZS_MAX

        public FastaStatisticsMethod Method { get; private set; }

        private readonly int _n0;
        private double _zsOff;                          // z offset of a library scored only in part (fasta heuristic)
        private double _scored = 1, _optimized = 1;     // FASTA's tot_scores / s_cnt[score_ix]
        private double _rho, _mu, _meanVarSqrt;         // regression / unscaled
        private double _lambda, _k, _h;                 // MLE / Altschul-Gish

        private FastaStatistics(int queryLength) => _n0 = queryLength;

        /// <summary>
        /// Fits the distribution. <paramref name="shuffled"/> is FASTA's <c>-z 11</c> (shuffled scores: no trimming of high
        /// scores). <paramref name="scores"/> may be reordered. Gap penalties are positive costs (a gap of k residues costs
        /// open + k * extend). A heuristic search optimizes only part of the library scores: <paramref name="fitted"/> are
        /// the counts of the comparisons that produced <paramref name="scores"/> (the shuffles' own counts for shuffled
        /// scores), which shift the z-scores (<c>zs_off</c>); <paramref name="searched"/> are the counts of the library
        /// search, which set the trimming and censoring thresholds. Null means every score is optimized, as in
        /// <c>ssearch</c>.
        /// </summary>
        public static FastaStatistics Fit(FastaScore[] scores, int queryLength, FastaStatisticsMatrix matrix,
            int gapOpen, int gapExtend, bool shuffled, (int Total, int Optimized)? fitted = null,
            (int Total, int Optimized)? searched = null)
        {
            var s = new FastaStatistics(queryLength);
            if (fitted is { Total: > 10 } f)
            {
                double fraction = Math.Min(1.0, (double)f.Optimized / f.Total);
                if (fraction > 0.0 && fraction < 1.0) s._zsOff = -Math.Log(fraction) / PiOverSqrt6;
            }

            if ((searched ?? fitted) is { } counts) (s._scored, s._optimized) = (counts.Total, counts.Optimized);

            bool trim = !shuffled;
            if (scores.Length < 10)
                s.FitAltschulGish(matrix, gapOpen, gapExtend);
            else if (!shuffled && queryLength <= MinLength) // process_hist() tests zsflag before removing the 10 of -z 11
                s.FitMaximumLikelihood(scores, matrix, gapOpen, gapExtend, trim);
            else
                s.FitRegression(scores, matrix, gapOpen, gapExtend, trim);
            return s;
        }

        /// <summary>z-score (mean 50, standard deviation 10) of a raw score against a library sequence.</summary>
        public double ZScore(int score, int length)
        {
            double z;
            switch (Method)
            {
                case FastaStatisticsMethod.Regression:
                    if (score <= 0 || length < MinLength) return 0;
                    z = _zsOff + (score - _rho * (LnFactor * Math.Log(length)) - _mu) / _meanVarSqrt;
                    break;
                case FastaStatisticsMethod.MaximumLikelihood:
                {
                    double n1 = Math.Max(length, 1.0), m = Math.Max((double)_n0, 1.0);
                    double v = _lambda * score - Math.Log(_k * n1 * m);
                    v = -v + EulerGamma;
                    z = v / -PiOverSqrt6 + _zsOff;
                    break;
                }
                case FastaStatisticsMethod.AltschulGish:
                {
                    double a1 = length, f1 = Math.Log(a1) / _h, f0 = Math.Log(_k * _n0) / _h;
                    double m = Math.Max(_n0 - f0 - f1, 1.0), n = Math.Max(a1 - f0 - f1, 1.0);
                    double v = _lambda * score - Math.Log(_k * n * m);
                    v = -v + EulerGamma;
                    z = v / -PiOverSqrt6;
                    break;
                }
                default:
                    z = _zsOff + (score - _mu) / _meanVarSqrt;
                    break;
            }

            return 50.0 + z * 10.0;
        }

        /// <summary>E() of a z-score (<c>zs_to_E</c>): protein libraries count sequences, DNA libraries length.</summary>
        public static double EValue(double zScore, double databaseSize)
        {
            double z = (zScore - 50.0) / 10.0;
            if (z > MaxZ) return 0.0;
            if (databaseSize < 1.0) databaseSize = 1.0;
            z *= PiOverSqrt6;
            z += EulerGamma;
            double e = Math.Exp(-z);
            // 1 - exp(-e) as written in FASTA (not expm1): the printed E() digits follow it.
            return databaseSize * (e > .01 ? 1.0 - Math.Exp(-e) : e);
        }

        /// <summary>Bit score of a z-score (<c>zs_to_bit</c>).</summary>
        public static double BitScore(double zScore, int queryLength, int length)
        {
            double z = (zScore - 50.0) / 10.0;
            return (PiOverSqrt6 * z + EulerGamma + Math.Log((double)queryLength * length)) / Ln2;
        }

        /// <summary>The raw score that reaches <paramref name="eValue"/> (<c>E1_to_s</c>).</summary>
        public int ScoreForEValue(double eValue, int length, int databaseSize)
        {
            if (_n0 < MinLength || length < MinLength) return int.MaxValue;
            double zs = (Math.Log(eValue / databaseSize) + EulerGamma) / -PiOverSqrt6 * 10.0 + 50.0;
            zs = (zs - 50.0) / 10.0;
            double p = eValue / databaseSize;
            double a0 = _n0, a1 = length;
            int score;
            switch (Method)
            {
                case FastaStatisticsMethod.Regression:
                    score = (int)(zs * _meanVarSqrt + _rho * (LnFactor * Math.Log(a1)) + _mu);
                    break;
                case FastaStatisticsMethod.MaximumLikelihood:
                    score = (int)((Math.Log(_k * a0 * a1) - Math.Log(p)) / _lambda + 0.5);
                    break;
                case FastaStatisticsMethod.AltschulGish:
                {
                    double f = Math.Log(_k * a0 * a1) / _h;
                    double m = Math.Max(a0 - f, 1.0), n = Math.Max(a1 - f, 1.0);
                    score = (int)((Math.Log(_k * m * n) - Math.Log(p)) / _lambda + 0.5);
                    break;
                }
                default:
                    score = (int)(zs * _meanVarSqrt + _mu);
                    break;
            }

            return Math.Max(score, 0);
        }

        // calc_thresh(): the high-score clip of the regression and the upper z trim limit (< 0: too few scores to trim).
        private (int MaxScore, double ZTrim) Thresholds(FastaScore[] scores, FastaStatisticsMatrix matrix)
        {
            int n = scores.Length;
            double averageLength = 0;
            foreach (var s in scores) averageLength += s.Length;
            averageLength /= n;
            double lengthFactor = matrix.IsDna ? 1.0 : 0.7;
            double t = 0.01 / ((double)n * matrix.UngappedK * _n0 * averageLength);
            t = -Math.Log(t) / (matrix.UngappedLambda * lengthFactor);
            int maxScore = (int)(t + 0.5);
            // tot_scores / (nstats * s_cnt): 1 / nstats when every library score is optimized (ssearch).
            double z = _scored / (n * _optimized);
            z = (Math.Log(z) + EulerGamma) / -PiOverSqrt6;
            return (maxScore, z < 3.0 ? -1.0 : 10.0 * z + 50.0);
        }

        private sealed class LengthHistogram
        {
            public readonly int[] Count = new int[LengthBins + 1];
            public readonly double[] Sum = new double[LengthBins + 1];
            public readonly double[] SquareSum = new double[LengthBins + 1];
            public readonly double[] Variance = new double[LengthBins + 1];
            public int MinScore = 10000, MaxScore = -1, MaxLength;

            public static int Bin(int length) => Math.Clamp((int)(LnFactor * Math.Log(length) + 0.5), 0, LengthBins);

            public void Add(int score, int length, int clip)
            {
                if (length < MinLength)
                {
                    MinScore = 0;
                    return;
                }

                MinScore = Math.Min(MinScore, score);
                MaxScore = Math.Max(MaxScore, score);
                MaxLength = Math.Max(MaxLength, length);
                score = Math.Min(score, clip);
                int bin = Bin(length);
                Count[bin]++;
                Sum[bin] += score;
                SquareSum[bin] += (double)score * score;
            }

            public void Prune(int score, int length, int clip)
            {
                if (score <= 0 || length < MinLength) return; // LOCAL_SCORE build of scaleswn.c
                score = Math.Min(score, clip);
                int bin = Bin(length);
                Count[bin]--;
                Sum[bin] -= score;
                SquareSum[bin] -= (double)score * score;
            }
        }

        // Weighted linear regression of the scores on the length bins (shared by fit_llen and fit_llens).
        private bool Regress(LengthHistogram h, int min, out bool enoughBins)
        {
            double weight = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
            int bins = 0;
            for (int j = min; j < LengthBins; j++)
            {
                if (h.Count[j] <= 1) continue;
                double x = j + 0.5, d = h.Count[j], v = h.Variance[j];
                weight += d / v;
                sx += d * x / v;
                sy += h.Sum[j] / v;
                sxx += d * x * x / v;
                sxy += x * h.Sum[j] / v;
                bins++;
            }

            double det = weight * sxx - sx * sx;
            enoughBins = bins >= 5;
            if (enoughBins && det > 0.001)
            {
                _rho = (weight * sxy - sx * sy) / det;
                _mu = (sxx * sy - sx * sxy) / det;
                return true;
            }

            _rho = 0;
            _mu = sy / weight;
            return false;
        }

        private static void BinVariances(LengthHistogram h, int min, double floor, bool floorInclusive)
        {
            for (int j = min; j < LengthBins; j++)
            {
                if (h.Count[j] <= 1) continue;
                double d = h.Count[j];
                double v = h.SquareSum[j] / d - (h.Sum[j] / d) * (h.Sum[j] / d);
                v /= h.Count[j] - 1;
                if (floorInclusive && v <= floor) v = floor;
                h.Variance[j] = v;
            }
        }

        private readonly record struct Moments(int N, double MeanX, double VarianceX);

        private static Moments MomentsOf(LengthHistogram h, int min)
        {
            int n = 0;
            double mx = 0, vx = 0;
            for (int j = min; j <= LengthBins; j++)
            {
                if (h.Count[j] <= 1) continue;
                n += h.Count[j];
                double x = j + 0.5;
                mx += h.Count[j] * x;
                vx += h.Count[j] * x * x;
            }

            mx /= n;
            return new Moments(n, mx, vx / n - mx * mx);
        }

        // fit_llen(): regression, then the residual variance. Returns llen->fit_flag.
        private bool FitLengths(LengthHistogram h)
        {
            int min = 0;
            while (min < LengthBins && h.Count[min] == 0) min++;
            BinVariances(h, min, 0.1, true);
            if (!Regress(h, min, out _)) return false;

            var m = MomentsOf(h, min);
            double residual = 0;
            for (int j = min; j <= LengthBins; j++)
            {
                if (h.Count[j] <= 1) continue;
                double u = _rho * (j + 0.5) + _mu;
                residual += h.SquareSum[j] - 2.0 * h.Sum[j] * u + h.Count[j] * u * u;
            }

            double meanVar = residual / m.N;
            _meanVarSqrt = Math.Sqrt(meanVar);
            return !(meanVar <= 0.01);
        }

        // fit_llens(): drop the length bins whose residual variance is an outlier, then refit.
        private void FitTrimmedLengths(LengthHistogram h)
        {
            int min = 0;
            while (min < LengthBins && h.Count[min] <= 1) min++;
            BinVariances(h, min, 1.0, true);
            if (!Regress(h, min, out _)) return;

            var m = MomentsOf(h, min);
            double meanY = 0, covariance = 0;
            for (int j = min; j <= LengthBins; j++)
            {
                if (h.Count[j] <= 1) continue;
                double x = j + 0.5, u = _rho * x + _mu;
                double y2 = h.SquareSum[j] - 2 * h.Sum[j] * u + h.Count[j] * u * u;
                meanY += y2;
                covariance += x * y2;
            }

            meanY /= m.N;
            covariance = covariance / m.N - m.MeanX * meanY;
            double rho2 = covariance / m.VarianceX;
            double mu2 = meanY - rho2 * m.MeanX;
            double z;
            if (rho2 < 0.0)
                z = rho2 * LnFactor * Math.Log(h.MaxLength) + mu2 > 0.0 ? h.MaxLength : Math.Exp((-1.0 - mu2 / rho2) / LnFactor);
            else
                z = rho2 != 0 ? Math.Exp((1.0 - mu2 / rho2) / LnFactor) : MinLength;
            if (z < 2 * MinLength) z = 2 * MinLength;
            double cutoff = rho2 * LnFactor * Math.Log(z) + mu2;

            double meanU = 0;
            int bins = 0;
            for (int j = min; j < LengthBins; j++)
            {
                if (h.Count[j] <= 1) continue;
                double y = j + 0.5, d = h.Count[j];
                double x = _rho * y + _mu, v = rho2 * y + mu2;
                if (v < cutoff) v = cutoff;
                double u = h.SquareSum[j] - 2 * x * h.Sum[j] + d * x * x - v * d;
                h.Variance[j] = u * u / (h.Count[j] - 1);
                meanU += h.Variance[j];
                bins++;
            }

            double limit = Math.Sqrt(meanU / bins) * 3.0;
            for (int j = min; j < LengthBins; j++)
            {
                if (h.Count[j] > 1 && Math.Sqrt(h.Variance[j]) > limit) h.Count[j] = 0;
            }

            FitLengths(h);
        }

        // proc_hist_r()
        private void FitRegression(FastaScore[] scores, FastaStatisticsMatrix matrix, int gapOpen, int gapExtend, bool trim)
        {
            var (clip, zTrim) = Thresholds(scores, matrix);
            if (trim && zTrim < 0.0)
            {
                FitAltschulGish(matrix, gapOpen, gapExtend);
                return;
            }

            var h = new LengthHistogram();
            foreach (var s in scores) h.Add(s.Score, s.Length, clip);
            if (h.MaxScore - h.MinScore < 10)
            {
                FitUnscaled(scores, matrix, gapOpen, gapExtend, trim);
                return;
            }

            Method = FastaStatisticsMethod.Regression;
            if (!FitLengths(h))
            {
                FitMaximumLikelihood(scores, matrix, gapOpen, gapExtend, trim);
                return;
            }

            if (!trim) return;

            int trimmed = 0;
            foreach (var s in scores)
            {
                double z = ZScore(s.Score, s.Length);
                if (z < 20.0 || z > zTrim)
                {
                    trimmed++;
                    h.Prune(s.Score, s.Length, clip);
                }
            }

            if (scores.Length - trimmed < 50)
            {
                FitMaximumLikelihood(scores, matrix, gapOpen, gapExtend, trim);
                return;
            }

            FitTrimmedLengths(h);
        }

        // proc_hist_n()
        private void FitUnscaled(FastaScore[] scores, FastaStatisticsMatrix matrix, int gapOpen, int gapExtend, bool trim)
        {
            var (clip, zTrim) = Thresholds(scores, matrix);
            bool noTrim = trim && zTrim < 0.0; // shuffled scores (do_trim = 0) are still trimmed, as in FASTA
            Method = FastaStatisticsMethod.Unscaled;

            var used = new bool[scores.Length];
            double sum = 0;
            int count = 0;
            for (int i = 0; i < scores.Length; i++)
            {
                if (scores[i].Score > clip) continue;
                used[i] = true;
                sum += scores[i].Score;
                count++;
            }

            void Variance(double mean, int divisor)
            {
                double s2 = 0;
                for (int i = 0; i < scores.Length; i++)
                {
                    if (!used[i]) continue;
                    double d = scores[i].Score - mean;
                    s2 += d * d;
                }

                _meanVarSqrt = Math.Sqrt(s2 / divisor);
            }

            if (count > 1)
            {
                _mu = sum / count;
                Variance(_mu, count - 1);
            }
            else
            {
                _mu = 50.0;
                _meanVarSqrt = Math.Sqrt(10.0);
            }

            if (_meanVarSqrt * _meanVarSqrt < 0.01)
            {
                FitAltschulGish(matrix, gapOpen, gapExtend);
                return;
            }

            if (noTrim) return;

            int trimmed = 0;
            for (int iteration = 0; iteration < 5; iteration++)
            {
                double removedSum = 0;
                int removed = 0;
                for (int i = 0; i < scores.Length; i++)
                {
                    if (!used[i]) continue;
                    double z = ZScore(scores[i].Score, scores[i].Length);
                    if (z > zTrim || z < 20.0)
                    {
                        removedSum += scores[i].Score;
                        removed++;
                        trimmed++;
                        used[i] = false;
                    }
                }

                if (count - removed > 1)
                {
                    _mu = (sum - removedSum) / (count - removed);
                    Variance(_mu, count - 1); // FASTA divides by j - 1, not by the number kept
                }
                else
                {
                    _mu = 50.0;
                    _meanVarSqrt = Math.Sqrt(10.0);
                }

                // FASTA then sets mean_var = mu but keeps mean_var_sqrt (0 when every score was trimmed: z = +-inf).
                if (trimmed < 5) break;
            }
        }

        // proc_hist_a()
        private void FitAltschulGish(FastaStatisticsMatrix matrix, int gapOpen, int gapExtend)
        {
            Method = FastaStatisticsMethod.AltschulGish;
            var parameters = LookUp(matrix.AltschulParameters, gapOpen + gapExtend, gapExtend)
                ?? (matrix.IsDna ? null : LookUp(FastaBlosum62Parameters, gapOpen + gapExtend, gapExtend))
                // proc_hist_a() then uses uninitialized variables: there is no FASTA result to reproduce.
                ?? throw new NotSupportedException(
                    $"FASTA has no statistical parameters for gap penalties {gapOpen}/{gapExtend}, needed because the " +
                    "library scores cannot be fitted.");
            (_lambda, _k, _h) = (parameters.Lambda, parameters.K, parameters.H);
        }

        private static (int Gap, int Extend, double Lambda, double K, double H)? LookUp(
            IReadOnlyList<(int Gap, int Extend, double Lambda, double K, double H)> rows, int gap, int extend)
        {
            if (gap > rows[1].Gap) return rows[0];
            for (int i = 1; i < rows.Count; i++)
            {
                if (rows[i].Gap > gap || rows[i].Extend > extend) continue;
                return rows[i];
            }

            return null;
        }

        // proc_hist_ml() + mle_cen()
        private void FitMaximumLikelihood(FastaScore[] scores, FastaStatisticsMatrix matrix, int gapOpen, int gapExtend, bool trim)
        {
            double censored = 0.0;
            if (trim)
            {
                int n = scores.Length;
                double optimized = _optimized / _scored; // opt_correct
                censored = n / 20.0 > 1000.0 ? 1000.0 / (n * optimized) : 0.05 / optimized;
                if (censored > 0.4) censored = 0.2;
            }

            if (MaximumLikelihood(scores, censored))
                Method = FastaStatisticsMethod.MaximumLikelihood;
            else
                FitUnscaled(scores, matrix, gapOpen, gapExtend, trim);
        }

        private bool MaximumLikelihood(FastaScore[] scores, double censored)
        {
            int n = scores.Length;
            int start = (int)(censored / 2.0 * n), stop = n - start, cut = start;
            SortByScore(scores);

            double sum = 0, squares = 0;
            for (int i = start; i < stop; i++) sum += scores[i].Score;
            double count = stop - start;
            for (int i = start; i < stop; i++) squares += scores[i].Score * scores[i].Score;
            double variance = squares / (count - 1.0); // as in FASTA: the mean square, only a starting value

            double lengthsLow = 0, lengthsHigh = 0;
            for (int i = 0; i < start; i++) lengthsLow += scores[i].Length;
            for (int i = stop; i < n; i++) lengthsHigh += scores[i].Length;

            double low, high;
            if (cut > 0)
            {
                low = scores[start].Score;
                high = scores[stop].Score;
            }
            else
            {
                low = scores[start].Score / 2.0;
                high = scores[start].Score * 2.0;
            }

            if (low >= high) return false;

            double lambda = PiOverSqrt6 / Math.Sqrt(variance);
            if (lambda > 1.0) lambda = 0.2;

            int iterations = 0;
            double previous;
            do
            {
                double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
                for (int i = start; i < stop; i++)
                {
                    double s = scores[i].Score, l = scores[i].Length;
                    double e = Math.Exp(-lambda * s);
                    s0 += s;
                    s2 += l * e;
                    s1 += s * l * e;
                    s3 += l * s * s * e;
                }

                double eLow = Math.Exp(-lambda * low), eHigh = Math.Exp(-lambda * high);
                double first = s1 + (lengthsLow * low * eLow - lengthsHigh * high * eHigh);
                double zeroth = s2 + (lengthsLow * eLow - lengthsHigh * eHigh);
                double second = s3 + (lengthsLow * low * low * eLow - lengthsHigh * high * high * eHigh);
                double derivative = 1.0 / lambda - s0 / (stop - start) + first / zeroth;
                double derivative2 = first * first / (zeroth * zeroth) - second / zeroth - 1.0 / (lambda * lambda);

                previous = lambda;
                lambda = lambda - derivative / derivative2 > 0.0 ? lambda - derivative / derivative2 : lambda / 2.0;
                iterations++;
            }
            while (Math.Abs((lambda - previous) / lambda) > 1.0e-6 && iterations < 100);

            if (iterations >= 100) return false;

            double total = 0;
            for (int i = start; i < stop; i++) total += scores[i].Length * Math.Exp(-lambda * scores[i].Score);

            _lambda = lambda;
            _k = n / ((double)_n0 * (total + lengthsLow * Math.Exp(-lambda * low) - lengthsHigh * Math.Exp(-lambda * high)));
            return true;
        }

        // st_sort(): shell sort by score (the order among equal scores affects floating-point sums).
        private static void SortByScore(FastaScore[] v)
        {
            int n = v.Length;
            int gap = 1;
            while (gap < n / 3) gap = 3 * gap + 1;
            for (; gap > 0; gap = (gap - 1) / 3)
            {
                for (int i = gap; i < n; i++)
                {
                    for (int j = i - gap; j >= 0; j -= gap)
                    {
                        if (v[j].Score <= v[j + gap].Score) break;
                        (v[j], v[j + gap]) = (v[j + gap], v[j]);
                    }
                }
            }
        }
    }

    // alt_parms.h: rows (gap = open + extend, extend, lambda, K, H); row 0 is the ungapped value.
    // alt_parms.h holds them in single precision, hence the float literals.
    internal static readonly (int Gap, int Extend, double Lambda, double K, double H)[] FastaBlosum50Parameters =
    [
        (0, 0, 0.232f, 0.11f, 0.34f), (16, 4, 0.222f, 0.08f, 0.31f), (16, 3, 0.213f, 0.06f, 0.27f), (16, 2, 0.207f, 0.05f, 0.24f),
        (16, 1, 0.180f, 0.024f, 0.15f), (15, 8, 0.222f, 0.09f, 0.31f), (15, 7, 0.219f, 0.08f, 0.29f), (15, 6, 0.219f, 0.08f, 0.29f),
        (15, 5, 0.216f, 0.07f, 0.28f), (15, 4, 0.216f, 0.07f, 0.28f), (15, 3, 0.210f, 0.06f, 0.25f), (15, 2, 0.202f, 0.05f, 0.22f),
        (15, 1, 0.166f, 0.018f, 0.11f), (14, 8, 0.218f, 0.08f, 0.29f), (14, 7, 0.214f, 0.07f, 0.27f), (14, 6, 0.214f, 0.07f, 0.27f),
        (14, 5, 0.214f, 0.07f, 0.27f), (14, 4, 0.205f, 0.05f, 0.24f), (14, 3, 0.201f, 0.05f, 0.22f), (14, 2, 0.188f, 0.034f, 0.17f),
        (14, 1, 0.140f, 0.009f, 0.07f), (13, 8, 0.211f, 0.06f, 0.27f), (13, 7, 0.205f, 0.05f, 0.24f), (13, 6, 0.205f, 0.05f, 0.24f),
        (13, 5, 0.205f, 0.05f, 0.24f), (13, 4, 0.202f, 0.05f, 0.22f), (13, 3, 0.188f, 0.034f, 0.18f), (13, 2, 0.174f, 0.025f, 0.13f),
        (13, 1, 0.114f, 0.006f, 0.04f), (12, 7, 0.205f, 0.06f, 0.24f), (12, 6, 0.197f, 0.05f, 0.21f), (12, 5, 0.197f, 0.05f, 0.21f),
        (12, 4, 0.192f, 0.04f, 0.18f), (12, 3, 0.178f, 0.028f, 0.15f), (12, 2, 0.158f, 0.019f, 0.10f), (11, 8, 0.197f, 0.05f, 0.21f),
        (11, 7, 0.190f, 0.04f, 0.19f), (11, 6, 0.190f, 0.04f, 0.19f), (11, 5, 0.184f, 0.04f, 0.17f), (11, 4, 0.177f, 0.031f, 0.15f),
        (11, 3, 0.167f, 0.028f, 0.11f), (11, 2, 0.130f, 0.009f, 0.06f), (10, 8, 0.183f, 0.04f, 0.17f), (10, 7, 0.178f, 0.035f, 0.16f),
        (10, 6, 0.178f, 0.035f, 0.16f), (10, 5, 0.168f, 0.026f, 0.13f), (10, 4, 0.156f, 0.020f, 0.10f), (10, 3, 0.139f, 0.013f, 0.07f),
        (10, 2, 0.099f, 0.007f, 0.03f), (9, 7, 0.164f, 0.029f, 0.13f), (9, 6, 0.152f, 0.021f, 0.10f), (9, 5, 0.152f, 0.021f, 0.10f),
        (9, 4, 0.134f, 0.014f, 0.07f), (9, 3, 0.107f, 0.008f, 0.04f), (8, 8, 0.139f, 0.017f, 0.08f), (8, 7, 0.134f, 0.015f, 0.07f),
        (8, 6, 0.127f, 0.013f, 0.06f), (8, 5, 0.117f, 0.011f, 0.05f), (8, 4, 0.101f, 0.009f, 0.03f), (7, 7, 0.100f, 0.010f, 0.04f),
        (7, 6, 0.094f, 0.010f, 0.03f),
    ];

    private static readonly (int Gap, int Extend, double Lambda, double K, double H)[] FastaBlosum62Parameters =
    [
        (0, 0, 0.318f, 0.13f, 0.40f), (12, 3, 0.305f, 0.10f, 0.38f), (12, 2, 0.300f, 0.09f, 0.34f), (12, 1, 0.275f, 0.05f, 0.25f),
        (11, 3, 0.301f, 0.09f, 0.36f), (11, 2, 0.286f, 0.07f, 0.29f), (11, 1, 0.255f, 0.035f, 0.19f), (10, 4, 0.293f, 0.08f, 0.33f),
        (10, 3, 0.281f, 0.06f, 0.29f), (10, 2, 0.266f, 0.04f, 0.24f), (10, 1, 0.216f, 0.014f, 0.12f), (9, 5, 0.286f, 0.08f, 0.29f),
        (9, 4, 0.273f, 0.06f, 0.25f), (9, 2, 0.244f, 0.030f, 0.18f), (9, 1, 0.176f, 0.008f, 0.06f), (8, 8, 0.270f, 0.06f, 0.25f),
        (8, 7, 0.270f, 0.06f, 0.25f), (8, 6, 0.262f, 0.05f, 0.23f), (8, 5, 0.262f, 0.05f, 0.23f), (8, 4, 0.262f, 0.05f, 0.23f),
        (8, 3, 0.243f, 0.035f, 0.18f), (8, 2, 0.215f, 0.021f, 0.12f), (7, 7, 0.247f, 0.05f, 0.18f), (7, 6, 0.247f, 0.05f, 0.18f),
        (7, 5, 0.230f, 0.030f, 0.15f), (7, 4, 0.230f, 0.030f, 0.15f), (7, 3, 0.208f, 0.021f, 0.11f), (7, 2, 0.164f, 0.009f, 0.06f),
        (6, 6, 0.200f, 0.021f, 0.10f), (6, 5, 0.200f, 0.021f, 0.10f), (6, 4, 0.179f, 0.014f, 0.08f), (6, 3, 0.153f, 0.010f, 0.05f),
        (5, 5, 0.131f, 0.009f, 0.04f),
    ];

    // +5/-4: do_karlin_a() values for equal base frequencies, its loop over three of the four library bases included
    // (printed by FASTA 36.3.8i), and alt_parms.h nt54_p.
    private static readonly FastaStatisticsMatrix FastaDnaStatistics = new(0.1915283203125, 0.17292511615109113, true,
        [(0, 0, 0.192f, 0.173f, 0.36f), (16, 4, 0.192f, 0.177f, 0.36f)]); // single precision, as alt_parms.h

    // Declared after the parameter rows: static initializers run in textual order within one file only.
    private static readonly FastaStatisticsMatrix FastaBlosum50Statistics =
        // do_karlin_a() values of BLOSUM50 for FASTA's average query and library composition (printed by FASTA 36.3.8i).
        new(0.20920753479003906, 0.10715408976257682, false, FastaBlosum50Parameters);
}
