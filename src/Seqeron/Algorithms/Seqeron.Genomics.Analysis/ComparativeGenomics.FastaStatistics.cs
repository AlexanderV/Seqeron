namespace Seqeron.Genomics.Analysis;

// FASTA36 statistics (E() estimation from the scores of a library search), shared by the FASTA-family searches of
// COMPGEN-COMPARE-001 (Tettelin 2005: ssearch, and later fasta / tfasty).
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
        private double _rho, _mu, _meanVarSqrt;         // regression / unscaled
        private double _lambda, _k, _h;                 // MLE / Altschul-Gish

        private FastaStatistics(int queryLength) => _n0 = queryLength;

        /// <summary>
        /// Fits the distribution. <paramref name="shuffled"/> is FASTA's <c>-z 11</c> (shuffled scores: no trimming of high
        /// scores). <paramref name="scores"/> may be reordered. Gap penalties are positive costs (a gap of k residues costs
        /// open + k * extend).
        /// </summary>
        public static FastaStatistics Fit(FastaScore[] scores, int queryLength, FastaStatisticsMatrix matrix,
            int gapOpen, int gapExtend, bool shuffled)
        {
            var s = new FastaStatistics(queryLength);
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
                    z = (score - _rho * (LnFactor * Math.Log(length)) - _mu) / _meanVarSqrt;
                    break;
                case FastaStatisticsMethod.MaximumLikelihood:
                {
                    double n1 = Math.Max(length, 1.0), m = Math.Max((double)_n0, 1.0);
                    double v = _lambda * score - Math.Log(_k * n1 * m);
                    v = -v + EulerGamma;
                    z = v / -PiOverSqrt6;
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
                    z = (score - _mu) / _meanVarSqrt;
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
            // ssearch scores every library sequence, so s_info.tot_scores = s_cnt = nstats and z = 1 / nstats.
            double z = 1.0 / n;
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

                if (_meanVarSqrt * _meanVarSqrt < 0.01) _meanVarSqrt = Math.Sqrt(_mu > 1.0 ? _mu : 1.0);
                if (trimmed < 5) break;
            }
        }

        // proc_hist_a()
        private void FitAltschulGish(FastaStatisticsMatrix matrix, int gapOpen, int gapExtend)
        {
            Method = FastaStatisticsMethod.AltschulGish;
            var parameters = LookUp(matrix.AltschulParameters, gapOpen + gapExtend, gapExtend)
                ?? LookUp(FastaBlosum62Parameters, gapOpen + gapExtend, gapExtend)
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
                censored = n / 20.0 > 1000.0 ? 1000.0 / n : 0.05;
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
    internal static readonly (int Gap, int Extend, double Lambda, double K, double H)[] FastaBlosum50Parameters =
    [
        (0, 0, 0.232, 0.11, 0.34), (16, 4, 0.222, 0.08, 0.31), (16, 3, 0.213, 0.06, 0.27), (16, 2, 0.207, 0.05, 0.24),
        (16, 1, 0.180, 0.024, 0.15), (15, 8, 0.222, 0.09, 0.31), (15, 7, 0.219, 0.08, 0.29), (15, 6, 0.219, 0.08, 0.29),
        (15, 5, 0.216, 0.07, 0.28), (15, 4, 0.216, 0.07, 0.28), (15, 3, 0.210, 0.06, 0.25), (15, 2, 0.202, 0.05, 0.22),
        (15, 1, 0.166, 0.018, 0.11), (14, 8, 0.218, 0.08, 0.29), (14, 7, 0.214, 0.07, 0.27), (14, 6, 0.214, 0.07, 0.27),
        (14, 5, 0.214, 0.07, 0.27), (14, 4, 0.205, 0.05, 0.24), (14, 3, 0.201, 0.05, 0.22), (14, 2, 0.188, 0.034, 0.17),
        (14, 1, 0.140, 0.009, 0.07), (13, 8, 0.211, 0.06, 0.27), (13, 7, 0.205, 0.05, 0.24), (13, 6, 0.205, 0.05, 0.24),
        (13, 5, 0.205, 0.05, 0.24), (13, 4, 0.202, 0.05, 0.22), (13, 3, 0.188, 0.034, 0.18), (13, 2, 0.174, 0.025, 0.13),
        (13, 1, 0.114, 0.006, 0.04), (12, 7, 0.205, 0.06, 0.24), (12, 6, 0.197, 0.05, 0.21), (12, 5, 0.197, 0.05, 0.21),
        (12, 4, 0.192, 0.04, 0.18), (12, 3, 0.178, 0.028, 0.15), (12, 2, 0.158, 0.019, 0.10), (11, 8, 0.197, 0.05, 0.21),
        (11, 7, 0.190, 0.04, 0.19), (11, 6, 0.190, 0.04, 0.19), (11, 5, 0.184, 0.04, 0.17), (11, 4, 0.177, 0.031, 0.15),
        (11, 3, 0.167, 0.028, 0.11), (11, 2, 0.130, 0.009, 0.06), (10, 8, 0.183, 0.04, 0.17), (10, 7, 0.178, 0.035, 0.16),
        (10, 6, 0.178, 0.035, 0.16), (10, 5, 0.168, 0.026, 0.13), (10, 4, 0.156, 0.020, 0.10), (10, 3, 0.139, 0.013, 0.07),
        (10, 2, 0.099, 0.007, 0.03), (9, 7, 0.164, 0.029, 0.13), (9, 6, 0.152, 0.021, 0.10), (9, 5, 0.152, 0.021, 0.10),
        (9, 4, 0.134, 0.014, 0.07), (9, 3, 0.107, 0.008, 0.04), (8, 8, 0.139, 0.017, 0.08), (8, 7, 0.134, 0.015, 0.07),
        (8, 6, 0.127, 0.013, 0.06), (8, 5, 0.117, 0.011, 0.05), (8, 4, 0.101, 0.009, 0.03), (7, 7, 0.100, 0.010, 0.04),
        (7, 6, 0.094, 0.010, 0.03),
    ];

    private static readonly (int Gap, int Extend, double Lambda, double K, double H)[] FastaBlosum62Parameters =
    [
        (0, 0, 0.318, 0.13, 0.40), (12, 3, 0.305, 0.10, 0.38), (12, 2, 0.300, 0.09, 0.34), (12, 1, 0.275, 0.05, 0.25),
        (11, 3, 0.301, 0.09, 0.36), (11, 2, 0.286, 0.07, 0.29), (11, 1, 0.255, 0.035, 0.19), (10, 4, 0.293, 0.08, 0.33),
        (10, 3, 0.281, 0.06, 0.29), (10, 2, 0.266, 0.04, 0.24), (10, 1, 0.216, 0.014, 0.12), (9, 5, 0.286, 0.08, 0.29),
        (9, 4, 0.273, 0.06, 0.25), (9, 2, 0.244, 0.030, 0.18), (9, 1, 0.176, 0.008, 0.06), (8, 8, 0.270, 0.06, 0.25),
        (8, 7, 0.270, 0.06, 0.25), (8, 6, 0.262, 0.05, 0.23), (8, 5, 0.262, 0.05, 0.23), (8, 4, 0.262, 0.05, 0.23),
        (8, 3, 0.243, 0.035, 0.18), (8, 2, 0.215, 0.021, 0.12), (7, 7, 0.247, 0.05, 0.18), (7, 6, 0.247, 0.05, 0.18),
        (7, 5, 0.230, 0.030, 0.15), (7, 4, 0.230, 0.030, 0.15), (7, 3, 0.208, 0.021, 0.11), (7, 2, 0.164, 0.009, 0.06),
        (6, 6, 0.200, 0.021, 0.10), (6, 5, 0.200, 0.021, 0.10), (6, 4, 0.179, 0.014, 0.08), (6, 3, 0.153, 0.010, 0.05),
        (5, 5, 0.131, 0.009, 0.04),
    ];

    // Declared after the parameter rows: static initializers run in textual order within one file only.
    private static readonly FastaStatisticsMatrix FastaBlosum50Statistics =
        // do_karlin_a() values of BLOSUM50 for FASTA's average query and library composition (printed by FASTA 36.3.8i).
        new(0.20920753479003906, 0.10715408976257682, false, FastaBlosum50Parameters);
}
