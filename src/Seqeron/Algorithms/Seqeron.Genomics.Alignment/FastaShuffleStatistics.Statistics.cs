using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// The statistics of libraries of several sequences (B09 WP114f, row R15-14e). Ported from the Apache-2.0 sources of FASTA 36.3.8i: scaleswn.c (process_hist for scores that are not all of one length: calc_thresh, proc_hist_r,
// proc_hist_ri, fit_llen, fit_llens, fit_llen2, prune_hist, the censored branches of proc_hist_ml, proc_hist_n and proc_hist_ml2, the histogram of the Z-scores inithistz / addhistz with its table of 100 jitter values,
// find_z*, zs_to_E, zs_to_Ec) and compacc2.c (prhist: the histogram, the Kolmogorov-Smirnov line); see THIRD-PARTY-NOTICES.md.
public static partial class FastaShuffleStatistics
{
    private const int MaxLlen = 200;        // scaleswn.c MAX_LLEN
    private const int VHistC = 5;           // scaleswn.c VHISTC
    private const double LnFact = 10.0;     // scaleswn.c LN_FACT
    private const double ZsMax = 400.0;     // scaleswn.c ZS_MAX
    private const int MaxHist = 50;         // scaleswn.c MAXHIST

    /// <summary>The fit of <c>proc_hist_*</c>: raised where the program reads memory that it never set (the result is undefined, the run is refused, never approximated).</summary>
    internal sealed class UndefinedBehaviourException(string message) : NotSupportedException(message);

    /// <summary>What process_hist of the program reads besides the scores: the flags of <c>ppst</c> and the score counts of <c>s_info</c>.</summary>
    internal sealed class HistContext
    {
        public required Setup S { get; init; }
        public required int N0 { get; init; }

        /// <summary><c>ppst-&gt;zsflag</c> at the call (1 = default, 11 = shuffled scores, 21 = second estimate ...).</summary>
        public required int ZsFlag { get; init; }

        /// <summary><c>ppst-&gt;zsflag2</c>: the flag of the second estimate.</summary>
        public required int ZsFlag2 { get; init; }

        /// <summary>The scores <c>proc_hist_n</c> trimmed in the last <see cref="ProcessHist"/> call: the program takes each of them off <c>histp-&gt;entries</c> (it matters when the histogram is not rebuilt afterwards).</summary>
        public int TrimmedEntries { get; set; }

        /// <summary><c>ppst-&gt;zs_win</c> (<c>-v</c>).</summary>
        public int Window { get; init; }

        /// <summary><c>s_info.tot_scores</c>: the comparisons done.</summary>
        public required long TotScores { get; init; }

        /// <summary><c>s_info.s_cnt[score_ix]</c>: the comparisons that count for the statistics.</summary>
        public required long SCnt { get; init; }

        public string ShuffledLabel(int nstats) => ZsFlag < 10 ? string.Empty : FastaShuffleStatistics.ShuffledLabel(nstats, Window);
    }

    /// <summary>The Z-score histogram of the program (<c>struct hist_str</c>): the print of the statistics block and the count of the sampled sequences come from it.</summary>
    internal sealed class HistState
    {
        public int[] Counts = [];
        public long Entries;
        public int MinHist, MaxHistValue, HistInt, MaxH;
        public int ZCalls;
        public string StatInfo = string.Empty;
    }

    private static readonly double[] Nrv =
    [
        0.3098900570, -0.0313400923, 0.1131975903, -0.2832547606, 0.0073672659,
        0.2914489107, 0.4209306311, -0.4630181404, 0.3326537896, 0.0050140359,
        -0.1117435426, -0.2835630301, 0.2302997065, -0.3102716394, 0.0819894916,
        -0.1676455701, -0.3782225018, -0.3204509938, -0.3594969187, -0.0308950398,
        0.2922813812, 0.1337170751, 0.4666577031, -0.2917784349, -0.2438179916,
        0.3002301394, 0.0231147123, 0.5687927366, -0.2318208709, -0.1476839273,
        -0.0385043851, -0.1213476523, 0.1486341995, 0.1027917167, 0.1409192644,
        -0.3280652579, 0.4232041455, 0.0775993309, 0.1159071787, 0.2769424442,
        0.3197284751, 0.1507346903, 0.0028580909, 0.4825103412, -0.0496843610,
        -0.2754357656, 0.6021881753, -0.0816123956, -0.0899148991, 0.4847183201,
        0.2151621865, -0.4542246220, 0.0690709102, 0.2461894193, 0.2126042295,
        -0.0767060668, 0.4819746149, 0.3323031326, 0.0177600676, 0.1143185210,
        0.2653977455, 0.0921872958, -0.1330986718, 0.0412287716, -0.1691604748,
        -0.0529679078, -0.0194157955, -0.6117493924, 0.1199067932, 0.0210243193,
        -0.5832259838, -0.1685528664, 0.0008591271, -0.1120347822, 0.0839125069,
        -0.2787486831, -0.1937017962, -0.1915733940, -0.7888453635, -0.3316745163,
        0.1180885226, -0.3347001067, -0.2477492636, -0.2445697600, 0.0001342482,
        -0.0015759812, -0.1516473992, -0.5202267615, 0.2136975210, 0.2500423188,
        -0.2402926401, -0.1094186280, -0.0618869933, -0.0815221188, 0.2623337275,
        0.0219427302 - 0.1774469919, 0.0828245026, -0.3271952808, -0.0632898028, 0.0,
    ];

    // scaleswn.c inithistz with zs_off = 0 (every comparison counts, so the sampling offset of the program is 0)
    private static void InitHistZ(HistState h)
    {
        h.ZCalls = 0;
        h.MinHist = 20;
        h.MaxHistValue = 120;
        h.HistInt = (int)((double)(h.MaxHistValue - h.MinHist + 2) / MaxHist + 0.5);
        h.MaxH = (int)((double)(h.MaxHistValue - h.MinHist + 2) / h.HistInt + 0.5);
        h.Counts = new int[h.MaxH];
        h.Entries = 0;
    }

    internal static void AddHistZ(double zs, HistState h)
    {
        double rv = Nrv[h.ZCalls++ % 100];
        int zi = CInt(zs + 0.5 + rv);
        if (zi >= 0 && zi <= 120)
            h.Entries++;
        if (zi < h.MinHist)
            zi = h.MinHist;
        if (zi > h.MaxHistValue)
            zi = h.MaxHistValue;
        h.Counts[(zi - h.MinHist) / h.HistInt]++;
    }

    // ---- process_hist ------------------------------------------------------------------------------------------------------------------------------------------------------

    /// <summary><c>process_hist</c>: the statistics of the scores in <paramref name="sptr"/> (sorted, trimmed and sign-changed in place, as the program does), and the histogram of the Z-scores (unless <paramref name="histogramDone"/>).</summary>
    internal static Stat ProcessHist(Entry[] sptr, int nstats, HistContext c, HistState hist, bool histogramDone = false)
    {
        c.TrimmedEntries = 0;
        int zsflag = c.ZsFlag;
        if (nstats < 10)
            zsflag = 3;
        if (c.N0 <= LengthCutoff && zsflag is 1 or 4 or 5)
            zsflag = 2;
        bool doTrim;
        if (zsflag >= 20)
        {
            zsflag = c.ZsFlag2 == 3 ? 2 : c.ZsFlag2;
            doTrim = false;
        }
        else if (zsflag >= 10)
        {
            zsflag -= 10;
            doTrim = false;
        }
        else
        {
            doTrim = true;
        }

        Stat st = zsflag switch
        {
            2 => ProcHistMl(sptr, nstats, c, doTrim),
            1 or 5 => ProcHistR(sptr, nstats, c, doTrim),
            3 => c.S.AltschulGish(c.N0),
            4 => ProcHistRi(sptr, nstats, c, doTrim),
            6 => ProcHistMl2(sptr, nstats, c, doTrim),
            _ => ProcHistN(sptr, nstats, c, doTrim),
        };
        hist.StatInfo = st.Text;
        hist.Entries -= c.TrimmedEntries;

        // do_hist: the histogram of a scan that estimated its statistics in the middle (stats_done) is kept, the Z-scores of the later scores were added as they came
        if (!histogramDone)
        {
            hist.Entries = nstats;
            InitHistZ(hist);
            for (int i = 0; i < nstats; i++)
            {
                if (sptr[i].N1 < 0)
                    sptr[i].N1 = -sptr[i].N1;
                AddHistZ(FindZ(st, sptr[i].Score, sptr[i].N1, sptr[i].Comp), hist);
            }
        }

        return st;
    }

    // find_z of the branch (find_zn, find_zr, find_ze, find_za, find_ze2 with zs_off = 0)
    internal static double FindZ(Stat st, int score, int length, double comp)
    {
        switch (st.Branch)
        {
            case StatisticsBranch.LengthRegression:
            case StatisticsBranch.LengthRegressionIterated:
            {
                if (score <= 0 || length < LengthCutoff)   // LOCAL_SCORE: scale_se.o of ssearch36
                    return 0.0;
                double logLen = LnFact * Math.Log(length);
                double z = 0.0 + (score - st.Rho * logLen - st.Mu) / st.MeanVarSqrt;
                return 50.0 + z * 10.0;
            }

            case StatisticsBranch.MaximumLikelihood:
            {
                double mp = st.ANo, np = length;
                if (np < 1.0)
                    np = 1.0;
                if (mp < 1.0)
                    mp = 1.0;
                double z = st.Lambda * score - Math.Log(st.K * np * mp);
                z = -z + EulerG;
                z /= -PiSqrt6;
                z += 0.0;
                return 50.0 + z * 10.0;
            }

            case StatisticsBranch.AltschulGish:
            {
                double a1 = length;
                double a1f = Math.Log(a1) / st.H;
                double mp = st.ANo - st.ANof - a1f;
                double np = a1 - st.ANof - a1f;
                if (np < 1.0)
                    np = 1.0;
                if (mp < 1.0)
                    mp = 1.0;
                double z = st.Lambda * score - Math.Log(st.K * np * mp);
                z = -z + EulerG;
                z /= -PiSqrt6;
                return 50.0 + z * 10.0;
            }

            case StatisticsBranch.MaximumLikelihoodComposition:
            {
                if (comp <= 0.0)
                    comp = st.AveComp;
                double mp = st.ANo, np = length;
                if (np < 1.0)
                    np = 1.0;
                if (mp < 1.0)
                    mp = 1.0;
                double z = (-(st.A0 + st.A1 * comp + st.A2 * comp * Math.Log(np * mp)) + score) / (st.B1 * comp);
                z = -z + EulerG;
                z /= -PiSqrt6;
                z += 0.0;
                return 50.0 + z * 10.0;
            }

            default:
            {
                double z = 0.0 + (score - st.Mu) / st.MeanVarSqrt;
                return 50.0 + z * 10.0;
            }
        }
    }

    // zs_to_E: the E-value of a Z-score; for nucleotides k is the library length over the library sequence length
    internal static double ZsToE(double zs, int n1, bool nucleotide, long entries, long dbEntries, long dbLength, int dbCarry = 0)
    {
        double z = (zs - 50.0) / 10.0;
        if (z > ZsMax)
            return 0.0;
        if (entries < 1)
            entries = dbEntries;
        double k = entries;
        if (nucleotide)
        {
            k = (dbCarry > 0 ? (double)unchecked((ulong)dbLength) : (double)dbLength) / n1;
            if (dbCarry > 0)
                k += (double)dbCarry * (double)long.MaxValue / n1;   // db.length went above LONG_MAX (the sum of the n1 of a library subset that starts behind the end of a sequence is negative)
        }

        if (k < 1.0)
            k = 1.0;
        z *= PiSqrt6;
        z += EulerG;
        double e = Math.Exp(-z);
        return k * (e > .01 ? 1.0 - Math.Exp(-e) : e);
    }

    internal static double ZsToBit(double zs, int n0, int n1)
    {
        double z = (zs - 50.0) / 10.0;
        return (PiSqrt6 * z + EulerG + Math.Log((double)n0 * (double)n1)) / 0.693147180559945309417232121458;
    }

    // zs_to_Ec: the expected number of library sequences below a Z-score (the E() column of the histogram)
    private static double ZsToEc(double zs, long entries)
    {
        if (entries < 5)
            return 0.0;
        double z = (zs - 50.0) / 10.0;
        if (z > ZsMax)
            return 1.0;
        double e = Math.Exp(-PiSqrt6 * z - EulerG);
        return entries * (e > .01 ? Math.Exp(-e) : 1.0 - e);
    }

    // ---- calc_thresh ----------------------------------------------------------------------------------------------------------------------------------------------------

    // the high-score threshold, the z-trim limit (-1 = too few scores to trim) and the mean length
    private static (int MaxHighScore, double ZsTrim, double AveN1) CalcThresh(Entry[] sptr, int nstats, HistContext c)
    {
        double ave = 0.0;
        for (int i = 0; i < nstats; i++)
            ave += sptr[i].N1;
        if (nstats >= 1)
            ave /= nstats;
        var kar = c.S.UngappedKarlin();
        double k = kar.K;
        if (k < 1.0e-50)
            k = 0.02;
        double tmp = 0.01 / (nstats * k * c.N0 * ave);
        tmp = -Math.Log(tmp) / (kar.Lambda * c.S.LFact);
        int maxHscore = CInt(tmp + 0.5);
        double z = (double)c.TotScores / ((double)nstats * (double)c.SCnt);
        z = (Math.Log(z) + EulerG) / -PiSqrt6;
        return (maxHscore, z < 3.0 ? -1.0 : 10.0 * z + 50.0, ave);
    }

    // ---- the length regression ------------------------------------------------------------------------------------------------------------------------------------------

    private sealed class Llen
    {
        public int Min, Max = MaxLlen, MaxScore = -1, MinScore = 10000;
        public int[] Hist = new int[MaxLlen + 1];
        public double[] ScoreSums = new double[MaxLlen + 1], Score2Sums = new double[MaxLlen + 1], ScoreVar = new double[MaxLlen + 1];
        public int MaxLength, MinLength = 10000, ZeroS;
        public bool FitFlag = true;
    }

    private static void AddHist(Llen l, int score, int length, int maxHscore)
    {
        if (length < LengthCutoff)
        {
            l.MinScore = 0;
            l.ZeroS++;
            return;
        }

        if (score < l.MinScore)
            l.MinScore = score;
        if (score > l.MaxScore)
            l.MaxScore = score;
        if (length > l.MaxLength)
            l.MaxLength = length;
        if (length < l.MinLength)
            l.MinLength = length;
        if (score > maxHscore)
            score = maxHscore;
        int llength = CInt(LnFact * Math.Log(length) + 0.5);
        if (llength < 0)
            llength = 0;
        if (llength > l.Max)
            llength = l.Max;
        l.Hist[llength]++;
        double dscore = score;
        l.ScoreSums[llength] += dscore;
        l.Score2Sums[llength] += dscore * dscore;
    }

    private static void PruneHist(Llen l, int score, int length, int maxHscore)
    {
        if (score <= 0 || length < LengthCutoff)   // LOCAL_SCORE: nothing was added for these scores
            return;
        if (score > maxHscore)
            score = maxHscore;
        int llength = CInt(LnFact * Math.Log(length) + 0.5);
        if (llength < 0)
            llength = 0;
        if (llength > l.Max)
            llength = l.Max;
        l.Hist[llength]--;
        double dscore = score;
        l.ScoreSums[llength] -= dscore;
        l.Score2Sums[llength] -= dscore * dscore;
    }

    // the weighted fit of the scores to the logarithm of the length (fit_llen, fit_llens): sets rho, mu (the line) and their errors; false = the program's fit_flag = 0 (fewer than 5 bins of 2 or more scores, or a singular fit)
    private static bool FitLine(Llen l, Stat pr, bool shortestNeedsTwo, double varFloor, out double nW, out double sumX, out double sumX2, out double sumXy, out double sumY)
    {
        for (l.Min = 0; l.Min < l.Max; l.Min++)
        {
            if (shortestNeedsTwo ? l.Hist[l.Min] > 1 : l.Hist[l.Min] != 0)
                break;
        }

        int nSize = 0;
        for (int j = l.Min; j < l.Max; j++)
        {
            if (l.Hist[j] > 1)
            {
                double dllj = l.Hist[j];
                l.ScoreVar[j] = l.Score2Sums[j] / dllj - l.ScoreSums[j] / dllj * (l.ScoreSums[j] / dllj);
                l.ScoreVar[j] /= (double)(l.Hist[j] - 1);
                if (l.ScoreVar[j] <= varFloor)
                    l.ScoreVar[j] = varFloor;
                nSize++;
            }
        }

        pr.NbTot = nSize;
        nW = sumX = sumY = sumX2 = sumXy = 0.0;
        for (int j = l.Min; j < l.Max; j++)
        {
            if (l.Hist[j] > 1)
            {
                double x = j + 0.5;
                double dllj = l.Hist[j];
                nW += dllj / l.ScoreVar[j];
                sumX += dllj * x / l.ScoreVar[j];
                sumY += l.ScoreSums[j] / l.ScoreVar[j];
                sumX2 += dllj * x * x / l.ScoreVar[j];
                sumXy += x * l.ScoreSums[j] / l.ScoreVar[j];
            }
        }

        if (nSize < 5)
        {
            l.FitFlag = false;
            pr.Rho = 0;
            pr.Mu = sumY / nW;
            return false;
        }

        double det = nW * sumX2 - sumX * sumX;
        if (det > 0.001)
        {
            l.FitFlag = true;
            pr.Rho = (nW * sumXy - sumX * sumY) / det;
            pr.RhoE = nW / det;
            pr.Mu = (sumX2 * sumY - sumX * sumXy) / det;
            pr.MuE = sumX2 / det;
            return true;
        }

        l.FitFlag = false;
        pr.Rho = 0;
        pr.Mu = sumY / nW;
        return false;
    }

    // fit_llen: no trimming
    private static void FitLlen(Llen l, Stat pr)
    {
        // the line is fitted with the weights n_j / var_j (fit_llen and fit_llens; fit_llen2 weights every bin once)
        if (!FitLine(l, pr, false, 0.1, out _, out _, out _, out _, out _))
            return;
        FitLlenTail(l, pr);
    }

    // the part of fit_llen after the line: mean variance after the regression, the regression of the variance (rho2, mu2) and the variance cut-off
    private static void FitLlenTail(Llen l, Stat pr)
    {
        int n = 0;
        double meanX = 0.0, meanY = 0.0, varX = 0.0, varY = 0.0, covarXy = 0.0;
        for (int j = l.Min; j <= l.Max; j++)
        {
            if (l.Hist[j] > 1)
            {
                n += l.Hist[j];
                double x = j + 0.5;
                meanX += (double)l.Hist[j] * x;
                meanY += l.ScoreSums[j];
                varX += (double)l.Hist[j] * x * x;
                varY += l.Score2Sums[j];
                covarXy += x * l.ScoreSums[j];
            }
        }

        meanX /= n;
        meanY /= n;
        varX = varX / n - meanX * meanX;
        varY = varY / n - meanY * meanY;
        covarXy = covarXy / n - meanX * meanY;
        _ = varY;
        _ = covarXy;

        double meanY2 = 0.0, covarXy2 = 0.0, varY2 = 0.0;
        for (int j = l.Min; j <= l.Max; j++)
        {
            if (l.Hist[j] > 1)
            {
                double x = j + 0.5;
                double u = pr.Rho * x + pr.Mu;
                double y2 = l.Score2Sums[j] - 2.0 * l.ScoreSums[j] * u + l.Hist[j] * u * u;
                meanY2 += y2;
                varY2 += y2 * y2;
                covarXy2 += x * y2;
            }
        }

        meanY2 /= (double)n;
        pr.MeanVar = meanY2;
        pr.MeanVarSqrt = Math.Sqrt(pr.MeanVar);
        covarXy2 = covarXy2 / (double)n - meanX * meanY2;
        if (pr.MeanVar <= 0.01)
        {
            l.FitFlag = false;
            pr.MeanVar = pr.Mu > 1.0 ? pr.Mu : 1.0;
        }

        pr.VarE = n > 1 ? (varY2 / n - meanY2 * meanY2) / (n - 1) : 0.0;
        if (l.FitFlag)
        {
            pr.Rho2 = covarXy2 / varX;
            pr.Mu2 = pr.MeanVar - pr.Rho2 * meanX;
        }
        else
        {
            pr.Rho2 = 0;
            pr.Mu2 = pr.MeanVar;
        }

        VarianceCutoff(l, pr);
    }

    private static void VarianceCutoff(Llen l, Stat pr)
    {
        double z;
        if (pr.Rho2 < 0.0)
            z = pr.Rho2 * LnFact * Math.Log(l.MaxLength) + pr.Mu2 > 0.0 ? l.MaxLength : Math.Exp((-1.0 - pr.Mu2 / pr.Rho2) / LnFact);
        else
            z = pr.Rho2 != 0.0 ? Math.Exp((1.0 - pr.Mu2 / pr.Rho2) / LnFact) : LengthCutoff;
        if (z < 2 * LengthCutoff)
            z = 2 * LengthCutoff;
        pr.VarCutoff = pr.Rho2 * LnFact * Math.Log(z) + pr.Mu2;
    }

    // fit_llens: trim the bins of high residual variance, then fit again
    private static void FitLlens(Llen l, Stat pr)
    {
        if (!FitLine(l, pr, true, 1.0, out _, out _, out _, out _, out _))
            return;
        int n = 0;
        double meanX = 0.0;
        for (int j = l.Min; j <= l.Max; j++)
        {
            if (l.Hist[j] > 1)
            {
                n += l.Hist[j];
                meanX += (double)l.Hist[j] * (j + 0.5);
            }
        }

        double varX = 0.0, meanY = 0.0;
        for (int j = l.Min; j <= l.Max; j++)
        {
            if (l.Hist[j] > 1)
            {
                double x = j + 0.5;
                varX += (double)l.Hist[j] * x * x;
                meanY += l.ScoreSums[j];
            }
        }

        meanX /= n;
        varX = varX / n - meanX * meanX;

        double meanY2 = 0.0, covarXy2 = 0.0;
        for (int j = l.Min; j <= l.Max; j++)
        {
            if (l.Hist[j] > 1)
            {
                double x = j + 0.5;
                double u = pr.Rho * x + pr.Mu;
                double y2 = l.Score2Sums[j] - 2 * l.ScoreSums[j] * u + l.Hist[j] * u * u;
                meanY2 += y2;
                covarXy2 += x * y2;
            }
        }

        meanY2 /= n;
        covarXy2 = covarXy2 / n - meanX * meanY2;
        pr.Rho2 = covarXy2 / varX;
        pr.Mu2 = meanY2 - pr.Rho2 * meanX;
        VarianceCutoff(l, pr);

        double meanU2 = 0.0;
        int nU2 = 0;
        for (int j = l.Min; j < l.Max; j++)
        {
            double y = j + 0.5;
            double dllj = l.Hist[j];
            double x = pr.Rho * y + pr.Mu;
            double v = pr.Rho2 * y + pr.Mu2;
            if (v < pr.VarCutoff)
                v = pr.VarCutoff;
            if (l.Hist[j] > 1)
            {
                double u2 = l.Score2Sums[j] - 2 * x * l.ScoreSums[j] + dllj * x * x - v * dllj;
                l.ScoreVar[j] = u2 * u2 / (l.Hist[j] - 1);
                meanU2 += l.ScoreVar[j];
                nU2++;
            }
            else
            {
                l.ScoreVar[j] = -1.0;
            }
        }

        meanU2 = Math.Sqrt(meanU2 / nU2);
        double mean3U2 = meanU2 * 3.0;
        for (int j = l.Min; j < l.Max; j++)
        {
            if (l.Hist[j] <= 1)
                continue;
            if (Math.Sqrt(l.ScoreVar[j]) > mean3U2)
            {
                pr.NbTrimmed++;
                pr.N1Trimmed += l.Hist[j];
                l.Hist[j] = 0;
            }
        }

        FitLlen(l, pr);
    }

    // fit_llen2: the line with every bin weighted once, the 5% of the bins of lowest and of highest residual variance excluded from the mean variance
    private static void FitLlen2(Llen l, Stat pr)
    {
        for (l.Min = 0; l.Min < l.Max; l.Min++)
        {
            if (l.Hist[l.Min] != 0)
                break;
        }

        for (; l.Max > l.Min; l.Max--)
        {
            if (l.Hist[l.Max] != 0)
                break;
        }

        int nSize = 0;
        for (int j = l.Min; j < l.Max; j++)
        {
            if (l.Hist[j] > 1)
            {
                double dllj = l.Hist[j];
                l.ScoreVar[j] = l.Score2Sums[j] / dllj - l.ScoreSums[j] / dllj * (l.ScoreSums[j] / dllj);
                l.ScoreVar[j] /= (double)(l.Hist[j] - 1);
                if (l.ScoreVar[j] <= 1.0)
                    l.ScoreVar[j] = 1.0;
                nSize++;
            }
        }

        pr.NbTot = nSize;
        double nW = 0.0, sumX = 0.0, sumY = 0.0, sumX2 = 0.0, sumXy = 0.0;
        for (int j = l.Min; j < l.Max; j++)
        {
            if (l.Hist[j] > 1)
            {
                double x = j + 0.5;
                double dllj = l.Hist[j];
                nW += (double)l.Hist[j] / dllj;
                sumX += (double)l.Hist[j] * x / l.ScoreVar[j];
                sumY += l.ScoreSums[j] / l.ScoreVar[j];
                sumX2 += dllj * x * x / l.ScoreVar[j];
                sumXy += x * l.ScoreSums[j] / l.ScoreVar[j];
            }
        }

        if (nSize < 5)
        {
            l.FitFlag = false;
            pr.Rho = 0;
            pr.Mu = sumY / nW;
            return;
        }

        double det = nW * sumX2 - sumX * sumX;
        if (det > 0.001)
        {
            l.FitFlag = true;
            pr.Rho = (nW * sumXy - sumX * sumY) / det;
            pr.RhoE = nW / det;
            pr.Mu = (sumX2 * sumY - sumX * sumXy) / det;
            pr.MuE = sumX2 / det;
        }
        else
        {
            l.FitFlag = false;
            pr.Rho = 0;
            pr.Mu = sumY / nW;
            return;
        }

        var ss = new (double S, int N)[l.Max + 1];
        double meanY2 = 0.0;
        int nY2 = 0, nb = 0;
        for (int j = l.Min; j <= l.Max; j++)
        {
            if (l.Hist[j] > VHistC)
            {
                nb++;
                ss[j].N = l.Hist[j];
                nY2 += ss[j].N;
                double x = j + 0.5;
                double u = pr.Rho * x + pr.Mu;
                double y2 = l.Score2Sums[j] - 2 * l.ScoreSums[j] * u + l.Hist[j] * u * u;
                ss[j].S = y2;
                meanY2 += y2;
            }
        }

        _ = nb;
        pr.MeanVar = meanY2 / (double)nY2;
        pr.MeanVarSqrt = Math.Sqrt(pr.MeanVar);

        S2Sort(ss, l.Min, l.Max - l.Min + 1);

        int llenDelta = 0;
        for (int j = l.Min; j <= l.Max; j++)
        {
            if (ss[j].N > 1)
                llenDelta++;
        }

        int llenDel05 = llenDelta / 20;
        for (int j = l.Min; j < l.Min + llenDel05; j++)
        {
            pr.N1Trimmed += ss[j].N;
            pr.NbTrimmed++;
        }

        meanY2 = 0.0;
        nY2 = 0;
        for (int j = l.Min + llenDel05; j <= l.Min + llenDelta - llenDel05; j++)
        {
            if (ss[j].N > 1)
            {
                meanY2 += ss[j].S;
                nY2 += ss[j].N;
            }
        }

        for (int j = l.Min + llenDelta - llenDel05 + 1; j < l.Max; j++)
        {
            pr.N1Trimmed += ss[j].N;
            pr.NbTrimmed++;
        }

        if (nY2 > 1)
        {
            pr.MeanVar = meanY2 / (double)nY2;
            pr.MeanVarSqrt = Math.Sqrt(pr.MeanVar);
        }
        else
        {
            l.FitFlag = false;
        }

        pr.VarE = 0.0;
    }

    // s2_sort: the shell sort (Knuth increments) by decreasing squared residual, on n entries from offset
    private static void S2Sort((double S, int N)[] a, int offset, int n)
    {
        int gap = 1;
        while (gap < n / 3)
            gap = 3 * gap + 1;

        for (; gap > 0; gap = (gap - 1) / 3)
        {
            for (int i = gap; i < n; i++)
            {
                for (int j = i - gap; j >= 0; j -= gap)
                {
                    if (a[offset + j].S >= a[offset + j + gap].S)
                        break;
                    (a[offset + j], a[offset + j + gap]) = (a[offset + j + gap], a[offset + j]);
                }
            }
        }
    }

    // proc_hist_r (-z 1, -z 5)
    private static Stat ProcHistR(Entry[] sptr, int nstats, HistContext c, bool doTrim)
    {
        var (maxHscore, zsTrim, _) = CalcThresh(sptr, nstats, c);
        if (doTrim && zsTrim < 0.0)
            return c.S.AltschulGish(c.N0);
        var l = new Llen();
        for (int i = 0; i < nstats; i++)
            AddHist(l, sptr[i].Score, sptr[i].N1, maxHscore);
        if (l.MaxScore - l.MinScore < 10)
        {
            l.FitFlag = false;
            return ProcHistN(sptr, nstats, c, doTrim);
        }

        var pr = new Stat { Branch = StatisticsBranch.LengthRegression };
        FitLlen(l, pr);
        if (!l.FitFlag)
            return ProcHistMl(sptr, nstats, c, doTrim);
        pr.NTrimmed = pr.N1Trimmed = pr.NbTrimmed = 0;
        if (doTrim)
        {
            for (int i = 0; i < nstats; i++)
            {
                double zs = FindZ(pr, sptr[i].Score, sptr[i].N1, sptr[i].Comp);
                if (zs < 20.0 || zs > zsTrim)
                {
                    pr.NTrimmed++;
                    PruneHist(l, sptr[i].Score, sptr[i].N1, maxHscore);
                }
            }

            if (nstats - pr.NTrimmed < 50)
            {
                l.FitFlag = false;
                return ProcHistMl(sptr, nstats, c, doTrim);
            }

            FitLlens(l, pr);
        }

        string s = c.ShuffledLabel(nstats);
        double rhoVal = pr.Rho * LnFact;
        if (c.ZsFlag is 5 or 15 or 25)
        {
            pr.Text = s + " Expectation_v fit: rho(ln(x))= " + CFormatF(rhoVal, 4).PadLeft(6) + "+/-" + CFormatG(Math.Sqrt(pr.RhoE), 3).PadLeft(6) + "; mu= " + CFormatF(pr.Mu, 4).PadLeft(6) + "+/-"
                + CFormatF(Math.Sqrt(pr.MuE), 3).PadLeft(6) + ";\n rho2=" + CFormatF(pr.Rho2, 2).PadLeft(6) + "; mu2= " + CFormatF(pr.Mu2, 2).PadLeft(6) + ", 0's: " + Inv(l.ZeroS) + " Z-trim: " + Inv(pr.NTrimmed)
                + "  B-trim: " + Inv(pr.N1Trimmed) + " in " + Inv(pr.NbTrimmed) + "/" + Inv(pr.NbTot);
        }
        else
        {
            pr.Text = s + " Expectation_n fit: rho(ln(x))= " + CFormatF(rhoVal, 4).PadLeft(6) + "+/-" + CFormatG(Math.Sqrt(pr.RhoE), 3).PadLeft(6) + "; mu= " + CFormatF(pr.Mu, 4).PadLeft(6) + "+/-"
                + CFormatF(Math.Sqrt(pr.MuE), 3).PadLeft(6) + "\n mean_var=" + CFormatF(pr.MeanVar, 4).PadLeft(6) + "+/-" + CFormatF(Math.Sqrt(pr.VarE), 3).PadLeft(6) + ", 0's: " + Inv(l.ZeroS)
                + " Z-trim(" + CFormatF(zsTrim, 1) + "): " + Inv(pr.NTrimmed) + "  B-trim: " + Inv(pr.N1Trimmed) + " in " + Inv(pr.NbTrimmed) + "/" + Inv(pr.NbTot) + "\n Lambda= "
                + CFormatF(PiSqrt6 / Math.Sqrt(pr.MeanVar), 6).PadLeft(8);
        }

        pr.ANo = c.N0;
        return pr;
    }

    // proc_hist_ri (-z 4): the iterated removal of outliers
    private static Stat ProcHistRi(Entry[] sptr, int nstats, HistContext c, bool doTrim)
    {
        var (maxHscore, zsTrim, _) = CalcThresh(sptr, nstats, c);
        if (doTrim && zsTrim < 0.0)
            return c.S.AltschulGish(c.N0);
        var l = new Llen();
        for (int i = 0; i < nstats; i++)
            AddHist(l, sptr[i].Score, sptr[i].N1, maxHscore);
        var pr = new Stat { Branch = StatisticsBranch.LengthRegressionIterated };
        pr.NTrimmed = pr.N1Trimmed = pr.NbTrimmed = 0;
        int nit = doTrim ? 5 : 0;
        while (nit-- > 0)
        {
            int nprune = 0;
            FitLlen2(l, pr);
            if (!l.FitFlag)
                break;
            for (int i = 0; i < nstats; i++)
            {
                if (sptr[i].N1 < 0)
                    continue;
                double zs = FindZ(pr, sptr[i].Score, sptr[i].N1, sptr[i].Comp);
                if (zs < 20.0 || zs > zsTrim)
                {
                    nprune++;
                    pr.NTrimmed++;
                    PruneHist(l, sptr[i].Score, sptr[i].N1, maxHscore);
                    sptr[i].N1 = -sptr[i].N1;
                }
            }

            if (nprune < LHistC)
                break;
        }

        FitLlen(l, pr);
        if (!l.FitFlag)
            return ProcHistMl(sptr, nstats, c, doTrim);
        string s = c.ShuffledLabel(nstats);
        pr.Text = s + " Expectation_i fit: rho(ln(x))= " + CFormatF(pr.Rho * LnFact, 4).PadLeft(6) + "+/-" + CFormatG(Math.Sqrt(pr.RhoE), 3).PadLeft(6) + "; mu= " + CFormatF(pr.Mu, 4).PadLeft(6) + "+/-"
            + CFormatF(Math.Sqrt(pr.MuE), 3).PadLeft(6) + ";\n mean_var=" + CFormatF(pr.MeanVar, 4).PadLeft(6) + "+/-" + CFormatF(Math.Sqrt(pr.VarE), 3).PadLeft(6) + " 0's: " + Inv(l.ZeroS) + " Z-trim: "
            + Inv(pr.NTrimmed) + " N-it: " + Inv(nit) + "\n Lambda= " + CFormatF(PiSqrt6 / Math.Sqrt(pr.MeanVar), 6).PadLeft(8);
        pr.ANo = c.N0;
        return pr;
    }

    private static string Inv(int value) => value.ToString(CultureInfo.InvariantCulture);

    // proc_hist_ml: the maximum likelihood fit; with do_trim the censored fit (f_cen of the scores are censored, 5% unless the library is large or only a fraction of the comparisons were done)
    private static Stat ProcHistMl(Entry[] e, int nstats, HistContext c, bool doTrim)
    {
        double lambda, k;
        string text;
        if (!doTrim)
        {
            if (!MleCen(e, nstats, c.N0, 0.0, out lambda, out k))
                return ProcHistN(e, nstats, c, doTrim);
            text = c.ShuffledLabel(nstats) + " MLE statistics: Lambda= " + CFormatF(lambda, 4).PadLeft(6) + ";  K=" + CFormatG(k, 4).PadLeft(6);
        }
        else
        {
            double optCorrect = (double)c.SCnt / (double)c.TotScores;
            double fCen = (double)nstats / 20.0 > 1000.0 ? 1000.0 / ((double)nstats * optCorrect) : 0.05 / optCorrect;
            if (fCen > 0.4)
                fCen = 0.2;
            if (!MleCen(e, nstats, c.N0, fCen, out lambda, out k))
                return ProcHistN(e, nstats, c, doTrim);
            text = "MLE_cen statistics: Lambda= " + CFormatF(lambda, 4).PadLeft(6) + ";  K=" + CFormatG(k, 4).PadLeft(6) + " (cen=" + Inv((int)((double)nstats * fCen)) + ")";
        }

        return new Stat { Branch = StatisticsBranch.MaximumLikelihood, Lambda = lambda, K = k, ANo = c.N0, Text = text };
    }

    // proc_hist_n: unscaled normal statistics; with do_trim and too few scores for a z-trim (zstrim < 0) the trimming loop is skipped
    private static Stat ProcHistN(Entry[] e, int nstats, HistContext c, bool doTrim)
    {
        var (maxHscore, zsTrim, _) = CalcThresh(e, nstats, c);
        bool noTrim = doTrim && zsTrim < 0.0;
        double sScore = 0, s2Score = 0, mean, variance;
        int j = 0;
        for (int i = 0; i < nstats; i++)
        {
            if (e[i].Score <= maxHscore)
            {
                sScore += e[i].Score;
                j++;
            }
            else
            {
                e[i].N1 = -e[i].N1;
            }
        }

        var st = new Stat { Branch = StatisticsBranch.UnscaledNormal };
        if (j > 1)
        {
            st.Mu = mean = sScore / j;
            for (int i = 0; i < nstats; i++)
            {
                if (e[i].N1 < 0)
                    continue;
                double ssd = e[i].Score - mean;
                s2Score += ssd * ssd;
            }

            variance = st.MeanVar = s2Score / (j - 1);
            st.MeanVarSqrt = Math.Sqrt(variance);
        }
        else
        {
            st.Mu = 50.0;
            st.MeanVar = 10.0;
            st.MeanVarSqrt = Math.Sqrt(10.0);
        }

        if (st.MeanVar < 0.01)
            return c.S.AltschulGish(c.N0);

        if (!noTrim)
        {
            int nit = 5, nTrimmed = 0;
            while (nit-- > 0)
            {
                double tScore = 0;
                int tj = 0;
                for (int i = 0; i < nstats; i++)
                {
                    if (e[i].N1 < 0)
                        continue;
                    double ssd = FindZ(st, e[i].Score, e[i].N1, e[i].Comp);
                    if (ssd > zsTrim || ssd < 20.0)
                    {
                        tScore += e[i].Score;
                        tj++;
                        nTrimmed++;
                        c.TrimmedEntries++;
                        e[i].N1 = -e[i].N1;
                    }
                }

                if (j - tj > 1)
                {
                    mean = st.Mu = (sScore - tScore) / (j - tj);
                    s2Score = 0.0;
                    for (int i = 0; i < nstats; i++)
                    {
                        if (e[i].N1 > 0 && e[i].Score <= maxHscore)
                        {
                            double ssd = e[i].Score - mean;
                            s2Score += ssd * ssd;
                        }
                    }

                    variance = st.MeanVar = s2Score / (j - 1);
                    st.MeanVarSqrt = Math.Sqrt(variance);
                }
                else
                {
                    st.Mu = 50.0;
                    st.MeanVar = 10.0;
                    st.MeanVarSqrt = Math.Sqrt(10.0);
                }

                if (st.MeanVar < 0.01)
                    st.MeanVar = st.Mu > 1.0 ? st.Mu : 1.0;
                if (nTrimmed < LHistC)
                    break;
            }
        }

        st.Lambda = PiSqrt6 / Math.Sqrt(st.MeanVarSqrt);
        st.Text = c.ShuffledLabel(nstats) + " Unscaled statistics: mu= " + CFormatF(st.Mu, 4).PadLeft(6) + "  var=" + CFormatF(st.MeanVar, 4).PadLeft(6) + "; Lambda= " + CFormatF(st.Lambda, 4).PadLeft(6);
        return st;
    }

    // ---- the histogram print (compacc2.c prhist) ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>The histogram of the Z-scores as the program prints it (when more than 20 library sequences gave a score) and the numbers of its Kolmogorov-Smirnov line.</summary>
    internal static List<string> HistogramLines(HistState hist, long ldbEntries, int nstats, out double maxDev, out int nChiSq, out int maxDevI, out long cumHl)
    {
        var lines = new List<string>();
        maxDev = 0.0;
        nChiSq = 0;
        int maxI = 0;
        maxDevI = 0;
        cumHl = 0;
        if (nstats <= 20)
            return lines;
        int mh1 = hist.MaxH - 1;
        int mht = (3 * hist.MaxH - 3) / 4 - 1;
        if (mh1 > 0)
        {
            int maxval = 0, maxvalt = 0;
            for (int i = 0; i < hist.MaxH; i++)
            {
                if (hist.Counts[i] > maxval)
                    maxval = hist.Counts[i];
                if (i >= mht && hist.Counts[i] > maxvalt)
                    maxvalt = hist.Counts[i];
            }

            cumHl = -hist.Counts[0];
            int dotsiz = (maxval - 1) / 60 + 1;
            int ddotsiz = (maxvalt - 1) / 50 + 1;
            bool doinset = ddotsiz < dotsiz && dotsiz > 2;
            lines.Add("       opt      E()");
            double prevE = ZsToEc(hist.MinHist - hist.HistInt / 2, hist.Entries);
            var hline = new char[256];
            for (int i = 0; i <= mh1; i++)
            {
                char pch = i == mh1 ? '>' : ' ';
                pch = i == 0 ? '<' : pch;
                int hl = hist.Counts[i];
                int hll = hl;
                cumHl += hl;
                double fInt = i * hist.HistInt + hist.MinHist + hist.HistInt / 2.0;
                double curE = ZsToEc(fInt, hist.Entries);
                int el = (int)(curE - prevE + 0.5);
                int ev = el;
                int ell = el;
                if (hl > 0 && i > 5 && i < (90 - hist.MinHist) / hist.HistInt)
                {
                    double xTmp = Math.Abs(cumHl - curE);
                    if (xTmp > maxDev)
                    {
                        maxDev = xTmp;
                        maxI = i;
                    }

                    nChiSq++;
                }

                el = Math.Min((el + dotsiz - 1) / dotsiz, 60);
                ell = Math.Min((ell + ddotsiz - 1) / ddotsiz, 40);
                string head = pch.ToString() + ((i < mh1 ? i * hist.HistInt + hist.MinHist : mh1 * hist.HistInt + hist.MinHist).ToString(CultureInfo.InvariantCulture)).PadLeft(3) + " "
                    + hl.ToString(CultureInfo.InvariantCulture).PadLeft(5) + " " + ev.ToString(CultureInfo.InvariantCulture).PadLeft(5) + ":";
                hl = Math.Min((hl + dotsiz - 1) / dotsiz, 60);
                hll = Math.Min((hll + ddotsiz - 1) / ddotsiz, 40);
                Array.Clear(hline);
                for (int j = 0; j < hl; j++)
                    hline[j] = '=';
                if (el <= hl)
                {
                    if (el > 0)
                        hline[el - 1] = '*';
                    hline[hl] = '\0';
                }
                else
                {
                    for (int j = hl; j < el; j++)
                        hline[j] = ' ';
                    hline[el - 1] = '*';
                    hl = el;
                    hline[hl] = '\0';
                }

                if (i == 1)
                {
                    for (int j = hl; j < 10; j++)
                        hline[j] = ' ';
                    PutString(hline, 10, " one = represents " + Inv(dotsiz) + " library sequences");
                }

                if (doinset && i == mht - 2)
                {
                    for (int j = hl; j < 10; j++)
                        hline[j] = ' ';
                    PutString(hline, 10, " inset = represents " + Inv(ddotsiz) + " library sequences");
                }

                if (i >= mht && doinset)
                {
                    for (int j = hl; j < 10; j++)
                        hline[j] = ' ';
                    hline[10] = ':';
                    for (int j = 11; j < 11 + hll; j++)
                        hline[j] = '=';
                    hline[11 + hll] = '\0';
                    if (ell <= hll)
                    {
                        hline[10 + ell] = '*';
                    }
                    else
                    {
                        for (int j = 11 + hll; j < 10 + ell; j++)
                            hline[j] = ' ';
                        hline[10 + ell] = '*';
                        hline[11 + ell] = '\0';
                    }
                }

                int len = Array.IndexOf(hline, '\0');
                lines.Add(head + new string(hline, 0, len < 0 ? hline.Length : len));
                prevE = curE;
            }
        }

        maxDevI = maxI * hist.HistInt + hist.MinHist;
        return lines;
    }

    private static void PutString(char[] buffer, int at, string text)
    {
        for (int i = 0; i < text.Length; i++)
            buffer[at + i] = text[i];
        buffer[at + text.Length] = '\0';
    }
}
