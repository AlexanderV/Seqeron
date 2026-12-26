using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// BLAST+ HSP sum statistics (Karlin &amp; Altschul 1993 PNAS 90:5873; Altschul 1997 "Evaluating the statistical
/// significance of multiple distinct local alignments") as used by <c>tblastn</c> by default (<c>-sum_stats</c>
/// default true for translated searches, <c>BlastHitSavingOptionsNew</c> in <c>blast_options.c</c>).
/// </summary>
/// <remarks>
/// <para><b>Ports</b> of NCBI C++ toolkit <c>src/algo/blast/core</c> text: <c>blast_stat.c</c>
/// (<c>BLAST_UnevenGapSumE</c>, <c>BLAST_SmallGapSumE</c>, <c>BLAST_LargeGapSumE</c>, <c>BLAST_GapDecayDivisor</c>,
/// <c>s_BlastSumP</c>, <c>s_BlastSumPCalc</c>, <c>BLAST_KarlinPtoE</c>), <c>ncbi_math.c</c>
/// (<c>BLAST_RombergIntegrate</c>, <c>BLAST_LnGammaInt</c>, <c>BLAST_LnFactorial</c>) and <c>link_hsps.c</c>
/// (<c>s_BlastUnevenGapLinkHSPs</c>, <c>s_LinkedHSPSetsAdmissible</c>, <c>s_SumHSPEvalue</c>,
/// <c>s_CombineLinkedHSPSets</c>) with the <c>tblastn</c> parameters of <c>blast_parameters.c</c>
/// (<c>BlastLinkHSPParametersNew</c>: gap decay 0.1 (gapped), gap size 40, overlap 9; longest intron
/// <c>(DEFAULT_LONGEST_INTRON 122 − 2) / 3 = 40</c> residues).</para>
/// </remarks>
public static class BlastSumStatistics
{
    /// <summary>BLAST_GAP_DECAY_RATE_GAPPED (blast_parameters.h).</summary>
    public const double GapDecayRateGapped = 0.1;

    /// <summary>BLAST_GAP_SIZE (blast_parameters.h): largest gap in the query between linked HSPs.</summary>
    public const int GapSize = 40;

    /// <summary>BLAST_OVERLAP_SIZE (blast_parameters.h): largest overlap between linked HSPs.</summary>
    public const int OverlapSize = 9;

    /// <summary>tblastn longest intron in protein residues: (DEFAULT_LONGEST_INTRON − 2) / 3 with DEFAULT_LONGEST_INTRON = 122.</summary>
    public const int LongestIntronResidues = (122 - 2) / 3;

    private const double Int4Max = int.MaxValue;

    /// <summary><c>BLAST_GapDecayDivisor</c>: (1 − d)·d^(n−1).</summary>
    public static double GapDecayDivisor(double decayRate, int numSegments)
        => (1.0 - decayRate) * Math.Pow(decayRate, numSegments - 1);

    /// <summary><c>BLAST_KarlinPtoE</c>: E = −ln(1 − p) (p = 1 gives INT4_MAX).</summary>
    public static double KarlinPtoE(double p)
    {
        if (p < 0.0 || p > 1.0)
            return int.MinValue;
        if (p == 1.0)
            return Int4Max;
        return -Log1p(-p);
    }

    /// <summary><c>BLAST_KarlinEtoP</c>: p = 1 - e^(-E) (<c>-BLAST_Expm1(-E)</c>).</summary>
    public static double KarlinEtoP(double e) => -Expm1(-e);

    /// <summary><c>BLAST_UnevenGapSumE</c>: E-value of <paramref name="num"/> HSPs with asymmetric gaps.</summary>
    /// <param name="queryStartPoints">Query window (overlap + gap size + 1).</param>
    /// <param name="subjectStartPoints">Subject window (overlap + longest intron + 1).</param>
    /// <param name="num">Number of HSPs.</param>
    /// <param name="xsum">Σ (λ·S − ln K) of the HSPs.</param>
    /// <param name="queryLength">Effective query length.</param>
    /// <param name="subjectLength">Effective subject length.</param>
    /// <param name="searchSpaceEff">Effective search space.</param>
    /// <param name="weightDivisor">Gap decay divisor.</param>
    public static double UnevenGapSumE(int queryStartPoints, int subjectStartPoints, int num, double xsum,
        int queryLength, int subjectLength, long searchSpaceEff, double weightDivisor)
    {
        double sumE;
        if (num == 1)
        {
            sumE = searchSpaceEff * Math.Exp(-xsum);
        }
        else
        {
            double pairSearchSpace = (double)subjectLength * queryLength;
            xsum -= Math.Log(pairSearchSpace) + (num - 1) * (Math.Log(queryStartPoints) + Math.Log(subjectStartPoints));
            xsum -= LnFactorial(num);
            double sumP = SumP(num, xsum);
            sumE = KarlinPtoE(sumP) * (searchSpaceEff / pairSearchSpace);
        }
        return Finish(sumE, weightDivisor);
    }

    /// <summary><c>BLAST_SmallGapSumE</c>: E-value of HSPs separated by small gaps.</summary>
    public static double SmallGapSumE(int startingPoints, int num, double xsum, int queryLength, int subjectLength,
        long searchSpaceEff, double weightDivisor)
    {
        double sumE;
        if (num == 1)
        {
            sumE = searchSpaceEff * Math.Exp(-xsum);
        }
        else
        {
            double pairSearchSpace = (double)subjectLength * queryLength;
            xsum -= Math.Log(pairSearchSpace) + 2 * (num - 1) * Math.Log(startingPoints);
            xsum -= LnFactorial(num);
            double sumP = SumP(num, xsum);
            sumE = KarlinPtoE(sumP) * (searchSpaceEff / pairSearchSpace);
        }
        return Finish(sumE, weightDivisor);
    }

    /// <summary><c>BLAST_LargeGapSumE</c>: E-value of HSPs separated by arbitrarily large gaps.</summary>
    public static double LargeGapSumE(int num, double xsum, int queryLength, int subjectLength, long searchSpaceEff,
        double weightDivisor)
    {
        double sumE;
        if (num == 1)
        {
            sumE = searchSpaceEff * Math.Exp(-xsum);
        }
        else
        {
            double lq = queryLength, ls = subjectLength;
            xsum -= num * Math.Log(ls * lq) - LnFactorial(num);
            double sumP = SumP(num, xsum);
            sumE = KarlinPtoE(sumP) * (searchSpaceEff / (lq * ls));
        }
        return Finish(sumE, weightDivisor);
    }

    private static double Finish(double sumE, double weightDivisor)
    {
        if (weightDivisor == 0.0 || (sumE /= weightDivisor) > Int4Max)
            sumE = Int4Max;
        return sumE;
    }

    /// <summary><c>BLAST_LnFactorial</c>: ln Γ(x + 1) (0 for x ≤ 0).</summary>
    public static double LnFactorial(double x) => x <= 0.0 ? 0.0 : LnGamma(x + 1.0);

    // BLAST_LnGammaInt: exact ln((n-1)!) for small n, ln Γ(n) otherwise.
    private static double LnGammaInt(int n)
    {
        if (n > 1 && n < 34)
        {
            double f = 1;
            for (int i = 2; i < n; i++)
                f *= i;
            return Math.Log(f);
        }
        return LnGamma(n);
    }

    private static double LnGamma(double x) => StatisticsHelper.LogGamma(x);

    // ---- s_BlastSumP (blast_stat.c) ----------------------------------------------------------------------------
    private static readonly double[] Tab2 =
    [
        0.01669, 0.0249, 0.03683, 0.05390, 0.07794, 0.1111, 0.1559, 0.2146,
        0.2890, 0.3794, 0.4836, 0.5965, 0.7092, 0.8114, 0.8931, 0.9490,
        0.9806, 0.9944, 0.9989,
    ];

    private static readonly double[] Tab3 =
    [
        0.9806, 0.9944, 0.9989, 0.0001682, 0.0002542, 0.0003829, 0.0005745, 0.0008587,
        0.001278, 0.001893, 0.002789, 0.004088, 0.005958, 0.008627, 0.01240, 0.01770,
        0.02505, 0.03514, 0.04880, 0.06704, 0.09103, 0.1220, 0.1612, 0.2097,
        0.2682, 0.3368, 0.4145, 0.4994, 0.5881, 0.6765, 0.7596, 0.8326,
        0.8922, 0.9367, 0.9667, 0.9846, 0.9939, 0.9980,
    ];

    private static readonly double[] Tab4 =
    [
        2.658e-07, 4.064e-07, 6.203e-07, 9.450e-07, 1.437e-06, 2.181e-06, 3.302e-06, 4.990e-06,
        7.524e-06, 1.132e-05, 1.698e-05, 2.541e-05, 3.791e-05, 5.641e-05, 8.368e-05, 0.0001237,
        0.0001823, 0.0002677, 0.0003915, 0.0005704, 0.0008275, 0.001195, 0.001718, 0.002457,
        0.003494, 0.004942, 0.006948, 0.009702, 0.01346, 0.01853, 0.02532, 0.03431,
        0.04607, 0.06128, 0.08068, 0.1051, 0.1352, 0.1719, 0.2157, 0.2669,
        0.3254, 0.3906, 0.4612, 0.5355, 0.6110, 0.6849, 0.7544, 0.8168,
        0.8699, 0.9127, 0.9451, 0.9679, 0.9827, 0.9915, 0.9963,
    ];

    /// <summary>
    /// <c>s_BlastSumP</c>: P-value of the sum of <paramref name="r"/> segment scores (<paramref name="s"/> in nats, adjusted by
    /// −r·ln(KN)); closed form r = 1, interpolation tables r = 2..4, Romberg double integral (<c>s_BlastSumPCalc</c>) r ≥ 5.
    /// </summary>
    public static double SumP(int r, double s)
    {
        if (r == 1)
            return -Expm1(-Math.Exp(-s));
        if (r <= 4)
        {
            if (r < 1)
                return 0.0;
            int r1 = r - 1;
            if (s >= r * r + r1)
            {
                double a = LnGammaInt(r + 1);
                return r * Math.Exp(r1 * Math.Log(s) - s - a - a);
            }
            if (s > -2 * r)
            {
                double[][] tables = [Tab2, Tab3, Tab4];
                int[] sizes = [Tab2.Length - 1, Tab3.Length - 1, Tab4.Length - 1];
                int r2 = r - 2;
                double af = s + s + 4 * r;
                int i = (int)af;
                af -= i;
                i = sizes[r2] - i;
                return af * tables[r2][i - 1] + (1.0 - af) * tables[r2][i];
            }
            return 1.0;
        }
        return SumPCalc(r, s);
    }

    // BLAST_Log1p (ncbi_math.c): ln(1 + x), alternating series for |x| < 0.2 (keeps precision for tiny p).
    private static double Log1p(double x)
    {
        if (Math.Abs(x) >= 0.2)
            return Math.Log(x + 1.0);
        double sum = 0.0, y = x;
        for (int i = 0; i < 500;)
        {
            sum += y / ++i;
            if (Math.Abs(y) < 2.2204460492503131e-16)
                break;
            y *= x;
            sum -= y / ++i;
            if (y < 2.2204460492503131e-16)
                break;
            y *= x;
        }
        return sum;
    }

    private static double Expm1(double x)
    {
        // BLAST_Expm1 (ncbi_math.c): exp(x) - 1 above 0.33, Taylor series below; Math.Exp-based fallback is exact enough.
        double absx = Math.Abs(x);
        if (absx > 0.33)
            return Math.Exp(x) - 1.0;
        if (absx < 1e-16)
            return x;
        // Horner form of the 13-term Taylor series of BLAST_Expm1: x(1 + x/2(1 + x/3(1 + ... x/13)))
        double acc = 1.0;
        for (int k = 13; k >= 2; k--)
            acc = 1.0 + x / k * acc;
        return x * acc;
    }

    private sealed class RombergArgs
    {
        public int NumHsps;
        public int NumHspsMinus2;
        public double Adj1, Adj2, SdVir, Epsilon;
    }

    private static double OuterIntegral(double x, RombergArgs a)
    {
        double y = Math.Exp(x - a.SdVir);
        if (double.IsPositiveInfinity(y))
            return 0.0;
        if (a.NumHspsMinus2 == 0)
            return Math.Exp(a.Adj2 - y);
        if (x == 0.0)
            return 0.0;
        return Math.Exp(a.NumHspsMinus2 * Math.Log(x) + a.Adj2 - y);
    }

    private static double InnerIntegral(double s, RombergArgs a)
    {
        a.Adj2 = a.Adj1 - s;
        a.SdVir = s / a.NumHsps;
        double mx = s > 0.0 ? a.SdVir + 3.0 : 3.0;
        return Romberg(x => OuterIntegral(x, a), 0.0, mx, a.Epsilon, 0, 1);
    }

    private static double SumPOneFactor(int r)
    {
        if (r < 8) return 2.3;
        if (r < 15) return 2.5;
        if (r < 27) return 3.0;
        if (r < 51) return 3.4;
        return r < 101 ? 4.0 : 0.0;
    }

    private static double SumPCalc(int r, double s)
    {
        const double sumpEpsilon = 0.002;
        if (r < 1)
            return 0.0;
        // thresholds below which the P-value is 1 (r < 8: 2.3r, < 15: 2.5r, < 27: 3.0r, < 51: 3.4r, < 101: 4.0r)
        double factor = SumPOneFactor(r);
        if (factor > 0.0 && s <= -factor * r)
            return 1.0;

        double stddev = Math.Sqrt(r);
        double stddev4 = 4.0 * stddev;
        int r1 = r - 1;
        if (r > 100)
        {
            double estMean = -r * r1;
            if (s <= estMean - stddev4)
                return 1.0;
        }

        double logr = Math.Log(r);
        double mean = r * (1.0 - logr) - 0.5;
        if (s <= mean - stddev4)
            return 1.0;

        double t;
        int itmin;
        if (s >= mean)
        {
            t = s + 6.0 * stddev;
            itmin = 1;
        }
        else
        {
            t = mean + 6.0 * stddev;
            itmin = 2;
        }

        var args = new RombergArgs
        {
            NumHsps = r,
            NumHspsMinus2 = r - 2,
            Adj1 = (r - 2) * logr - LnGammaInt(r1) - LnGammaInt(r),
            Epsilon = sumpEpsilon,
        };

        double d;
        do
        {
            d = Romberg(x => InnerIntegral(x, args), s, t, args.Epsilon, 0, itmin);
            if (double.IsPositiveInfinity(d))
                return d;
        } while (s < mean && d < 0.4 && itmin++ < 4);

        return d < 1.0 ? d : 1.0;
    }

    /// <summary><c>BLAST_RombergIntegrate</c> (ncbi_math.c; Scheid 1968, Schaum's Numerical Analysis p. 115).</summary>
    private static double Romberg(Func<double, double> f, double p, double q, double eps, int epsit, int itmin)
    {
        const int maxDiags = 20;
        var romb = new double[maxDiags];
        itmin = Math.Max(1, itmin);
        itmin = Math.Min(itmin, maxDiags - 1);
        epsit = Math.Max(epsit, 1);
        epsit = Math.Min(epsit, 3);
        int epsck = itmin - epsit;
        int epsitCnt = 0;

        long npts = 1;
        double h = q - p;
        double x = f(p);
        if (double.IsInfinity(x))
            return x;
        double y = f(q);
        if (double.IsInfinity(y))
            return y;
        romb[0] = 0.5 * h * (x + y);
        for (int i = 1; i < maxDiags; ++i, npts *= 2, h *= 0.5)
        {
            double sum = 0.0;
            x = p + 0.5 * h;
            for (long k = 0; k < npts; k++, x += h)
            {
                y = f(x);
                if (double.IsInfinity(y))
                    return y;
                sum += y;
            }
            romb[i] = 0.5 * (romb[i - 1] + h * sum);
            long n = 4;
            for (int j = i - 1; j >= 0; n *= 4, --j)
                romb[j] = (n * romb[j + 1] - romb[j]) / (n - 1);

            if (i > epsck)
            {
                if (Math.Abs(romb[1] - romb[0]) > eps * Math.Abs(romb[0]))
                {
                    epsitCnt = 0;
                    continue;
                }
                ++epsitCnt;
                if (i >= itmin && epsitCnt >= epsit)
                    return romb[0];
            }
        }
        return double.PositiveInfinity;
    }

    // ---- link_hsps.c: s_BlastUnevenGapLinkHSPs ------------------------------------------------------------------

    /// <summary>One HSP offered to the linker (offsets in protein residues of its own translation frame, ends exclusive).</summary>
    /// <param name="QueryOffset">Query start (0-based).</param>
    /// <param name="QueryEnd">Query end, exclusive.</param>
    /// <param name="SubjectOffset">Subject (translated frame) start (0-based).</param>
    /// <param name="SubjectEnd">Subject (translated frame) end, exclusive.</param>
    /// <param name="Score">Raw alignment score.</param>
    /// <param name="Frame">Subject frame (±1..3); only its sign is used (HSPs link on the same strand).</param>
    /// <param name="EValue">Individual E-value (already divided by the gap decay divisor).</param>
    public readonly record struct LinkableHsp(int QueryOffset, int QueryEnd, int SubjectOffset, int SubjectEnd, int Score, int Frame, double EValue);

    /// <summary>Linked result of one HSP: the E-value of its set and the number of HSPs in the set.</summary>
    public readonly record struct LinkedHspResult(double EValue, int Count);

    private sealed class Node
    {
        public int Index;
        public LinkableHsp Hsp;
        public Node? Next, Prev;
        public double SumScore;
        public int Num = 1;
        public double EValue;
    }

    /// <summary>
    /// Port of <c>s_BlastUnevenGapLinkHSPs</c> for one query context (tblastn): greedy linking of the HSPs of one subject
    /// sequence into sets whose sum-statistics E-value beats every member's individual E-value.
    /// </summary>
    /// <param name="hsps">HSPs of one subject sequence (all frames).</param>
    /// <param name="lambda">Gapped λ.</param>
    /// <param name="logK">ln K.</param>
    /// <param name="queryLength">Query length (residues).</param>
    /// <param name="subjectLength">Translated subject length used by BLAST (<c>subject_length</c> before its division by 3).</param>
    /// <param name="lengthAdjustment">Length adjustment ℓ of the context.</param>
    /// <param name="searchSpaceEff">Effective search space of the context.</param>
    /// <returns>Per input HSP: its (possibly linked) E-value and the size of its set.</returns>
    public static LinkedHspResult[] LinkUnevenGap(IReadOnlyList<LinkableHsp> hsps, double lambda, double logK,
        int queryLength, int subjectLength, int lengthAdjustment, long searchSpaceEff)
    {
        int n = hsps.Count;
        var result = new LinkedHspResult[n];
        for (int i = 0; i < n; i++)
            result[i] = new LinkedHspResult(hsps[i].EValue, 1);
        if (n <= 1)
            return result;

        var nodes = new Node[n];
        for (int i = 0; i < n; i++)
            nodes[i] = new Node { Index = i, Hsp = hsps[i], SumScore = lambda * hsps[i].Score - logK, EValue = hsps[i].EValue };

        var byScore = nodes.ToArray();
        Array.Sort(byScore, (a, b) => CompareSumScore(a, b));
        var byOffset = nodes.ToArray();
        Array.Sort(byOffset, (a, b) => CompareOffset(a, b));
        var qendIndex = IndexQueryEnds(byOffset);

        const int gapSize = GapSize;
        Node? head = null;
        int index = 0;
        while (index < n)
        {
            if (head is null)
            {
                while (index < n && (byScore[index].Next is not null || byScore[index].Prev is not null))
                    index++;
                if (index == n)
                    break;
                head = byScore[index];
            }
            Node tail = head;
            while (tail.Next is not null)
                tail = tail.Next;

            double bestE = head.EValue;
            double bestSum = head.SumScore;
            Node? best = null;
            int leftOffset = head.Hsp.QueryOffset - gapSize;
            int left = OffsetEndSearch(byOffset, qendIndex, leftOffset);
            int right = OffsetSearch(byOffset, tail.Hsp.QueryEnd + gapSize);

            for (int j = left; j < right; j++)
            {
                var lhsp = byOffset[j];
                if (lhsp.Prev is not null && lhsp.Prev.Hsp.QueryEnd >= leftOffset)
                    continue;
                if (!Admissible(head, lhsp))
                    continue;
                double sumScore = lhsp.SumScore + head.SumScore;
                int num = head.Num + lhsp.Num;
                int qEff = Math.Max(queryLength - lengthAdjustment, 1);
                int sEff = Math.Max(subjectLength / 3 - lengthAdjustment, 1);
                double e = UnevenGapSumE(OverlapSize + GapSize + 1, OverlapSize + LongestIntronResidues + 1, num, sumScore,
                    qEff, sEff, searchSpaceEff, GapDecayDivisor(GapDecayRateGapped, num));
                if (e < Math.Min(bestE, lhsp.EValue))
                {
                    best = lhsp;
                    bestE = e;
                    bestSum = sumScore;
                }
            }

            if (best is not null)
                head = Combine(head, best, bestSum, bestE);
            else
            {
                head = null;
                index++;
            }
        }

        for (int i = 0; i < n; i++)
            result[i] = new LinkedHspResult(nodes[i].EValue, nodes[i].Num);
        return result;
    }

    private static int CompareSumScore(Node a, Node b)
    {
        if (a.SumScore < b.SumScore) return 1;
        if (a.SumScore > b.SumScore) return -1;
        return CompareScore(a.Hsp, b.Hsp);
    }

    // ScoreCompareHSPs (blast_hits.c): score descending, subject offset ascending, subject end descending, query offset ascending, query end descending.
    private static int CompareScore(LinkableHsp a, LinkableHsp b)
    {
        int c = b.Score.CompareTo(a.Score);
        if (c != 0) return c;
        c = a.SubjectOffset.CompareTo(b.SubjectOffset);
        if (c != 0) return c;
        c = b.SubjectEnd.CompareTo(a.SubjectEnd);
        if (c != 0) return c;
        c = a.QueryOffset.CompareTo(b.QueryOffset);
        if (c != 0) return c;
        return b.QueryEnd.CompareTo(a.QueryEnd);
    }

    private static int CompareOffset(Node a, Node b)
    {
        int c = a.Hsp.QueryOffset.CompareTo(b.Hsp.QueryOffset);
        if (c != 0) return c;
        return a.Hsp.SubjectOffset.CompareTo(b.Hsp.SubjectOffset);
    }

    private static int[] IndexQueryEnds(Node[] byOffset)
    {
        var idx = new int[byOffset.Length];
        int currentEnd = byOffset[0].Hsp.QueryEnd;
        int currentIndex = 0;
        for (int i = 1; i < byOffset.Length; i++)
        {
            if (byOffset[i].Hsp.QueryEnd > currentEnd)
            {
                currentIndex = i;
                currentEnd = byOffset[i].Hsp.QueryEnd;
            }
            idx[i] = currentIndex;
        }
        return idx;
    }

    // s_HSPOffsetBinarySearch (single query context).
    private static int OffsetSearch(Node[] arr, int offset)
    {
        int begin = 0, end = arr.Length;
        while (begin < end)
        {
            int mid = (begin + end) / 2;
            if (arr[mid].Hsp.QueryOffset >= offset) end = mid;
            else begin = mid + 1;
        }
        return end;
    }

    // s_HSPOffsetEndBinarySearch (single query context).
    private static int OffsetEndSearch(Node[] arr, int[] qendIndex, int offset)
    {
        int begin = 0, end = arr.Length;
        while (begin < end)
        {
            int right = (begin + end) / 2;
            int left = qendIndex[right];
            if (arr[left].Hsp.QueryEnd >= offset) end = left;
            else begin = right + 1;
        }
        return end;
    }

    private static List<Node> Chain(Node any)
    {
        while (any.Prev is not null)
            any = any.Prev;
        var list = new List<Node>();
        for (Node? n = any; n is not null; n = n.Next)
            list.Add(n);
        return list;
    }

    // s_MergeLinkedHSPSets: merge by increasing query offset (set 1 first on ties).
    private static List<Node> Merge(Node set1, Node set2)
    {
        var a = Chain(set1);
        var b = Chain(set2);
        var merged = new List<Node>(a.Count + b.Count);
        int i = 0, j = 0;
        while (i < a.Count || j < b.Count)
        {
            if (j >= b.Count || (i < a.Count && a[i].Hsp.QueryOffset < b[j].Hsp.QueryOffset))
                merged.Add(a[i++]);
            else
                merged.Add(b[j++]);
        }
        return merged;
    }

    // s_LinkedHSPSetsAdmissible (tblastn: gap_s = longest_intron in the subject, gap_q = gap_size in the query).
    private static bool Admissible(Node set1, Node set2)
    {
        if (set1.Prev is not null)
            return false;
        while (set2.Prev is not null)
            set2 = set2.Prev;
        if (ReferenceEquals(set1, set2))
            return false;
        if (Math.Sign(set1.Hsp.Frame) != Math.Sign(set2.Hsp.Frame))
            return false;

        var merged = Merge(set1, set2);
        int gapS = LongestIntronResidues, gapQ = GapSize, overlap = OverlapSize;
        for (int i = 0; i < merged.Count - 1; i++)
        {
            var l = merged[i].Hsp;
            var r = merged[i + 1].Hsp;
            if (l.QueryEnd < r.QueryOffset - gapQ) return false;
            if (l.QueryOffset >= r.QueryOffset) return false;
            if (l.QueryEnd > r.QueryOffset + overlap || l.QueryEnd >= r.QueryEnd) return false;
            if (l.SubjectEnd > r.SubjectOffset + overlap || l.SubjectEnd < r.SubjectOffset - gapS
                || l.SubjectOffset >= r.SubjectOffset || l.SubjectEnd >= r.SubjectEnd)
                return false;
        }
        return true;
    }

    // s_CombineLinkedHSPSets
    private static Node Combine(Node set1, Node set2, double sumScore, double evalue)
    {
        var merged = Merge(set1, set2);
        int count = merged.Count;
        merged[0].Prev = null;
        for (int i = 0; i < count; i++)
        {
            var link = merged[i];
            if (i < count - 1)
            {
                link.Next = merged[i + 1];
                merged[i + 1].Prev = link;
            }
            else
            {
                link.Next = null;
            }
            link.SumScore = sumScore;
            link.EValue = evalue;
            link.Num = count;
        }
        return merged[0];
    }
}
