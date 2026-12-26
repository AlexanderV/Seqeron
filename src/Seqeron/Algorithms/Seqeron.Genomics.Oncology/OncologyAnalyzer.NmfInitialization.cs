using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Start values of the NMF (ONCO-SIG-002)

    // Port of Nndsvd.initialize (nndsvd.py) and NMF._initialise_wh (nmf_cpu.py) of SigProfilerExtractor 1.6.1 (BSD-2-Clause, see
    // Resources/PORTS_NOTICE.txt); the method is that of Boutsidis & Gallopoulos (2008), Pattern Recognition 41:1350.

    /// <summary>
    /// Start values of W and H in the NMF (SigProfilerExtractor <c>nmf_init</c>). The NNDSVD starts take component j from the
    /// j-th singular triplet of the matrix: the non-negative parts of its two vectors, or the parts of the opposite sign when these
    /// have the larger product of norms.
    /// </summary>
    public enum NmfInitialization
    {
        /// <summary><c>"random"</c>, the default: uniform random numbers.</summary>
        Random = 0,

        /// <summary>
        /// <c>"nndsvd"</c>: about half of the start values are 0. They are raised to 1e-12, because a 0 never changes under
        /// multiplicative updates; the reference raises every value to at least 1e-16 after each update. The tolerance does not
        /// end the iterations while such a value is still growing.
        /// </summary>
        Nndsvd = 1,

        /// <summary><c>"nndsvda"</c>: the zeros are replaced by the mean of the matrix.</summary>
        NndsvdAverage = 2,

        /// <summary><c>"nndsvdar"</c>: the zeros are replaced by random numbers below a hundredth of the mean of the matrix.</summary>
        NndsvdRandom = 3,

        /// <summary>
        /// <c>"nndsvd_min"</c>: as <see cref="NndsvdRandom"/>, then everything below the smallest positive cell of the matrix is
        /// raised to it.
        /// </summary>
        NndsvdMinimum = 4,
    }

    /// <summary>Product of norms up to which a component stays 0, and what is added to a norm before dividing by it.</summary>
    private const double NndsvdEpsilon = 1e-6;

    /// <summary>Upper limit of the random fill as a share of the mean of the matrix.</summary>
    private const double NndsvdNoise = 0.01;

    /// <summary>Share of the largest value of a factor below which a value counts as a zero of the start.</summary>
    private const double NearZeroShare = 1e-6;

    /// <summary>Growth per iteration above which a zero of the start is expected to become a relevant value.</summary>
    private const double GrowthOfZero = 1.001;

    private static double[][] Copy(double[][] rows) => rows.Select(row => (double[])row.Clone()).ToArray();

    /// <summary>
    /// Whether a value close to 0 has grown in an iteration. The objective hardly changes then, but it will when the value has
    /// become large enough.
    /// </summary>
    private static bool IsLeavingZero(double[][] before, double[][] after)
    {
        double small = after.Max(row => row.Max()) * NearZeroShare;
        return after.Zip(before).Any(rows => rows.First.Zip(rows.Second).Any(x => x.First < small && x.First > x.Second * GrowthOfZero));
    }

    /// <summary>W (channels × rank) and H (rank × samples) before the first update.</summary>
    private static (double[][] W, double[][] H) StartFactors(
        double[][] v, int rank, NmfInitialization initialization, Func<double> uniform)
    {
        if (initialization == NmfInitialization.Random)
        {
            // Lee & Seung do not prescribe a start; uniform (0,1] is standard.
            return (InitializeNonNegativeFactor(uniform, v.Length, rank), InitializeNonNegativeFactor(uniform, rank, v[0].Length));
        }

        (double[][] w, double[][] h) = NndsvdFactors(v, rank, initialization, uniform);
        Replace([.. w, .. h], x => Math.Max(x, NmfEpsilon));
        return (w, h);
    }

    /// <summary>
    /// The NNDSVD start as the reference computes it, with the zeros of <see cref="NmfInitialization.Nndsvd"/>. Changing the sign of
    /// both vectors of a triplet changes nothing except for equal products of norms, and in the first triplet, where the
    /// reference takes the positive part of vectors that have both signs. Here the sign with the larger sum is used there; that
    /// happens only if the matrix has zeros, which a replicate of <see cref="SelectRank"/> has not.
    /// </summary>
    internal static (double[][] W, double[][] H) NndsvdFactors(
        double[][] v, int rank, NmfInitialization initialization, Func<double> uniform)
    {
        double[][] w = v.Select(_ => new double[rank]).ToArray();
        double[][] h = Enumerable.Range(0, rank).Select(_ => new double[v[0].Length]).ToArray();
        SingularValueDecomposition.Result svd = SingularValueDecomposition.Compute(v);
        for (int j = 0; j < Math.Min(rank, svd.Values.Count); j++)
        {
            (double[] left, double[] right) = j == 0
                ? (PositivePart(svd.Left[0], svd.Left[0].Sum() < 0.0), PositivePart(svd.Right[0], svd.Right[0].Sum() < 0.0))
                : LargerPart(svd.Left[j], svd.Right[j]);
            double normLeft = Norm(left), normRight = Norm(right);
            if (normLeft * normRight <= NndsvdEpsilon)
            {
                continue;
            }

            double scaleLeft = Math.Sqrt(svd.Values[j] * (j == 0 ? 1.0 : normRight / (normLeft + NndsvdEpsilon)));
            double scaleRight = Math.Sqrt(svd.Values[j] * (j == 0 ? 1.0 : normLeft / (normRight + NndsvdEpsilon)));
            for (int c = 0; c < w.Length; c++)
            {
                w[c][j] = scaleLeft * left[c];
            }

            h[j] = right.Select(x => scaleRight * x).ToArray();
        }

        double[] cells = v.SelectMany(row => row).ToArray();
        double mean = NumPyReductions.Mean(cells);
        double[][] factors = [.. w, .. h];
        if (initialization == NmfInitialization.NndsvdAverage)
        {
            Replace(factors, x => x == 0.0 ? mean : x);
        }
        else if (initialization != NmfInitialization.Nndsvd)
        {
            Replace(factors, x => x == 0.0 ? mean * NndsvdNoise * uniform() : x);
        }

        if (initialization == NmfInitialization.NndsvdMinimum)
        {
            double smallest = cells.Where(x => x > 0.0).DefaultIfEmpty(0.0).Min();
            Replace(factors, x => Math.Max(x, smallest));
        }

        return (w, h);
    }

    private static (double[] Left, double[] Right) LargerPart(double[] left, double[] right)
    {
        (double[] Left, double[] Right) positive = (PositivePart(left, false), PositivePart(right, false));
        (double[] Left, double[] Right) negative = (PositivePart(left, true), PositivePart(right, true));
        return Norm(positive.Left) * Norm(positive.Right) >= Norm(negative.Left) * Norm(negative.Right) ? positive : negative;
    }

    private static double[] PositivePart(double[] vector, bool opposite)
        => vector.Select(x => Math.Max(opposite ? -x : x, 0.0)).ToArray();

    private static double Norm(double[] vector) => Math.Sqrt(StatisticsHelper.DotProduct(vector, vector));

    /// <summary>Replaces every value, row by row.</summary>
    private static void Replace(double[][] rows, Func<double, double> replacement)
    {
        foreach (double[] row in rows)
        {
            for (int i = 0; i < row.Length; i++)
            {
                row[i] = replacement(row[i]);
            }
        }
    }

    #endregion
}
