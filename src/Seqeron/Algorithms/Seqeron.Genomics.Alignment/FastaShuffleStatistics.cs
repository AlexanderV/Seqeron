using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The PRSS procedure of the FASTA package as the 36.3.8i programs run it when two sequences are compared (<c>ssearch36 -T 1 -q query library</c>; <c>prss36</c> is a link to <c>ssearch36</c> and the manual page calls
/// the old program "discontinued: all the FASTA programs will estimate statistical significance using 500 shuffled sequence scores if two sequences are compared"; EMBOSS 6.6.0 has no <c>prss</c>): the library sequence is
/// shuffled <c>k + 1</c> times with the program's own generator (the minimal standard generator of Park and Miller, seeded by <c>usec % 65535</c> made odd), every shuffle is scored against the query by Smith-Waterman, the
/// <c>k</c> kept scores are fitted by maximum likelihood to an extreme-value distribution (<c>mle_cen</c>, no censoring) and the score of the unshuffled pair gets its Z-score, bit score and E-value from the fitted
/// <c>Lambda</c> and <c>K</c>.
/// </summary>
/// <remarks>
/// Ported from the Apache-2.0 sources of FASTA 36.3.8i (W. R. Pearson, University of Virginia): <c>mrandom.c</c> (<c>my_srand</c>, <c>my_nrand</c>), <c>compacc2.c</c> (<c>shuffle</c>, <c>buf_shuf_seq</c>, <c>save_shuf</c>),
/// <c>comp_lib9.c</c> (the shuffle decision), <c>scaleswn.c</c> (<c>process_hist</c>, <c>proc_hist_r</c> falling back to <c>proc_hist_ml</c>, <c>mle_cen</c>, <c>first_deriv_cen</c>, <c>second_deriv_cen</c>, <c>find_ze</c>,
/// <c>zs_to_bit</c>, <c>zs_to_E</c>), <c>mshowalign2.c</c> (the printed <c>s-w opt</c> line); see THIRD-PARTY-NOTICES.md. The Smith-Waterman scores are those of an exact affine-gap local alignment
/// (the same value as the SSE2 kernel; a score-only kernel in this class). Scope (the rest is refused with <see cref="NotSupportedException"/>, rows of B09.md WP114): protein sequences, one query and one library sequence, the maximum-likelihood
/// branch (the branch of every library sequence of 10 or more residues whose shuffled scores span 10 or more points), 10 to 1000 shuffles, uniform shuffle.
/// </remarks>
public static class FastaShuffleStatistics
{
    /// <summary><c>MAX_RSTATS</c>: the default number of shuffles.</summary>
    public const int DefaultShuffles = 500;

    private const int LengthCutoff = 10;      // scaleswn.c LENGTH_CUTOFF
    private const int MaxShuffles = 1000;     // up to 1200 the buffers hold k / 2 shuffles; beyond, the batches follow the buffer size
    private const double EulerG = 0.57721566490153286060;
    private const double PiSqrt6 = 1.28254983016186409554;

    /// <summary>The result of the procedure.</summary>
    /// <param name="Score">The Smith-Waterman score of the unshuffled pair (<c>s-w opt</c>).</param>
    /// <param name="QueryLength">Query length (<c>n0</c>).</param>
    /// <param name="LibraryLength">Library sequence length (<c>n1</c>).</param>
    /// <param name="Shuffles">Number of kept shuffled scores.</param>
    /// <param name="Lambda">Maximum-likelihood lambda.</param>
    /// <param name="K">Maximum-likelihood K.</param>
    /// <param name="ZScore">Z-score of the score (50 + 10 z).</param>
    /// <param name="BitScore">Bit score.</param>
    /// <param name="EValue">E-value for one library sequence (<c>E(1)</c>).</param>
    public sealed record Estimate(int Score, int QueryLength, int LibraryLength, int Shuffles, double Lambda, double K, double ZScore, double BitScore, double EValue)
    {
        /// <summary>The line the program prints: <c>Statistics: (shuffled [500]) MLE statistics: Lambda= 0.2493;  K=0.2892</c>.</summary>
        public string StatisticsLine => "Statistics: (shuffled [" + Shuffles.ToString(CultureInfo.InvariantCulture) + "]) MLE statistics: Lambda= "
            + Lambda.ToString("F4", CultureInfo.InvariantCulture).PadLeft(6) + ";  K=" + CFormatG(K, 4).PadLeft(6);

        /// <summary>The line the program prints under the library sequence: <c> s-w opt: 115  Z-score: 229.6  bits: 43.2 E(1): 5.6e-11</c>.</summary>
        public string ScoreLine => " s-w opt: " + Score.ToString(CultureInfo.InvariantCulture).PadLeft(3) + "  Z-score: " + ZScore.ToString("F1", CultureInfo.InvariantCulture).PadLeft(4)
            + "  bits: " + BitScore.ToString("F1", CultureInfo.InvariantCulture) + " E(1): " + CFormatG(EValue, 2).PadLeft(4);
    }

    /// <summary>The seed of <c>my_srand</c> for a clock reading: <c>tv_usec % 65535</c>, made odd.</summary>
    /// <param name="microseconds">The microseconds of the clock (0 - 999999).</param>
    public static int SeedFromMicroseconds(int microseconds)
    {
        int n = microseconds % 65535;
        return n % 2 == 0 ? n + 1 : n;
    }

    /// <summary>
    /// Runs the procedure. The two generators of the program (the worker thread shuffles, the main thread draws the reservoir replacement) are seeded by two clock readings; with a frozen clock both have the same seed.
    /// </summary>
    /// <param name="query">Query protein (<c>n0</c> residues).</param>
    /// <param name="library">Library protein, the sequence that is shuffled.</param>
    /// <param name="matrix">Scoring matrix (default BLOSUM50, the <c>ssearch36</c> default).</param>
    /// <param name="gapOpen"><c>-f</c> as a positive number (default 10): a gap of k residues costs <c>gapOpen + k * gapExtend</c>.</param>
    /// <param name="gapExtend"><c>-g</c> as a positive number (default 2).</param>
    /// <param name="shuffles"><c>-k</c> (10 - 1000, default 500).</param>
    /// <param name="workerSeed">Seed of the worker generator (<see cref="SeedFromMicroseconds"/>).</param>
    /// <param name="mainSeed">Seed of the main generator.</param>
    public static Estimate Run(string query, string library, SubstitutionMatrix? matrix = null, int gapOpen = 10, int gapExtend = 2, int shuffles = DefaultShuffles,
        int workerSeed = 1, int mainSeed = 1)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(library);
        if (query.Length == 0 || library.Length == 0)
            throw new ArgumentException("Both sequences must be non-empty.");
        if (shuffles is < 10 or > MaxShuffles)
            throw new NotSupportedException("Between 10 and 1000 shuffles are supported (fewer than 10 scores use the normal-distribution branch; above 1200 the batches follow the buffer size: row R15-14a).");
        if (library.Length < LengthCutoff)
            throw new NotSupportedException("A library sequence below 10 residues is not fitted by the maximum-likelihood branch (row R15-14a).");
        if (workerSeed < 1 || mainSeed < 1)
            throw new ArgumentOutOfRangeException(nameof(workerSeed), "Seeds are positive.");
        matrix ??= FastaBuiltInMatrices.Get("BL50");
        if (gapOpen < 0 || gapExtend < 0)
            throw new ArgumentOutOfRangeException(nameof(gapOpen), "Gap costs are positive numbers (-f 10 -g 2 is gapOpen 10, gapExtend 2).");
        query = query.ToUpperInvariant();
        library = library.ToUpperInvariant();
        var table = ScoreTable(matrix);
        int[] q = Encode(query, matrix), lib = Encode(library, matrix);
        int score = SmithWaterman(q, lib, table, gapOpen, gapExtend);

        // buf_shuf_seq: shuff_mult = (k + 1) / 1 shuffles, in buffers of k / 2 shuffles; the buffers of the threaded program are saved in the order of their slots:
        // the last (short) buffer first, then the full buffers (measured; the buffer ring of get_rbuf is 0, 1, 2 and the library scan uses slot 0)
        int total = shuffles + 1;
        int batch = shuffles / 2;
        var worker = new ParkMiller(workerSeed);
        var raw = new int[total];
        int[] shuffled = new int[lib.Length];
        var prev = new int[q.Length + 1];
        var gapCol = new int[q.Length + 1];
        for (int s = 0; s < total; s++)
        {
            lib.CopyTo(shuffled, 0);
            for (int i = shuffled.Length; i > 0; i--)
            {
                int j = worker.Next(i);
                (shuffled[j], shuffled[i - 1]) = (shuffled[i - 1], shuffled[j]);
            }

            raw[s] = SmithWaterman(q, shuffled, table, gapOpen, gapExtend, prev, gapCol);
        }

        var order = new List<int>(total);
        int fullEnd = (total / batch) * batch;
        for (int s = fullEnd; s < total; s++)
            order.Add(raw[s]);
        for (int s = 0; s < fullEnd; s++)
            order.Add(raw[s]);

        // save_shuf: the first k scores fill rstats[], every further one replaces rstats[nrand_main(++kstats)] when that index is below k
        var kept = new int[shuffles];
        var main = new ParkMiller(mainSeed);
        int kstats = 0;
        for (int i = 0; i < order.Count; i++)
        {
            if (i < shuffles)
            {
                kept[i] = order[i];
                kstats = i;
            }
            else
            {
                int j = main.Next(++kstats);
                if (j < shuffles)
                    kept[j] = order[i];
            }
        }

        // addhist / proc_hist_r: a score span below 10 points goes to the normal-distribution branch; one library length cannot be regressed (fewer than 5 length bins) and falls back to proc_hist_ml
        int min = kept.Min(), max = kept.Max();
        if (max - min < 10)
            throw new NotSupportedException("The shuffled scores span fewer than 10 points: the program takes the normal-distribution branch (proc_hist_n), not ported (row R15-14a).");
        var (lambda, k) = MleCen(kept, query.Length, library.Length);
        double a = query.Length, b = library.Length;
        double z = lambda * score - Math.Log(k * b * a);
        z = (-z + EulerG) / -PiSqrt6;
        double zs = 50.0 + z * 10.0;
        double bit = (PiSqrt6 * ((zs - 50.0) / 10.0) + EulerG + Math.Log(a * b)) / Math.Log(2.0);
        double zz = (zs - 50.0) / 10.0;
        double e;
        if (zz > 400.0)
        {
            e = 0.0;
        }
        else
        {
            double ex = Math.Exp(-(zz * PiSqrt6 + EulerG));
            e = ex > .01 ? 1.0 - Math.Exp(-ex) : ex;
        }

        return new Estimate(score, query.Length, library.Length, shuffles, lambda, k, zs, bit, e);
    }

    private static int[,] ScoreTable(SubstitutionMatrix matrix)
    {
        int n = matrix.Alphabet.Length;
        var table = new int[n, n];
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
            {
                decimal v = matrix.GetScore(matrix.Alphabet[i], matrix.Alphabet[j]);
                if (v != decimal.Truncate(v))
                    throw new NotSupportedException("A fractional matrix is not a FASTA matrix (integer scores).");
                table[i, j] = (int)v;
            }
        }

        return table;
    }

    private static int[] Encode(string sequence, SubstitutionMatrix matrix)
    {
        var codes = new int[sequence.Length];
        for (int i = 0; i < codes.Length; i++)
        {
            int c = matrix.Alphabet.IndexOf(sequence[i], StringComparison.Ordinal);
            if (c < 0)
                throw new ArgumentException($"Residue '{sequence[i]}' at {i} is not a symbol of matrix {matrix.Name}.");
            codes[i] = c;
        }

        return codes;
    }

    // Exact local alignment score, affine gaps: a gap of k residues costs gapOpen + k * gapExtend (ssearch36 -f -g); rolling rows
    private static int SmithWaterman(int[] q, int[] lib, int[,] table, int gapOpen, int gapExtend, int[]? hBuffer = null, int[]? fBuffer = null)
    {
        var h = hBuffer ?? new int[q.Length + 1];
        var f = fBuffer ?? new int[q.Length + 1];
        Array.Clear(h);
        Array.Fill(f, int.MinValue / 2);
        int best = 0;
        int first = gapOpen + gapExtend;
        foreach (int b in lib)
        {
            int diag = 0;          // H[i-1][j-1]
            int above = 0;         // H[i-1][j], the cell just computed
            int e = int.MinValue / 2;   // gap along the query
            for (int i = 1; i <= q.Length; i++)
            {
                int before = h[i]; // H[i][j-1], the previous library residue
                e = Math.Max(e - gapExtend, above - first);
                f[i] = Math.Max(f[i] - gapExtend, before - first);
                int cell = Math.Max(0, diag + table[q[i - 1], b]);
                cell = Math.Max(cell, Math.Max(e, f[i]));
                diag = before;
                h[i] = cell;
                above = cell;
                if (cell > best)
                    best = cell;
            }
        }

        return best;
    }

    // scaleswn.c mle_cen with fc = 0 (no censoring): Newton iteration on the first and second derivative of the log-likelihood
    private static (double Lambda, double K) MleCen(int[] kept, int m, int n1)
    {
        var sc = (int[])kept.Clone();
        Array.Sort(sc);
        int n = sc.Length;
        double sum = 0, sum2 = 0;
        foreach (int s in sc)
            sum += s;
        foreach (int s in sc)
            sum2 += (double)s * s;
        double varS = sum2 / (n - 1.0);
        double lambda = PiSqrt6 / Math.Sqrt(varS);
        if (lambda > 1.0)
            lambda = 0.2;
        double len = n1;
        int nit = 0;
        double old;
        do
        {
            double s1 = 0, s2 = 0, s3 = 0;
            foreach (int s in sc)
            {
                double es = Math.Exp(-lambda * s);
                s2 += len * es;
                s1 += s * len * es;
                s3 += (double)s * s * len * es;
            }

            double deriv = 1.0 / lambda - sum / n + s1 / s2;
            double deriv2 = s1 * s1 / (s2 * s2) - s3 / s2 - 1.0 / (lambda * lambda);
            old = lambda;
            lambda = lambda - deriv / deriv2 > 0.0 ? lambda - deriv / deriv2 : lambda / 2.0;
            nit++;
        }
        while (Math.Abs((lambda - old) / lambda) > 1.0e-6 && nit < 100);
        if (nit >= 100)
            throw new NotSupportedException("The maximum-likelihood iteration did not converge: the program takes the normal-distribution branch (row R15-14a).");
        double total = 0;
        foreach (int s in sc)
            total += len * Math.Exp(-lambda * s);
        return (lambda, n / (m * total));
    }

    /// <summary>C <c>printf("%.Pg")</c>: P significant digits, scientific notation below 1e-4 or from 10^P, trailing zeros removed.</summary>
    internal static string CFormatG(double value, int precision)
    {
        if (value == 0.0)
            return "0";
        string sci = value.ToString("E" + (precision - 1).ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        int ePos = sci.IndexOf('E', StringComparison.Ordinal);
        int exp = int.Parse(sci[(ePos + 1)..], CultureInfo.InvariantCulture);
        if (exp < -4 || exp >= precision)
        {
            string mantissa = sci[..ePos];
            if (mantissa.Contains('.', StringComparison.Ordinal))
                mantissa = mantissa.TrimEnd('0').TrimEnd('.');
            return mantissa + "e" + (exp < 0 ? "-" : "+") + Math.Abs(exp).ToString("00", CultureInfo.InvariantCulture);
        }

        string fixedText = value.ToString("F" + Math.Max(0, precision - 1 - exp).ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        if (fixedText.Contains('.', StringComparison.Ordinal))
            fixedText = fixedText.TrimEnd('0').TrimEnd('.');
        return fixedText;
    }

    // mrandom.c: minimal standard random number generator (Park and Miller 1988); my_nrand(n) = seed % n
    private sealed class ParkMiller(int seed)
    {
        private const int A = 16807, M = 2147483647, Q = 127773, R = 2836;
        private int _seed = seed;

        internal int Next(int n)
        {
            int hi = _seed / Q;
            int lo = _seed % Q;
            int test = A * lo - R * hi;
            _seed = test > 0 ? test : test + M;
            return (int)((uint)_seed % (uint)n);
        }
    }
}
