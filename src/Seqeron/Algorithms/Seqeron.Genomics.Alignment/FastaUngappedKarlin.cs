using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The ungapped Karlin-Altschul parameters that <c>ssearch36</c> 36.3.8i computes from the scoring matrix at start-up (<c>karlin.c</c> <c>init_karlin_a</c> / <c>do_karlin_a</c> / <c>karlin_k</c>; Altschul's routine of the NCBI, public domain in the
/// FASTA package, Apache-2.0 port, see THIRD-PARTY-NOTICES.md): the lambda and K of the score distribution of a random protein pair (Robinson and Robinson background for both sequences, residues 1..20 of the first, 1..19 of the second as the
/// program's loops run). They set the high-score threshold of the unscaled-normal statistics (<c>calc_thresh</c>).
/// </summary>
internal static class FastaUngappedKarlin
{
    private const int MaxIterations = 25;   // karlin.c MAXIT
    private const double Tiny = 1e-6;       // karlin.c TINY

    internal readonly record struct Block(double Lambda, double K, double H);

    internal static bool TryCompute(SubstitutionMatrix matrix, out Block block)
    {
        block = default;
        string alphabet = matrix.Alphabet;
        int low = int.MaxValue, high = int.MinValue;
        foreach (char a in alphabet)
        {
            foreach (char b in alphabet)
            {
                int s = matrix.GetScore(a, b);
                low = Math.Min(low, s);
                high = Math.Max(high, s);
            }
        }

        // aa0_f / aa1_f: the Robinson and Robinson frequencies are indexed by the position of the residue in the matrix
        // alphabet as the program sorts it (ASCII order, ABCDEFGHIKLMNPQRSTVW...), so the i-th frequency (ARNDCQEGHILKMFPSTWYV)
        // belongs to the i-th letter of that order: measured against the program (ssearch36 -m BB) for single-diagonal matrices
        const string order = "ABCDEFGHIKLMNPQRSTVW";
        const string frequencyOrder = "ARNDCQEGHILKMFPSTWYV";
        var f = new double[20];
        double total = 0;
        for (int i = 0; i < 20; i++)
        {
            f[i] = BlastUngappedKarlin.Background[ProteinAligner.Labels.IndexOf(frequencyOrder[i], StringComparison.Ordinal)];
            total += f[i];
        }

        var p = new double[high - low + 2];
        for (int i = 0; i < 20; i++)
        {
            for (int j = 0; j < 19; j++)
                p[matrix.GetScore(order[i], order[j]) - low] += f[i] / total * (f[j] / total);
        }

        double sum = 0;
        foreach (double v in p)
            sum += v;
        if (sum <= 0.00001)
            return false;
        for (int i = 0; i < p.Length; i++)
            p[i] /= sum;
        return KarlinK(low, high, p, out block);
    }

    /// <summary>
    /// <c>do_karlin_a</c> for nucleotide sequences (<c>nt_align</c>): four residues of frequency 0.25 each, the first index runs over A C G T, the second over A C G only (the program's <c>j &lt; kar_nsq</c>), the score range is
    /// the matrix extreme pair <paramref name="low"/> / <paramref name="high"/> (<c>pam_l</c> / <c>pam_h</c>). False: the program returns 0 (non-negative expected score).
    /// </summary>
    /// <exception cref="NotSupportedException">A score outside the extreme pair (the program then writes outside its array).</exception>
    internal static bool TryComputeNucleotide(int[,] table, int low, int high, out Block block)
    {
        block = default;
        CheckNucleotideRange(table, low, high);
        var p = new double[high - low + 2];
        for (int i = 1; i <= 4; i++)
        {
            for (int j = 1; j < 4; j++)
                p[table[i, j] - low] += 0.25 * (0.25 / 1.0);
        }

        double sum = 0;
        foreach (double v in p)
            sum += v;
        if (sum <= 0.00001)
            return false;
        for (int i = 0; i < p.Length; i++)
            p[i] /= sum;
        return KarlinK(low, high, p, out block);
    }

    /// <summary>
    /// <c>init_karlin_a</c> runs when every search starts. A score of the A C G T block outside the extreme pair <c>pam_l</c> .. <c>pam_h</c> (the asymmetric RNA matrix puts <c>G:G - 3</c> into three cells after the pair was taken) makes
    /// the program index its <c>kar_p</c> array outside its bounds (heap corruption: <c>double free or corruption</c>, SIGABRT; valgrind: invalid read / write).
    /// </summary>
    /// <exception cref="NotSupportedException">A score outside the extreme pair.</exception>
    internal static void CheckNucleotideRange(int[,] table, int low, int high)
    {
        for (int i = 1; i <= 4; i++)
        {
            for (int j = 1; j < 4; j++)
            {
                if (table[i, j] < low || table[i, j] > high)
                    throw new NotSupportedException("A matrix score outside the extreme pair of the matrix: the program writes outside its Karlin array (heap corruption, SIGABRT; refused).");
            }
        }
    }

    private static int Gcd(int a, int b)
    {
        if (b < 0)
            b = -b;
        if (b > a)
            (a, b) = (b, a);
        while (b != 0)
        {
            int c = a % b;
            a = b;
            b = c;
        }

        return a;
    }

    /// <summary>karlin.c <c>karlin</c> (no K): lambda and H of a score distribution; false = the program returns 0 (non-negative expected score, or no root).</summary>
    internal static bool Karlin(int low, int high, double[] pr, out double lambda, out double h)
        => LambdaAndH(low, high, pr, out lambda, out h, out _, out _);

    // the part that karlin.c karlin() and karlin_k() share: lambda by bisection, then H = lambda * sum(pr * i * exp(...)); beta stays what the last bisection step set (the program reuses it)
    private static bool LambdaAndH(int low, int high, double[] pr, out double lambda, out double h, out double beta, out double av)
    {
        lambda = h = av = 0;
        beta = 0;
        int range = high - low;
        double sum = 0;
        for (int i = low; i <= high; i++)
            sum += i * pr[i - low];
        if (sum >= 0.0)
            return false;

        double up = 0.5, ftemp;
        do
        {
            up *= 2.0;
            beta = Math.Exp(up);
            ftemp = Math.Exp(up * (low - 1));
            sum = 0.0;
            for (int i = 0; i <= range; i++)
            {
                ftemp *= beta;
                sum += pr[i] * ftemp;
            }
        }
        while (sum < 1.0);

        lambda = 0.0;
        int nit = 0;
        bool done = false;
        while (nit++ < MaxIterations)
        {
            double nw = (lambda + up) / 2.0;
            beta = Math.Exp(nw);
            ftemp = Math.Exp(nw * (low - 1));
            sum = 0.0;
            for (int i = 0; i <= range; i++)
            {
                ftemp *= beta;
                sum += pr[i] * ftemp;
            }

            if (sum > 1.0 + Tiny)
            {
                up = nw;
            }
            else
            {
                if (Math.Abs(lambda - nw) < Tiny)
                {
                    done = true;
                    break;
                }

                lambda = nw;
            }
        }

        if (!done && lambda <= 1e-10)
        {
            lambda = -1.0;
            return false;
        }

        ftemp = Math.Exp(lambda * (low - 1));
        av = 0.0;
        for (int i = low; i <= high; i++)
        {
            ftemp *= beta;
            av += pr[i - low] * i * ftemp;
        }

        h = lambda * av;
        return true;
    }

    // karlin.c karlin_k, statement by statement
    private static bool KarlinK(int low, int high, double[] pr, out Block block)
    {
        block = default;
        int range = high - low;
        if (!LambdaAndH(low, high, pr, out double lambda, out double h, out double beta, out double av))
            return false;
        double sum, ftemp;

        // parameter K
        double bigSum = 0;
        int lo = 0, hi = 0;
        var pp = new double[MaxIterations * range + 1];
        pp[0] = 1.0;
        sum = 1.0;
        double oldsum = 1.0, ratio = 0.0;
        int j = 1;
        while (j <= MaxIterations && sum > 0.001)
        {
            int first = range, last = range;
            hi += high;
            lo += low;
            int ptr = hi - lo;
            while (ptr >= 0)
            {
                int p1 = ptr - first, p2 = first;
                sum = 0;
                for (int i = first; i <= last; i++)
                {
                    sum += pp[p1] * pr[p2];
                    p1--;
                    p2++;
                }

                if (first != 0)
                    first--;
                if (ptr <= range)
                    last--;
                pp[ptr] = sum;
                ptr--;
            }

            ftemp = Math.Exp(lambda * (lo - 1));
            sum = 0;
            int k = lo;
            while (k != 0)
            {
                ftemp *= beta;
                sum += pp[++ptr] * ftemp;
                k++;
            }

            for (; k <= hi; k++)
                sum += pp[++ptr];
            ratio = sum / oldsum;
            oldsum = sum;
            sum /= j++;
            bigSum += sum;
        }

        for (; j <= 200; j++)
        {
            oldsum *= ratio;
            bigSum += oldsum / j;
        }

        int s0 = low;
        while (pr[s0 - low] == 0.0)
            s0++;
        int g = -s0;
        while (s0 < high && g > 1)
        {
            if (pr[++s0 - low] != 0.0)
                g = Gcd(g, s0);
        }

        double kk = g * Math.Exp(-2 * bigSum) / (av * (1.0 - Math.Exp(-lambda * g)));
        block = new Block(lambda, kk, h);
        return true;
    }
}
