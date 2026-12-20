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

    // karlin.c karlin_k, statement by statement
    private static bool KarlinK(int low, int high, double[] pr, out Block block)
    {
        block = default;
        int range = high - low;
        double sum = 0;
        for (int i = low; i <= high; i++)
            sum += i * pr[i - low];
        if (sum >= 0.0)
            return false;

        double up = 0.5, beta, ftemp;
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

        double lambda = 0.0;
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
            return false;

        ftemp = Math.Exp(lambda * (low - 1));
        double av = 0.0;
        for (int i = low; i <= high; i++)
        {
            ftemp *= beta;
            av += pr[i - low] * i * ftemp;
        }

        double h = lambda * av;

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
