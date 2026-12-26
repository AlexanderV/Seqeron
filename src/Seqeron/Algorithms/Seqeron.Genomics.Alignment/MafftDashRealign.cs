#pragma warning disable S3776, S1541, S107, S1854, IDE0059
namespace Seqeron.Genomics.Alignment;

/// <summary>The re-alignment of a pair of template chains on an equivalence matrix: <c>AlignMatrix</c> of <c>dash_client.go</c> (a global dynamic program with the gap penalties 5 (open) and 1 (extend) in the middle and none at the ends of the first row / column, run backwards from the end).</summary>
internal static class MafftDashRealign
{
    private const int AlignmentBufferLength = 30000;

    /// <summary>
    /// <c>AlignMatrix(equivalence_matrix)</c>: the rows <c>(k1, k2, score)</c> of the alignment in order - <c>(k1, k2, matrix[k1][k2])</c> for an aligned pair, <c>(k1, -1, -1)</c> / <c>(-1, k2, -1)</c> for a residue against a gap.
    /// </summary>
    /// <exception cref="InvalidOperationException">The alignment is longer than the 30 000 columns of the buffer of the program (it panics).</exception>
    internal static List<double[]> AlignMatrix(double[][] equivalence)
    {
        int na = equivalence.Length;
        int nb = na == 0 ? 0 : equivalence[0].Length;
        if (na == 0)
            throw new InvalidOperationException("dash_client panics: index out of range [0] with length 0 (a template chain without residues).");
        const double bog = 0.0, beg = 0.0, iog = 5.0, ieg = 1.0;
        var d = Matrix(na + 1, nb + 1);
        var e = Matrix(na + 1, nb + 1);
        var f = Matrix(na + 1, nb + 1);
        var p1 = new int[na + 1][];
        var p2 = new int[na + 1][];
        var pe = new int[na + 1][];
        var pf = new int[na + 1][];
        for (int i = 0; i <= na; i++)
        {
            p1[i] = new int[nb + 1];
            p2[i] = new int[nb + 1];
            pe[i] = new int[nb + 1];
            pf[i] = new int[nb + 1];
        }
        for (int i = 0; i <= na; i++)
        {
            if (i != na)
            {
                d[i][nb] = -1 * (bog + (na - 1 - i) * beg);
                p1[i][nb] = na;
                p2[i][nb] = na;
            }
            e[i][nb] = -2000.0;
            f[i][nb] = -2000.0;
            pe[i][nb] = na;
            pf[i][nb] = na;
        }
        for (int i = 0; i <= nb; i++)
        {
            if (i != nb)
            {
                d[na][i] = -1 * (bog + (nb - 1 - i) * beg);
                p1[na][i] = nb;
                p2[na][i] = nb;
            }
            e[na][i] = -2000.0;
            f[na][i] = -2000.0;
            pe[na][i] = nb;
            pf[na][i] = nb;
        }
        for (int i = 0; i < na; i++)
            for (int j = 0; j < nb; j++)
                d[i][j] = equivalence[i][j];

        for (int i = na - 1; i >= 0; i--)
        {
            double gp1o = iog, gp1e = ieg;
            if (i == 0)
            {
                gp1o = bog;
                gp1e = beg;
            }
            for (int j = nb - 1; j >= 0; j--)
            {
                double gp2o = iog, gp2e = ieg;
                if (j == 0)
                {
                    gp2o = bog;
                    gp2e = beg;
                }
                double d1 = e[i + 1][j] - gp2e;
                double d2 = d[i + 1][j] - gp2o;
                if (d1 > d2)
                {
                    e[i][j] = d1;
                    pe[i][j] = pe[i + 1][j];
                }
                else
                {
                    e[i][j] = d2;
                    pe[i][j] = i + 1;
                }
                d1 = f[i][j + 1] - gp1e;
                d2 = d[i][j + 1] - gp1o;
                if (d1 > d2)
                {
                    f[i][j] = d1;
                    pf[i][j] = pf[i][j + 1];
                }
                else
                {
                    f[i][j] = d2;
                    pf[i][j] = j + 1;
                }
                double mx;
                if (e[i][j] > f[i][j])
                {
                    mx = e[i][j];
                    p1[i][j] = pe[i][j];
                    p2[i][j] = j;
                }
                else
                {
                    mx = f[i][j];
                    p1[i][j] = i;
                    p2[i][j] = pf[i][j];
                }
                d1 = d[i][j] + d[i + 1][j + 1];
                if (d1 >= mx)
                {
                    d[i][j] = d1;
                    p1[i][j] = i + 1;
                    p2[i][j] = j + 1;
                }
                else
                {
                    d[i][j] = mx;
                }
            }
        }

        var dal0 = new List<int>();
        var dal1 = new List<int>();
        void Put(int a, int b)
        {
            if (dal0.Count >= AlignmentBufferLength)
                throw new InvalidOperationException("dash_client panics: index out of range [30000] with length 30000 (the alignment of two template chains is longer than the buffer of the program).");
            dal0.Add(a);
            dal1.Add(b);
        }
        int ii = 0, jj = 0;
        while (ii < na && jj < nb)
        {
            if (ii == p1[ii][jj] && jj != p2[ii][jj])
            {
                for (int k = jj; k < p2[ii][jj]; k++)
                    Put(-10, k);
            }
            else if (ii != p1[ii][jj] && jj == p2[ii][jj])
            {
                for (int k = ii; k < p1[ii][jj]; k++)
                    Put(k, -10);
            }
            else if (p1[ii][jj] == ii + 1 && p2[ii][jj] == jj + 1)
            {
                Put(ii, jj);
            }
            int l = ii;
            ii = p1[ii][jj];
            jj = p2[l][jj];
        }
        if (ii == na && jj < nb)
        {
            for (int k = jj; k < nb; k++)
                Put(-10, k);
        }
        else if (ii < na && jj == nb)
        {
            for (int k = ii; k < na; k++)
                Put(k, -10);
        }

        var map12 = new List<double[]>(dal0.Count);
        for (int j = 0; j < dal0.Count; j++)
        {
            int k1 = dal0[j], k2 = dal1[j];
            if (k1 >= 0 && k2 >= 0)
                map12.Add([k1, k2, equivalence[k1][k2]]);
            else if (k1 >= 0)
                map12.Add([k1, -1, -1]);
            else if (k2 >= 0)
                map12.Add([-1, k2, -1]);
        }
        return map12;
    }

    private static double[][] Matrix(int a, int b)
    {
        var m = new double[a][];
        for (int i = 0; i < a; i++)
            m[i] = new double[b];
        return m;
    }
}
