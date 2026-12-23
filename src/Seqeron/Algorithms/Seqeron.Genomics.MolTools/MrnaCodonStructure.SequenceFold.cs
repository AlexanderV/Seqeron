using System.Numerics;
using System.Runtime.CompilerServices;
using E = Seqeron.Genomics.MolTools.MrnaDanglefreeEnergy;

namespace Seqeron.Genomics.MolTools;

/// <summary>
/// Dangle-free Zuker minimum-free-energy fold of ONE fixed RNA sequence in integer centi-kcal/mol (exact arithmetic: every
/// Turner 2004 term is a multiple of 0.01), using the same energy tables as the lattice folder
/// (<see cref="MrnaDanglefreeEnergy"/>). It is the lattice recursion of <see cref="MrnaLatticeFolder"/> specialised to a single path
/// (one node per boundary) and is what <see cref="MrnaCodonStructure.CalculateMfeNoDangles"/> runs: the recursion is identical
/// (V = hairpin / stack-bulge-interior (n1 + n2 &lt;= 30) / multiloop, WM = multiloop segment, W = exterior), only the data layout is flat.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
internal static class MrnaSequenceFold
{
    /// <summary>Longest sequence (nt) folded: three n x n int tables (12 n^2 bytes, 432 MB at 6000).</summary>
    internal const int MaxLength = 6000;

    private const int Inf = 1 << 28;
    private const int MinSpan = 5;      // 3 hairpin bases + the pair
    private const int MaxLoop = E.MaxLoop;

    private static readonly int[] StackC = new int[49];
    private static readonly int[] BulgeC = new int[(MaxLoop + 1) * 49];
    private static readonly int AuC = ToCenti(E.TerminalAu);
    private static readonly int MlClosingC = ToCenti(E.MlClosing + E.MlIntern);
    private static readonly int MlInternC = ToCenti(E.MlIntern);

    static MrnaSequenceFold()
    {
        for (int t1 = 1; t1 <= 6; t1++)
            for (int t2 = 1; t2 <= 6; t2++)
            {
                StackC[t1 * 7 + t2] = ToCenti(E.Stack(t1, t2));
                for (int s = 1; s <= MaxLoop; s++) BulgeC[s * 49 + t1 * 7 + t2] = ToCenti(E.Bulge(s, t1, t2));
            }
    }

    private static int ToCenti(double kcal) => (int)Math.Round(kcal * 100.0);

    /// <summary>Minimum free energy of the sequence (letter codes 0..3 = A C G U) in centi-kcal/mol.</summary>
    internal static int MinEnergyCenti(byte[] s, CancellationToken ct)
    {
        int n = s.Length;
        System.Diagnostics.Debug.Assert(n <= MaxLength, "the public entry point guards the length");
        if (n < MinSpan) return 0;

        var v = new int[n * n];
        var wm = new int[n * n];
        var wmT = new int[n * n];
        Array.Fill(v, Inf);
        Array.Fill(wm, Inf);
        Array.Fill(wmT, Inf);

        bool parallel = n >= 300;
        var po = new ParallelOptions { CancellationToken = ct, MaxDegreeOfParallelism = Math.Max(1, Environment.ProcessorCount) };
        for (int span = MinSpan; span <= n; span++)
        {
            ct.ThrowIfCancellationRequested();
            int count = n - span + 1;
            int sp = span;
            if (parallel && count >= 64)
                Parallel.For(0, count, po, i => Cell(v, wm, wmT, s, n, i, i + sp - 1));
            else
                for (int i = 0; i < count; i++) Cell(v, wm, wmT, s, n, i, i + span - 1);
        }

        var w = new int[n + 1];
        for (int k = 1; k <= n; k++)
        {
            int best = w[k - 1];
            for (int i = 0; i + MinSpan - 1 <= k - 1; i++)
            {
                int vv = v[i * n + k - 1];
                if (vv >= Inf) continue;
                int t = E.PairTable[s[i] * 4 + s[k - 1]];
                int cand = w[i] + vv + (E.IsAuGu(t) ? AuC : 0);
                if (cand < best) best = cand;
            }
            w[k] = best;
        }
        return w[n];
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static void Cell(int[] v, int[] wm, int[] wmT, byte[] s, int n, int i, int j)
    {
        int t1 = E.PairTable[s[i] * 4 + s[j]];
        int vBest = Inf;
        if (t1 != 0) vBest = PairValue(v, wm, wmT, s, n, i, j, t1);
        v[i * n + j] = vBest;

        int best = Inf;
        if (vBest < Inf)
        {
            best = vBest + MlInternC;
            if (E.IsAuGu(t1)) best += AuC;
        }
        if (j - i >= MinSpan)
        {
            int a = wm[(i + 1) * n + j], b = wm[i * n + j - 1];
            if (a < best) best = a;
            if (b < best) best = b;
        }
        int cnt = j - i - 2 * MinSpan + 2; // k = i + 4 .. j - 5
        if (cnt > 0)
        {
            int split = SplitMin(wm.AsSpan(i * n + i + MinSpan - 1, cnt), wmT.AsSpan(j * n + i + MinSpan, cnt));
            if (split < best) best = split;
        }
        wm[i * n + j] = best;
        wmT[j * n + i] = best;
    }

    // V(i, j) for a canonical pair of type t1.
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static int PairValue(int[] v, int[] wm, int[] wmT, byte[] s, int n, int i, int j, int t1)
    {
        int m = j - i - 1;
        int best;

        // hairpin
        if (m == 3 || m == 4 || m == 6)
        {
            Span<int> loop = stackalloc int[6];
            for (int k = 0; k < m; k++) loop[k] = s[i + 1 + k];
            best = ToCenti(E.HairpinSmallLoop(s[i], loop[..m], s[j]));
        }
        else
        {
            best = ToCenti(E.HairpinGeneric(t1, s[i + 1], s[j - 1], m));
        }

        // stack, bulge and interior loops
        int f = s[i + 1], l = s[j - 1];
        for (int n1 = 0; n1 <= MaxLoop; n1++)
        {
            int p = i + 1 + n1;
            if (p > j - MinSpan) break;
            int g = s[p - 1];
            int rowP = p * n;
            for (int n2 = 0; n1 + n2 <= MaxLoop; n2++)
            {
                int q = j - 1 - n2;
                if (q - p < MinSpan - 1) break;
                int vin = v[rowP + q];
                if (vin >= Inf) continue;
                int tf2 = E.PairTable[s[p] * 4 + s[q]];
                int e;
                if (n1 == 0 && n2 == 0)
                    e = StackC[t1 * 7 + tf2];
                else if (n1 == 0 || n2 == 0)
                    e = BulgeC[(n1 + n2) * 49 + t1 * 7 + tf2];
                else
                    e = ToCenti(E.Interior(n1, n2, t1, E.Reverse(tf2), f, g, s[q + 1], l));
                int total = vin + e;
                if (total < best) best = total;
            }
        }

        // multiloop closed by (i, j): WM(i+1, k) + WM(k+1, j-1), k = i + 5 .. j - 6
        int cnt = j - i - 2 * MinSpan;
        if (cnt > 0)
        {
            int u = i + 1, w = j - 1;
            int split = SplitMin(wm.AsSpan(u * n + u + MinSpan - 1, cnt), wmT.AsSpan(w * n + u + MinSpan, cnt));
            if (split < Inf)
            {
                int total = split + MlClosingC + (E.IsAuGu(t1) ? AuC : 0);
                if (total < best) best = total;
            }
        }
        return best;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static int SplitMin(ReadOnlySpan<int> l, ReadOnlySpan<int> r)
    {
        int n = l.Length, i = 0;
        int best = Inf;
        if (Vector.IsHardwareAccelerated && n >= Vector<int>.Count * 2)
        {
            int w = Vector<int>.Count;
            var acc = new Vector<int>(Inf);
            for (; i <= n - w; i += w)
                acc = Vector.Min(acc, new Vector<int>(l.Slice(i, w)) + new Vector<int>(r.Slice(i, w)));
            for (int q = 0; q < w; q++) best = Math.Min(best, acc[q]);
        }
        for (; i < n; i++)
        {
            int sum = l[i] + r[i];
            if (sum < best) best = sum;
        }
        return best;
    }
}
