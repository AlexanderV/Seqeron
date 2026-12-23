using System.Runtime.CompilerServices;
using E = Seqeron.Genomics.MolTools.MrnaDanglefreeEnergy;

namespace Seqeron.Genomics.MolTools;

/// <summary>Receives the candidate values of one dynamic-programming cell (minimum search or traceback match).</summary>
internal interface IFoldSink
{
    /// <summary>Offers a candidate; returns true to stop the enumeration (traceback found its option).</summary>
    bool Offer(double value, int kind, int p1, int p2, int p3, int p4, int p5, int p6);
}

internal struct MinFoldSink : IFoldSink
{
    internal double Best;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Offer(double value, int kind, int p1, int p2, int p3, int p4, int p5, int p6)
    {
        if (value < Best) Best = value;
        return false;
    }
}

internal struct MatchFoldSink : IFoldSink
{
    internal double Target;
    internal bool Found;
    internal int Kind, P1, P2, P3, P4, P5, P6;
    internal int[]? Path;

    public bool Offer(double value, int kind, int p1, int p2, int p3, int p4, int p5, int p6)
    {
        if (Math.Abs(value - Target) > 1e-9) return false;
        Found = true;
        Kind = kind;
        P1 = p1; P2 = p2; P3 = p3; P4 = p4; P5 = p5; P6 = p6;
        if (kind == 4) Path = (int[])MrnaLatticeFolder.PathScratch.Clone();
        return true;
    }
}

/// <summary>
/// Exact Zuker-style minimum-free-energy folding over a <see cref="MrnaCodingLattice"/> ("lattice parsing", Zhang et al. 2023 Methods
/// "SCFG, lattice parsing and intersection"): the minimum over every path of the lattice and every pseudoknot-free structure of the
/// dangle-free Turner 2004 energy plus the path weights (the objective MFE - lambda sum ln w, eq. 5). Optional beam pruning keeps the
/// best b items per right end (Supplementary Fig. 3-4, after LinearFold). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// Items: V(i,j)(a,b) = i and j pair, a / b the lattice edges (hence nucleotides) at i and j; WM(u,v)(qs,qe) = multiloop segment of
/// positions u..v with at least one branch between node qs of boundary u and node qe of boundary v+1; W(k)(q) = exterior prefix of the
/// positions 0..k-1 ending at node q. The energy needs only the letters next to a loop, which the lattice supplies per edge; the path
/// between them is priced by <see cref="MrnaCodingLattice.FreeCost"/>.
/// </remarks>
internal sealed class MrnaLatticeFolder
{
    private const double Inf = MrnaCodingLattice.Inf;
    private const double InfHalf = Inf / 2;
    private const int MaxLoop = E.MaxLoop;
    private const int MinSpan = 5; // 3 hairpin bases + the pair

    private readonly MrnaCodingLattice _lat;
    private readonly int _n;
    private readonly int[] _pre;     // edge prefix (positions)
    private readonly int[] _npre;    // node prefix (boundaries)
    private readonly double[][] _v;
    private readonly double[][] _wm;
    private readonly double[][] _w;
    private readonly int[] _vspan;
    private readonly int[] _wspan;
    private readonly int _beam;      // 0 = exact
    private readonly bool[][]? _wmDead;
    private readonly double[][]? _wmT;
    private readonly CancellationToken _ct;
    private readonly double _auPen = E.TerminalAu;
    private readonly double _mlc;    // closing constant incl. one branch constant
    private readonly double _mli;

    [ThreadStatic] private static Scratch? t_scratch;

    internal static int[] PathScratch => Sc.Path;

    private static Scratch Sc => t_scratch ??= new Scratch();

    private sealed class Scratch
    {
        internal readonly int[] Path = new int[8];
        internal readonly int[] Loop = new int[8];
        internal readonly byte[] LCount = new byte[(MaxLoop + 1) * 6];
        internal readonly byte[] RCount = new byte[(MaxLoop + 1) * 6];
        internal readonly byte[] LIdx = new byte[(MaxLoop + 1) * 6 * 16];
        internal readonly byte[] RIdx = new byte[(MaxLoop + 1) * 6 * 16];
        internal readonly double[] LCost = new double[(MaxLoop + 1) * 6 * 16];
        internal readonly double[] RCost = new double[(MaxLoop + 1) * 6 * 16];
        internal readonly double[] LMin = new double[(MaxLoop + 1) * 6];
        internal readonly double[] RMin = new double[(MaxLoop + 1) * 6];
        internal readonly double[] Tmp = new double[16];
    }

    internal MrnaLatticeFolder(MrnaCodingLattice lattice, int beamSize, CancellationToken cancellationToken)
    {
        _lat = lattice;
        _n = lattice.Length;
        _beam = beamSize;
        _ct = cancellationToken;
        _mlc = E.MlClosing + E.MlIntern;
        _mli = E.MlIntern;
        int n = _n;

        _pre = lattice.EdgeStart;
        _npre = new int[n + 2];
        for (int k = 0; k <= n; k++) _npre[k + 1] = _npre[k] + lattice.NodeCount[k];

        _v = new double[n][];
        _vspan = new int[n];
        _wm = new double[n][];
        _wspan = new int[n];
        for (int i = 0; i < n; i++)
        {
            _vspan[i] = _pre[n] - _pre[i];
            _v[i] = new double[lattice.EdgeCount(i) * _vspan[i]];
            Array.Fill(_v[i], Inf);
            _wspan[i] = _npre[n + 1] - _npre[i + 1];
            _wm[i] = new double[lattice.NodeCount[i] * _wspan[i]];
            Array.Fill(_wm[i], Inf);
        }
        _w = new double[n + 1][];
        for (int k = 0; k <= n; k++) _w[k] = new double[lattice.NodeCount[k]];
        if (beamSize == 0)
        {
            // Transposed copy of WM keyed by (end boundary v, end node qe, start node): the right operand of a split then scans contiguously.
            _wmT = new double[n][];
            for (int v = 0; v < n; v++)
            {
                _wmT[v] = new double[lattice.NodeCount[v + 1] * _npre[v + 1]];
                Array.Fill(_wmT[v], Inf);
            }
        }
        if (beamSize > 0)
        {
            _wmDead = new bool[n][];
            for (int i = 0; i < n; i++) _wmDead[i] = new bool[n - i];
        }
    }

    /// <summary>Estimated bytes of the dense tables for a lattice (used by the length guard).</summary>
    internal static long EstimateBytes(MrnaCodingLattice lattice)
    {
        int n = lattice.Length;
        long totalEdges = lattice.EdgeStart[n];
        long totalNodes = 0;
        for (int k = 0; k <= n; k++) totalNodes += lattice.NodeCount[k];
        return (totalEdges * totalEdges + totalNodes * totalNodes) * sizeof(double) / 2 + (long)n * n;
    }

    // ------------------------------------------------------------------ storage access

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private int VIdx(int i, int j, int a, int b) => a * _vspan[i] + (_pre[j] - _pre[i]) + b;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private double Vget(int i, int j, int a, int b) => _v[i][a * _vspan[i] + (_pre[j] - _pre[i]) + b];

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private int WIdx(int u, int v, int qs, int qe) => qs * _wspan[u] + (_npre[v + 1] - _npre[u + 1]) + qe;

    // WM read by a cell of column curJ; in beam mode a cell of an earlier column that was pruned reads as infinite.
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private double Wmget(int u, int v, int qs, int qe, int curJ)
    {
        if (_wmDead is not null && v < curJ && _wmDead[u][v - u]) return Inf;
        return _wm[u][qs * _wspan[u] + (_npre[v + 1] - _npre[u + 1]) + qe];
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private double PathCost(int k1, int e1, int k2, int e2)
    {
        var lat = _lat;
        if (k1 == k2) return e1 == e2 ? lat.Weight[lat.EdgeStart[k1] + e1] : Inf;
        int g1 = lat.EdgeStart[k1] + e1, g2 = lat.EdgeStart[k2] + e2;
        double fc = lat.FreeCost(k1 + 1, lat.To[g1], k2, lat.From[g2]);
        if (fc >= InfHalf) return Inf;
        return lat.Weight[g1] + fc + lat.Weight[g2];
    }

    // ------------------------------------------------------------------ fill

    /// <summary>Fills every table and returns W(n)(0), the minimum of energy plus weights.</summary>
    internal double Fill()
    {
        int n = _n;
        _w[0][0] = 0.0;
        if (n < MinSpan)
        {
            for (int k = 1; k <= n; k++) ComputeW(k);
            return _w[n][0];
        }

        if (_beam == 0)
        {
            bool parallel = n >= 120;
            var po = new ParallelOptions { CancellationToken = _ct, MaxDegreeOfParallelism = Math.Max(1, Environment.ProcessorCount) };
            for (int span = MinSpan; span <= n; span++)
            {
                _ct.ThrowIfCancellationRequested();
                int count = n - span + 1;
                int sp = span;
                if (parallel && count >= 16)
                    Parallel.For(0, count, po, i => ComputeCell(i, i + sp - 1));
                else
                    for (int i = 0; i < count; i++) ComputeCell(i, i + span - 1);
            }
            for (int k = 1; k <= n; k++) ComputeW(k);
        }
        else
        {
            var po = new ParallelOptions { CancellationToken = _ct, MaxDegreeOfParallelism = Math.Max(1, Environment.ProcessorCount) };
            for (int j = 0; j < n; j++)
            {
                _ct.ThrowIfCancellationRequested();
                int jj = j;
                int maxI = j - MinSpan + 1;
                if (maxI >= 0)
                {
                    if (n >= 120 && maxI >= 32)
                        Parallel.For(0, maxI + 1, po, i => ComputeV(i, jj));
                    else
                        for (int i = 0; i <= maxI; i++) ComputeV(i, j);
                    PruneV(j);
                    for (int i = maxI; i >= 0; i--) ComputeWm(i, j);
                    PruneWm(j);
                }
                ComputeW(j + 1);
            }
        }
        return _w[n][0];
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeCell(int i, int j)
    {
        ComputeV(i, j);
        ComputeWm(i, j);
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeV(int i, int j)
    {
        var lat = _lat;
        int ea = lat.EdgeCount(i), eb = lat.EdgeCount(j);
        double[] row = _v[i];
        for (int a = 0; a < ea; a++)
        {
            int ga = lat.EdgeStart[i] + a;
            for (int b = 0; b < eb; b++)
            {
                int gb = lat.EdgeStart[j] + b;
                if (E.PairTable[lat.Label[ga] * 4 + lat.Label[gb]] == 0) continue;
                var sink = new MinFoldSink { Best = Inf };
                EvalV(i, j, a, b, ref sink);
                row[VIdx(i, j, a, b)] = sink.Best >= InfHalf ? Inf : sink.Best + lat.Weight[ga] + lat.Weight[gb];
            }
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void ComputeWm(int i, int j)
    {
        var lat = _lat;
        int nq = lat.NodeCount[i], ne = lat.NodeCount[j + 1];
        for (int qs = 0; qs < nq; qs++)
            for (int qe = 0; qe < ne; qe++)
            {
                var sink = new MinFoldSink { Best = Inf };
                EvalWm(i, j, qs, qe, j, ref sink);
                double value = sink.Best >= InfHalf ? Inf : sink.Best;
                _wm[i][WIdx(i, j, qs, qe)] = value;
                if (_wmT is not null) _wmT[j][qe * _npre[j + 1] + _npre[i] + qs] = value;
            }
    }

    private void ComputeW(int k)
    {
        var lat = _lat;
        int nodes = lat.NodeCount[k];
        for (int q = 0; q < nodes; q++)
        {
            var sink = new MinFoldSink { Best = Inf };
            EvalW(k, q, ref sink);
            _w[k][q] = sink.Best;
        }
    }

    // W(k)(q): the last position k-1 is unpaired, or it closes a stem (i, k-1).
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void EvalW<TSink>(int k, int q, ref TSink sink) where TSink : struct, IFoldSink
    {
        var lat = _lat;
        int j = k - 1;
        int esj = lat.EdgeStart[j], cj = lat.EdgeCount(j);
        for (int e = 0; e < cj; e++)
        {
            int g = esj + e;
            if (lat.To[g] != q) continue;
            double prev = _w[j][lat.From[g]];
            if (prev >= InfHalf) continue;
            if (sink.Offer(prev + lat.Weight[g], 1, e, 0, 0, 0, 0, 0)) return;
        }
        for (int i = 0; i + MinSpan - 1 <= j; i++)
        {
            int esi = lat.EdgeStart[i], ci = lat.EdgeCount(i);
            for (int a = 0; a < ci; a++)
            {
                int ga = esi + a;
                double prev = _w[i][lat.From[ga]];
                if (prev >= InfHalf) continue;
                for (int b = 0; b < cj; b++)
                {
                    int gb = esj + b;
                    if (lat.To[gb] != q) continue;
                    double v = Vget(i, j, a, b);
                    if (v >= InfHalf) continue;
                    int t = E.PairTable[lat.Label[ga] * 4 + lat.Label[gb]];
                    double val = prev + v + (E.IsAuGu(t) ? _auPen : 0.0);
                    if (sink.Offer(val, 2, i, a, b, 0, 0, 0)) return;
                }
            }
        }
    }

    // ------------------------------------------------------------------ V(i,j)(a,b) options (without the weights of a and b)

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void EvalV<TSink>(int i, int j, int a, int b, ref TSink sink) where TSink : struct, IFoldSink
    {
        var lat = _lat;
        var sc = Sc;
        int ga = lat.EdgeStart[i] + a, gb = lat.EdgeStart[j] + b;
        int la = lat.Label[ga], lb = lat.Label[gb];
        int t1 = E.PairTable[la * 4 + lb];
        int toA = lat.To[ga], fromB = lat.From[gb];
        int m = j - i - 1;

        // (1) hairpin loop
        if (m == 3 || m == 4 || m == 6)
        {
            if (EnumSmallHairpin(i + 1, toA, j, fromB, 0.0, 0, la, lb, m, ref sink)) return;
        }
        else
        {
            int esF = lat.EdgeStart[i + 1], cF = lat.EdgeCount(i + 1);
            int esL = lat.EdgeStart[j - 1], cL = lat.EdgeCount(j - 1);
            for (int f = 0; f < cF; f++)
            {
                if (lat.From[esF + f] != toA) continue;
                for (int l = 0; l < cL; l++)
                {
                    if (lat.To[esL + l] != fromB) continue;
                    double pc = PathCost(i + 1, f, j - 1, l);
                    if (pc >= InfHalf) continue;
                    double e = E.HairpinGeneric(t1, lat.Label[esF + f], lat.Label[esL + l], m) + pc;
                    if (sink.Offer(e, 1, f, l, 0, 0, 0, 0)) return;
                }
            }
        }

        // (2) stack, bulge and interior loops
        int maxN1 = Math.Min(MaxLoop, j - i - 1 - MinSpan);
        if (maxN1 >= 0)
        {
            BuildLeft(i, a, toA, maxN1, sc);
            BuildRight(j, b, fromB, Math.Min(MaxLoop, j - i - 1 - MinSpan), sc);
            for (int n1 = 0; n1 <= maxN1; n1++)
            {
                int p = i + 1 + n1;
                int ep = lat.EdgeCount(p), esp = lat.EdgeStart[p];
                for (int n2 = 0; n1 + n2 <= MaxLoop; n2++)
                {
                    int q = j - 1 - n2;
                    if (q - p < MinSpan - 1) break;
                    int eq = lat.EdgeCount(q), esq = lat.EdgeStart[q];
                    for (int c = 0; c < ep; c++)
                    {
                        int li = n1 * 6 + c;
                        if (sc.LCount[li] == 0) continue;
                        int lc = lat.Label[esp + c];
                        for (int d = 0; d < eq; d++)
                        {
                            int ri = n2 * 6 + d;
                            if (sc.RCount[ri] == 0) continue;
                            int tf2 = E.PairTable[lc * 4 + lat.Label[esq + d]];
                            if (tf2 == 0) continue;
                            double vin = Vget(p, q, c, d);
                            if (vin >= InfHalf) continue;
                            if (n1 == 0 || n2 == 0)
                            {
                                double eloop = n1 == 0 && n2 == 0 ? E.Stack(t1, tf2) : E.Bulge(n1 + n2, t1, tf2);
                                if (sink.Offer(vin + eloop + sc.LMin[li] + sc.RMin[ri], 2, n1, n2, c, d, -1, -1)) return;
                            }
                            else
                            {
                                int t2 = E.Reverse(tf2);
                                int lcnt = sc.LCount[li], rcnt = sc.RCount[ri];
                                for (int x = 0; x < lcnt; x++)
                                {
                                    int fg = sc.LIdx[li * 16 + x];
                                    double cl = sc.LCost[li * 16 + x];
                                    for (int y = 0; y < rcnt; y++)
                                    {
                                        int hl = sc.RIdx[ri * 16 + y];
                                        double e = E.Interior(n1, n2, t1, t2, fg >> 2, fg & 3, hl >> 2, hl & 3);
                                        if (sink.Offer(vin + e + cl + sc.RCost[ri * 16 + y], 2, n1, n2, c, d, fg, hl)) return;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        // (3) multiloop closed by (i,j): at least two branches
        double closing = _mlc + (E.IsAuGu(t1) ? _auPen : 0.0);
        int u = i + 1, v = j - 1;
        if (_wmT is not null && typeof(TSink) == typeof(MinFoldSink))
        {
            int gLo = _npre[u + MinSpan], gHi = _npre[v - MinSpan + 2];
            if (gLo < gHi)
            {
                var l = _wm[u].AsSpan(toA * _wspan[u] - _npre[u + 1] + gLo, gHi - gLo);
                var r = _wmT[v].AsSpan(fromB * _npre[v + 1] + gLo, gHi - gLo);
                double best = SplitMin(l, r);
                if (best < InfHalf) sink.Offer(closing + best, 3, 0, 0, 0, 0, 0, 0);
            }
            return;
        }

        for (int k = u + MinSpan - 1; k <= v - MinSpan; k++)
        {
            int nx = lat.NodeCount[k + 1];
            for (int x = 0; x < nx; x++)
            {
                double left = Wmget(u, k, toA, x, j);
                if (left >= InfHalf) continue;
                double right = Wmget(k + 1, v, x, fromB, j);
                if (right >= InfHalf) continue;
                if (sink.Offer(closing + left + right, 3, k, x, 0, 0, 0, 0)) return;
            }
        }
    }

    // Left stretch options for every (n1, c): minimum cost per (first letter, last letter) of the unpaired bases i+1..p-1.
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void BuildLeft(int i, int a, int toA, int maxN1, Scratch sc)
    {
        var lat = _lat;
        double[] tmp = sc.Tmp;
        for (int n1 = 0; n1 <= maxN1; n1++)
        {
            int p = i + 1 + n1;
            int cp = lat.EdgeCount(p), esp = lat.EdgeStart[p];
            for (int c = 0; c < cp; c++)
            {
                int idx = n1 * 6 + c;
                int fromC = lat.From[esp + c];
                sc.LCount[idx] = 0;
                sc.LMin[idx] = Inf;
                if (n1 == 0)
                {
                    if (fromC == toA)
                    {
                        sc.LCount[idx] = 1;
                        sc.LIdx[idx * 16] = 0;
                        sc.LCost[idx * 16] = 0.0;
                        sc.LMin[idx] = 0.0;
                    }
                    continue;
                }
                Array.Fill(tmp, Inf);
                int esF = lat.EdgeStart[i + 1], cF = lat.EdgeCount(i + 1);
                int esG = lat.EdgeStart[p - 1], cG = lat.EdgeCount(p - 1);
                for (int f = 0; f < cF; f++)
                {
                    if (lat.From[esF + f] != toA) continue;
                    if (n1 == 1)
                    {
                        if (lat.To[esF + f] != fromC) continue;
                        int lf = lat.Label[esF + f];
                        double wf = lat.Weight[esF + f];
                        if (wf < tmp[lf * 4 + lf]) tmp[lf * 4 + lf] = wf;
                        continue;
                    }
                    for (int g = 0; g < cG; g++)
                    {
                        if (lat.To[esG + g] != fromC) continue;
                        double pc = PathCost(i + 1, f, p - 1, g);
                        if (pc >= InfHalf) continue;
                        int key = lat.Label[esF + f] * 4 + lat.Label[esG + g];
                        if (pc < tmp[key]) tmp[key] = pc;
                    }
                }
                CompressOptions(tmp, idx, sc.LCount, sc.LIdx, sc.LCost, sc.LMin);
            }
        }
    }

    // Right stretch options for every (n2, d): the unpaired bases q+1..j-1, key = first letter * 4 + last letter.
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void BuildRight(int j, int b, int fromB, int maxN1, Scratch sc)
    {
        var lat = _lat;
        double[] tmp = sc.Tmp;
        int maxN2 = MaxLoop;
        for (int n2 = 0; n2 <= maxN2; n2++)
        {
            int q = j - 1 - n2;
            if (q < 0) { sc.RCount.AsSpan(n2 * 6, 6).Clear(); continue; }
            int cq = lat.EdgeCount(q), esq = lat.EdgeStart[q];
            for (int d = 0; d < cq; d++)
            {
                int idx = n2 * 6 + d;
                int toD = lat.To[esq + d];
                sc.RCount[idx] = 0;
                sc.RMin[idx] = Inf;
                if (n2 == 0)
                {
                    if (toD == fromB)
                    {
                        sc.RCount[idx] = 1;
                        sc.RIdx[idx * 16] = 0;
                        sc.RCost[idx * 16] = 0.0;
                        sc.RMin[idx] = 0.0;
                    }
                    continue;
                }
                Array.Fill(tmp, Inf);
                int esH = lat.EdgeStart[q + 1], cH = lat.EdgeCount(q + 1);
                int esL = lat.EdgeStart[j - 1], cL = lat.EdgeCount(j - 1);
                for (int h = 0; h < cH; h++)
                {
                    if (lat.From[esH + h] != toD) continue;
                    if (n2 == 1)
                    {
                        if (lat.To[esH + h] != fromB) continue;
                        int lh = lat.Label[esH + h];
                        double wh = lat.Weight[esH + h];
                        if (wh < tmp[lh * 4 + lh]) tmp[lh * 4 + lh] = wh;
                        continue;
                    }
                    for (int l = 0; l < cL; l++)
                    {
                        if (lat.To[esL + l] != fromB) continue;
                        double pc = PathCost(q + 1, h, j - 1, l);
                        if (pc >= InfHalf) continue;
                        int key = lat.Label[esH + h] * 4 + lat.Label[esL + l];
                        if (pc < tmp[key]) tmp[key] = pc;
                    }
                }
                CompressOptions(tmp, idx, sc.RCount, sc.RIdx, sc.RCost, sc.RMin);
            }
        }
    }

    private static void CompressOptions(double[] tmp, int idx, byte[] count, byte[] keys, double[] costs, double[] min)
    {
        int cnt = 0;
        double mn = Inf;
        for (int key = 0; key < 16; key++)
        {
            if (tmp[key] >= InfHalf) continue;
            keys[idx * 16 + cnt] = (byte)key;
            costs[idx * 16 + cnt] = tmp[key];
            cnt++;
            if (tmp[key] < mn) mn = tmp[key];
        }
        count[idx] = (byte)cnt;
        min[idx] = mn;
    }

    // Hairpins of 3, 4 or 6 unpaired bases: the energy depends on every loop base, so every path of the lattice is enumerated.
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private bool EnumSmallHairpin<TSink>(int pos, int node, int endPos, int endNode, double w, int depth, int la, int lb, int m, ref TSink sink)
        where TSink : struct, IFoldSink
    {
        var lat = _lat;
        var sc = Sc;
        if (pos == endPos)
        {
            if (node != endNode) return false;
            double e = E.HairpinSmallLoop(la, sc.Loop.AsSpan(0, m), lb);
            return sink.Offer(e + w, 4, 0, 0, 0, 0, 0, 0);
        }
        int es = lat.EdgeStart[pos], cnt = lat.EdgeCount(pos);
        for (int e = 0; e < cnt; e++)
        {
            int g = es + e;
            if (lat.From[g] != node) continue;
            sc.Loop[depth] = lat.Label[g];
            sc.Path[depth] = e;
            if (EnumSmallHairpin(pos + 1, lat.To[g], endPos, endNode, w + lat.Weight[g], depth + 1, la, lb, m, ref sink)) return true;
        }
        return false;
    }

    // ------------------------------------------------------------------ WM(u,v)(qs,qe) options

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private void EvalWm<TSink>(int u, int v, int qs, int qe, int curJ, ref TSink sink) where TSink : struct, IFoldSink
    {
        var lat = _lat;
        int esU = lat.EdgeStart[u], cU = lat.EdgeCount(u);
        int esV = lat.EdgeStart[v], cV = lat.EdgeCount(v);

        // (1) one branch spanning u..v
        for (int a = 0; a < cU; a++)
        {
            if (lat.From[esU + a] != qs) continue;
            for (int b = 0; b < cV; b++)
            {
                if (lat.To[esV + b] != qe) continue;
                double vv = Vget(u, v, a, b);
                if (vv >= InfHalf) continue;
                int t = E.PairTable[lat.Label[esU + a] * 4 + lat.Label[esV + b]];
                if (sink.Offer(vv + _mli + (E.IsAuGu(t) ? _auPen : 0.0), 1, a, b, 0, 0, 0, 0)) return;
            }
        }

        // (2) the first position is unpaired
        if (v - u >= MinSpan)
            for (int a = 0; a < cU; a++)
            {
                int g = esU + a;
                if (lat.From[g] != qs) continue;
                double rest = Wmget(u + 1, v, lat.To[g], qe, curJ);
                if (rest >= InfHalf) continue;
                if (sink.Offer(rest + lat.Weight[g], 2, a, 0, 0, 0, 0, 0)) return;
            }

        // (3) the last position is unpaired
        if (v - u >= MinSpan)
            for (int b = 0; b < cV; b++)
            {
                int g = esV + b;
                if (lat.To[g] != qe) continue;
                double rest = Wmget(u, v - 1, qs, lat.From[g], curJ);
                if (rest >= InfHalf) continue;
                if (sink.Offer(rest + lat.Weight[g], 3, b, 0, 0, 0, 0, 0)) return;
            }

        // (4) two parts, each with at least one branch
        if (_wmT is not null && typeof(TSink) == typeof(MinFoldSink))
        {
            int gLo = _npre[u + MinSpan], gHi = _npre[v - MinSpan + 2];
            if (gLo < gHi)
            {
                var l = _wm[u].AsSpan(qs * _wspan[u] - _npre[u + 1] + gLo, gHi - gLo);
                var r = _wmT[v].AsSpan(qe * _npre[v + 1] + gLo, gHi - gLo);
                double best = SplitMin(l, r);
                if (best < InfHalf) sink.Offer(best, 4, 0, 0, 0, 0, 0, 0);
            }
            return;
        }

        for (int k = u + MinSpan - 1; k <= v - MinSpan; k++)
        {
            int nx = lat.NodeCount[k + 1];
            for (int x = 0; x < nx; x++)
            {
                double left = Wmget(u, k, qs, x, curJ);
                if (left >= InfHalf) continue;
                double right = Wmget(k + 1, v, x, qe, curJ);
                if (right >= InfHalf) continue;
                if (sink.Offer(left + right, 4, k, x, 0, 0, 0, 0)) return;
            }
        }
    }

    // min over g of l[g] + r[g] (vectorised; infinite entries are 1e18 so sums stay finite)
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static double SplitMin(ReadOnlySpan<double> l, ReadOnlySpan<double> r)
    {
        int n = l.Length, i = 0;
        double best = Inf;
        if (System.Numerics.Vector.IsHardwareAccelerated && n >= System.Numerics.Vector<double>.Count * 2)
        {
            int w = System.Numerics.Vector<double>.Count;
            var acc = new System.Numerics.Vector<double>(Inf);
            for (; i <= n - w; i += w)
                acc = System.Numerics.Vector.Min(acc, new System.Numerics.Vector<double>(l.Slice(i, w)) + new System.Numerics.Vector<double>(r.Slice(i, w)));
            for (int q = 0; q < w; q++) best = Math.Min(best, acc[q]);
        }
        for (; i < n; i++)
        {
            double sum = l[i] + r[i];
            if (sum < best) best = sum;
        }
        return best;
    }

    // ------------------------------------------------------------------ beam pruning (Supplementary Fig. 3: prefix score + item score)

    private void PruneV(int j)
    {
        var lat = _lat;
        int maxI = j - MinSpan + 1;
        if (maxI + 1 <= _beam) return;
        var scores = new List<(double Score, int I)>();
        int ej = lat.EdgeCount(j);
        for (int i = 0; i <= maxI; i++)
        {
            double best = Inf;
            int ei = lat.EdgeCount(i);
            for (int a = 0; a < ei; a++)
            {
                double prefix = _w[i][lat.From[lat.EdgeStart[i] + a]];
                if (prefix >= InfHalf) continue;
                for (int b = 0; b < ej; b++)
                {
                    double vv = Vget(i, j, a, b);
                    if (vv < InfHalf && prefix + vv < best) best = prefix + vv;
                }
            }
            if (best < InfHalf) scores.Add((best, i));
        }
        if (scores.Count <= _beam)
            return;
        scores.Sort((x, y) => x.Score != y.Score ? x.Score.CompareTo(y.Score) : x.I.CompareTo(y.I));
        var keep = new bool[maxI + 1];
        for (int r = 0; r < _beam; r++) keep[scores[r].I] = true;
        for (int i = 0; i <= maxI; i++)
        {
            if (keep[i]) continue;
            int ei = lat.EdgeCount(i);
            for (int a = 0; a < ei; a++)
                for (int b = 0; b < ej; b++)
                    _v[i][VIdx(i, j, a, b)] = Inf;
        }
    }

    private void PruneWm(int j)
    {
        var lat = _lat;
        int maxI = j - MinSpan + 1;
        var scores = new List<(double Score, int I)>();
        for (int i = 0; i <= maxI; i++)
        {
            double best = Inf;
            int nq = lat.NodeCount[i], ne = lat.NodeCount[j + 1];
            for (int qs = 0; qs < nq; qs++)
            {
                double prefix = _w[i][qs];
                if (prefix >= InfHalf) continue;
                for (int qe = 0; qe < ne; qe++)
                {
                    double vv = _wm[i][WIdx(i, j, qs, qe)];
                    if (vv < InfHalf && prefix + vv < best) best = prefix + vv;
                }
            }
            if (best < InfHalf) scores.Add((best, i));
            else _wmDead![i][j - i] = true;
        }
        if (scores.Count <= _beam) return;
        scores.Sort((x, y) => x.Score != y.Score ? x.Score.CompareTo(y.Score) : x.I.CompareTo(y.I));
        for (int r = _beam; r < scores.Count; r++) _wmDead![scores[r].I][j - scores[r].I] = true;
    }

    // ------------------------------------------------------------------ traceback

    /// <summary>Result of a traceback: the chosen edge of every position and the base pairs.</summary>
    internal sealed record Trace(int[] Edges, List<(int I, int J)> Pairs);

    internal Trace TraceBack()
    {
        int n = _n;
        var edges = new int[n];
        Array.Fill(edges, -1);
        var pairs = new List<(int, int)>();
        var work = new Stack<(int Kind, int A, int B, int C, int D)>();

        // exterior: iterate from W(n)(0) down
        int k = n, q = 0;
        while (k > 0)
        {
            _ct.ThrowIfCancellationRequested();
            var ms = new MatchFoldSink { Target = _w[k][q] };
            EvalW(k, q, ref ms);
            if (!ms.Found) throw new InvalidOperationException("MRNA-CODON-STRUCT-001: exterior traceback found no matching option.");
            if (ms.Kind == 1)
            {
                edges[k - 1] = ms.P1;
                q = _lat.From[_lat.EdgeStart[k - 1] + ms.P1];
                k--;
            }
            else
            {
                int i = ms.P1, a = ms.P2, b = ms.P3;
                work.Push((0, i, k - 1, a, b));
                q = _lat.From[_lat.EdgeStart[i] + a];
                k = i;
            }
        }

        while (work.Count > 0)
        {
            _ct.ThrowIfCancellationRequested();
            var (kind, x1, x2, x3, x4) = work.Pop();
            if (kind == 0) TraceV(x1, x2, x3, x4, edges, pairs, work);
            else TraceWm(x1, x2, x3, x4, edges, work);
        }
        return new Trace(edges, pairs);
    }

    private void TraceV(int i, int j, int a, int b, int[] edges, List<(int, int)> pairs, Stack<(int Kind, int A, int B, int C, int D)> work)
    {
        var lat = _lat;
        int ga = lat.EdgeStart[i] + a, gb = lat.EdgeStart[j] + b;
        edges[i] = a;
        edges[j] = b;
        pairs.Add((i, j));
        int toA = lat.To[ga], fromB = lat.From[gb];
        var ms = new MatchFoldSink { Target = Vget(i, j, a, b) - lat.Weight[ga] - lat.Weight[gb] };
        EvalV(i, j, a, b, ref ms);
        if (!ms.Found) throw new InvalidOperationException("MRNA-CODON-STRUCT-001: pair traceback found no matching option.");
        switch (ms.Kind)
        {
            case 1: // general hairpin: first and last loop edge, free path between
            {
                int f = ms.P1, l = ms.P2;
                edges[i + 1] = f;
                edges[j - 1] = l;
                TraceFree(i + 2, lat.To[lat.EdgeStart[i + 1] + f], j - 1, lat.From[lat.EdgeStart[j - 1] + l], edges);
                break;
            }
            case 4: // small hairpin: explicit path
                for (int d = 0; d < j - i - 1; d++) edges[i + 1 + d] = ms.Path![d];
                break;
            case 2:
            {
                int n1 = ms.P1, n2 = ms.P2, c = ms.P3, d = ms.P4;
                int p = i + 1 + n1, q = j - 1 - n2;
                int fl = ms.P5 < 0 ? -1 : ms.P5 >> 2, gl = ms.P5 < 0 ? -1 : ms.P5 & 3;
                int hl = ms.P6 < 0 ? -1 : ms.P6 >> 2, ll = ms.P6 < 0 ? -1 : ms.P6 & 3;
                if (n1 > 0) TraceStretch(i + 1, toA, p - 1, lat.From[lat.EdgeStart[p] + c], fl, gl, edges);
                if (n2 > 0) TraceStretch(q + 1, lat.To[lat.EdgeStart[q] + d], j - 1, fromB, hl, ll, edges);
                work.Push((0, p, q, c, d));
                break;
            }
            default: // multiloop
            {
                int k = ms.P1, x = ms.P2;
                work.Push((1, i + 1, k, toA, x));
                work.Push((1, k + 1, j - 1, x, fromB));
                break;
            }
        }
    }

    private void TraceWm(int u, int v, int qs, int qe, int[] edges, Stack<(int Kind, int A, int B, int C, int D)> work)
    {
        var lat = _lat;
        var ms = new MatchFoldSink { Target = _wm[u][WIdx(u, v, qs, qe)] };
        EvalWm(u, v, qs, qe, v, ref ms);
        if (!ms.Found) throw new InvalidOperationException("MRNA-CODON-STRUCT-001: multiloop traceback found no matching option.");
        switch (ms.Kind)
        {
            case 1:
                work.Push((0, u, v, ms.P1, ms.P2));
                break;
            case 2:
                edges[u] = ms.P1;
                work.Push((1, u + 1, v, lat.To[lat.EdgeStart[u] + ms.P1], qe));
                break;
            case 3:
                edges[v] = ms.P1;
                work.Push((1, u, v - 1, qs, lat.From[lat.EdgeStart[v] + ms.P1]));
                break;
            default:
                work.Push((1, u, ms.P1, qs, ms.P2));
                work.Push((1, ms.P1 + 1, v, ms.P2, qe));
                break;
        }
    }

    // Edges of positions u..v-1 on a cheapest path from node a of boundary u to node b of boundary v.
    private void TraceFree(int u, int a, int v, int b, int[] edges)
    {
        var lat = _lat;
        int node = a;
        for (int k = u; k < v; k++)
        {
            int es = lat.EdgeStart[k], cnt = lat.EdgeCount(k);
            double best = Inf;
            int pick = -1;
            for (int e = 0; e < cnt; e++)
            {
                if (lat.From[es + e] != node) continue;
                double fc = lat.FreeCost(k + 1, lat.To[es + e], v, b);
                if (fc >= InfHalf) continue;
                double tot = lat.Weight[es + e] + fc;
                if (tot < best - 1e-12) { best = tot; pick = e; }
            }
            if (pick < 0) throw new InvalidOperationException("MRNA-CODON-STRUCT-001: free-path traceback failed.");
            edges[k] = pick;
            node = lat.To[es + pick];
        }
    }

    // Unpaired stretch positions s..t (inclusive), start node a, end node b; first / last letters fixed unless negative.
    private void TraceStretch(int s, int a, int t, int b, int firstLetter, int lastLetter, int[] edges)
    {
        var lat = _lat;
        int esF = lat.EdgeStart[s], cF = lat.EdgeCount(s);
        int esG = lat.EdgeStart[t], cG = lat.EdgeCount(t);
        double best = Inf;
        int pf = -1, pg = -1;
        for (int f = 0; f < cF; f++)
        {
            if (lat.From[esF + f] != a) continue;
            if (firstLetter >= 0 && lat.Label[esF + f] != firstLetter) continue;
            for (int g = 0; g < cG; g++)
            {
                if (lat.To[esG + g] != b) continue;
                if (lastLetter >= 0 && lat.Label[esG + g] != lastLetter) continue;
                double pc = PathCost(s, f, t, g);
                if (pc < best - 1e-12) { best = pc; pf = f; pg = g; }
            }
        }
        if (pf < 0) throw new InvalidOperationException("MRNA-CODON-STRUCT-001: stretch traceback failed.");
        edges[s] = pf;
        edges[t] = pg;
        if (t > s) TraceFree(s + 1, lat.To[esF + pf], t, lat.From[esG + pg], edges);
    }
}
