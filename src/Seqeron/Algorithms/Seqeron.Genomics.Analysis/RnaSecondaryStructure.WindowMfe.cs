using System.Buffers;

namespace Seqeron.Genomics.Analysis;

public static partial class RnaSecondaryStructure
{
    /// <summary>
    /// The minimum-free-energy fold of one window [<see cref="Start"/>, <see cref="End"/>] of a longer sequence, as
    /// returned by <see cref="CalculateWindowMfe"/>. <see cref="FreeEnergy"/> is exactly
    /// <c>CalculateMfeStructure(Sequence).FreeEnergy</c>; <see cref="Structure"/> is that fold and is computed on first
    /// access (the energy scan itself does not trace any structure back).
    /// </summary>
    public sealed class WindowMfe
    {
        private readonly string _sequence;      // the whole normalised sequence (upper-case, T read as U), shared by all windows
        private readonly int _minLoopSize;
        private readonly double _temperature;
        private readonly RnaEnergyParameters _parameters;
        private readonly StartTables? _tables; // the shared DP tables of this window's start, valid while the enumeration stays on it
        private MfeStructure? _structure;

        internal WindowMfe(string sequence, int start, int length, double freeEnergy, int minLoopSize, double temperature,
            RnaEnergyParameters parameters, StartTables? tables = null)
        {
            _parameters = parameters;
            _tables = tables;
            _sequence = sequence;
            Start = start;
            Length = length;
            FreeEnergy = freeEnergy;
            _minLoopSize = minLoopSize;
            _temperature = temperature;
        }

        /// <summary>0-based start of the window in the input sequence.</summary>
        public int Start { get; }

        /// <summary>Window length in nucleotides.</summary>
        public int Length { get; }

        /// <summary>0-based inclusive end of the window in the input sequence.</summary>
        public int End => Start + Length - 1;

        /// <summary>MFE ΔG (kcal/mol) of the window folded as an independent sequence.</summary>
        public double FreeEnergy { get; }

        /// <summary>The window's bases (upper-case, T read as U).</summary>
        public string Sequence => _sequence.Substring(Start, Length);

        /// <summary>
        /// The MFE structure of the window (<see cref="CalculateMfeStructure"/> of <see cref="Sequence"/>, computed on
        /// first access and cached): its <see cref="MfeStructure.FreeEnergy"/> equals <see cref="FreeEnergy"/>.
        /// </summary>
        /// <remarks>
        /// While the enumeration of <see cref="CalculateWindowMfe"/> is still on this window's start (the usual
        /// "screen by <see cref="FreeEnergy"/>, then read <see cref="Structure"/>" loop) the structure is traced back from
        /// the shared DP tables, O(window length) instead of a refold; it is the same structure, tie-breaking included.
        /// Read later (after the enumeration moved on, or was disposed) it is recomputed by an independent
        /// <see cref="CalculateMfeStructure"/> of <see cref="Sequence"/>, which gives the identical result.
        /// </remarks>
        public MfeStructure Structure => _structure ??= _tables?.TryTrace(this) ?? CalculateMfeStructure(Sequence, _parameters, _minLoopSize, _temperature);
    }

    /// <summary>
    /// The DP tables of one window start of <see cref="CalculateWindowMfe"/> (banded V / WM of the chunk, the start's
    /// exterior prefix, the start-row patch already applied): lent to the windows of that start for traceback and
    /// withdrawn (<see cref="Invalidate"/>) before the enumerator touches the tables again. The lock makes a read from
    /// another thread wait for, or lose against, the enumerator instead of reading a table being refilled.
    /// </summary>
    internal sealed class StartTables
    {
        private readonly object _gate = new();
        private TurnerModel? _m;
        private byte[]? _s;
        private readonly int _n, _minLoopSize, _ls;
        private double[]? _v, _wm, _wInt;

        public StartTables(TurnerModel m, byte[] s, int n, int minLoopSize, double[] v, double[] wm, double[] wInt, int ls)
        {
            _m = m; _s = s; _n = n; _minLoopSize = minLoopSize; _v = v; _wm = wm; _wInt = wInt; _ls = ls;
        }

        public void Invalidate()
        {
            lock (_gate) { _m = null; _s = null; _v = _wm = _wInt = null; }
        }

        /// <summary>The traced structure of <paramref name="w"/>, or null when the tables are no longer lent.</summary>
        public MfeStructure? TryTrace(WindowMfe w)
        {
            lock (_gate)
            {
                if (_m is null) return null;
                int len = w.Length;
                string seq = w.Sequence;
                if (len < _minLoopSize + 2)
                    return OpenChain(seq);

                int last = _ls + len - 1;
                double saved = _wInt![last];
                _wInt[last] = WindowEnergy(_m, _s!, _n, _minLoopSize, _v!, _wInt, _ls, last); // W(last): the window's own 3′ end
                List<(int Position1, int Position2)> raw;
                try { raw = TracebackMfe(_m, _s!, _n, _minLoopSize, _v!, _wm!, _wInt, null, _ls, last); }
                finally { _wInt[last] = saved; }

                var pairs = new List<(int Position1, int Position2)>(raw.Count);
                foreach (var (a, b) in raw) pairs.Add((a - _ls, b - _ls));
                pairs.Sort((x, y) => x.Position1.CompareTo(y.Position1));
                return new MfeStructure(seq, ToDotBracket(len, pairs), pairs, w.FreeEnergy);
            }
        }
    }

    // Upper bound of the side of the chunk tables (n×n doubles ×2): long sequences are folded in overlapping chunks.
    private const int WindowMfe_ChunkSide = 1024;

    /// <summary>
    /// Minimum free energy of EVERY window of a sequence — the windows (start, length) with start = 0, step, 2·step, …
    /// and minWindow ≤ length ≤ maxWindow that lie inside the sequence — in one pass, with the same Turner 2004 model
    /// as <see cref="CalculateMfeStructure"/>: each window's <see cref="WindowMfe.FreeEnergy"/> equals
    /// <c>CalculateMfeStructure(window).FreeEnergy</c> and its <see cref="WindowMfe.Structure"/> is that fold.
    /// </summary>
    /// <remarks>
    /// <para>Why one pass is exact: the pair-closed tables V(i,j) / WM(i,j) of the Zuker DP (<see cref="FillDp"/>) read
    /// only the bases i..j, so one fill banded to span ≤ <paramref name="maxWindow"/> serves all windows. Only the
    /// exterior loop depends on the window bounds (the d2 terminal mismatch / dangle of an exterior helix reads
    /// i−1 and j+1 only inside the window) — evaluated per window start in O(L²) plus O(L) per end — and the special
    /// GU-closure hairpin rule (<c>GG</c> before a G·U closing pair), which reads two bases 5′ of the pair: the two
    /// rows i = start and i = start+1 are re-evaluated for a window start where that rule would read outside the window.
    /// Cost ≈ O(n·L³) in total instead of O(n·L·L³) for independent folds (n sequence length, L = maxWindow);
    /// sequences longer than ~1000 nt are processed in overlapping chunks, so memory stays bounded.</para>
    /// <para>Windows are produced by ascending start, then ascending length. Windows longer than the sequence do not
    /// exist and are skipped (no clamping): a sequence shorter than <paramref name="minWindow"/> yields nothing. A window
    /// shorter than minLoopSize + 2 (no pair possible) has energy 0. Evaluation is lazy and single-threaded.</para>
    /// </remarks>
    /// <param name="rnaSequence">RNA (or DNA; T read as U) sequence; case-insensitive. Null/empty yields nothing.</param>
    /// <param name="minWindow">Shortest window length (≥ 1).</param>
    /// <param name="maxWindow">Longest window length; below <paramref name="minWindow"/> yields nothing.</param>
    /// <param name="step">Distance between consecutive window starts (≥ 1; default 1 = every start).</param>
    /// <param name="minLoopSize">Minimum hairpin loop size (NNDB minimum 3; smaller is clamped to 3).</param>
    /// <param name="temperature">Absolute temperature in Kelvin (default 310.15 K), as in <see cref="CalculateMfeStructure"/>.</param>
    /// <param name="cancellationToken">
    /// Observed once per chunk fill span and per window start while the sequence is enumerated (the token is captured by the lazy
    /// enumeration); a cancelled token makes the enumeration throw <see cref="OperationCanceledException"/>.
    /// </param>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="minWindow"/> or <paramref name="step"/> is &lt; 1, or <paramref name="temperature"/> is not a positive finite number.
    /// </exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled (raised while enumerating).</exception>
    public static IEnumerable<WindowMfe> CalculateWindowMfe(
        string rnaSequence, int minWindow, int maxWindow, int step = 1, int minLoopSize = 3,
        double temperature = DefaultTemperatureKelvin, CancellationToken cancellationToken = default)
        => WindowMfeOf(RnaEnergyParameters.Turner2004, rnaSequence, minWindow, maxWindow, step, minLoopSize, temperature, cancellationToken);

    /// <summary>
    /// <see cref="CalculateWindowMfe(string, int, int, int, int, double, CancellationToken)"/> under the given
    /// parameter set.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    public static IEnumerable<WindowMfe> CalculateWindowMfe(
        string rnaSequence, RnaEnergyParameters parameters, int minWindow, int maxWindow, int step = 1, int minLoopSize = 3,
        double temperature = DefaultTemperatureKelvin, CancellationToken cancellationToken = default)
        => WindowMfeOf(parameters, rnaSequence, minWindow, maxWindow, step, minLoopSize, temperature,
            cancellationToken);

    private static IEnumerable<WindowMfe> WindowMfeOf(
        RnaEnergyParameters parameters, string rnaSequence, int minWindow, int maxWindow, int step, int minLoopSize,
        double temperature, CancellationToken cancellationToken)
    {
        var model = ModelFor(parameters, temperature);
        ArgumentOutOfRangeException.ThrowIfLessThan(minWindow, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(step, 1);
        minLoopSize = ClampMinLoop(minLoopSize);

        return CalculateWindowMfeIterator(model, parameters, rnaSequence, minWindow, maxWindow, step, minLoopSize, temperature, cancellationToken);
    }

    private static IEnumerable<WindowMfe> CalculateWindowMfeIterator(
        TurnerModel m, RnaEnergyParameters parameters, string? rnaSequence, int minWindow, int maxWindow, int step,
        int minLoopSize, double temperature, CancellationToken ct)
    {
        if (string.IsNullOrEmpty(rnaSequence)) yield break;

        string seq = NormalizeRna(rnaSequence);
        int total = seq.Length;
        int maxW = Math.Min(maxWindow, total);
        if (minWindow > maxW) yield break;

        // Any step >= total yields only start 0; bounding it keeps start + step within int.
        step = Math.Min(step, total);
        byte[] all = TurnerModel.Encode(seq);
        int side = (int)Math.Min(total, Math.Max(2L * maxW, WindowMfe_ChunkSide));

        int size = TableSize(side, side);
        var pool = ArrayPool<double>.Shared;
        double[] vBuf = pool.Rent(size);
        double[] wmBuf = pool.Rent(size);
        double[] wInt = pool.Rent(side);   // exterior prefix W for "has a 3' neighbour inside the window"
        try
        {
            int firstStart = 0;
            while (firstStart + minWindow <= total)
            {
                // Chunk [c, c+n): every start whose longest window fits is handled here; the last chunk takes the rest.
                int c = firstStart;
                int n = Math.Min(side, total - c);
                bool lastChunk = c + n >= total;
                int startLimit = lastChunk ? total - minWindow : c + n - maxW;

                byte[] s = new byte[n];
                Array.Copy(all, c, s, 0, n);
                FillPairTables(m, s, n, minLoopSize, vBuf, wmBuf, maxW, null, ct);

                int start = c;
                for (; start <= startLimit; start += step)
                {
                    ct.ThrowIfCancellationRequested(); // one poll per window start (an O(L²) read-out)
                    int ls = start - c;
                    int maxLen = Math.Min(maxW, n - ls);
                    if (maxLen < minWindow) continue;

                    double[]? savedV = null, savedWm = null;
                    int jMax = ls + maxLen - 1;
                    bool patched = WindowStartReadsOutside(s, ls);
                    if (patched)
                        (savedV, savedWm) = PatchWindowStartRows(m, s, n, minLoopSize, vBuf, wmBuf, ls, jMax);

                    // Interior prefix: W over [ls..j] where j+1 is still inside every window that reaches past j.
                    FillExterior(m, s, n, minLoopSize, vBuf, wInt, ls, n - 1, Math.Min(n - 2, jMax - 1), null);

                    // The tables (patched start rows, interior prefix) stay as they are while this start's windows are
                    // handed out, so a window's Structure is traced back from them; they are withdrawn before the next start.
                    var lent = new StartTables(m, s, n, minLoopSize, vBuf, wmBuf, wInt, ls);
                    try
                    {
                        var windows = new List<WindowMfe>(maxLen - minWindow + 1);
                        for (int len = minWindow; len <= maxLen; len++)
                        {
                            double e = len < minLoopSize + 2 ? 0.0 : WindowEnergy(m, s, n, minLoopSize, vBuf, wInt, ls, ls + len - 1);
                            windows.Add(new WindowMfe(seq, start, len, RoundEnergy(m, e), minLoopSize, temperature, parameters, lent));
                        }

                        foreach (var w in windows) yield return w;
                    }
                    finally
                    {
                        lent.Invalidate();
                        if (patched) RestoreWindowStartRows(vBuf, wmBuf, n, ls, jMax, savedV!, savedWm!);
                    }
                }

                firstStart = start;
            }
        }
        finally
        {
            pool.Return(vBuf);
            pool.Return(wmBuf);
            pool.Return(wInt);
        }
    }

    // W(last) of the window [lo, last]: the exterior loop closed at the window's 3′ end (no neighbour j+1), on top of
    // the interior prefix W(lo..last−1) already in wInt.
    private static double WindowEnergy(TurnerModel m, byte[] s, int n, int minLoopSize, double[] vBuf, double[] wInt,
        int lo, int last)
    {
        return ExteriorValue(m, s, n, minLoopSize, vBuf, wInt, lo, last, last);
    }

    // True when the banded fill (which treats positions ≥ 2 as having two 5′ neighbours) evaluates the special GU-closure
    // hairpin rule (GG·G…U) of row i = lo or lo+1 with bases that lie before the window start.
    private static bool WindowStartReadsOutside(byte[] s, int lo)
    {
        for (int i = lo; i <= lo + 1 && i < s.Length; i++)
            if (i >= 2 && s[i] == 3 && s[i - 1] == 3 && s[i - 2] == 3) return true;
        return false;
    }

    // Re-evaluates V(lo..lo+1, ·) and WM(lo+1, ·) for the fragment starting at lo (HairpinTerm with its own start) in
    // place and returns the overwritten cells; only these cells depend on the bases before the window.
    private static (double[] V, double[] Wm) PatchWindowStartRows(TurnerModel m, byte[] s, int n, int minLoopSize,
        double[] vBuf, double[] wmBuf, int lo, int jMax)
    {
        int width = jMax - lo + 1;
        var savedV = new double[2 * width];
        var savedWm = new double[width];
        Array.Copy(vBuf, lo * n + lo, savedV, 0, width);
        if (lo + 1 < n)
        {
            Array.Copy(wmBuf, (lo + 1) * n + lo, savedWm, 0, width);
            Array.Copy(vBuf, (lo + 1) * n + lo, savedV, width, width);
        }

        for (int row = lo + 1; row >= lo; row--)
        {
            for (int j = row + minLoopSize + 1; j <= jMax; j++)
            {
                vBuf[row * n + j] = Dp_INF;
                FillVCell(m, s, n, vBuf, wmBuf, row, j, lo);
                if (row == lo + 1)
                    FillWmCell(m, s, n, vBuf, wmBuf, row, j, null);
            }
        }
        return (savedV, savedWm);
    }

    private static void RestoreWindowStartRows(double[] vBuf, double[] wmBuf, int n, int lo, int jMax,
        double[] savedV, double[] savedWm)
    {
        int width = jMax - lo + 1;
        Array.Copy(savedV, 0, vBuf, lo * n + lo, width);
        if (lo + 1 < n)
        {
            Array.Copy(savedWm, 0, wmBuf, (lo + 1) * n + lo, width);
            Array.Copy(savedV, width, vBuf, (lo + 1) * n + lo, width);
        }
    }
}
