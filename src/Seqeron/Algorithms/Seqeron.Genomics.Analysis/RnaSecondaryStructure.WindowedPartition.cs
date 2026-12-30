namespace Seqeron.Genomics.Analysis;

public static partial class RnaSecondaryStructure
{
    #region Windowed (local) partition function — RNAplfold (Bernhart et al. 2006)

    /// <summary>
    /// Result of the local sliding-window partition function — the counterpart of ViennaRNA 2.7.2
    /// <c>RNA.pfl_fold_up()</c> (unpaired probabilities, <c>RNAplfold -u</c>) and <c>RNA.pfl_fold()</c> (pair probabilities).
    /// </summary>
    /// <param name="WindowSize">Effective window size W (clamped to the sequence length).</param>
    /// <param name="MaxBasePairSpan">Effective maximum base-pair span L (clamped to W): a pair (i,j) is allowed iff j − i + 1 ≤ L.</param>
    /// <param name="MaxUnpairedLength">Number of region lengths u = 1..MaxUnpairedLength reported per position.</param>
    /// <param name="Temperature">Absolute temperature (K).</param>
    /// <param name="UnpairedProbabilities">
    /// <c>UnpairedProbabilities[y][u − 1]</c> = probability that the u-nucleotide region ENDING at 0-based position y
    /// (positions y−u+1..y) is entirely unpaired, averaged over all windows that contain the region (the <c>_lunp</c> table of
    /// RNAplfold). <see cref="double.NaN"/> where the region does not fit in the sequence (u &gt; y + 1; RNAplfold prints NA).
    /// </param>
    /// <param name="BasePairProbabilities">
    /// P[(i,j)] for 0-based i &lt; j, averaged over all windows that contain the pair (the <c>_dp.ps</c> table of RNAplfold,
    /// <c>RNA.pfl_fold</c>). Only pairs with P &gt; 0 are listed.
    /// </param>
    public readonly record struct WindowedPartitionResult(
        int WindowSize,
        int MaxBasePairSpan,
        int MaxUnpairedLength,
        double Temperature,
        double[][] UnpairedProbabilities,
        IReadOnlyDictionary<(int I, int J), double> BasePairProbabilities);

    /// <summary>
    /// RNAplfold-style local partition function (Bernhart, Hofacker, Stadler 2006, Bioinformatics 22:614; ViennaRNA 2.7.2
    /// <c>partfunc/pf_window.c</c>: <c>vrna_probs_window</c>, <c>compute_probs</c>, <c>compute_pU</c>, <c>probability_correction</c>)
    /// on the Turner 2004 model of <see cref="CalculatePartitionFunction"/>: for every window [a, a+W−1] of the sequence the
    /// ensemble of pseudoknot-free structures whose pairs span at most L nucleotides is weighted with McCaskill's recursion, and
    /// the reported pair probabilities and the probabilities that a u-nucleotide region is unpaired are AVERAGED over all windows
    /// that contain the pair / region.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Why this is not a mean over independent window folds computed one by one: the inside weights V̂, ŴM, ŴM1 of a loop do not
    /// depend on the window, so they are computed once (band storage, pairs of span ≤ L: O(n·L) memory, O(n·L²) time for the
    /// inside/outside recursions); only the exterior loop of each window differs. With Q(a,b) the exterior-loop partition
    /// function of the segment [a,b] (stems dangle onto the real neighbours of the sequence, exactly as ViennaRNA's
    /// <c>q_local</c>), the window-summed outside weight of a pair is
    /// Ō_ext(i,j) = e^{−Ext(i,j)/RT}·Σ_a Q(a,i−1)·Q(j+1,a+W−1)/Q(a,a+W−1) over the windows a ∋ (i,j), every enclosing-loop term of the
    /// McCaskill outside recursion is then identical to the whole-sequence case (it is a sum over windows of terms that do not depend
    /// on the window), and P(i,j) = V̂(i,j)·Ō(i,j) / (number of windows containing (i,j)) — <c>pR[k][l] · qb / howoften</c> of
    /// <c>probability_correction</c>. A region [x,y] is unpaired in a window iff it lies in the unpaired part of exactly one loop:
    /// the exterior loop (the per-window sum Q(a,x−1)·us^u·Q(y+1,b)/Q(a,b)), a hairpin, a strand of a bulge / interior loop (the
    /// aggregate QI5 of ViennaRNA), or an unpaired run of a multiloop (leading run: the <c>us^(k−a)</c> term of ŴM(a,j);
    /// trailing run: the chain ŴM1(k,x−1)·us^u→ŴM1(k,y)); each case is the closing pair's window-summed outside weight times the loop's
    /// inside weight, and the total is divided by the number of windows containing the region
    /// (<c>rightmost − leftmost + 1</c> of <c>compute_pU</c>).
    /// </para>
    /// <para>
    /// W ≥ n and L ≥ n is the whole-sequence ensemble: the values equal <see cref="CalculateRegionUnpairedProbability"/> and
    /// <see cref="CalculatePartitionFunction"/> (same engine). Parameter handling follows ViennaRNA's <c>fold_compound.c</c>:
    /// W &gt; n is set to n and L &gt; W is set to W.
    /// </para>
    /// <para>
    /// Numerical range: no single pf_scale fits every input (A-rich next to GC-rich windows, long unpaired flanks, long GC
    /// helices above ≈ 62 °C), so the recursions are computed in IEEE doubles with ViennaRNA's default pf_scale for an
    /// unknown MFE, and that pass is accepted only if every inside, window and outside value that is mathematically positive
    /// lies in [1e−150, 1e140], where no product or quotient the recursions form can lose a significant term. Otherwise (or
    /// below 200 K) the same recursions run in extended-exponent arithmetic (double mantissa, 64-bit block exponent), which
    /// needs no scale: every input within the length limit has a result at every positive temperature. That second pass is
    /// several times slower and its tables take twice the memory. Pair and unpaired-region probabilities are relatively accurate
    /// (every read-out term is non-negative and only added).
    /// </para>
    /// </remarks>
    /// <param name="sequence">RNA (or DNA; T read as U) sequence; case-insensitive. Characters other than A/C/G/U/T never pair.</param>
    /// <param name="windowSize">Window size W ≥ 2 (RNAplfold <c>-W</c>; TargetScan uses 80).</param>
    /// <param name="maxBasePairSpan">Maximum base-pair span L ≥ 2 (RNAplfold <c>-L</c>; TargetScan uses 40); larger values are set to W.</param>
    /// <param name="maxUnpairedLength">Largest region length u (RNAplfold <c>-u</c>; TargetScan uses 14 within 20), 0 ≤ u ≤ W (the requested W).</param>
    /// <param name="minLoopSize">Minimum hairpin loop size (NNDB minimum 3; smaller is clamped to 3).</param>
    /// <param name="temperature">Absolute temperature in Kelvin (default 310.15 K = 37 °C).</param>
    /// <param name="cancellationToken">
    /// Observed once per DP span / per row of every pass (inside, exterior, outside, region read-out); a cancelled token throws
    /// <see cref="OperationCanceledException"/> promptly.
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="windowSize"/> or <paramref name="maxBasePairSpan"/> &lt; 2, <paramref name="maxUnpairedLength"/> negative or
    /// larger than <paramref name="windowSize"/>, or <paramref name="temperature"/> is not a positive finite number.
    /// </exception>
    /// <exception cref="ArgumentException">The band tables (n × L, n × W, n × u) would exceed the largest array.</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static WindowedPartitionResult CalculateWindowedPartition(
        string sequence, int windowSize, int maxBasePairSpan, int maxUnpairedLength,
        int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
        => CalculateWindowedPartition(sequence, RnaEnergyParameters.Turner2004, windowSize, maxBasePairSpan, maxUnpairedLength,
            minLoopSize, temperature, cancellationToken);

    /// <summary>
    /// <see cref="CalculateWindowedPartition(string, int, int, int, int, double, CancellationToken)"/> under the given
    /// parameter set (<see cref="RnaEnergyParameters.Turner2004"/> gives the same result as that overload). For
    /// <see cref="RnaEnergyParameters.Turner1999"/> and parsed files the values are those of ViennaRNA
    /// <c>pfl_fold_up()</c> / <c>pfl_fold()</c> with the same file and its default model (see
    /// <see cref="CalculatePartitionFunction(string, RnaEnergyParameters, int, double, CancellationToken)"/>).
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> or <paramref name="parameters"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Invalid W, L, u or temperature.</exception>
    /// <exception cref="ArgumentException">The band tables (n × L, n × W, n × u) would exceed the largest array.</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static WindowedPartitionResult CalculateWindowedPartition(
        string sequence, RnaEnergyParameters parameters, int windowSize, int maxBasePairSpan, int maxUnpairedLength,
        int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentNullException.ThrowIfNull(parameters);
        ValidateTemperature(temperature);
        // T → 0: the floor model, as for the whole-sequence ensemble (see EnsembleModel).
        var model = parameters.ModelAt(Math.Max(temperature, PfMinTemperature), ensemble: true);
        if (windowSize < 2)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be at least 2.");
        if (maxBasePairSpan < 2)
            throw new ArgumentOutOfRangeException(nameof(maxBasePairSpan), "Maximum base-pair span must be at least 2.");
        if (maxUnpairedLength < 0 || maxUnpairedLength > windowSize)
            throw new ArgumentOutOfRangeException(nameof(maxUnpairedLength), "Unpaired region length must be between 0 and the window size.");
        minLoopSize = ClampMinLoop(minLoopSize);

        string seq = NormalizeRna(sequence);
        int n = seq.Length;
        int w = Math.Min(windowSize, n);
        int l = Math.Min(maxBasePairSpan, w);
        int maxU = maxUnpairedLength; // rows keep the requested length; entries that do not fit are NaN
        TableSize(n, Math.Max(1, maxU));

        var unpaired = new double[n][];
        for (int y = 0; y < n; y++)
        {
            unpaired[y] = new double[maxU];
            for (int u = 1; u <= maxU; u++)
                unpaired[y][u - 1] = u <= y + 1 ? 1.0 : double.NaN;
        }
        var bpp = new Dictionary<(int I, int J), double>();

        if (n < minLoopSize + 2 || l < minLoopSize + 2)
            return new WindowedPartitionResult(w, l, maxU, temperature, unpaired, bpp); // no pair can form anywhere

        byte[] s = TurnerModel.Encode(seq);

        // Fast path: IEEE doubles with ViennaRNA's default pf_scale for an unknown MFE (params.c,
        // vrna_exp_params_rescale). One scale per nucleotide cannot fit every input, so the pass verifies its own range;
        // an input that fails is computed with the wide-exponent numbers, which need no scale and cannot fail.
        if (model.RT >= PfDoubleMinRt)
        {
            double ePerNt = (-185.0 + (temperature - TurnerModel.ReferenceTemperatureKelvin) * 7.27) / 1000.0;
            var us = new PfDouble(Math.Min(1.0, Math.Exp(PfScaleFactor * ePerNt / model.RT)));
            if (TryFillWindowed(model, s, n, minLoopSize, w, l, us, unpaired, bpp, cancellationToken))
                return new WindowedPartitionResult(w, l, maxU, temperature, unpaired, bpp);
        }
        TryFillWindowed(model, s, n, minLoopSize, w, l, PfExtended.One, unpaired, bpp, cancellationToken);

        return new WindowedPartitionResult(w, l, maxU, temperature, unpaired, bpp);
    }

    // One windowed inside / exterior / outside / read-out pass in the arithmetic T. A double pass returns false, writing
    // no result, unless it passes the accuracy test (see IsAccurate); unpaired / bpp are filled only on success.
    private static bool TryFillWindowed<T>(
        TurnerModel model, byte[] s, int n, int minLoopSize, int w, int l, T us,
        double[][] unpaired, Dictionary<(int I, int J), double> bpp, CancellationToken ct)
        where T : struct, IPfNumber<T>
    {
        int maxU = unpaired[0].Length;
        var inside = FillPartitionInside(model, s, n, minLoopSize, us, maxSpan: l, computeExterior: false, ct: ct);
        var support = inside is PfInside<PfDouble> ? PairSupport.Of(s, n, inside.Stride, minLoopSize) : null;
        if (inside is PfInside<PfDouble> fast && !IsAccurate(fast, support!))
            return false;
        var (q, zw, ext) = FillWindowExterior(model, s, n, minLoopSize, w, inside, ct);
        if (q is PfDouble[] segments && !SegmentsAccurate(segments, n, w))
            return false;

        int stride = inside.Stride;
        int ixV(int a, int b) => a * stride + (b - a);
        // Q(a,b): exterior-loop partition function of the segment [a,b]; empty segment (b = a−1) = 1.
        T Q(int a, int b) => b < a ? T.One : q[a * w + (b - a)];

        // Window-summed outside weight of the exterior loop of pair (i,j).
        T ExteriorOutside(int i, int j)
        {
            int aLo = Math.Max(0, j - w + 1), aHi = Math.Min(i, n - w);
            T sum = default;
            for (int a = aLo; a <= aHi; a++)
                sum += Q(a, i - 1) * Q(j + 1, a + w - 1) / zw[a];
            return sum * ext[ixV(i, j)];
        }

        var runs = maxU > 0 ? PfInteriorRuns<T>.For(n) : null;
        var outside = ComputeOutside(model, s, n, minLoopSize, inside, ExteriorOutside, T.One, runs, ct);
        if (outside is PfOutside<PfDouble> o && !IsAccurate(o, (inside as PfInside<PfDouble>)!, support!))
            return false;

        // Pair probabilities: window sum / number of windows containing the pair (probability_correction).
        for (int i = 0; i < n; i++)
            for (int j = i + minLoopSize + 1; j < n && j - i + 1 <= l; j++)
            {
                double sum = outside.Prob[ixV(i, j)].ToDouble();
                if (!(sum > 0)) continue;
                int howOften = Math.Min(i, n - w) - Math.Max(0, j - w + 1) + 1;
                double p = sum / howOften;
                bpp[(i, j)] = p > 1.0 ? 1.0 : p; // round-off guard
            }

        if (maxU > 0)
            FillUnpairedRegions(model, s, n, minLoopSize, w, maxU, inside, outside, runs!, Q, zw, T.One, unpaired, ct);
        return true;
    }

    /// <summary>
    /// RNAplfold unpaired probabilities (<c>RNAplfold -W W -L L -u u</c>, ViennaRNA <c>RNA.pfl_fold_up(seq, u, W, L)</c>):
    /// <c>result[y][u − 1]</c> is the probability that the u-nucleotide region ending at 0-based position y is entirely
    /// unpaired, averaged over all windows of size W containing it, for every y and u = 1..<paramref name="maxUnpairedLength"/>
    /// (NaN where the region does not fit). See <see cref="CalculateWindowedPartition"/>.
    /// </summary>
    /// <param name="sequence">RNA (or DNA; T read as U) sequence; case-insensitive.</param>
    /// <param name="windowSize">Window size W ≥ 2.</param>
    /// <param name="maxBasePairSpan">Maximum base-pair span L ≥ 2 (larger than W is set to W).</param>
    /// <param name="maxUnpairedLength">Largest region length u, 1 ≤ u ≤ W.</param>
    /// <param name="minLoopSize">Minimum hairpin loop size (NNDB minimum 3).</param>
    /// <param name="temperature">Absolute temperature in Kelvin (default 310.15 K = 37 °C).</param>
    /// <param name="cancellationToken">
    /// Observed once per DP span / per row of every pass (inside, exterior, outside, region read-out); a cancelled token throws
    /// <see cref="OperationCanceledException"/> promptly.
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <param name="cancellationToken">Observed once per DP span / row; see <see cref="CalculateWindowedPartition"/>.</param>
    /// <exception cref="ArgumentOutOfRangeException">Invalid W, L, u or temperature (see <see cref="CalculateWindowedPartition"/>).</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static double[][] CalculateWindowedUnpairedProbabilities(
        string sequence, int windowSize, int maxBasePairSpan, int maxUnpairedLength,
        int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
        => CalculateWindowedUnpairedProbabilities(sequence, RnaEnergyParameters.Turner2004, windowSize, maxBasePairSpan,
            maxUnpairedLength, minLoopSize, temperature, cancellationToken);

    /// <summary>
    /// <see cref="CalculateWindowedUnpairedProbabilities(string, int, int, int, int, double, CancellationToken)"/> under the
    /// given parameter set.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> or <paramref name="parameters"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Invalid W, L, u or temperature.</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static double[][] CalculateWindowedUnpairedProbabilities(
        string sequence, RnaEnergyParameters parameters, int windowSize, int maxBasePairSpan, int maxUnpairedLength,
        int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
    {
        if (maxUnpairedLength < 1)
            throw new ArgumentOutOfRangeException(nameof(maxUnpairedLength), "Unpaired region length must be at least 1.");
        return CalculateWindowedPartition(
                sequence, parameters, windowSize, maxBasePairSpan, maxUnpairedLength, minLoopSize, temperature, cancellationToken)
            .UnpairedProbabilities;
    }

    // Every window segment Q(a,b), a ≤ b < a + w, is positive (the open segment is one of its structures).
    private static bool SegmentsAccurate(PfDouble[] q, int n, int w)
    {
        for (int a = 0; a < n; a++)
            for (int b = a; b < n && b - a < w; b++)
                if (!Accurate(q[a * w + (b - a)], true)) return false;
        return true;
    }

    // Per-segment exterior-loop partition functions Q(a,b) for b − a < w (band storage a*w + (b−a)):
    //   Q(a,b) = Q(a,b−1)·us + Σ_k Q(a,k−1)·V̂(k,b)·e^{−Ext(k,b)/RT}   (ViennaRNA exp_E_ext_fast, q_local)
    // with the stems dangling onto the real neighbours of the sequence; also Q of every full window and e^{−Ext/RT} per pair.
    private static (T[] Q, T[] Zw, T[] Ext) FillWindowExterior<T>(
        TurnerModel m, byte[] s, int n, int minLoopSize, int w, PfInside<T> f, CancellationToken ct = default)
        where T : struct, IPfNumber<T>
    {
        double rt = m.RT;
        T us = f.Us;
        int stride = f.Stride;
        var ve = new T[n * stride];   // V̂(k,b)·e^{−Ext(k,b)/RT}
        var ext = new T[n * stride];  // e^{−Ext(k,b)/RT} of every pair that can form
        for (int k = 0; k < n; k++)
            for (int b = k + minLoopSize + 1; b < n && b - k + 1 <= stride; b++)
            {
                var v = f.V[f.Ix(k, b)];
                if (v.IsNotPositive) continue;
                var e = T.Exp(-m.ExteriorStem(s, k, b) / rt);
                ext[f.Ix(k, b)] = e;
                ve[f.Ix(k, b)] = v * e;
            }

        var q = new T[TableSize(n, w)];
        for (int a = 0; a < n; a++)
        {
            ct.ThrowIfCancellationRequested(); // one poll per segment start
            for (int b = a; b < n && b - a < w; b++)
            {
                T acc = (b > a ? q[a * w + (b - 1 - a)] : T.One) * us; // b unpaired
                for (int k = Math.Max(a, b - stride + 1); k <= b - minLoopSize - 1; k++)
                {
                    var x = ve[f.Ix(k, b)];
                    if (x.IsPositive) acc += (k > a ? q[a * w + (k - 1 - a)] : T.One) * x;
                }
                q[a * w + (b - a)] = acc;
            }
        }

        var zw = new T[Math.Max(0, n - w + 1)];
        for (int a = 0; a < zw.Length; a++) zw[a] = q[a * w + (w - 1)];
        return (q, zw, ext);
    }

    // Region-unpaired probabilities (compute_pU) from the window-summed outside weights (see CalculateWindowedPartition);
    // the whole sequence is the one-window case. outsideNorm divides the loop terms when the outside weights are not yet
    // normalised (the exterior term is divided by zw). Every term is non-negative and only added, so small probabilities
    // keep their relative accuracy.
    private static void FillUnpairedRegions<T>(
        TurnerModel m, byte[] s, int n, int minLoopSize, int w, int maxU,
        PfInside<T> f, PfOutside<T> o, PfInteriorRuns<T> runs, Func<int, int, T> Q, T[] zw, T outsideNorm,
        double[][] result, CancellationToken ct = default)
        where T : struct, IPfNumber<T>
    {
        const int MAXLOOP = Dp_MAXLOOP;
        double rt = m.RT;
        int stride = f.Stride;
        T[] usp = f.Usp, umlp = f.Umlp;
        int ix(int a, int b) => a * stride + (b - a);

        // inLoop[from·stride + (to − from)]: weight of all structures (summed over windows) in which [from, to] is one unpaired
        // run of a loop of a pair (a run is shorter than the pair that encloses it, so it fits the band); direct[u−1][y]:
        // the trailing multiloop runs, accumulated per region.
        var inLoop = new T[TableSize(n, stride)];
        var direct = new T[maxU][];
        for (int u = 0; u < maxU; u++) direct[u] = new T[n];

        void AddRun(int runStart, int runEnd, T g)
        {
            if (g.IsPositive) inLoop[ix(runStart, runEnd)] += g;
        }

        // Hairpin loop closed by (i,j): the whole loop interior i+1..j−1 is one unpaired run.
        for (int i = 0; i < n; i++)
        {
            ct.ThrowIfCancellationRequested();
            for (int j = i + minLoopSize + 1; j < n && j - i + 1 <= stride; j++)
            {
                var vo = o.Vo[ix(i, j)];
                if (o.Vx is { } restrictedContexts) vo += restrictedContexts[ix(i, j)];
                if (!vo.IsPositive || !f.V[ix(i, j)].IsPositive) continue;
                AddRun(i + 1, j - 1, vo * T.Exp(-m.HairpinTerm(s, i, j) / rt) * usp[j - i + 1]);
            }
        }

        // Strands of bulge / interior loops (aggregated while the outside recursion enumerated the loops).
        for (int p = 0; p < n; p++)
            for (int len = 1; len <= MAXLOOP; len++)
            {
                AddRun(p + 1, p + len, runs.Left[p * (MAXLOOP + 1) + len]);
                AddRun(p + 1, p + len, runs.Right[p * (MAXLOOP + 1) + len]);
            }

        // Multiloops. Leading run [a,k−1] before the first branch: the us^(k−a) term of ŴM(a,j) = Σ_k [us^(k−a) + ŴM(a,k−1)]·ŴM1(k,j),
        // summed over j for each (a,k) — a product of the rows a of Ōwm and k of ŴM1.
        for (int a = 1; a < n - 1; a++)
        {
            ct.ThrowIfCancellationRequested();
            int jEnd = Math.Min(n - 2, a + stride - 1);
            for (int k = a + 1; k <= jEnd - minLoopSize - 1; k++)
            {
                T lead = default;
                for (int j = Math.Max(k + minLoopSize + 1, f.Wm1FirstCol[k]); j <= jEnd; j++)
                    lead += o.Wmo[ix(a, j)] * f.Wm1[ix(k, j)];
                if (lead.IsPositive) AddRun(a, k - 1, lead * umlp[k - a]);
            }
        }

        // Trailing run [x,y] after the branch that starts at k: the chain ŴM1(k,x−1)·us^u → ŴM1(k,y) of ŴM1(k,y) = ŴM1(k,y−1)·us + …;
        // Ōg(k,y) already sums the continuations of the run beyond y (ŴM1(k,y') for y' ≥ y).
        for (int k = 1; k < n - 1; k++)
        {
            ct.ThrowIfCancellationRequested();
            for (int y = k + minLoopSize + 2; y < n - 1 && y - k + 1 <= stride; y++)
            {
                var wo = o.Go[ix(k, y)];
                if (wo.IsNotPositive) continue;
                for (int u = 1; u <= maxU; u++)
                {
                    int x = y - u + 1;
                    if (x - 1 < k + minLoopSize + 1) break;
                    direct[u - 1][y] += wo * f.Wm1[ix(k, x - 1)] * umlp[u];
                }
            }
        }

        // inLoop[from, y] → Σ_{to ≥ y} of the runs starting at from (the runs from there that reach y).
        for (int from = 0; from < n; from++)
            for (int to = Math.Min(n - 1, from + stride - 1) - 1; to >= from; to--)
                inLoop[ix(from, to)] += inLoop[ix(from, to + 1)];

        // Region [x, y]: the runs that start at or before x and reach y, plus the exterior-loop term; normalised by the
        // number of windows containing the region.
        int reach = Math.Max(stride, maxU);
        for (int y = 0; y < n; y++)
        {
            ct.ThrowIfCancellationRequested();
            T run = default;
            for (int x = Math.Max(0, y - reach + 1); x <= y; x++)
            {
                if (y - x < stride) run += inLoop[ix(x, y)];
                int u = y - x + 1;
                if (u > maxU) continue;
                int aLo = Math.Max(0, y - w + 1), aHi = Math.Min(x, n - w);
                T ext = default;
                for (int a = aLo; a <= aHi; a++)
                    ext += Q(a, x - 1) * Q(y + 1, a + w - 1) / zw[a];
                ext *= usp[u];
                double p = (ext + (run + direct[u - 1][y]) / outsideNorm).ToDouble() / (aHi - aLo + 1);
                result[y][u - 1] = Math.Min(p, 1.0); // round-off guard
            }
        }
    }

    #endregion
}
