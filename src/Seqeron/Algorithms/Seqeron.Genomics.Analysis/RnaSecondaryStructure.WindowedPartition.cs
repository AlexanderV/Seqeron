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
    /// W &gt; n is set to n and L &gt; W is set to W. Same <c>pf_scale</c> as the whole-sequence region probability
    /// (ViennaRNA's default for an unknown MFE).
    /// </para>
    /// </remarks>
    /// <param name="sequence">RNA (or DNA; T read as U) sequence; case-insensitive. Characters other than A/C/G/U/T never pair.</param>
    /// <param name="windowSize">Window size W ≥ 2 (RNAplfold <c>-W</c>; TargetScan uses 80).</param>
    /// <param name="maxBasePairSpan">Maximum base-pair span L ≥ 2 (RNAplfold <c>-L</c>; TargetScan uses 40); larger values are set to W.</param>
    /// <param name="maxUnpairedLength">Largest region length u (RNAplfold <c>-u</c>; TargetScan uses 14 within 20), 0 ≤ u ≤ W.</param>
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
    public static WindowedPartitionResult CalculateWindowedPartition(
        string sequence, int windowSize, int maxBasePairSpan, int maxUnpairedLength,
        int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        var model = ModelFor(temperature);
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
        int maxU = maxUnpairedLength;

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
        double rt = model.RT;

        // pf_scale: ViennaRNA's default for an unknown MFE (params.c, vrna_exp_params_rescale), as in
        // ViennaRNA; a window ensemble that still leaves the double range is retried with a stronger or a weaker scale.
        double ePerNt = (-185.0 + (temperature - TurnerModel.ReferenceTemperatureKelvin) * 7.27) / 1000.0;
        PfInside? inside = null;
        double[]? q = null;
        double[]? zw = null;
        double[]? ext = null;
        // A boost > 1 cures overflow; a boost < 1 (0 = unscaled) cures the underflow of long, weakly structured windows,
        // where repeated multiplication by us leaves a stuck subnormal rather than 0 (hence the guard, not "> 0").
        foreach (double boost in new[] { 1.0, 0.5, 1.6, 0.25, 2.5, 0.1, 4.0, 0.0, 8.0 })
        {
            double us = Math.Min(1.0, Math.Exp(boost * PfScaleFactor * ePerNt / rt));
            inside = FillPartitionInside(model, s, n, minLoopSize, us, maxSpan: l, computeExterior: false, ct: cancellationToken);
            (q, zw, ext) = FillWindowExterior(model, s, n, minLoopSize, w, inside, cancellationToken);
            if (zw.All(z => double.IsFinite(z) && z > PfUnderflowGuard)) break;
            inside = null;
        }
        if (inside is null || q is null || zw is null || ext is null)
            throw new InvalidOperationException("The windowed partition function left the range of a double at every pf_scale.");

        int stride = inside.Stride;
        int ixV(int a, int b) => a * stride + (b - a);
        // Q(a,b): exterior-loop partition function of the segment [a,b]; empty segment (b = a−1) = 1.
        double Q(int a, int b) => b < a ? 1.0 : q[a * w + (b - a)];

        // Window-summed outside weight of the exterior loop of pair (i,j).
        double ExteriorOutside(int i, int j)
        {
            int aLo = Math.Max(0, j - w + 1), aHi = Math.Min(i, n - w);
            double sum = 0.0;
            for (int a = aLo; a <= aHi; a++)
                sum += Q(a, i - 1) * Q(j + 1, a + w - 1) / zw[a];
            return sum * ext[ixV(i, j)];
        }

        var runs = maxU > 0
            ? new PfInteriorRuns { Left = new double[TableSize(n, Dp_MAXLOOP + 1)], Right = new double[TableSize(n, Dp_MAXLOOP + 1)] }
            : null;
        var outside = ComputeOutside(model, s, n, minLoopSize, inside, ExteriorOutside, 1.0, runs, cancellationToken);

        // Pair probabilities: window sum / number of windows containing the pair (probability_correction).
        for (int i = 0; i < n; i++)
            for (int j = i + minLoopSize + 1; j < n && j - i + 1 <= l; j++)
            {
                double sum = outside.Prob[ixV(i, j)];
                if (!(sum > 0)) continue;
                int howOften = Math.Min(i, n - w) - Math.Max(0, j - w + 1) + 1;
                double p = sum / howOften;
                bpp[(i, j)] = p > 1.0 ? 1.0 : p; // round-off guard
            }

        if (maxU > 0)
            FillWindowedUnpaired(model, s, n, minLoopSize, w, maxU, inside, outside, runs!, Q, zw, unpaired, cancellationToken);

        return new WindowedPartitionResult(w, l, maxU, temperature, unpaired, bpp);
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
    {
        if (maxUnpairedLength < 1)
            throw new ArgumentOutOfRangeException(nameof(maxUnpairedLength), "Unpaired region length must be at least 1.");
        return CalculateWindowedPartition(sequence, windowSize, maxBasePairSpan, maxUnpairedLength, minLoopSize, temperature, cancellationToken)
            .UnpairedProbabilities;
    }

    // Per-segment exterior-loop partition functions Q(a,b) for b − a < w (band storage a*w + (b−a)):
    //   Q(a,b) = Q(a,b−1)·us + Σ_k Q(a,k−1)·V̂(k,b)·e^{−Ext(k,b)/RT}   (ViennaRNA exp_E_ext_fast, q_local)
    // with the stems dangling onto the real neighbours of the sequence; also Q of every full window and e^{−Ext/RT} per pair.
    private static (double[] Q, double[] Zw, double[] Ext) FillWindowExterior(
        TurnerModel m, byte[] s, int n, int minLoopSize, int w, PfInside f, CancellationToken ct = default)
    {
        double rt = m.RT, us = f.Us;
        int stride = f.Stride;
        var ve = new double[n * stride];   // V̂(k,b)·e^{−Ext(k,b)/RT}
        var ext = new double[n * stride];  // e^{−Ext(k,b)/RT} of every pair that can form
        for (int k = 0; k < n; k++)
            for (int b = k + minLoopSize + 1; b < n && b - k + 1 <= stride; b++)
            {
                double v = f.V[f.Ix(k, b)];
                if (v <= 0) continue;
                double e = Math.Exp(-m.ExteriorStem(s, k, b) / rt);
                ext[f.Ix(k, b)] = e;
                ve[f.Ix(k, b)] = v * e;
            }

        var q = new double[TableSize(n, w)];
        for (int a = 0; a < n; a++)
        {
            ct.ThrowIfCancellationRequested(); // one poll per segment start
            for (int b = a; b < n && b - a < w; b++)
            {
                double acc = (b > a ? q[a * w + (b - 1 - a)] : 1.0) * us; // b unpaired
                for (int k = Math.Max(a, b - stride + 1); k <= b - minLoopSize - 1; k++)
                {
                    double x = ve[f.Ix(k, b)];
                    if (x > 0) acc += (k > a ? q[a * w + (k - 1 - a)] : 1.0) * x;
                }
                q[a * w + (b - a)] = acc;
            }
        }

        var zw = new double[Math.Max(0, n - w + 1)];
        for (int a = 0; a < zw.Length; a++) zw[a] = q[a * w + (w - 1)];
        return (q, zw, ext);
    }

    // Region-unpaired probabilities (compute_pU) from the window-summed outside weights; see CalculateWindowedPartition.
    private static void FillWindowedUnpaired(
        TurnerModel m, byte[] s, int n, int minLoopSize, int w, int maxU,
        PfInside f, PfOutside o, PfInteriorRuns runs, Func<int, int, double> Q, double[] zw, double[][] result,
        CancellationToken ct = default)
    {
        const int MAXLOOP = Dp_MAXLOOP;
        double rt = m.RT;
        int stride = f.Stride;
        double[] usp = f.Usp;
        int ix(int a, int b) => a * stride + (b - a);

        // total[u−1][y]: weight of all structures (summed over windows) with region (y−u+1..y) unpaired inside a loop of a pair;
        // unpaired runs [rs, rt] of a loop are added as range updates over the region ends (difference array).
        var diff = new double[maxU][];
        for (int u = 0; u < maxU; u++) diff[u] = new double[n + 2];
        var direct = new double[maxU][];
        for (int u = 0; u < maxU; u++) direct[u] = new double[n];

        void AddRun(int runStart, int runEnd, double g)
        {
            if (!(g > 0)) return;
            int len = runEnd - runStart + 1;
            for (int u = 1; u <= Math.Min(maxU, len); u++)
            {
                diff[u - 1][runStart + u - 1] += g;
                diff[u - 1][runEnd + 1] -= g;
            }
        }

        // Hairpin loop closed by (i,j): the whole loop interior i+1..j−1 is one unpaired run.
        for (int i = 0; i < n; i++)
        {
            ct.ThrowIfCancellationRequested();
            for (int j = i + minLoopSize + 1; j < n && j - i + 1 <= stride; j++)
            {
                double vo = o.Vo[ix(i, j)];
                if (!(vo > 0) || !(f.V[ix(i, j)] > 0)) continue;
                AddRun(i + 1, j - 1, vo * Math.Exp(-m.HairpinTerm(s, i, j) / rt) * usp[j - i + 1]);
            }
        }

        // Strands of bulge / interior loops (aggregated while the outside recursion enumerated the loops).
        for (int p = 0; p < n; p++)
            for (int len = 1; len <= MAXLOOP; len++)
            {
                AddRun(p + 1, p + len, runs.Left[p * (MAXLOOP + 1) + len]);
                AddRun(p + 1, p + len, runs.Right[p * (MAXLOOP + 1) + len]);
            }

        // Multiloops. Leading run [a,k−1] before the first branch: the us^(k−a) term of ŴM(a,j) = Σ_k [us^(k−a) + ŴM(a,k−1)]·ŴM1(k,j).
        var lead = new double[stride + 1];
        for (int a = 1; a < n - 1; a++)
        {
            ct.ThrowIfCancellationRequested();
            Array.Clear(lead);
            for (int j = a + minLoopSize + 1; j < n - 1 && j - a + 1 <= stride; j++)
            {
                double wo = o.Wmo[ix(a, j)];
                if (wo <= 0) continue;
                for (int k = a + 1; k <= j - minLoopSize - 1; k++)
                    lead[k - a] += wo * f.Wm1[ix(k, j)];
            }
            for (int len = 1; len < lead.Length; len++)
                if (lead[len] > 0) AddRun(a, a + len - 1, lead[len] * usp[len]);
        }

        // Trailing run [x,y] after the branch that starts at k: the chain ŴM1(k,x−1)·us^u → ŴM1(k,y) of ŴM1(k,y) = ŴM1(k,y−1)·us + …;
        // Ōg(k,y) already sums the continuations of the run beyond y (ŴM1(k,y') for y' ≥ y).
        for (int k = 1; k < n - 1; k++)
        {
            ct.ThrowIfCancellationRequested();
            for (int y = k + minLoopSize + 2; y < n - 1 && y - k + 1 <= stride; y++)
            {
                double wo = o.Go[ix(k, y)];
                if (wo <= 0) continue;
                for (int u = 1; u <= maxU; u++)
                {
                    int x = y - u + 1;
                    if (x - 1 < k + minLoopSize + 1) break;
                    direct[u - 1][y] += wo * f.Wm1[ix(k, x - 1)] * usp[u];
                }
            }
        }

        // Combine with the exterior-loop term and normalise by the number of windows containing the region.
        for (int u = 1; u <= maxU; u++)
        {
            double run = 0.0;
            for (int y = 0; y < n; y++)
            {
                run += diff[u - 1][y];
                int x = y - u + 1;
                if (x < 0) continue;
                int aLo = Math.Max(0, y - w + 1), aHi = Math.Min(x, n - w);
                double ext = 0.0;
                for (int a = aLo; a <= aHi; a++)
                    ext += Q(a, x - 1) * Q(y + 1, a + w - 1) / zw[a];
                ext *= usp[u];
                double p = (ext + run + direct[u - 1][y]) / (aHi - aLo + 1);
                result[y][u - 1] = Math.Clamp(p, 0.0, 1.0);
            }
        }
    }

    #endregion
}
