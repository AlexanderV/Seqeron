namespace Seqeron.Genomics.Analysis;

// HMMER3 acceleration pipeline filters (B10 R4-WP11b, A21-37): MSV (generic_msv.c p7_GMSV), bias filter HMM (p7_bg.c
// p7_bg_SetFilter / p7_bg_FilterScore, easel esl_hmm.c esl_hmm_Forward), local multihit Viterbi (generic_viterbi.c p7_GViterbi)
// and the cascade of p7_pipeline.c p7_Pipeline (F1 0.02 MSV, bias, F2 1e-3 Viterbi, F3 1e-5 Forward, thresholds from the
// STATS LOCAL lines of the profile). Additive: the existing scores and searches are unchanged.
//
// The cascade thresholds the integer filters of the binary: MsvFilterScore = p7_MSVFilter (8-bit, scale 3/ln2, final "-3.0" instead of the exact
// N/C/J loop costs) and ViterbiFilterScore = p7_ViterbiFilter (16-bit). MsvScore / LocalViterbiScore are the generic float p7_GMSV / p7_GViterbi.
// The cascade (MsvFilterScore, BiasFilterScore, ViterbiFilterScore, Forward, the bit scores and the STATS parameters) runs in the float variables of the C code, so a P-value
// equals that of hmmsearch to the last bit and a threshold next to it decides the same way (B14 R2-6).
// Degenerate letters B, J, Z, X score as the background-weighted expectation of their members (R19d, F1389); the nonresidue and unknown letters score 0 (odds 1).
public sealed partial class Plan7ProfileHmm
{
    /// <summary>Thresholds of the HMMER filter cascade (<c>hmmsearch --F1 --F2 --F3 --max --nobias</c>).</summary>
    /// <param name="HmmerFilters">true (default, <c>hmmsearch</c> default): apply the cascade; false = all sequences pass (as <c>--max</c>).</param>
    /// <param name="F1">MSV stage: promote when P ≤ F1 (<c>--F1</c>, default 0.02).</param>
    /// <param name="F2">Viterbi stage: promote when P ≤ F2 (<c>--F2</c>, default 1e-3).</param>
    /// <param name="F3">Forward stage: promote when P ≤ F3 (<c>--F3</c>, default 1e-5).</param>
    /// <param name="BiasFilter">Use the biased-composition filter HMM (<c>--nobias</c> = false, default true).</param>
    public sealed record Plan7SearchOptions(
        bool HmmerFilters = true, double F1 = 0.02, double F2 = 1e-3, double F3 = 1e-5, bool BiasFilter = true)
    {
        /// <summary><c>--max</c>: all heuristic filters off (F1 = F2 = F3 = 1, no bias filter).</summary>
        public static Plan7SearchOptions Max { get; } = new(false, 1.0, 1.0, 1.0, false);
    }

    /// <summary>Outcome of the filter cascade for one sequence (bit scores, P-values per stage; NaN when a stage was not run).</summary>
    /// <param name="Passed">The sequence reaches domain definition.</param>
    /// <param name="FailedStage">0 = passed, 1 = MSV, 2 = bias-corrected MSV, 3 = Viterbi, 4 = Forward.</param>
    /// <param name="MsvBits">MSV bit score against null1.</param>
    /// <param name="MsvP">MSV P-value (null1).</param>
    /// <param name="MsvBiasP">MSV P-value with the filter-HMM null (NaN without bias filter).</param>
    /// <param name="ViterbiP">Viterbi P-value (NaN when skipped because the MSV P ≤ F2 or not reached).</param>
    /// <param name="ForwardP">Forward P-value (NaN when not reached).</param>
    /// <param name="FilterBits">Filter-HMM null score in bits relative to null1.</param>
    public readonly record struct HmmerFilterResult(
        bool Passed, int FailedStage, double MsvBits, double MsvP, double MsvBiasP, double ViterbiP, double ForwardP, double FilterBits);

    // p7_bg_SetFilter sets t[0] from L0 = 400, but p7_bg_SetLength (called per sequence, before the pipeline) overwrites t[0] = (p1, 1 - p1).
    private const double FilterPi1 = 0.001;      // p7_bg_SetFilter: pi[1]

    /// <summary>
    /// MSV score in nats (<c>generic_msv.c</c> <c>p7_GMSV</c>, multihit <c>nu</c> = 2): ungapped local alignments, B→M_k = 2/(M(M+1)),
    /// E→J = ln((nu−1)/nu), E→C = ln(1/nu), N/J/C loops ln(L/(L+3)), moves ln(3/(L+3)).
    /// </summary>
    public double MsvScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        int n = sequence.Length, m = Length;
        if (n == 0) return double.NegativeInfinity;
        const double nu = 2.0;
        double tloop = Math.Log((double)n / (n + 3)), tmove = Math.Log(3.0 / (n + 3));
        double tbmk = Math.Log(2.0 / ((double)m * (m + 1)));
        double tej = Math.Log((nu - 1.0) / nu), tec = Math.Log(1.0 / nu);
        double xN = 0.0, xB = tmove, xJ = double.NegativeInfinity, xC = double.NegativeInfinity;
        var prev = NegRow(m);
        var cur = NegRow(m);
        for (int i = 1; i <= n; i++)
        {
            int x = ResidueOf(sequence[i - 1]);
            double xE = double.NegativeInfinity;
            cur[0] = double.NegativeInfinity;
            for (int k = 1; k <= m; k++)
            {
                cur[k] = Add(Math.Max(prev[k - 1], Add(xB, tbmk)), EmissionLogOddsHmmer(_matchEmissionLn[k], x));
                xE = Math.Max(xE, cur[k]);
            }
            double nJ = Math.Max(Add(xJ, tloop), Add(xE, tej));
            double nC = Math.Max(Add(xC, tloop), Add(xE, tec));
            double nN = xN + tloop;
            xB = Math.Max(nN + tmove, Add(nJ, tmove));
            xJ = nJ; xC = nC; xN = nN;
            (prev, cur) = (cur, prev);
        }
        return Add(xC, tmove);
    }

    /// <summary>
    /// MSV score in nats of the 8-bit SSE filter (<c>impl_sse/msvfilter.c</c> <c>p7_MSVFilter</c>, including the exact shortcut of <c>p7_SSVFilter</c>) that <c>p7_Pipeline</c>
    /// actually thresholds: costs in 1/3-bit units (<c>mf_conversion</c>: scale 3/ln 2, base 190, bias = rounded maximum residue score, rounded
    /// B→M / E→C / J→B costs), unsigned saturating arithmetic, the N/C/J loops replaced by the constant −3 nats. The striped layout has no lazy loop
    /// in MSV, so the cell recurrence below is the same integer computation. Returns <c>+∞</c> where the filter reports an overflow (a certain hit).
    /// The generic float <see cref="MsvScore"/> differs from it by several bits on repetitive targets (F2002).
    /// </summary>
    public double MsvFilterScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        int n = sequence.Length, m = Length;
        if (n == 0) return double.NegativeInfinity;
        const float scale = (float)(3.0 / Ln2);
        const int baseB = 190;
        var profile = Sse;
        int[] dsq = SseDigitize(sequence);

        static int RoundCost(float s) => (int)-MathF.Round(s, MidpointRounding.AwayFromZero);
        int Unbiased(float sc) { int c = RoundCost(scale * sc); return c > 255 ? 255 : c; }

        float maxScore = 0f;
        for (int x = 0; x < 20; x++)
        {
            var r = profile.MatchScores(x);
            for (int k = 1; k <= m; k++) if (r[k] > maxScore) maxScore = r[k];
        }

        int bias = Unbiased(-maxScore);
        var rbv = new Dictionary<int, byte[]>();
        byte[] Cost(int x)
        {
            if (rbv.TryGetValue(x, out var c)) return c;
            var row = profile.MatchScores(x);
            c = new byte[m + 1];
            for (int k = 1; k <= m; k++)
            {
                if (float.IsNegativeInfinity(row[k])) { c[k] = 255; continue; }
                int cost = RoundCost(scale * row[k]);
                c[k] = (byte)(cost > 255 - bias ? 255 : cost + bias);
            }

            return rbv[x] = c;
        }

        int tbm = Unbiased(MathF.Log(2.0f / ((float)m * (m + 1)))), tec = Unbiased(MathF.Log(0.5f)), tjb = Unbiased(MathF.Log(3.0f / (n + 3)));
        static int Sat(int v) => Math.Clamp(v, 0, 255);
        var dp = new int[m + 1];
        var next = new int[m + 1];
        int xJ = 0, xB = Sat(baseB - (tjb + tbm));
        for (int i = 1; i <= n; i++)
        {
            var cost = Cost(dsq[i]);
            int xE = 0;
            for (int k = 1; k <= m; k++)
            {
                int sv = Sat(Math.Max(dp[k - 1], xB) + bias);
                sv = Sat(sv - cost[k]);
                next[k] = sv;
                if (sv > xE) xE = sv;
            }

            if (xE + bias >= 255) return double.PositiveInfinity;
            (dp, next) = (next, dp);
            xE = Sat(xE - tec);
            if (xE > xJ) xJ = xE;
            xB = Sat(Math.Max(baseB, xJ) - (tjb + tbm));
        }

        // p7_SSVFilter answers first and counts the empty diagonal, so its score is not below that of a zero-score match (seen when every residue scores
        // negative, e.g. a target of X only). It declines, and the MSV recurrence decides alone, when the costs add up to 127 or the J state may have been used.
        if (tjb + tbm + tec + bias < 127) xJ = Math.Max(xJ, baseB - tjb - tbm - tec);
        return ((float)(xJ - tjb) - baseB) / scale - 3f;
    }

    private static short Wordify(float scale, float sc)
    {
        float r = MathF.Round(scale * sc, MidpointRounding.AwayFromZero);
        if (r >= 32767f) return 32767;
        return r <= -32768f ? (short)-32768 : (short)r;
    }

    /// <summary>
    /// Viterbi score in nats of the 16-bit SSE filter (<c>impl_sse/vitfilter.c</c> <c>p7_ViterbiFilter</c>) that <c>p7_Pipeline</c> thresholds: scores in 1/500-bit units
    /// (<c>vf_conversion</c>: scale 500/ln 2, base 12000, rounded, transitions clipped at 0 and II at −1, −32768 = −∞), saturating signed arithmetic, N/C/J loops
    /// replaced by the −3 nat constant, and the "lazy F" rule: D→D paths are evaluated on a row only when <c>Dmax + ddbound &gt; xB</c>
    /// (otherwise the row keeps the M→D contributions alone). Returns <c>+∞</c> on overflow, <c>−∞</c> when C is never reached.
    /// </summary>
    public double ViterbiFilterScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        int n = sequence.Length, m = Length;
        if (n == 0) return double.NegativeInfinity;
        const int NegInf = -32768, BaseW = 12000;
        float scale = (float)(500.0 / Ln2);
        int Ws(float score) => Wordify(scale, score);
        static int AddS(int a, int b) => Math.Clamp(a + b, -32768, 32767);

        var profile = Sse;
        int[] dsq = SseDigitize(sequence);
        int Transition(int k, int t) => k < 1 ? NegInf : Ws(profile.TransitionScore(k, t));

        // transitions into node k (index k = 1..M): B->M_k, M_{k-1}->M_k, I_{k-1}->M_k, D_{k-1}->M_k; out of node k: M->D_{k+1}, M->I_k, I->I_k, D->D_{k+1}
        var tBM = new int[m + 2]; var tMM = new int[m + 2]; var tIM = new int[m + 2]; var tDM = new int[m + 2];
        var tMD = new int[m + 2]; var tMI = new int[m + 2]; var tII = new int[m + 2]; var tDD = new int[m + 2];
        for (int k = 1; k <= m; k++)
        {
            tBM[k] = Math.Min(0, Ws(profile.EntryScore(k)));
            tMM[k] = Math.Min(0, Transition(k - 1, TMM));
            tIM[k] = Math.Min(0, Transition(k - 1, TIM));
            tDM[k] = Math.Min(0, Transition(k - 1, TDM));
            bool inner = k < m;
            tMD[k] = inner ? Math.Min(0, Transition(k, TMD)) : NegInf;
            tMI[k] = inner ? Math.Min(0, Transition(k, TMI)) : NegInf;
            tII[k] = inner ? Math.Min(-1, Transition(k, TII)) : NegInf;
            tDD[k] = inner ? Math.Min(0, Transition(k, TDD)) : NegInf;
        }

        int ddBound = NegInf;
        for (int k = 2; k < m - 1; k++)
        {
            int tmp = Transition(k, TDD) + Transition(k + 1, TDM) - Ws(profile.EntryScore(k + 2));
            if (tmp > ddBound) ddBound = tmp;
        }

        int xwNMove = Ws(MathF.Log(SseLengthModel.For(n, multihit: true).Move)), xwEMove = Ws(MathF.Log(0.5f)), xwELoop = xwEMove;
        var rows = new Dictionary<int, int[]>();
        int[] Emit(int x)
        {
            if (rows.TryGetValue(x, out var e)) return e;
            var f = profile.MatchScores(x);
            e = new int[m + 1];
            for (int k = 1; k <= m; k++) e[k] = float.IsNegativeInfinity(f[k]) ? NegInf : Wordify(scale, f[k]);
            return rows[x] = e;
        }

        var pM = new int[m + 1]; var pI = new int[m + 1]; var pD = new int[m + 1];
        var cM = new int[m + 1]; var cI = new int[m + 1]; var cD = new int[m + 1];
        Array.Fill(pM, NegInf); Array.Fill(pI, NegInf); Array.Fill(pD, NegInf);
        int xN = BaseW, xB = xN + xwNMove, xJ = NegInf, xC = NegInf;
        for (int i = 1; i <= n; i++)
        {
            var emit = Emit(dsq[i]);
            int xE = NegInf, dmax = NegInf;
            cM[0] = cI[0] = cD[0] = NegInf;
            for (int k = 1; k <= m; k++)
            {
                int sv = AddS(xB, tBM[k]);
                sv = Math.Max(sv, AddS(pM[k - 1], tMM[k]));
                sv = Math.Max(sv, AddS(pI[k - 1], tIM[k]));
                sv = Math.Max(sv, AddS(pD[k - 1], tDM[k]));
                sv = AddS(sv, emit[k]);
                cM[k] = sv;
                if (sv > xE) xE = sv;
                cI[k] = Math.Max(AddS(pM[k], tMI[k]), AddS(pI[k], tII[k]));
            }

            // M->D contributions: D(i,k+1) = M(i,k) + tMD[k]
            cD[1] = NegInf;
            for (int k = 1; k < m; k++)
            {
                cD[k + 1] = AddS(cM[k], tMD[k]);
                if (cD[k + 1] > dmax) dmax = cD[k + 1];
            }

            if (xE >= 32767) return double.PositiveInfinity;
            xC = Math.Max(xC, xE + xwEMove);
            xJ = Math.Max(xJ, xE + xwELoop);
            xB = Math.Max(xJ + xwNMove, xN + xwNMove);
            if (dmax + ddBound > xB)
                for (int k = 2; k <= m; k++) cD[k] = Math.Max(cD[k], AddS(cD[k - 1], tDD[k - 1]));
            (pM, cM) = (cM, pM); (pI, cI) = (cI, pI); (pD, cD) = (cD, pD);
        }

        return xC > NegInf ? ((float)xC + xwNMove - BaseW) / scale - 3f : double.NegativeInfinity;
    }

    /// <summary>MSV bit score of the 8-bit filter (<see cref="MsvFilterScore"/>) against the null1 model: the <c>seq_score</c> that <c>p7_Pipeline</c> turns into the stage-1 P-value.</summary>
    public double MsvFilterBitScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return sequence.Length == 0 ? double.NegativeInfinity : (MsvFilterScore(sequence) - NullOneScore(sequence.Length)) / Ln2;
    }

    /// <summary>MSV bit score against the null1 model: <c>(msv − nullsc) / ln 2</c> (the <c>seq_score</c> of the first pipeline stage).</summary>
    public double MsvBitScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (sequence.Length == 0) return double.NegativeInfinity;
        return (MsvScore(sequence) - NullOneScore(sequence.Length)) / Ln2;
    }

    /// <summary>
    /// Local multihit Viterbi score in nats (<c>generic_viterbi.c</c> <c>p7_GViterbi</c> of the local-multihit profile, nj = 1): the
    /// maximum of the same paths that <see cref="LocalForwardScore"/> sums (E collects M_k and D_M; D_k→E never wins in local mode).
    /// </summary>
    public double LocalViterbiScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        int n = sequence.Length, m = Length;
        if (n == 0) return double.NegativeInfinity;
        double[] bm = LocalEntryLn();
        double pmove = (2.0 + MultihitNj) / (n + 2.0 + MultihitNj);
        double xLoop = Math.Log(1.0 - pmove), xMove = Math.Log(pmove), eMove = -Ln2, eLoop = -Ln2;
        double xN = 0.0, xB = xMove, xJ = double.NegativeInfinity, xC = double.NegativeInfinity;
        double[] pM = NegRow(m), pI = NegRow(m), pD = NegRow(m);
        double[] cM = NegRow(m), cI = NegRow(m), cD = NegRow(m);
        for (int i = 1; i <= n; i++)
        {
            int x = ResidueOf(sequence[i - 1]);
            cM[0] = cI[0] = cD[0] = double.NegativeInfinity;
            double xE = double.NegativeInfinity;
            for (int k = 1; k <= m; k++)
            {
                double sc = Math.Max(Add(pM[k - 1], _transitionLn[k - 1][TMM]), Add(pI[k - 1], _transitionLn[k - 1][TIM]));
                sc = Math.Max(sc, Add(pD[k - 1], _transitionLn[k - 1][TDM]));
                sc = Math.Max(sc, Add(xB, bm[k]));
                cM[k] = Add(sc, EmissionLogOddsHmmer(_matchEmissionLn[k], x));
                if (k < m)
                {
                    xE = Math.Max(xE, cM[k]);
                    cI[k] = Math.Max(Add(pM[k], _transitionLn[k][TMI]), Add(pI[k], _transitionLn[k][TII]));
                }
                else cI[k] = double.NegativeInfinity;
                cD[k] = k == 1 ? double.NegativeInfinity
                    : Math.Max(Add(cM[k - 1], _transitionLn[k - 1][TMD]), Add(cD[k - 1], _transitionLn[k - 1][TDD]));
            }
            xE = Math.Max(Math.Max(xE, cM[m]), cD[m]);
            double nJ = Math.Max(Add(xJ, xLoop), Add(xE, eLoop));
            double nC = Math.Max(Add(xC, xLoop), Add(xE, eMove));
            double nN = xN + xLoop;
            xB = Math.Max(nN + xMove, Add(nJ, xMove));
            xJ = nJ; xC = nC; xN = nN;
            (pM, cM) = (cM, pM); (pI, cI) = (cI, pI); (pD, cD) = (cD, pD);
        }
        return Add(xC, xMove);
    }

    /// <summary>
    /// Filter null score in nats (<c>p7_bg_FilterScore</c>): Forward score of the two-state filter HMM (state 0 = background composition,
    /// state 1 = the model's COMPO composition; <c>t[0] = (p1, 1−p1)</c> with <c>p1 = L/(L+1)</c>, <c>t[1] = (1/(L1+1), L1/(L1+1))</c>,
    /// <c>L1 = M/8</c>, <c>π = (0.999, 0.001)</c>) relative to the iid background, plus the null1 length term <c>L ln p1 + ln(1−p1)</c>.
    /// Single precision, operation by operation as in HMMER.
    /// </summary>
    public double BiasFilterScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        int n = sequence.Length;
        if (n == 0) return NullOneScore(0);
        float p1 = (float)n / (float)(n + 1);
        float l1 = (float)(Length / 8.0);
        float t00 = p1, t01 = 1f - p1, t10 = 1f / (l1 + 1f), t11 = l1 / (l1 + 1f);

        float logsc = 0f;
        float d0 = 0f, d1 = 0f;
        for (int i = 1; i <= n; i++)
        {
            float odds = BiasFilterOdds(_compoProb, ResidueOf(sequence[i - 1])); // state 0: 1
            float n0 = i == 1 ? (float)(1.0 - FilterPi1) : d0 * t00 + d1 * t10;
            float n1 = odds * (i == 1 ? (float)FilterPi1 : d0 * t01 + d1 * t11);
            float max = Math.Max(n0, n1);
            d0 = n0 / max; d1 = n1 / max;
            logsc += (float)Math.Log(max);
        }
        logsc += (float)Math.Log(d0 + d1); // transitions into the end state are 1.0
        return logsc + (float)n * MathF.Log(p1) + MathF.Log((float)(1.0 - p1));
    }

    /// <summary>
    /// The filter cascade of <c>p7_Pipeline</c> for one sequence: MSV (P ≤ F1), bias-filtered MSV (P ≤ F1), Viterbi (skipped when the MSV P
    /// is already ≤ F2; P ≤ F2), Forward against the filter-HMM null (P ≤ F3). An uncalibrated profile (no STATS lines) cannot compute
    /// P-values and passes. Thresholds default to <c>hmmsearch</c>'s.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A filter limit is NaN.</exception>
    public HmmerFilterResult RunHmmerFilters(string sequence, Plan7SearchOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        var o = options ?? new Plan7SearchOptions();
        if (double.IsNaN(o.F1) || double.IsNaN(o.F2) || double.IsNaN(o.F3))
            throw new ArgumentOutOfRangeException(nameof(options), "The filter limits F1, F2 and F3 must be numbers.");
        int n = sequence.Length;
        if (n == 0 || !o.HmmerFilters || Statistics is not { } st)
            return new HmmerFilterResult(true, 0, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN);

        static double Gumbel(float bits, double mu, double lambda) => GumbelSurvival(bits, (float)mu, (float)lambda);

        float nullsc = FloatNullOneScore(n);
        float usc = (float)MsvFilterScore(sequence);
        float msvBits = ToBits(usc, nullsc);
        double p = Gumbel(msvBits, st.MsvMu, st.MsvLambda);
        double msvP = p, biasP = double.NaN, vitP = double.NaN, fwdP = double.NaN;
        float filtersc = nullsc;
        if (p > o.F1) return new HmmerFilterResult(false, 1, msvBits, msvP, biasP, vitP, fwdP, double.NaN);

        if (o.BiasFilter)
        {
            filtersc = (float)BiasFilterScore(sequence);
            p = biasP = Gumbel(ToBits(usc, filtersc), st.MsvMu, st.MsvLambda);
            if (p > o.F1) return new HmmerFilterResult(false, 2, msvBits, msvP, biasP, vitP, fwdP, ToBits(filtersc, nullsc));
        }
        double filterBits = ToBits(filtersc, nullsc);

        if (p > o.F2)
        {
            float vfsc = (float)ViterbiFilterScore(sequence);
            p = vitP = Gumbel(ToBits(vfsc, filtersc), st.ViterbiMu, st.ViterbiLambda);
            if (p > o.F2) return new HmmerFilterResult(false, 3, msvBits, msvP, biasP, vitP, fwdP, filterBits);
        }

        float fwdsc = Sse.Forward(SseDigitize(sequence), 1, SseLengthModel.For(n, multihit: true), Sse.NewMatrix(n, full: false)); // p7_ForwardParser
        if (float.IsNaN(fwdsc)) fwdsc = float.NegativeInfinity; // eslERANGE: no alignment has a nonzero probability
        fwdP = ExponentialSurvival(ToBits(fwdsc, filtersc), (float)st.ForwardTau, (float)st.ForwardLambda);
        if (fwdP > o.F3) return new HmmerFilterResult(false, 4, msvBits, msvP, biasP, vitP, fwdP, filterBits);
        return new HmmerFilterResult(true, 0, msvBits, msvP, biasP, vitP, fwdP, filterBits);
    }

    /// <summary>
    /// <see cref="SearchSequence(string)"/> behind the HMMER filter cascade of <paramref name="options"/> (<c>p7_Pipeline</c>): a sequence
    /// that fails a filter yields <c>null</c>, as <c>hmmsearch</c> reports nothing for it.
    /// </summary>
    public SequenceHit? SearchSequence(string sequence, Plan7SearchOptions options)
    {
        ArgumentNullException.ThrowIfNull(options);
        return RunHmmerFilters(sequence, options).Passed ? SearchSequence(sequence) : null;
    }

    // Emission odds of the biased-composition state of the filter HMM relative to the null state (esl_hmm.c esl_hmm_Configure with fq = bg->f): compo[x] / bg[x]
    // for a residue; for a degenerate code Σ_{y in degen(x)} compo[y] / Σ_{y in degen(x)} bg[y] (X = 1 over the 20 residues' sums, B = D|N, J = I|L, Z = Q|E);
    // the nonresidue and unknown letters score 1 (the null state's odds are 1 for every code).
    private static float BiasFilterOdds(float[] compo, int code)
    {
        if (code < 0) return 1f;
        if (code < DegenerateFirst) return compo[code] / (float)HmmerAminoBackground[code];
        float num = 0f, den = 0f;
        foreach (int y in DegenMembers[code - DegenerateFirst])
        {
            num += compo[y];
            den += (float)HmmerAminoBackground[y];
        }

        return num / den;
    }
}
