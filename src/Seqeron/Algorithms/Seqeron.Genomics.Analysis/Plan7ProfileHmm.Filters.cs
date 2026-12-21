namespace Seqeron.Genomics.Analysis;

// HMMER3 acceleration pipeline filters (B10 R4-WP11b, A21-37): MSV (generic_msv.c p7_GMSV), bias filter HMM (p7_bg.c
// p7_bg_SetFilter / p7_bg_FilterScore, easel esl_hmm.c esl_hmm_Forward), local multihit Viterbi (generic_viterbi.c p7_GViterbi)
// and the cascade of p7_pipeline.c p7_Pipeline (F1 0.02 MSV, bias, F2 1e-3 Viterbi, F3 1e-5 Forward, thresholds from the
// STATS LOCAL lines of the profile). Additive: the existing scores and searches are unchanged.
//
// Differences from the binary (documented): HMMER runs the SIMD filters p7_MSVFilter (8-bit, scale 3/ln2, final "-3.0" instead of
// the exact N/C/J loop costs) and p7_ViterbiFilter (16-bit), which approximate the generic float routines used here (the generic
// p7_GMSV / p7_GViterbi are the reference implementations the SIMD code is tested against); a borderline P-value can differ.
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
    /// </summary>
    public double BiasFilterScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        int n = sequence.Length;
        if (n == 0) return NullOneScore(0);
        double p1 = (double)n / (n + 1);
        double l1 = Length / 8.0;
        double[,] t = { { p1, 1.0 - p1 }, { 1.0 / (l1 + 1.0), l1 / (l1 + 1.0) } };
        double[] pi = { 1.0 - FilterPi1, FilterPi1 };
        var compo = new double[20];
        for (int a = 0; a < 20; a++) compo[a] = Math.Exp(_backgroundLn[a]);

        double logsc = 0.0;
        double d0 = 0, d1 = 0;
        for (int i = 1; i <= n; i++)
        {
            int x = ResidueOf(sequence[i - 1]);
            double eo0 = 1.0, eo1 = BiasFilterOdds(compo, x);
            double n0, n1;
            if (i == 1) { n0 = eo0 * pi[0]; n1 = eo1 * pi[1]; }
            else
            {
                n0 = (d0 * t[0, 0] + d1 * t[1, 0]) * eo0;
                n1 = (d0 * t[0, 1] + d1 * t[1, 1]) * eo1;
            }
            double max = Math.Max(n0, n1);
            d0 = n0 / max; d1 = n1 / max;
            logsc += Math.Log(max);
        }
        logsc += Math.Log(d0 + d1); // transitions into the end state are 1.0
        return logsc + n * Math.Log(p1) + Math.Log(1.0 - p1);
    }

    /// <summary>
    /// The filter cascade of <c>p7_Pipeline</c> for one sequence: MSV (P ≤ F1), bias-filtered MSV (P ≤ F1), Viterbi (skipped when the MSV P
    /// is already ≤ F2; P ≤ F2), Forward against the filter-HMM null (P ≤ F3). An uncalibrated profile (no STATS lines) cannot compute
    /// P-values and passes. Thresholds default to <c>hmmsearch</c>'s.
    /// </summary>
    public HmmerFilterResult RunHmmerFilters(string sequence, Plan7SearchOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        var o = options ?? new Plan7SearchOptions();
        int n = sequence.Length;
        if (n == 0 || !o.HmmerFilters || Statistics is not { } st)
            return new HmmerFilterResult(true, 0, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN);

        double nullsc = NullOneScore(n);
        double usc = MsvScore(sequence);
        double msvBits = (usc - nullsc) / Ln2;
        double p = GumbelSurvival(msvBits, st.MsvMu, st.MsvLambda);
        double msvP = p, biasP = double.NaN, vitP = double.NaN, fwdP = double.NaN;
        double filtersc = nullsc;
        if (p > o.F1) return new HmmerFilterResult(false, 1, msvBits, msvP, biasP, vitP, fwdP, double.NaN);

        if (o.BiasFilter)
        {
            filtersc = BiasFilterScore(sequence);
            p = biasP = GumbelSurvival((usc - filtersc) / Ln2, st.MsvMu, st.MsvLambda);
            if (p > o.F1) return new HmmerFilterResult(false, 2, msvBits, msvP, biasP, vitP, fwdP, (filtersc - nullsc) / Ln2);
        }
        double filterBits = (filtersc - nullsc) / Ln2;

        if (p > o.F2)
        {
            double vfsc = LocalViterbiScore(sequence);
            p = vitP = GumbelSurvival((vfsc - filtersc) / Ln2, st.ViterbiMu, st.ViterbiLambda);
            if (p > o.F2) return new HmmerFilterResult(false, 3, msvBits, msvP, biasP, vitP, fwdP, filterBits);
        }

        double fwdsc = LocalForwardScore(sequence);
        fwdP = ExponentialSurvival((fwdsc - filtersc) / Ln2, st.ForwardTau, st.ForwardLambda);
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
    private static double BiasFilterOdds(double[] compo, int code)
    {
        if (code < 0) return 1.0;
        if (code < DegenerateFirst) return compo[code] / HmmerAminoBackground[code];
        double num = 0.0, den = 0.0;
        foreach (int y in DegenMembers[code - DegenerateFirst])
        {
            num += compo[y];
            den += HmmerAminoBackground[y];
        }

        return num / den;
    }
}
