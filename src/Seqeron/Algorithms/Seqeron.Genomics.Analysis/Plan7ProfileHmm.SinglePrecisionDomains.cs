using System.Runtime.Intrinsics;
using System.Text;

namespace Seqeron.Genomics.Analysis;

// Domain definition of hmmsearch 3.4 on the single-precision matrices of Plan7ProfileHmm.SinglePrecision.cs (B10 R24d, F2290-F2292): p7_domaindef.c
// (region thresholds, is_multidomain_region, region_trace_ensemble, rescore_isolated_domain), impl_sse/stotrace.c (p7_StochasticTrace: the float
// selection steps, esl_vec_FNorm, esl_rnd_FChoose and the striped cell order of select_e), impl_sse/null2.c (p7_Null2_ByTrace), impl_sse/optacc.c
// (p7_OptimalAccuracy, p7_OATrace) and the per-domain score of p7_pipeline.c.
public sealed partial class Plan7ProfileHmm
{
    // Trace state codes.
    private const byte StM = 0, StI = 1, StD = 2, StN = 3, StB = 4, StE = 5, StJ = 6, StC = 7, StS = 8, StT = 9;

    // p7_domaindef_ByPosteriorHeuristics. <n2sc> receives ddef->n2sc (index 1..n).
    private IReadOnlyList<DomainEnvelope> FindDomainsCore(string sequence, bool clusterOverlapping, List<DomainDetail>? details, float[]? n2sc = null, bool doNull2 = true)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        var result = new List<DomainEnvelope>();
        int n = sequence.Length;
        if (n == 0) return result;

        var dsq = FloatDigitize(sequence, 0, n);
        var xf = FloatLength.Of(n, multihit: true);
        FloatForward(dsq, n, xf, full: false, out var oxf);
        var oxb = FloatBackward(dsq, n, xf, oxf, full: false);
        FloatDomainDecoding(oxf, oxb, xf, n, out var btot, out var etot, out var mocc);

        n2sc ??= new float[n + 1];
        var run = new DomainRun(sequence, dsq, n, FloatNullOne(n), n2sc, details, doNull2, result);

        int i = -1;
        bool triggered = false;
        for (int j = 1; j <= n; j++)
        {
            if (!triggered)
            {
                if (mocc[j] - (btot[j] - btot[j - 1]) < Rt2) i = j;
                else if (i == -1) i = j;
                if (mocc[j] >= Rt1) triggered = true;
            }
            else if (mocc[j] - (etot[j] - etot[j - 1]) < Rt2)
            {
                if (clusterOverlapping && IsMultidomainRegion(etot, btot, i, j))
                {
                    // the envelopes of a multi-domain region are rescored with the region-wide n2sc of the ensemble (null2_is_done = TRUE).
                    // F2000: a region whose ensemble has no cluster of posterior >= min_posterior yields no envelope (nc = 0).
                    foreach (var (i2, j2) in RegionTraceEnsemble(run, i, j))
                        RescoreEnvelope(run, i2, j2, null2Done: true);
                }
                else
                {
                    RescoreEnvelope(run, i, j, null2Done: false);
                }

                i = -1;
                triggered = false;
            }
        }

        return result;
    }

    private sealed record DomainRun(
        string Sequence, int[] Dsq, int N, float NullSc, float[] N2sc, List<DomainDetail>? Details, bool DoNull2, List<DomainEnvelope> Result);

    // is_multidomain_region: TRUE if max_z min(E(z), B(z)) >= rt3 over the region.
    private static bool IsMultidomainRegion(float[] etot, float[] btot, int i, int j)
    {
        float max = -1.0f;
        for (int z = i; z <= j; z++)
        {
            float expectedN = Math.Min(etot[z] - etot[i - 1], btot[j] - btot[z - 1]);
            if (expectedN > max) max = expectedN;
        }

        return max >= Rt3;
    }

    // rescore_isolated_domain + the per-domain bit score of p7_pipeline.c. The envelope is rescored in unihit mode with the length model of the
    // full sequence. A decoding overflow (eslERANGE) drops the domain, as in HMMER.
    private void RescoreEnvelope(DomainRun run, int i, int j, bool null2Done)
    {
        int ld = j - i + 1;
        var sub = new int[ld + 1];
        for (int p = 1; p <= ld; p++) sub[p] = run.Dsq[i + p - 1];

        var xf = FloatLength.Of(run.N, multihit: false);
        float envsc = FloatForward(sub, ld, xf, full: true, out var ox1);
        var ox2 = FloatBackward(sub, ld, xf, ox1, full: true);
        if (!FloatDecoding(ox1, ox2, xf, ld, out var pp)) return;

        if (!null2Done)
        {
            var null2 = FloatNull2ByExpectation(pp, ld);
            for (int pos = i; pos <= j; pos++) run.N2sc[pos] = MathF.Log(null2[run.Dsq[pos]]);
        }

        float domcorrection = 0f;
        for (int pos = i; pos <= j; pos++) domcorrection += run.N2sc[pos];

        float bitscore = (float)(envsc + (run.N - ld) * Math.Log((float)run.N / (float)(run.N + 3)));
        float dombias = run.DoNull2 ? FLogSum(0.0f, (float)(Math.Log(FloatOmega) + domcorrection)) : 0.0f;
        bitscore = (float)((bitscore - (run.NullSc + dombias)) / Log2Const);

        double iEvalue = double.NaN;
        if (Statistics is { } s)
        {
            double lnP = bitscore < s.ForwardTau ? 0.0 : -s.ForwardLambda * (bitscore - s.ForwardTau);
            iEvalue = Math.Exp(lnP);
        }

        var envelope = new DomainEnvelope(i, j, bitscore, dombias / Log2Const, iEvalue);
        run.Result.Add(envelope);
        if (run.Details is null) return;

        var (aliFrom, aliTo, hmmFrom, hmmTo, states, aseq) = OptimalAccuracyAlignment(pp, run.Sequence, i, ld, xf);
        run.Details.Add(new DomainDetail(new DomainHit(envelope, aliFrom, aliTo, hmmFrom, hmmTo, states, aseq), envsc, domcorrection));
    }

    // region_trace_ensemble: 200 stochastic tracebacks of the region's multihit Forward matrix (RNG reseeded per region), null2 by trace into
    // n2sc[ireg..jreg], then p7_spensemble_Cluster and the removal of dominated clusters.
    private List<(int Start, int End)> RegionTraceEnsemble(DomainRun run, int ireg, int jreg)
    {
        int lr = jreg - ireg + 1;
        var sub = new int[lr + 1];
        for (int p = 1; p <= lr; p++) sub[p] = run.Dsq[ireg + p - 1];
        var xf = FloatLength.Of(run.N, multihit: true);
        FloatForward(sub, lr, xf, full: true, out var fwd);

        var rng = new EslLcgRandom(EnsembleSeed);
        var ensemble = new List<SegPair>();
        var n2acc = new float[lr + 1];
        for (int t = 0; t < EnsembleSamples; t++)
        {
            var trace = StochasticTrace(fwd, lr, xf, rng);
            int pos = 1;
            foreach (var d in IndexTrace(trace))
            {
                ensemble.Add(new SegPair(t, d.SqFrom + ireg - 1, d.SqTo + ireg - 1, d.HmmFrom, d.HmmTo));
                var null2 = Null2ByTrace(trace, d.TFrom, d.TTo);
                // residues outside domains get +1; the loop bound is <= sqfrom, so the first residue of a domain counts as outside, as in HMMER
                for (; pos <= d.SqFrom; pos++) n2acc[pos] += 1.0f;
                for (; pos <= d.SqTo; pos++) n2acc[pos] += null2[sub[pos]];
            }

            for (; pos <= lr; pos++) n2acc[pos] += 1.0f;
        }

        for (int p = 1; p <= lr; p++) run.N2sc[ireg + p - 1] = MathF.Log(n2acc[p] / (float)EnsembleSamples);
        return ClusterEnsemble(ensemble, EnsembleSamples);
    }

    // p7_Null2_ByTrace (impl_sse/null2.c): the emitting states of the trace segment; an I state increments the usage slot of the MATCH state of
    // the same node (the insert slot is never written), D states emit nothing.
    private float[] Null2ByTrace(List<(byte St, int K, int I)> trace, int zstart, int zend)
    {
        int Q = Floats.Q;
        var counts = new float[4 * Q];
        int ld = 0;
        for (int z = zstart; z <= zend; z++)
        {
            var (st, k, _) = trace[z];
            if (st != StM && st != StI) continue;
            ld++;
            counts[4 * ((k - 1) % Q) + (k - 1) / Q] += 1.0f;
        }

        var usage = new Vector128<float>[3 * Q];
        for (int q = 0; q < Q; q++) usage[3 * q] = Vector128.Create(counts[4 * q], counts[4 * q + 1], counts[4 * q + 2], counts[4 * q + 3]);
        return FloatNull2Odds(usage, ld, 0f, 0f, 0f);
    }

    // esl_vec_FNorm: Kahan-compensated float sum, then float division.
    private static void FNorm(Span<float> vec)
    {
        float sum = 0f, c = 0f;
        foreach (float v in vec)
        {
            float y = v - c;
            float t = sum + y;
            c = (t - sum) - y;
            sum = t;
        }

        for (int z = 0; z < vec.Length; z++) vec[z] = sum != 0.0f ? vec[z] / sum : (float)(1.0 / (float)vec.Length);
    }

    // esl_rnd_FChoose: roll and cumulative sum in double precision.
    private static int FChoose(EslLcgRandom rng, Span<float> p)
    {
        double norm = 0.0, sum = 0.0;
        double roll = rng.NextDouble();
        foreach (float v in p) norm += v;
        for (int z = 0; z < p.Length; z++)
        {
            sum += p[z];
            if (roll < sum / norm) return z;
        }

        throw new InvalidOperationException("stochastic traceback: no state selected"); // esl_fatal
    }

    private static int FNormChoose(EslLcgRandom rng, Span<float> p)
    {
        FNorm(p);
        return FChoose(rng, p);
    }

    // p7_StochasticTrace over the full region matrix; returns the trace in forward order (S .. T).
    private List<(byte St, int K, int I)> StochasticTrace(FloatMatrix ox, int len, FloatLength xf, EslLcgRandom rng)
    {
        var om = Floats;
        int Q = om.Q;
        var tfv = om.Tfv;
        var rev = new List<(byte, int, int)> { (StT, 0, 0), (StC, 0, 0) };
        int i = len, k = 0;
        byte s0 = StC;
        Span<float> path4 = stackalloc float[4];
        Span<float> path2 = stackalloc float[2];
        while (s0 != StS)
        {
            byte s1;
            switch (s0)
            {
                case StM:
                    {
                        int q = (k - 1) % Q, r = (k - 1) / Q;
                        var row = ox.Row(i - 1);
                        Vector128<float> mpv, dpv, ipv;
                        if (q > 0)
                        {
                            mpv = row[3 * (q - 1)];
                            dpv = row[3 * (q - 1) + 1];
                            ipv = row[3 * (q - 1) + 2];
                        }
                        else
                        {
                            mpv = RightShiftZ(row[3 * (Q - 1)]);
                            dpv = RightShiftZ(row[3 * (Q - 1) + 1]);
                            ipv = RightShiftZ(row[3 * (Q - 1) + 2]);
                        }

                        path4[0] = ox.B[i - 1] * tfv[7 * q].GetElement(r);
                        path4[1] = (mpv * tfv[7 * q + 1]).GetElement(r);
                        path4[2] = (ipv * tfv[7 * q + 2]).GetElement(r);
                        path4[3] = (dpv * tfv[7 * q + 3]).GetElement(r);
                        s1 = FNormChoose(rng, path4) switch { 0 => StB, 1 => StM, 2 => StI, _ => StD };
                        k--; i--;
                        break;
                    }

                case StD:
                    {
                        int q = (k - 1) % Q, r = (k - 1) / Q;
                        var row = ox.Row(i);
                        Vector128<float> mpv, dpv, tmd, tdd;
                        if (q > 0)
                        {
                            mpv = row[3 * (q - 1)];
                            dpv = row[3 * (q - 1) + 1];
                            tmd = tfv[7 * (q - 1) + 4];
                            tdd = tfv[7 * Q + (q - 1)];
                        }
                        else
                        {
                            mpv = RightShiftZ(row[3 * (Q - 1)]);
                            dpv = RightShiftZ(row[3 * (Q - 1) + 1]);
                            tmd = RightShiftZ(tfv[7 * (Q - 1) + 4]);
                            tdd = RightShiftZ(tfv[8 * Q - 1]);
                        }

                        path2[0] = (mpv * tmd).GetElement(r);
                        path2[1] = (dpv * tdd).GetElement(r);
                        s1 = FNormChoose(rng, path2) == 0 ? StM : StD;
                        k--;
                        break;
                    }

                case StI:
                    {
                        int q = (k - 1) % Q, r = (k - 1) / Q;
                        var row = ox.Row(i - 1);
                        path2[0] = (row[3 * q] * tfv[7 * q + 5]).GetElement(r);
                        path2[1] = (row[3 * q + 2] * tfv[7 * q + 6]).GetElement(r);
                        s1 = FNormChoose(rng, path2) == 0 ? StM : StI;
                        i--;
                        break;
                    }

                case StN:
                    s1 = i == 0 ? StS : StN;
                    break;

                case StC:
                    path2[0] = ox.C[i - 1] * xf.Loop;
                    path2[1] = ox.E[i] * xf.EMove * ox.Scale[i];
                    s1 = FNormChoose(rng, path2) == 0 ? StC : StE;
                    break;

                case StJ:
                    path2[0] = ox.J[i - 1] * xf.Loop;
                    path2[1] = ox.E[i] * xf.ELoop * ox.Scale[i];
                    s1 = FNormChoose(rng, path2) == 0 ? StJ : StE;
                    break;

                case StE:
                    {
                        // one roll, cumulative f/E(i) in the striped order: M of stripe q (lanes r = 0..3), then D of stripe q
                        var row = ox.Row(i);
                        double sum = 0.0;
                        double roll = rng.NextDouble();
                        var norm = Vector128.Create((float)(1.0 / ox.E[i]));
                        int found = -1;
                        s1 = StM;
                        int pass = 0;
                        while (found < 0)
                        {
                            if (++pass > 100) throw new InvalidOperationException("stochastic traceback: E state selection failed");
                            for (int q = 0; q < Q && found < 0; q++)
                            {
                                for (int which = 0; which < 2 && found < 0; which++)
                                {
                                    var u = row[3 * q + which] * norm;
                                    for (int r = 0; r < 4; r++)
                                    {
                                        sum += u.GetElement(r);
                                        if (roll < sum) { found = r * Q + q + 1; s1 = which == 0 ? StM : StD; break; }
                                    }
                                }
                            }
                        }

                        k = found;
                        break;
                    }

                case StB:
                    path2[0] = ox.N[i] * xf.Move;
                    path2[1] = ox.J[i] * xf.Move;
                    s1 = FNormChoose(rng, path2) == 0 ? StN : StJ;
                    break;

                default:
                    throw new InvalidOperationException("bogus state in stochastic traceback");
            }

            // p7_trace_Append: i is kept for emitting states only (N, C, J emit on the loop transition)
            int ei = s1 switch { StM or StI => i, StN or StJ or StC => s1 == s0 ? i : 0, _ => 0 };
            rev.Add((s1, s1 is StM or StI or StD ? k : 0, ei));
            if (s1 is StN or StJ or StC && s1 == s0) i--;
            s0 = s1;
        }

        rev.Reverse();
        return rev;
    }

    // p7_trace_Index: split a trace into its B..E domains (first / last match state residue and node).
    private static List<(int SqFrom, int SqTo, int HmmFrom, int HmmTo, int TFrom, int TTo)> IndexTrace(List<(byte St, int K, int I)> trace)
    {
        var doms = new List<(int, int, int, int, int, int)>();
        int sqFrom = 0, sqTo = 0, hmmFrom = 0, hmmTo = 0, tFrom = 0;
        for (int z = 0; z < trace.Count; z++)
        {
            var (st, kk, ii) = trace[z];
            if (st == StB) { sqFrom = 0; hmmFrom = 0; tFrom = z; }
            else if (st == StM)
            {
                if (sqFrom == 0) sqFrom = ii;
                if (hmmFrom == 0) hmmFrom = kk;
                sqTo = ii; hmmTo = kk;
            }
            else if (st == StE)
            {
                doms.Add((sqFrom, sqTo, hmmFrom, hmmTo, tFrom, z));
            }
        }

        return doms;
    }

    // p7_OptimalAccuracy + p7_OATrace (impl_sse/optacc.c) on the posterior matrix of the unihit envelope. hmm / ali coordinates are those of the
    // first and last match state (p7_alidisplay_Create).
    private (int AliFrom, int AliTo, int HmmFrom, int HmmTo, string States, string Aseq) OptimalAccuracyAlignment(
        FloatMatrix pp, string sequence, int envStart, int len, FloatLength xf)
    {
        var om = Floats;
        int Q = om.Q;
        var tfv = om.Tfv;
        var zero = Vector128<float>.Zero;
        var infv = Vector128.Create(float.NegativeInfinity);
        var ox = new FloatMatrix(Q, len, full: true);
        Array.Fill(ox.Row(0), infv);
        ox.E[0] = ox.J[0] = ox.C[0] = float.NegativeInfinity;

        static Vector128<float> Max(Vector128<float> a, Vector128<float> b) => Vector128.ConditionalSelect(Vector128.GreaterThan(a, b), a, b);
        static Vector128<float> IfPositive(Vector128<float> t, Vector128<float> v, Vector128<float> z) => Vector128.GreaterThan(t, z) & v;
        Vector128<float> RightShiftInf(Vector128<float> a) => Vector128.Shuffle(a, Vector128.Create(0, 0, 1, 2)).WithElement(0, float.NegativeInfinity);

        for (int i = 1; i <= len; i++)
        {
            var dpp = ox.Row(i - 1);
            var dpc = ox.Row(i);
            var ppp = pp.Row(i);
            int tp = 0;
            var dcv = infv;
            var xEv = infv;
            var xBv = Vector128.Create(ox.B[i - 1]);
            var mpv = RightShiftInf(dpp[3 * (Q - 1)]);
            var dpv = RightShiftInf(dpp[3 * (Q - 1) + 1]);
            var ipv = RightShiftInf(dpp[3 * (Q - 1) + 2]);
            for (int q = 0; q < Q; q++)
            {
                var sv = IfPositive(tfv[tp], xBv, zero); tp++;
                sv = Max(sv, IfPositive(tfv[tp], mpv, zero)); tp++;
                sv = Max(sv, IfPositive(tfv[tp], ipv, zero)); tp++;
                sv = Max(sv, IfPositive(tfv[tp], dpv, zero)); tp++;
                sv += ppp[3 * q];
                xEv = Max(xEv, sv);
                mpv = dpp[3 * q];
                dpv = dpp[3 * q + 1];
                ipv = dpp[3 * q + 2];
                dpc[3 * q] = sv;
                dpc[3 * q + 1] = dcv;
                dcv = IfPositive(tfv[tp], sv, zero); tp++;
                sv = IfPositive(tfv[tp], mpv, zero); tp++;
                sv = Max(sv, IfPositive(tfv[tp], ipv, zero)); tp++;
                dpc[3 * q + 2] = sv + ppp[3 * q + 2];
            }

            dcv = RightShiftInf(dcv);
            tp = 7 * Q;
            for (int q = 0; q < Q; q++)
            {
                dpc[3 * q + 1] = Max(dcv, dpc[3 * q + 1]);
                dcv = IfPositive(tfv[tp], dpc[3 * q + 1], zero); tp++;
            }

            for (int j = 1; j < 4; j++)
            {
                dcv = RightShiftInf(dcv);
                tp = 7 * Q;
                for (int q = 0; q < Q; q++)
                {
                    dpc[3 * q + 1] = Max(dcv, dpc[3 * q + 1]);
                    dcv = IfPositive(tfv[tp], dcv, zero); tp++;
                }
            }

            for (int q = 0; q < Q; q++) xEv = Max(xEv, dpc[3 * q + 1]);
            var h = Max(xEv, Vector128.Shuffle(xEv, Vector128.Create(1, 2, 3, 0)));
            h = Max(h, Vector128.Shuffle(h, Vector128.Create(2, 3, 0, 1)));
            ox.E[i] = h.GetElement(0);

            float t1 = xf.Loop == 0.0f ? 0.0f : ox.J[i - 1] + pp.J[i];
            float t2 = xf.ELoop == 0.0f ? 0.0f : ox.E[i];
            ox.J[i] = t1 > t2 ? t1 : t2;
            t1 = xf.Loop == 0.0f ? 0.0f : ox.C[i - 1] + pp.C[i];
            t2 = xf.EMove == 0.0f ? 0.0f : ox.E[i];
            ox.C[i] = t1 > t2 ? t1 : t2;
            ox.N[i] = xf.Loop == 0.0f ? 0.0f : ox.N[i - 1] + pp.N[i];
            t1 = xf.Move == 0.0f ? 0.0f : ox.N[i];
            t2 = xf.Move == 0.0f ? 0.0f : ox.J[i];
            ox.B[i] = t1 > t2 ? t1 : t2;
        }

        // traceback
        var trace = new List<(byte St, int K, int I)> { (StT, 0, len), (StC, 0, len) };
        int ti = len, tk = 0;
        byte s0 = StC;
        int guard = 0, maxSteps = 4 * (len + Length + 8) + 16;
        while (s0 != StS)
        {
            if (++guard > maxSteps) throw new InvalidOperationException("OA traceback did not terminate.");
            byte s1;
            switch (s0)
            {
                case StM:
                    {
                        int q = (tk - 1) % Q, r = (tk - 1) / Q;
                        var row = ox.Row(ti - 1);
                        Vector128<float> mpv, dpv, ipv;
                        if (q > 0)
                        {
                            mpv = row[3 * (q - 1)];
                            dpv = row[3 * (q - 1) + 1];
                            ipv = row[3 * (q - 1) + 2];
                        }
                        else
                        {
                            mpv = RightShiftZ(row[3 * (Q - 1)]);
                            dpv = RightShiftZ(row[3 * (Q - 1) + 1]);
                            ipv = RightShiftZ(row[3 * (Q - 1) + 2]);
                        }

                        Span<float> path = stackalloc float[4];
                        path[3] = tfv[7 * q].GetElement(r) == 0.0f ? float.NegativeInfinity : ox.B[ti - 1];
                        path[0] = tfv[7 * q + 1].GetElement(r) == 0.0f ? float.NegativeInfinity : mpv.GetElement(r);
                        path[1] = tfv[7 * q + 2].GetElement(r) == 0.0f ? float.NegativeInfinity : ipv.GetElement(r);
                        path[2] = tfv[7 * q + 3].GetElement(r) == 0.0f ? float.NegativeInfinity : dpv.GetElement(r);
                        int best = 0;
                        for (int z = 1; z < 4; z++)
                            if (path[z] > path[best]) best = z;
                        s1 = best switch { 0 => StM, 1 => StI, 2 => StD, _ => StB };
                        tk--; ti--;
                        break;
                    }

                case StD:
                    {
                        int q = (tk - 1) % Q, r = (tk - 1) / Q;
                        var row = ox.Row(ti);
                        Vector128<float> mpv, dpv, tmd, tdd;
                        if (q > 0)
                        {
                            mpv = row[3 * (q - 1)];
                            dpv = row[3 * (q - 1) + 1];
                            tmd = tfv[7 * (q - 1) + 4];
                            tdd = tfv[7 * Q + (q - 1)];
                        }
                        else
                        {
                            mpv = RightShiftZ(row[3 * (Q - 1)]);
                            dpv = RightShiftZ(row[3 * (Q - 1) + 1]);
                            tmd = RightShiftZ(tfv[7 * (Q - 1) + 4]);
                            tdd = RightShiftZ(tfv[8 * Q - 1]);
                        }

                        float p0 = tmd.GetElement(r) == 0.0f ? float.NegativeInfinity : mpv.GetElement(r);
                        float p1 = tdd.GetElement(r) == 0.0f ? float.NegativeInfinity : dpv.GetElement(r);
                        s1 = p0 >= p1 ? StM : StD;
                        tk--;
                        break;
                    }

                case StI:
                    {
                        int q = (tk - 1) % Q, r = (tk - 1) / Q;
                        var row = ox.Row(ti - 1);
                        float p0 = tfv[7 * q + 5].GetElement(r) == 0.0f ? float.NegativeInfinity : row[3 * q].GetElement(r);
                        float p1 = tfv[7 * q + 6].GetElement(r) == 0.0f ? float.NegativeInfinity : row[3 * q + 2].GetElement(r);
                        s1 = p0 >= p1 ? StM : StI;
                        ti--;
                        break;
                    }

                case StN:
                    s1 = ti == 0 ? StS : StN;
                    break;

                case StC:
                    {
                        if (ti < 1) throw new InvalidOperationException("OA traceback left the sequence in C.");
                        float p0 = xf.Loop == 0.0f ? float.NegativeInfinity : ox.C[ti - 1] + pp.C[ti];
                        float p1 = xf.EMove == 0.0f ? float.NegativeInfinity : ox.E[ti];
                        s1 = p0 > p1 ? StC : StE;
                        break;
                    }

                case StE:
                    {
                        float max = float.NegativeInfinity;
                        int kmax = -1;
                        s1 = StM;
                        for (int q = 0; q < Q; q++)
                        {
                            for (int r = 0; r < 4; r++)
                            {
                                float v = ox.Row(ti)[3 * q].GetElement(r);
                                if (v >= max) { max = v; s1 = StM; kmax = r * Q + q + 1; }
                            }

                            for (int r = 0; r < 4; r++)
                            {
                                float v = ox.Row(ti)[3 * q + 1].GetElement(r);
                                if (v > max) { max = v; s1 = StD; kmax = r * Q + q + 1; }
                            }
                        }

                        if (kmax < 0 || kmax > Length) throw new InvalidOperationException("OA traceback choice failed at E.");
                        tk = kmax;
                        break;
                    }

                case StB:
                    s1 = ox.N[ti] > ox.J[ti] ? StN : StJ; // unihit: J is never chosen
                    break;

                default:
                    throw new InvalidOperationException("OA traceback reached an unexpected state.");
            }

            trace.Add((s1, tk, ti));
            if (s1 is StN or StC && s1 == s0) ti--;
            s0 = s1;
        }

        trace.Reverse();
        int z1 = trace.FindIndex(t => t.St == StM);
        int z2 = trace.FindLastIndex(t => t.St == StM);
        if (z1 < 0) throw new InvalidOperationException("OA trace contains no match state.");
        var states = new StringBuilder();
        var aseq = new StringBuilder();
        for (int z = z1; z <= z2; z++)
        {
            var (st, _, i) = trace[z];
            if (st == StM) { states.Append('M'); aseq.Append(AlignedResidue(ResidueOf(sequence[envStart + i - 2]))); }
            else if (st == StI) { states.Append('I'); aseq.Append(SequenceCase.ToLowerAscii(AlignedResidue(ResidueOf(sequence[envStart + i - 2])))); }
            else if (st == StD) { states.Append('D'); aseq.Append('-'); }
        }

        return (trace[z1].I + envStart - 1, trace[z2].I + envStart - 1, trace[z1].K, trace[z2].K, states.ToString(), aseq.ToString());
    }
}
