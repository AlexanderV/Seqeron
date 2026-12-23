using System.Runtime.Intrinsics;

namespace Seqeron.Genomics.Analysis;

// Single-precision, striped Forward / Backward / posterior decoding / null2 of hmmsearch 3.4 (B10 R24d, F2290), op by op from the text of hmmer-3.4
// src/impl_sse/p7_oprofile.c (fb_conversion, p7_oprofile_Reconfig*), impl_sse/fwdback.c (forward_engine, backward_engine), impl_sse/decoding.c
// (p7_Decoding, p7_DomainDecoding), impl_sse/null2.c, p7_hmm.c (p7_hmm_CalculateOccupancy), modelconfig.c (p7_ProfileConfig), easel esl_sse.c
// (esl_sse_expf) and logsum.c (p7_FLogsum). Domain definition thresholds posteriors and samples tracebacks from these float matrices, so the
// domain count and the envelope borders of borderline targets depend on every rounding; Vector128<float> keeps the four stripes, the order of
// the additions and IEEE single precision of the SSE code on every platform.
public sealed partial class Plan7ProfileHmm
{
    // Digital codes of the single-precision path beyond 0..23 (20 residues and B J Z X): U, O, the nonresidue '*' and any other character.
    private const int CodeU = 24, CodeO = 25, CodeStop = 26, CodeOther = 27, CodeCount = 28;
    private const int LogSumTableSize = 16000;
    private const float LogSumScale = 1000f;
    private const float FloatOmega = 1f / 256f;                 // bg->omega (float)
    private const double Log2Const = 0.69314718055994529;       // eslCONST_LOG2

    private static readonly float[] LogSumTable = BuildLogSumTable();

    // lazy: HmmerAminoBackground is initialised in another partial file
    private static float[]? _floatBackground;

    private static float[] FloatBackground => _floatBackground ??= HmmerAminoBackground.Select(v => (float)v).ToArray();

    private FloatProfile? _floatProfile;

    private FloatProfile Floats => _floatProfile ??= new FloatProfile(this);

    private static float[] BuildLogSumTable()
    {
        var t = new float[LogSumTableSize];
        for (int i = 0; i < t.Length; i++) t[i] = (float)Math.Log(1.0 + Math.Exp((double)-i / LogSumScale));
        return t;
    }

    // p7_FLogsum (logsum.c): table-driven log(e^a + e^b) in single precision.
    private static float FLogSum(float a, float b)
    {
        float max = a > b ? a : b, min = a < b ? a : b;
        return (float.IsNegativeInfinity(min) || max - min >= 15.7f) ? max : max + LogSumTable[(int)((max - min) * LogSumScale)];
    }

    // p7_bg_SetLength + p7_bg_NullOne: p1 is a float, the logarithms are double, the result is stored as float.
    private static float FloatNullOne(int length)
    {
        float p1 = (float)length / (length + 1);
        return (float)((float)length * Math.Log(p1) + Math.Log(1.0 - p1));
    }

    private static int[] FloatDigitize(string sequence, int start, int length)
    {
        var dsq = new int[length + 1];
        for (int i = 1; i <= length; i++)
        {
            char c = SequenceCase.ToUpperAscii(sequence[start + i - 1]);
            dsq[i] = c switch { '*' => CodeStop, 'U' => CodeU, 'O' => CodeO, _ => ResidueOf(c) is var r && r >= 0 ? r : CodeOther };
        }

        return dsq;
    }

    // esl_sse_expf (Cephes polynomial), one lane.
    private static float SseExpf(float x)
    {
        const float MaxLogF = 88.3762626647949f, MinLogF = -88.3762626647949f;
        if (x > MaxLogF) return float.PositiveInfinity;
        if (x <= MinLogF) return 0f;
        float fx = x * (float)1.44269504088896340735992468100;
        fx += 0.5f;
        int k = (int)fx;
        float tmp = k;
        float mask = tmp > fx ? 1f : 0f;
        fx = tmp - mask;
        k = (int)fx;
        tmp = fx * 0.693359375f;
        float z = fx * -2.12194440e-4f;
        x -= tmp;
        x -= z;
        z = x * x;
        float y = 1.9875691500E-4f;
        y *= x;
        y += 1.3981999507E-3f; y *= x;
        y += 8.3334519073E-3f; y *= x;
        y += 4.1665795894E-2f; y *= x;
        y += 1.6666665459E-1f; y *= x;
        y += 5.0000001201E-1f; y *= z;
        y += x;
        y += 1.0f;
        return y * BitConverter.Int32BitsToSingle((k + 127) << 23);
    }

    // _mm_shuffle_ps helpers: rightshiftz = (0, a0, a1, a2); leftshift = (a1, a2, a3, 0).
    private static Vector128<float> RightShiftZ(Vector128<float> a) => Vector128.Shuffle(a, Vector128.Create(4, 0, 1, 2));

    private static Vector128<float> LeftShiftZ(Vector128<float> a) => Vector128.Shuffle(a, Vector128.Create(1, 2, 3, 4));

    private static float HSum(Vector128<float> a)
    {
        a += Vector128.Shuffle(a, Vector128.Create(1, 2, 3, 0));
        a += Vector128.Shuffle(a, Vector128.Create(2, 3, 0, 1));
        return a.GetElement(0);
    }

    /// <summary>The striped single-precision odds-ratio profile (<c>P7_OPROFILE</c> <c>rfv</c> / <c>tfv</c>).</summary>
    private sealed class FloatProfile
    {
        public readonly int M, Q;
        public readonly Vector128<float>[][] Rfv; // [code][q]
        public readonly Vector128<float>[] Tfv;   // 7*q + {BM,MM,IM,DM,MD,MI,II}; 7*Q + q: DD

        public FloatProfile(Plan7ProfileHmm hmm)
        {
            M = hmm.Length;
            Q = Math.Max(2, (M - 1) / 4 + 1);

            float P(int node, int t) => MathF.Exp((float)hmm._transitionLn[node][t]);
            var occ = new float[M + 1];
            occ[1] = P(0, TMI) + P(0, TMM);
            for (int k = 2; k <= M; k++)
            {
                float a = occ[k - 1] * (P(k - 1, TMM) + P(k - 1, TMI));
                occ[k] = (float)(a + (1.0 - occ[k - 1]) * P(k - 1, TDM));
            }

            float zsum = 0f;
            for (int k = 1; k <= M; k++) zsum += occ[k] * (float)(M - k + 1);

            // generic profile transition scores (log space), "tg" at node kb
            var tsc = new float[M][];
            for (int k = 0; k < M; k++)
            {
                tsc[k] = new float[8];
                Array.Fill(tsc[k], float.NegativeInfinity);
                tsc[k][0] = (float)Math.Log(occ[k + 1] / zsum);
                if (k == 0) continue;
                tsc[k][1] = (float)Math.Log(P(k, TMM));
                tsc[k][2] = (float)Math.Log(P(k, TIM));
                tsc[k][3] = (float)Math.Log(P(k, TDM));
                tsc[k][4] = (float)Math.Log(P(k, TMD));
                tsc[k][5] = (float)Math.Log(P(k, TMI));
                tsc[k][6] = (float)Math.Log(P(k, TII));
                tsc[k][7] = (float)Math.Log(P(k, TDD));
            }

            Tfv = new Vector128<float>[8 * Q];
            var lane = new float[4];
            int j = 0;
            for (int q = 0; q < Q; q++)
                for (int t = 0; t < 7; t++)
                {
                    int kb = t <= 3 ? q : q + 1; // BM, MM, IM, DM are stored rotated by one node
                    for (int z = 0; z < 4; z++) lane[z] = SseExpf(kb + z * Q < M ? tsc[kb + z * Q][t] : float.NegativeInfinity);
                    Tfv[j++] = Vector128.Create(lane[0], lane[1], lane[2], lane[3]);
                }

            for (int q = 0; q < Q; q++)
            {
                for (int z = 0; z < 4; z++) lane[z] = SseExpf(q + 1 + z * Q < M ? tsc[q + 1 + z * Q][7] : float.NegativeInfinity);
                Tfv[j++] = Vector128.Create(lane[0], lane[1], lane[2], lane[3]);
            }

            // match scores: log(mat / bg) as float, degeneracies by esl_abc_FExpectScVec
            var sc = new float[CodeCount][];
            for (int x = 0; x < CodeCount; x++)
            {
                sc[x] = new float[M + 1];
                Array.Fill(sc[x], float.NegativeInfinity);
            }

            for (int k = 1; k <= M; k++)
            {
                for (int x = 0; x < 20; x++)
                {
                    float mat = MathF.Exp((float)hmm._matchEmissionLn[k][x]);
                    sc[x][k] = (float)Math.Log((double)mat / FloatBackground[x]);
                }

                for (int x = 20; x <= CodeO; x++)
                {
                    float result = 0f, denom = 0f;
                    foreach (int y in FloatMembers(x))
                    {
                        result += sc[y][k] * FloatBackground[y];
                        denom += FloatBackground[y];
                    }

                    sc[x][k] = result / denom;
                }

                sc[CodeOther][k] = 0f; // not a symbol of the alphabet: odds 1
            }

            Rfv = new Vector128<float>[CodeCount][];
            for (int x = 0; x < CodeCount; x++)
            {
                Rfv[x] = new Vector128<float>[Q];
                for (int q = 0; q < Q; q++)
                {
                    for (int z = 0; z < 4; z++)
                    {
                        int k = q + 1 + z * Q;
                        lane[z] = SseExpf(k <= M ? sc[x][k] : float.NegativeInfinity);
                    }

                    Rfv[x][q] = Vector128.Create(lane[0], lane[1], lane[2], lane[3]);
                }
            }
        }
    }

    private static int[] FloatMembers(int code) => code switch
    {
        CodeU => new[] { AminoAlphabet.IndexOf('C') },
        CodeO => new[] { AminoAlphabet.IndexOf('K') },
        _ => DegenMembers[code - DegenerateFirst],
    };

    // Length model of p7_oprofile_Reconfig{Multihit,Unihit} (L, nj).
    private readonly record struct FloatLength(float Loop, float Move, float ELoop, float EMove)
    {
        public static FloatLength Of(int configLength, bool multihit)
        {
            float nj = multihit ? 1f : 0f;
            float pmove = (2.0f + nj) / ((float)configLength + 2.0f + nj);
            return new FloatLength(1.0f - pmove, pmove, multihit ? 0.5f : 0f, multihit ? 0.5f : 1f);
        }
    }

    // P7_OMX in the order M, D, I per stripe (p7X_M, p7X_D, p7X_I); a parser matrix keeps two rolling rows.
    private sealed class FloatMatrix
    {
        public readonly Vector128<float>[][] Rows;
        public readonly float[] E, N, J, B, C, Scale;
        public float TotalScale;
        public bool OwnScales;

        public FloatMatrix(int q, int length, bool full)
        {
            Rows = new Vector128<float>[full ? length + 1 : 2][];
            for (int i = 0; i < Rows.Length; i++) Rows[i] = new Vector128<float>[3 * q];
            E = new float[length + 1]; N = new float[length + 1]; J = new float[length + 1];
            B = new float[length + 1]; C = new float[length + 1]; Scale = new float[length + 1];
        }

        public Vector128<float>[] Row(int i) => Rows.Length > 2 ? Rows[i] : Rows[i & 1];
    }

    // forward_engine (impl_sse/fwdback.c). Returns the score in nats (NaN where the SSE code raises eslERANGE).
    private float FloatForward(int[] dsq, int len, FloatLength xf, bool full, out FloatMatrix ox)
    {
        var om = Floats;
        int Q = om.Q;
        ox = new FloatMatrix(Q, len, full);
        float xE = 0f, xN = 1f, xJ = 0f, xC = 0f, xB = xf.Move;
        ox.N[0] = 1f; ox.B[0] = xB; ox.Scale[0] = 1f;
        ox.OwnScales = true;
        var tfv = om.Tfv;

        for (int i = 1; i <= len; i++)
        {
            var dpp = ox.Row(i - 1);
            var dpc = ox.Row(i);
            var rp = om.Rfv[dsq[i]];
            int tp = 0;
            var dcv = Vector128<float>.Zero;
            var xEv = Vector128<float>.Zero;
            var xBv = Vector128.Create(xB);
            var mpv = RightShiftZ(dpp[3 * (Q - 1)]);
            var dpv = RightShiftZ(dpp[3 * (Q - 1) + 1]);
            var ipv = RightShiftZ(dpp[3 * (Q - 1) + 2]);
            for (int q = 0; q < Q; q++)
            {
                var sv = xBv * tfv[tp++];
                sv += mpv * tfv[tp++];
                sv += ipv * tfv[tp++];
                sv += dpv * tfv[tp++];
                sv *= rp[q];
                xEv += sv;
                mpv = dpp[3 * q];
                dpv = dpp[3 * q + 1];
                ipv = dpp[3 * q + 2];
                dpc[3 * q] = sv;
                dpc[3 * q + 1] = dcv;
                dcv = sv * tfv[tp++];
                sv = mpv * tfv[tp++];
                dpc[3 * q + 2] = sv + ipv * tfv[tp++];
            }

            dcv = RightShiftZ(dcv);
            dpc[1] = Vector128<float>.Zero;
            tp = 7 * Q;
            for (int q = 0; q < Q; q++)
            {
                dpc[3 * q + 1] = dcv + dpc[3 * q + 1];
                dcv = dpc[3 * q + 1] * tfv[tp++];
            }

            for (int j = 1; j < 4; j++)
            {
                dcv = RightShiftZ(dcv);
                tp = 7 * Q;
                int changed = 0;
                for (int q = 0; q < Q; q++)
                {
                    var sv = dcv + dpc[3 * q + 1];
                    changed |= (int)Vector128.GreaterThan(sv, dpc[3 * q + 1]).ExtractMostSignificantBits();
                    dpc[3 * q + 1] = sv;
                    dcv *= tfv[tp++];
                }

                if (om.M >= 100 && changed == 0) break;
            }

            for (int q = 0; q < Q; q++) xEv = dpc[3 * q + 1] + xEv;
            xE = HSum(xEv);
            xN *= xf.Loop;
            xC = (xC * xf.Loop) + (xE * xf.EMove);
            xJ = (xJ * xf.Loop) + (xE * xf.ELoop);
            xB = (xJ * xf.Move) + (xN * xf.Move);

            if (xE > 1.0e4)
            {
                xN /= xE; xC /= xE; xJ /= xE; xB /= xE;
                var scale = Vector128.Create((float)(1.0 / xE));
                for (int q = 0; q < 3 * Q; q++) dpc[q] *= scale;
                ox.Scale[i] = xE;
                ox.TotalScale = (float)(ox.TotalScale + Math.Log(xE));
                xE = 1.0f;
            }
            else ox.Scale[i] = 1.0f;

            ox.E[i] = xE; ox.N[i] = xN; ox.J[i] = xJ; ox.B[i] = xB; ox.C[i] = xC;
        }

        if (float.IsNaN(xC) || (len > 0 && xC == 0.0f) || float.IsInfinity(xC)) return float.NaN;
        return (float)(ox.TotalScale + Math.Log(xC * xf.Move));
    }

    // backward_engine (impl_sse/fwdback.c), with the scale factors of the Forward matrix.
    private FloatMatrix FloatBackward(int[] dsq, int len, FloatLength xf, FloatMatrix fwd, bool full)
    {
        var om = Floats;
        int Q = om.Q;
        var bck = new FloatMatrix(Q, len, full);
        var tfv = om.Tfv;
        var zero = Vector128<float>.Zero;

        var dpc = bck.Row(len);
        float xJ = 0f, xB = 0f, xN = 0f;
        float xC = xf.Move;
        float xE = xC * xf.EMove;
        var xEv = Vector128.Create(xE);
        var dcv = zero;
        for (int q = 0; q < Q; q++)
        {
            dpc[3 * q] = xEv;
            dpc[3 * q + 1] = xEv;
            dpc[3 * q + 2] = zero;
        }

        int tp = 8 * Q - 1;
        var dpv = LeftShiftZ(dpc[3 * (Q - 1) + 1]);
        for (int q = Q - 1; q >= 0; q--)
        {
            dcv = dpv * tfv[tp--];
            dpc[3 * q + 1] += dcv;
            dpv = dpc[3 * q + 1];
        }

        for (int j = 1; j < 4; j++)
        {
            tp = 8 * Q - 1;
            dcv = LeftShiftZ(dcv);
            for (int q = Q - 1; q >= 0; q--)
            {
                dcv *= tfv[tp--];
                dpc[3 * q + 1] += dcv;
            }
        }

        tp = 7 * Q - 3;
        dcv = LeftShiftZ(dpc[1]);
        for (int q = Q - 1; q >= 0; q--)
        {
            dpc[3 * q] += dcv * tfv[tp];
            tp -= 7;
            dcv = dpc[3 * q + 1];
        }

        if (fwd.Scale[len] > 1.0f)
        {
            float s = fwd.Scale[len];
            xE /= s; xN /= s; xC /= s; xJ /= s; xB /= s;
            var sv = Vector128.Create((float)(1.0 / s));
            for (int q = 0; q < 3 * Q; q++) dpc[q] *= sv;
        }

        bck.Scale[len] = fwd.Scale[len];
        bck.E[len] = xE; bck.N[len] = xN; bck.J[len] = xJ; bck.B[len] = xB; bck.C[len] = xC;

        for (int i = len - 1; i >= 1; i--)
        {
            dpc = bck.Row(i);
            var dpp = bck.Row(i + 1);
            var rfv = om.Rfv[dsq[i + 1]];
            int rp = Q - 1;
            tp = 7 * Q - 1;
            var tmmv = LeftShiftZ(tfv[1]);
            var timv = LeftShiftZ(tfv[2]);
            var tdmv = LeftShiftZ(tfv[3]);
            var mpv = LeftShiftZ(dpp[0] * rfv[0]);
            var xBv = zero;
            for (int q = Q - 1; q >= 0; q--)
            {
                var ipv = dpp[3 * q + 2];
                dpc[3 * q + 2] = ipv * tfv[tp] + mpv * timv; tp--;
                dpc[3 * q + 1] = mpv * tdmv;
                var mcv = ipv * tfv[tp] + mpv * tmmv; tp -= 2;
                mpv = dpp[3 * q] * rfv[rp--];
                dpc[3 * q] = mcv;
                tdmv = tfv[tp--];
                timv = tfv[tp--];
                tmmv = tfv[tp--];
                xBv += mpv * tfv[tp--];
            }

            xB = HSum(xBv);
            xC *= xf.Loop;
            xJ = (xB * xf.Move) + (xJ * xf.Loop);
            xN = (xB * xf.Move) + (xN * xf.Loop);
            xE = (xC * xf.EMove) + (xJ * xf.ELoop);
            xEv = Vector128.Create(xE);

            tp = 8 * Q - 1;
            dpv = LeftShiftZ(dpc[1] + xEv);
            for (int q = Q - 1; q >= 0; q--)
            {
                dcv = dpv * tfv[tp--];
                dpc[3 * q + 1] += dcv + xEv;
                dpv = dpc[3 * q + 1];
                dpc[3 * q] += xEv;
            }

            for (int j = 1; j < 4; j++)
            {
                dcv = LeftShiftZ(dcv);
                tp = 8 * Q - 1;
                for (int q = Q - 1; q >= 0; q--)
                {
                    dcv *= tfv[tp--];
                    dpc[3 * q + 1] += dcv;
                }
            }

            dcv = LeftShiftZ(dpc[1]);
            tp = 7 * Q - 3;
            for (int q = Q - 1; q >= 0; q--)
            {
                dpc[3 * q] += dcv * tfv[tp];
                tp -= 7;
                dcv = dpc[3 * q + 1];
            }

            if (xB > 1.0e16) bck.OwnScales = true;
            if (bck.OwnScales) bck.Scale[i] = xB > 1.0e4 ? xB : 1.0f;
            else bck.Scale[i] = fwd.Scale[i];
            if (bck.Scale[i] > 1.0f)
            {
                float s = bck.Scale[i];
                xE /= s; xN /= s; xJ /= s; xB /= s; xC /= s;
                var sv = Vector128.Create((float)(1.0 / s));
                for (int q = 0; q < 3 * Q; q++) dpc[q] *= sv;
            }

            bck.E[i] = xE; bck.N[i] = xN; bck.J[i] = xJ; bck.B[i] = xB; bck.C[i] = xC;
        }

        // i = 0: only N and B
        {
            var dpp = bck.Row(1);
            var rfv = om.Rfv[dsq[1]];
            var xBv = zero;
            for (int q = 0; q < Q; q++) xBv += dpp[3 * q] * rfv[q] * tfv[7 * q];
            xB = HSum(xBv);
            xN = (xB * xf.Move) + (xN * xf.Loop);
            bck.B[0] = xB; bck.N[0] = xN; bck.Scale[0] = 1.0f;
        }

        return bck;
    }

    // p7_DomainDecoding: cumulative expected B / E usage and per-residue occupancy (all float).
    private static void FloatDomainDecoding(FloatMatrix f, FloatMatrix b, FloatLength xf, int len, out float[] btot, out float[] etot, out float[] mocc)
    {
        btot = new float[len + 1]; etot = new float[len + 1]; mocc = new float[len + 1];
        float scaleproduct = (float)(1.0 / b.N[0]);
        for (int i = 1; i <= len; i++)
        {
            btot[i] = btot[i - 1] + (f.B[i - 1] * b.B[i - 1] * f.Scale[i - 1] * scaleproduct);
            if (b.OwnScales) scaleproduct *= f.Scale[i - 1] / b.Scale[i - 1];
            etot[i] = etot[i - 1] + (f.E[i] * b.E[i] * f.Scale[i] * scaleproduct);
            float njcp = f.N[i - 1] * b.N[i] * xf.Loop * scaleproduct;
            njcp += f.J[i - 1] * b.J[i] * xf.Loop * scaleproduct;
            njcp += f.C[i - 1] * b.C[i] * xf.Loop * scaleproduct;
            mocc[i] = (float)(1.0 - njcp);
        }
    }

    // Posterior matrix of p7_Decoding: M and I per stripe (D is 0) and the N, J, C emission posteriors. False = eslERANGE.
    private bool FloatDecoding(FloatMatrix f, FloatMatrix b, FloatLength xf, int len, out FloatMatrix pp)
    {
        int Q = Floats.Q;
        pp = new FloatMatrix(Q, len, full: true);
        float scaleproduct = (float)(1.0 / b.N[0]);
        for (int i = 1; i <= len; i++)
        {
            var ppv = pp.Row(i);
            var fv = f.Row(i);
            var bv = b.Row(i);
            var totrv = Vector128.Create(scaleproduct * f.Scale[i]);
            for (int q = 0; q < Q; q++)
            {
                ppv[3 * q] = fv[3 * q] * bv[3 * q] * totrv;
                ppv[3 * q + 1] = Vector128<float>.Zero;
                ppv[3 * q + 2] = fv[3 * q + 2] * bv[3 * q + 2] * totrv;
            }

            pp.N[i] = f.N[i - 1] * b.N[i] * xf.Loop * scaleproduct;
            pp.J[i] = f.J[i - 1] * b.J[i] * xf.Loop * scaleproduct;
            pp.C[i] = f.C[i - 1] * b.C[i] * xf.Loop * scaleproduct;
            if (b.OwnScales) scaleproduct *= f.Scale[i] / b.Scale[i];
        }

        return !float.IsInfinity(scaleproduct);
    }

    // p7_Null2_ByExpectation: odds ratios f'/f per residue code from the summed posteriors of the envelope.
    private float[] FloatNull2ByExpectation(FloatMatrix pp, int len)
    {
        int Q = Floats.Q;
        var sum = (Vector128<float>[])pp.Row(1).Clone();
        float n = pp.N[1], c = pp.C[1], j = pp.J[1];
        for (int i = 2; i <= len; i++)
        {
            var row = pp.Row(i);
            for (int q = 0; q < Q; q++)
            {
                sum[3 * q] = row[3 * q] + sum[3 * q];
                sum[3 * q + 2] = row[3 * q + 2] + sum[3 * q + 2];
            }

            n += pp.N[i]; c += pp.C[i]; j += pp.J[i];
        }

        return FloatNull2Odds(sum, len, n, c, j);
    }

    // Shared tail of p7_Null2_ByExpectation / p7_Null2_ByTrace: usage (M stripe 3q, I stripe 3q+2) and N, C, J counts over Ld, weighted emission odds.
    private float[] FloatNull2Odds(Vector128<float>[] usage, int ld, float n, float c, float j)
    {
        var om = Floats;
        int Q = om.Q;
        float norm = (float)(1.0 / (float)ld);
        var nv = Vector128.Create(norm);
        for (int q = 0; q < Q; q++)
        {
            usage[3 * q] *= nv;
            usage[3 * q + 2] *= nv;
        }

        n *= norm; c *= norm; j *= norm;
        float xfactor = n + c + j;
        var null2 = new float[CodeCount];
        for (int x = 0; x < 20; x++)
        {
            var sv = Vector128<float>.Zero;
            var rp = om.Rfv[x];
            for (int q = 0; q < Q; q++)
            {
                sv += usage[3 * q] * rp[q];
                sv += usage[3 * q + 2]; // insert emission odds implicitly 1.0
            }

            null2[x] = HSum(sv) + xfactor;
        }

        for (int x = 20; x <= CodeO; x++) // esl_abc_FAvgScVec
        {
            var members = FloatMembers(x);
            float result = 0f;
            foreach (int y in members) result += null2[y];
            null2[x] = result / members.Length;
        }

        null2[CodeStop] = 1f;
        null2[CodeOther] = 1f;
        return null2;
    }

    // p7_ForwardParser score of the whole sequence in multihit mode (the fwdsc of p7_Pipeline), in nats.
    private float PipelineForwardScore(string sequence)
        => FloatForward(FloatDigitize(sequence, 0, sequence.Length), sequence.Length, FloatLength.Of(sequence.Length, multihit: true), full: false, out _);
}
