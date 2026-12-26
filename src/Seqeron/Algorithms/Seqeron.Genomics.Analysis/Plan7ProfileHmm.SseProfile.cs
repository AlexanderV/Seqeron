using System.Runtime.CompilerServices;
using System.Runtime.Intrinsics;

namespace Seqeron.Genomics.Analysis;

// Single-precision, striped-SSE arithmetic of hmmsearch 3.4 (B10 F2193 / B14 WP9): the operations of impl_sse/{p7_oprofile,fwdback,decoding,stotrace,null2,optacc}.c in their original
// order, on Vector128<float> (IEEE-754 single precision on every platform, no fused multiply-add). The order matters: the 200 stochastic tracebacks of p7_domaindef.c region_trace_ensemble
// compare a random number with cumulative float probabilities, and a roll that falls within one rounding error of a boundary sends the rest of the ensemble down another random path, so
// the envelopes hmmsearch reports are those of the float matrix, not of the exact one.
// One difference is left out: impl_Init sets flush-to-zero, here numbers below 1.2e-38 stay subnormal. They only ever meet terms at least B(i) * t(B->M_k) large, so no sum changes.
public sealed partial class Plan7ProfileHmm
{
    private SseProfile? _sseProfile;

    private SseProfile Sse => _sseProfile ??= new SseProfile(this); // immutable: a race only builds it twice

    // Digital codes of this path: 0..23 as ResidueOf, then O and U. They score as K and C, but Easel computes even a one-member degeneracy as (s * p) / p, which can move the last bit.
    private const int PyrrolysineCode = 24, SelenocysteineCode = 25;

    // dsq[1..n]
    private static int[] SseDigitize(string sequence)
    {
        var dsq = new int[sequence.Length + 1];
        for (int i = 1; i < dsq.Length; i++)
        {
            dsq[i] = sequence[i - 1] switch
            {
                'O' or 'o' => PyrrolysineCode,
                'U' or 'u' => SelenocysteineCode,
                char c => ResidueOf(c),
            };
        }

        return dsq;
    }

    // esl_sse_expf (esl_sse.c, Cephes polynomial) for one element.
    private static float EslExp(float x)
    {
        const float MaxLog = 88.3762626647949f;
        if (float.IsNaN(x)) return x;
        if (x > MaxLog) return float.PositiveInfinity;
        if (x <= -MaxLog) return 0f;
        float fx = x * 1.44269504088896341f;
        fx += 0.5f;
        float tmp = (int)fx;
        fx = tmp > fx ? tmp - 1f : tmp;
        int k = (int)fx;
        tmp = fx * 0.693359375f;
        float z = fx * -2.12194440e-4f;
        x -= tmp;
        x -= z;
        z = x * x;
        float y = 1.9875691500E-4f;
        y *= x; y += 1.3981999507E-3f;
        y *= x; y += 8.3334519073E-3f;
        y *= x; y += 4.1665795894E-2f;
        y *= x; y += 1.6666665459E-1f;
        y *= x; y += 5.0000001201E-1f;
        y *= z;
        y += x;
        y += 1f;
        return y * BitConverter.Int32BitsToSingle((k + 127) << 23);
    }

    // p7_FLogsum (logsum.c): log(e^a + e^b) through a table of 0.001-nat steps; the null2 corrections of p7_pipeline.c use it.
    private static readonly float[] FLogsumTable = BuildFLogsumTable();

    private static float[] BuildFLogsumTable()
    {
        var t = new float[16000];
        for (int i = 0; i < t.Length; i++) t[i] = (float)Math.Log(1.0 + Math.Exp(-i / 1000.0));
        return t;
    }

    private static float FLogsum(float a, float b)
    {
        float max = a > b ? a : b, min = a < b ? a : b;
        return float.IsNegativeInfinity(min) || max - min >= 15.7f ? max : max + FLogsumTable[(int)((max - min) * 1000f)];
    }

    // esl_vec_FSum: Kahan-compensated.
    private static float FSum(ReadOnlySpan<float> v)
    {
        float sum = 0f, c = 0f;
        foreach (float e in v)
        {
            float y = e - c;
            float t = sum + y;
            c = (t - sum) - y;
            sum = t;
        }

        return sum;
    }

    /// <summary>One element of a sampled or optimal-accuracy trace (states <see cref="StM"/> …); <c>I</c> is meaningful for M and I states only.</summary>
    private readonly record struct TraceStep(byte St, int K, int I);

    private const byte StM = 0, StI = 1, StD = 2, StN = 3, StB = 4, StE = 5, StJ = 6, StC = 7, StS = 8;

    /// <summary>Special-state transition probabilities <c>om->xf</c> (p7_oprofile_ReconfigMultihit / ReconfigUnihit; N, J and C share loop and move).</summary>
    private readonly record struct SseLengthModel(float Loop, float Move, float EMove, float ELoop)
    {
        public static SseLengthModel For(int length, bool multihit)
        {
            float nj = multihit ? 1f : 0f;
            float move = (2f + nj) / ((float)length + 2f + nj);
            return new SseLengthModel(1f - move, move, multihit ? 0.5f : 1f, multihit ? 0.5f : 0f);
        }
    }

    /// <summary>
    /// A P7_OMX: striped M/D/I vectors (<c>dpf[i][3q + s]</c>) and special states per row. A "parser" matrix keeps one M/D/I row.
    /// </summary>
    private sealed class SseMatrix
    {
        private readonly int _stride;

        public SseMatrix(int length, int segments, bool full)
        {
            Length = length;
            Full = full;
            _stride = 3 * segments;
            Dp = new Vector128<float>[(full ? length + 1 : 1) * _stride];
            E = new float[length + 1]; N = new float[length + 1]; J = new float[length + 1];
            B = new float[length + 1]; C = new float[length + 1]; Scale = new float[length + 1];
        }

        public int Length { get; }
        public bool Full { get; }
        public Vector128<float>[] Dp { get; }
        public float[] E { get; }
        public float[] N { get; }
        public float[] J { get; }
        public float[] B { get; }
        public float[] C { get; }
        public float[] Scale { get; }
        public bool HasOwnScales { get; set; }

        public Span<Vector128<float>> Row(int i) => Dp.AsSpan(Full ? i * _stride : 0, _stride);
    }

    /// <summary>The Forward/Backward part of a P7_OPROFILE and the routines that run on it.</summary>
    private sealed partial class SseProfile
    {
        // offsets inside a node block of tfv: p7O_BM, MM, IM, DM, MD, MI, II; the DD vectors follow at 7Q
        private const int OBM = 0, OMM = 1, OIM = 2, ODM = 3, OMD = 4, OMI = 5, OII = 6;

        // residue rows beyond the codes of SseDigitize: '*' (all match odds 0) and unknown letters (odds 1)
        private const int NonResidueRow = 26, UnknownRow = 27;

        private readonly int _m, _q;
        private readonly Vector128<float>[] _tfv;
        private readonly Vector128<float>[][] _rfv;
        private readonly float[][] _matchScores;      // [residue row][k = 1..M]
        private readonly float[][] _transitionScores; // [k = 1..M][transition]
        private readonly float[] _entryScores;        // [k = 1..M]

        public SseProfile(Plan7ProfileHmm hmm)
        {
            int m = _m = hmm.Length;
            int nq = _q = Math.Max(2, (m - 1) / 4 + 1); // p7O_NQF

            // read_asc30hmm: hmm->t, hmm->mat = expf(-atof(field)); p7_ProfileConfig: scores = (float) log(p)
            var p = new float[m + 1][];
            for (int k = 0; k <= m; k++) p[k] = Array.ConvertAll(hmm._transitionLn[k], v => MathF.Exp((float)v));

            // p7_hmm_CalculateOccupancy and the local entry scores
            var occ = new float[m + 1];
            occ[1] = p[0][TMI] + p[0][TMM];
            for (int k = 2; k <= m; k++)
            {
                float stay = occ[k - 1] * (p[k - 1][TMM] + p[k - 1][TMI]);
                occ[k] = (float)(stay + (1.0 - occ[k - 1]) * p[k - 1][TDM]);
            }

            float z = 0f;
            for (int k = 1; k <= m; k++) z += occ[k] * (float)(m - k + 1);
            _entryScores = Array.ConvertAll(occ, o => (float)Math.Log(o / z));

            _transitionScores = Array.ConvertAll(p, t => Array.ConvertAll(t, v => (float)Math.Log(v)));
            float Tsc(int k, int t) => k < 1 ? float.NegativeInfinity : _transitionScores[k][t];

            // fb_conversion
            _tfv = new Vector128<float>[8 * nq];
            for (int q = 0; q < nq; q++)
            {
                int k = q + 1;
                Vector128<float> Quad(int kb, Func<int, float> score)
                {
                    float At(int lane) => kb + lane * nq < m ? EslExp(score(kb + lane * nq)) : 0f;
                    return Vector128.Create(At(0), At(1), At(2), At(3));
                }

                _tfv[7 * q + OBM] = Quad(k - 1, kb => _entryScores[kb + 1]);
                _tfv[7 * q + OMM] = Quad(k - 1, kb => Tsc(kb, TMM));
                _tfv[7 * q + OIM] = Quad(k - 1, kb => Tsc(kb, TIM));
                _tfv[7 * q + ODM] = Quad(k - 1, kb => Tsc(kb, TDM));
                _tfv[7 * q + OMD] = Quad(k, kb => Tsc(kb, TMD));
                _tfv[7 * q + OMI] = Quad(k, kb => Tsc(kb, TMI));
                _tfv[7 * q + OII] = Quad(k, kb => Tsc(kb, TII));
                _tfv[7 * nq + q] = Quad(k, kb => Tsc(kb, TDD));
            }

            // match scores: (float) log(mat / f), degenerate letters by esl_abc_FExpectScore
            var bg = Array.ConvertAll(HmmerAminoBackground, v => (float)v);
            var sc = _matchScores = new float[UnknownRow + 1][];
            for (int x = 0; x < sc.Length; x++) sc[x] = new float[m + 1];
            for (int k = 1; k <= m; k++)
            {
                for (int x = 0; x < DegenerateFirst; x++)
                    sc[x][k] = (float)Math.Log((double)MathF.Exp((float)hmm._matchEmissionLn[k][x]) / bg[x]);
                for (int d = 0; d < SseDegenMembers.Length; d++)
                {
                    float result = 0f, denom = 0f;
                    foreach (int y in SseDegenMembers[d])
                    {
                        result += sc[y][k] * bg[y];
                        denom += bg[y];
                    }

                    sc[DegenerateFirst + d][k] = result / denom;
                }

                sc[NonResidueRow][k] = float.NegativeInfinity;
            }

            _rfv = new Vector128<float>[sc.Length][];
            for (int x = 0; x < sc.Length; x++)
            {
                var row = _rfv[x] = new Vector128<float>[nq];
                for (int q = 0; q < nq; q++)
                {
                    float At(int lane) => q + 1 + lane * nq <= m ? EslExp(sc[x][q + 1 + lane * nq]) : 0f;
                    row[q] = Vector128.Create(At(0), At(1), At(2), At(3));
                }
            }
        }

        private static int ResidueRow(int code)
        {
            if (code >= 0) return code;
            return code == NonResidue ? NonResidueRow : UnknownRow;
        }

        private Vector128<float>[] Odds(int code) => _rfv[ResidueRow(code)];

        /// <summary>Match scores <c>p7P_MSC(gm, k, x)</c> of a <see cref="SseDigitize"/> code, index k = 1..M.</summary>
        public ReadOnlySpan<float> MatchScores(int code) => _matchScores[ResidueRow(code)];

        /// <summary>Transition score <c>p7P_TSC(gm, k, t)</c>, k = 1..M.</summary>
        public float TransitionScore(int k, int transition) => _transitionScores[k][transition];

        /// <summary>Local entry score B→M_k, k = 1..M.</summary>
        public float EntryScore(int k) => _entryScores[k];

        public SseMatrix NewMatrix(int length, bool full) => new(length, _q, full);

        // esl_sse_rightshiftz_float: [a0 a1 a2 a3] -> [0 a0 a1 a2]
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector128<float> ShiftRight(Vector128<float> a) => Vector128.Shuffle(a, Vector128.Create(4, 0, 1, 2));

        // _mm_move_ss + _mm_shuffle_ps: [a0 a1 a2 a3] -> [a1 a2 a3 0]
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector128<float> ShiftLeft(Vector128<float> a) => Vector128.Shuffle(a, Vector128.Create(1, 2, 3, 4));

        // esl_sse_hsum_ps: (a0 + a1) + (a2 + a3)
        private static float HorizontalSum(Vector128<float> a) => (a.GetElement(0) + a.GetElement(1)) + (a.GetElement(2) + a.GetElement(3));

        /// <summary>
        /// <c>forward_engine</c> (fwdback.c) over dsq[start..start+ox.Length-1]: p7_Forward for a full matrix, p7_ForwardParser otherwise.
        /// Returns the score in nats, or NaN where HMMER raises <c>eslERANGE</c>.
        /// </summary>
        public float Forward(int[] dsq, int start, in SseLengthModel xf, SseMatrix ox)
        {
            int nq = _q, length = ox.Length;
            var tfv = _tfv.AsSpan();
            var tdd = tfv.Slice(7 * nq, nq);
            ox.HasOwnScales = true;
            ox.Row(0).Clear();
            float xE = 0f, xN = 1f, xJ = 0f, xB = xf.Move, xC = 0f, totscale = 0f;
            Store(ox, 0, xE, xN, xJ, xB, xC, 1f);

            for (int i = 1; i <= length; i++)
            {
                var dpp = ox.Row(i - 1);
                var dpc = ox.Row(i);
                var rp = Odds(dsq[start + i - 1]).AsSpan(0, nq);
                var dcv = Vector128<float>.Zero;
                var xEv = Vector128<float>.Zero;
                var xBv = Vector128.Create(xB);
                var mpv = ShiftRight(dpp[3 * nq - 3]);
                var dpv = ShiftRight(dpp[3 * nq - 2]);
                var ipv = ShiftRight(dpp[3 * nq - 1]);
                for (int q = 0; q < nq; q++)
                {
                    var tp = tfv.Slice(7 * q, 7);
                    var sv = xBv * tp[OBM];
                    sv += mpv * tp[OMM];
                    sv += ipv * tp[OIM];
                    sv += dpv * tp[ODM];
                    sv *= rp[q];
                    xEv += sv;
                    mpv = dpp[3 * q];
                    dpv = dpp[3 * q + 1];
                    ipv = dpp[3 * q + 2];
                    dpc[3 * q] = sv;
                    dpc[3 * q + 1] = dcv;
                    dcv = sv * tp[OMD];
                    dpc[3 * q + 2] = mpv * tp[OMI] + ipv * tp[OII];
                }

                // D->D paths: one pass that extends D(q), then up to three that extend the carried path only
                dcv = ShiftRight(dcv);
                dpc[1] = Vector128<float>.Zero;
                for (int q = 0; q < nq; q++)
                {
                    var d = dcv + dpc[3 * q + 1];
                    dpc[3 * q + 1] = d;
                    dcv = d * tdd[q];
                }

                for (int j = 1; j < 4; j++)
                {
                    dcv = ShiftRight(dcv);
                    var changed = Vector128<float>.Zero;
                    for (int q = 0; q < nq; q++)
                    {
                        var old = dpc[3 * q + 1];
                        var sv = dcv + old;
                        changed |= Vector128.GreaterThan(sv, old);
                        dpc[3 * q + 1] = sv;
                        dcv *= tdd[q];
                    }

                    if (_m >= 100 && changed.AsUInt32() == Vector128<uint>.Zero) break;
                }

                for (int q = 0; q < nq; q++) xEv = dpc[3 * q + 1] + xEv;
                xE = HorizontalSum(xEv);

                xN *= xf.Loop;
                xC = xC * xf.Loop + xE * xf.EMove;
                xJ = xJ * xf.Loop + xE * xf.ELoop;
                xB = xJ * xf.Move + xN * xf.Move;

                float scale = 1f;
                if (xE > 1.0e4f)
                {
                    scale = xE;
                    xN /= xE; xC /= xE; xJ /= xE; xB /= xE;
                    Rescale(dpc, xE);
                    totscale = (float)(totscale + Math.Log(xE));
                    xE = 1f;
                }

                Store(ox, i, xE, xN, xJ, xB, xC, scale);
            }

            return float.IsFinite(xC) && xC != 0f ? (float)(totscale + Math.Log(xC * xf.Move)) : float.NaN;
        }

        /// <summary><c>backward_engine</c> (fwdback.c); <paramref name="fwd"/> supplies the scale factors. Returns false where HMMER raises <c>eslERANGE</c>.</summary>
        public bool Backward(int[] dsq, int start, in SseLengthModel xf, SseMatrix fwd, SseMatrix bck)
        {
            int nq = _q, length = bck.Length;
            var tfv = _tfv.AsSpan();
            var tdd = tfv.Slice(7 * nq, nq);
            bck.HasOwnScales = false;

            var dpc = bck.Row(length);
            float xJ = 0f, xB = 0f, xN = 0f, xC = xf.Move, xE = xC * xf.EMove;
            var xEv = Vector128.Create(xE);
            for (int q = 0; q < nq; q++)
            {
                dpc[3 * q] = dpc[3 * q + 1] = xEv;
                dpc[3 * q + 2] = Vector128<float>.Zero;
            }

            var dcv = Vector128<float>.Zero;
            var dpv = ShiftLeft(dpc[3 * nq - 2]); // sic: vector Q-1 (all vectors are equal on this row)
            for (int q = nq - 1; q >= 0; q--)
            {
                dcv = dpv * tdd[q];
                dpv = dpc[3 * q + 1] += dcv;
            }

            ExtendDeletes(dpc, tdd, dcv);
            AddMatchToDelete(dpc, tfv);
            float scale = fwd.Scale[length];
            if (scale > 1f)
            {
                xE /= scale; xN /= scale; xC /= scale; xJ /= scale; xB /= scale;
                Rescale(dpc, scale);
            }

            Store(bck, length, xE, xN, xJ, xB, xC, scale);

            for (int i = length - 1; i >= 1; i--)
            {
                dpc = bck.Row(i);
                var dpp = bck.Row(i + 1);
                var rp = Odds(dsq[start + i]).AsSpan(0, nq);
                var tmmv = ShiftLeft(tfv[OMM]);
                var timv = ShiftLeft(tfv[OIM]);
                var tdmv = ShiftLeft(tfv[ODM]);
                var mpv = ShiftLeft(dpp[0] * rp[0]);
                var xBv = Vector128<float>.Zero;
                for (int q = nq - 1; q >= 0; q--)
                {
                    var tp = tfv.Slice(7 * q, 7);
                    var ipv = dpp[3 * q + 2];
                    var next = dpp[3 * q]; // read before the row is overwritten (parser matrix)
                    dpc[3 * q + 2] = ipv * tp[OII] + mpv * timv;
                    dpc[3 * q + 1] = mpv * tdmv;
                    var mcv = ipv * tp[OMI] + mpv * tmmv;
                    mpv = next * rp[q];
                    dpc[3 * q] = mcv;
                    tdmv = tp[ODM];
                    timv = tp[OIM];
                    tmmv = tp[OMM];
                    xBv += mpv * tp[OBM];
                }

                xB = HorizontalSum(xBv);
                xC *= xf.Loop;
                xJ = xB * xf.Move + xJ * xf.Loop;
                xN = xB * xf.Move + xN * xf.Loop;
                xE = xC * xf.EMove + xJ * xf.ELoop;
                xEv = Vector128.Create(xE);

                dpv = ShiftLeft(dpc[1] + xEv);
                for (int q = nq - 1; q >= 0; q--)
                {
                    dcv = dpv * tdd[q];
                    dpv = dpc[3 * q + 1] += dcv + xEv;
                    dpc[3 * q] += xEv;
                }

                ExtendDeletes(dpc, tdd, dcv);
                AddMatchToDelete(dpc, tfv);

                if (xB > 1.0e16f) bck.HasOwnScales = true;
                scale = fwd.Scale[i];
                if (bck.HasOwnScales) scale = xB > 1.0e4f ? xB : 1f;
                if (scale > 1f)
                {
                    xE /= scale; xN /= scale; xJ /= scale; xB /= scale; xC /= scale;
                    Rescale(dpc, scale);
                }

                Store(bck, i, xE, xN, xJ, xB, xC, scale);
            }

            var first = bck.Row(1);
            var r1 = Odds(dsq[start]);
            var sum = Vector128<float>.Zero;
            for (int q = 0; q < nq; q++) sum += first[3 * q] * r1[q] * tfv[7 * q + OBM];
            xB = HorizontalSum(sum);
            xN = xB * xf.Move + xN * xf.Loop;
            Store(bck, 0, 0f, xN, 0f, xB, 0f, 1f);
            return float.IsFinite(xN) && xN != 0f;
        }

        private static void ExtendDeletes(Span<Vector128<float>> dpc, ReadOnlySpan<Vector128<float>> tdd, Vector128<float> dcv)
        {
            for (int j = 1; j < 4; j++)
            {
                dcv = ShiftLeft(dcv);
                for (int q = tdd.Length - 1; q >= 0; q--)
                {
                    dcv *= tdd[q];
                    dpc[3 * q + 1] += dcv;
                }
            }
        }

        private static void AddMatchToDelete(Span<Vector128<float>> dpc, ReadOnlySpan<Vector128<float>> tfv)
        {
            var dcv = ShiftLeft(dpc[1]);
            for (int q = dpc.Length / 3 - 1; q >= 0; q--)
            {
                dpc[3 * q] += dcv * tfv[7 * q + OMD];
                dcv = dpc[3 * q + 1];
            }
        }

        private static void Rescale(Span<Vector128<float>> row, float scale)
        {
            var f = Vector128.Create((float)(1.0 / scale));
            for (int v = 0; v < row.Length; v++) row[v] *= f;
        }

        private static void Store(SseMatrix ox, int i, float e, float n, float j, float b, float c, float scale)
        {
            ox.E[i] = e; ox.N[i] = n; ox.J[i] = j; ox.B[i] = b; ox.C[i] = c; ox.Scale[i] = scale;
        }

        /// <summary><c>p7_DomainDecoding</c> (decoding.c). Returns false on <c>eslERANGE</c>.</summary>
        public static bool DomainDecoding(in SseLengthModel xf, SseMatrix oxf, SseMatrix oxb, out float[] btot, out float[] etot, out float[] mocc)
        {
            int length = oxf.Length;
            btot = new float[length + 1]; etot = new float[length + 1]; mocc = new float[length + 1];
            float scaleproduct = (float)(1.0 / oxb.N[0]);
            for (int i = 1; i <= length; i++)
            {
                btot[i] = btot[i - 1] + oxf.B[i - 1] * oxb.B[i - 1] * oxf.Scale[i - 1] * scaleproduct;
                if (oxb.HasOwnScales) scaleproduct *= oxf.Scale[i - 1] / oxb.Scale[i - 1];
                etot[i] = etot[i - 1] + oxf.E[i] * oxb.E[i] * oxf.Scale[i] * scaleproduct;
                float njcp = oxf.N[i - 1] * oxb.N[i] * xf.Loop * scaleproduct;
                njcp += oxf.J[i - 1] * oxb.J[i] * xf.Loop * scaleproduct;
                njcp += oxf.C[i - 1] * oxb.C[i] * xf.Loop * scaleproduct;
                mocc[i] = (float)(1.0 - njcp);
            }

            return !float.IsInfinity(scaleproduct);
        }

        /// <summary><c>p7_Decoding</c> (decoding.c): overwrites the Backward matrix with posterior probabilities. Returns false on <c>eslERANGE</c>.</summary>
        public static bool Decoding(in SseLengthModel xf, SseMatrix oxf, SseMatrix oxb)
        {
            float scaleproduct = (float)(1.0 / oxb.N[0]);
            oxb.Row(0).Clear();
            for (int i = 1; i <= oxf.Length; i++)
            {
                var fv = oxf.Row(i);
                var pp = oxb.Row(i);
                var totrv = Vector128.Create(scaleproduct * oxf.Scale[i]);
                for (int v = 0; v < pp.Length; v += 3)
                {
                    pp[v] = fv[v] * pp[v] * totrv;
                    pp[v + 1] = Vector128<float>.Zero;
                    pp[v + 2] = fv[v + 2] * pp[v + 2] * totrv;
                }

                oxb.N[i] = oxf.N[i - 1] * oxb.N[i] * xf.Loop * scaleproduct;
                oxb.J[i] = oxf.J[i - 1] * oxb.J[i] * xf.Loop * scaleproduct;
                oxb.C[i] = oxf.C[i - 1] * oxb.C[i] * xf.Loop * scaleproduct;
                if (oxb.HasOwnScales) scaleproduct *= oxf.Scale[i] / oxb.Scale[i];
            }

            return !float.IsInfinity(scaleproduct);
        }

        /// <summary><c>p7_Null2_ByExpectation</c> (null2.c): null2 odds per residue code 0..25 from the posterior matrix (row 0 is used as workspace).</summary>
        public float[] Null2ByExpectation(SseMatrix pp)
        {
            var acc = pp.Row(0);
            pp.Row(1).CopyTo(acc);
            float n = pp.N[1], c = pp.C[1], j = pp.J[1];
            for (int i = 2; i <= pp.Length; i++)
            {
                var row = pp.Row(i);
                for (int v = 0; v < acc.Length; v += 3)
                {
                    acc[v] = row[v] + acc[v];
                    acc[v + 2] = row[v + 2] + acc[v + 2];
                }

                n += pp.N[i]; c += pp.C[i]; j += pp.J[i];
            }

            float norm = (float)(1.0 / pp.Length);
            for (int v = 0; v < acc.Length; v++) acc[v] *= Vector128.Create(norm);
            n *= norm; c *= norm; j *= norm;
            float xfactor = n + c + j;
            var null2 = new float[DegenerateFirst + SseDegenMembers.Length];
            for (int x = 0; x < DegenerateFirst; x++)
            {
                var sv = Vector128<float>.Zero;
                var rp = _rfv[x];
                for (int q = 0; q < rp.Length; q++)
                {
                    sv += acc[3 * q] * rp[q];
                    sv += acc[3 * q + 2];
                }

                null2[x] = HorizontalSum(sv) + xfactor;
            }

            return AverageDegenerate(null2);
        }

        /// <summary>
        /// <c>p7_Null2_ByTrace</c> (null2.c) for one B..E segment. The SSE code books an insert on the match counter of its node, so an insert is weighed with
        /// that node's match odds, not with the 1.0 of the generic version; no N/J/C state lies inside the segment.
        /// </summary>
        public float[] Null2ByTrace(ReadOnlySpan<TraceStep> segment)
        {
            Span<Vector128<float>> usage = _q <= 128 ? stackalloc Vector128<float>[_q] : new Vector128<float>[_q];
            usage.Clear();
            int ld = 0;
            foreach (var s in segment)
            {
                if (s.St is not (StM or StI)) continue;
                ld++;
                int q = (s.K - 1) % _q, r = (s.K - 1) / _q;
                usage[q] = usage[q].WithElement(r, usage[q].GetElement(r) + 1f);
            }

            var norm = Vector128.Create((float)(1.0 / ld));
            for (int q = 0; q < usage.Length; q++) usage[q] *= norm;
            var null2 = new float[DegenerateFirst + SseDegenMembers.Length];
            for (int x = 0; x < DegenerateFirst; x++)
            {
                var sv = Vector128<float>.Zero;
                var rp = _rfv[x];
                for (int q = 0; q < rp.Length; q++) sv += usage[q] * rp[q];
                null2[x] = HorizontalSum(sv);
            }

            return AverageDegenerate(null2);
        }

        // esl_abc_FAvgScVec
        private static float[] AverageDegenerate(float[] null2)
        {
            for (int d = 0; d < SseDegenMembers.Length; d++)
            {
                float sum = 0f;
                foreach (int y in SseDegenMembers[d]) sum += null2[y];
                null2[DegenerateFirst + d] = sum / SseDegenMembers[d].Length;
            }

            return null2;
        }

        private static float Cell(SseMatrix ox, int i, int k, int state, int nq) => k < 1 ? 0f : ox.Row(i)[3 * ((k - 1) % nq) + state].GetElement((k - 1) / nq);

        /// <summary>Posterior probability of an M or I trace step in the <see cref="Decoding"/> matrix (<c>get_postprob</c>, optacc.c).</summary>
        public float Posterior(SseMatrix pp, TraceStep s) => Cell(pp, s.I, s.K, s.St == StM ? XM : XI, _q);

        // transition probability into node k (OBM..ODM) or out of it (OMD..OII); T->D uses OutDd
        private float Tf(int k, int t) => _tfv[7 * ((k - 1) % _q) + t].GetElement((k - 1) / _q);

        private float OutDd(int k) => _tfv[7 * _q + (k - 1) % _q].GetElement((k - 1) / _q);

        // matrix state offsets p7X_M, p7X_D, p7X_I
        private const int XM = 0, XD = 1, XI = 2;

        /// <summary><c>p7_StochasticTrace</c> (stotrace.c): samples one trace of a full multihit Forward matrix into <paramref name="tr"/>, in reverse order (end of the sequence first).</summary>
        public void StochasticTrace(in SseLengthModel xf, SseMatrix ox, EslLcgRandom rng, List<TraceStep> tr)
        {
            tr.Clear();
            Span<float> path = stackalloc float[4];
            int i = ox.Length, k = 0, nq = _q;
            byte s0 = StC;
            tr.Add(new TraceStep(StC, k, i));
            while (s0 != StS)
            {
                byte s1;
                switch (s0)
                {
                    case StM:
                        path[0] = ox.B[i - 1] * Tf(k, OBM);
                        path[1] = Cell(ox, i - 1, k - 1, XM, nq) * Tf(k, OMM);
                        path[2] = Cell(ox, i - 1, k - 1, XI, nq) * Tf(k, OIM);
                        path[3] = Cell(ox, i - 1, k - 1, XD, nq) * Tf(k, ODM);
                        s1 = Choose(rng, path) switch { 0 => StB, 1 => StM, 2 => StI, _ => StD };
                        k--; i--;
                        break;
                    case StD:
                        path[0] = k > 1 ? Cell(ox, i, k - 1, XM, nq) * Tf(k - 1, OMD) : 0f;
                        path[1] = k > 1 ? Cell(ox, i, k - 1, XD, nq) * OutDd(k - 1) : 0f;
                        s1 = Choose(rng, path[..2]) == 0 ? StM : StD;
                        k--;
                        break;
                    case StI:
                        path[0] = Cell(ox, i - 1, k, XM, nq) * Tf(k, OMI);
                        path[1] = Cell(ox, i - 1, k, XI, nq) * Tf(k, OII);
                        s1 = Choose(rng, path[..2]) == 0 ? StM : StI;
                        i--;
                        break;
                    case StN:
                        s1 = i == 0 ? StS : StN;
                        break;
                    case StC:
                        path[0] = ox.C[i - 1] * xf.Loop;
                        path[1] = ox.E[i] * xf.EMove * ox.Scale[i];
                        s1 = Choose(rng, path[..2]) == 0 ? StC : StE;
                        break;
                    case StJ:
                        path[0] = ox.J[i - 1] * xf.Loop;
                        path[1] = ox.E[i] * xf.ELoop * ox.Scale[i];
                        s1 = Choose(rng, path[..2]) == 0 ? StJ : StE;
                        break;
                    case StE:
                        s1 = SelectE(ox, i, rng, out k);
                        break;
                    case StB:
                        path[0] = ox.N[i] * xf.Move;
                        path[1] = ox.J[i] * xf.Move;
                        s1 = Choose(rng, path[..2]) == 0 ? StN : StJ;
                        break;
                    default:
                        throw new InvalidOperationException("bogus state in stochastic traceback");
                }

                tr.Add(new TraceStep(s1, k, i));
                if (s1 is StN or StJ or StC && s1 == s0) i--;
                s0 = s1;
            }
        }

        // esl_vec_FNorm followed by esl_rnd_FChoose: float probabilities, double cumulative sums
        private static int Choose(EslLcgRandom rng, Span<float> p)
        {
            float total = FSum(p);
            if (total != 0f)
                for (int z = 0; z < p.Length; z++) p[z] /= total;
            else p.Fill((float)(1.0 / p.Length));

            double norm = 0.0, sum = 0.0, roll = rng.NextDouble();
            foreach (float v in p) norm += v;
            for (int z = 0; z < p.Length; z++)
            {
                sum += p[z];
                if (roll < sum / norm) return z;
            }

            throw new InvalidOperationException("random choice failed: probabilities are not a number");
        }

        // select_e: cumulative sum in striped order (M lanes, then D lanes, of each vector), starting over when rounding leaves the total below the roll
        private byte SelectE(SseMatrix ox, int i, EslLcgRandom rng, out int k)
        {
            double sum = 0.0, roll = rng.NextDouble();
            var norm = Vector128.Create((float)(1.0 / ox.E[i]));
            var row = ox.Row(i);
            while (true)
            {
                double before = sum;
                for (int q = 0; q < _q; q++)
                {
                    for (int state = XM; state <= XD; state++)
                    {
                        var u = row[3 * q + state] * norm;
                        for (int r = 0; r < 4; r++)
                        {
                            sum += u.GetElement(r);
                            if (roll < sum)
                            {
                                k = r * _q + q + 1;
                                return state == XM ? StM : StD;
                            }
                        }
                    }
                }

                if (!(sum > before)) throw new InvalidOperationException("stochastic traceback choice failed at E");
            }
        }

        // _mm_max_ps(a, b)
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector128<float> Max(Vector128<float> a, Vector128<float> b) => Vector128.ConditionalSelect(Vector128.GreaterThan(a, b), a, b);

        // _mm_and_ps(_mm_cmpgt_ps(t, 0), v): v where the transition exists, else 0
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector128<float> If(Vector128<float> t, Vector128<float> v) => Vector128.GreaterThan(t, Vector128<float>.Zero) & v;

        /// <summary><c>p7_OptimalAccuracy</c> (optacc.c) for a unihit model: fills <paramref name="ox"/> from the posterior matrix.</summary>
        public void OptimalAccuracy(SseMatrix pp, SseMatrix ox)
        {
            int nq = _q;
            const float NegInf = float.NegativeInfinity;
            var infv = Vector128.Create(NegInf);
            static Vector128<float> ShiftIn(Vector128<float> a) => ShiftRight(a).WithElement(0, NegInf);

            var tdd = _tfv.AsSpan(7 * nq, nq);
            ox.Row(0).Fill(infv);
            Store(ox, 0, NegInf, 0f, NegInf, 0f, NegInf, 1f);
            for (int i = 1; i <= pp.Length; i++)
            {
                var dpp = ox.Row(i - 1);
                var dpc = ox.Row(i);
                var ppp = pp.Row(i);
                var dcv = infv;
                var xEv = infv;
                var xBv = Vector128.Create(ox.B[i - 1]);
                var mpv = ShiftIn(dpp[3 * nq - 3]);
                var dpv = ShiftIn(dpp[3 * nq - 2]);
                var ipv = ShiftIn(dpp[3 * nq - 1]);
                for (int q = 0; q < nq; q++)
                {
                    var tp = _tfv.AsSpan(7 * q, 7);
                    var sv = If(tp[OBM], xBv);
                    sv = Max(sv, If(tp[OMM], mpv));
                    sv = Max(sv, If(tp[OIM], ipv));
                    sv = Max(sv, If(tp[ODM], dpv));
                    sv += ppp[3 * q];
                    xEv = Max(xEv, sv);
                    mpv = dpp[3 * q];
                    dpv = dpp[3 * q + 1];
                    ipv = dpp[3 * q + 2];
                    dpc[3 * q] = sv;
                    dpc[3 * q + 1] = dcv;
                    dcv = If(tp[OMD], sv);
                    dpc[3 * q + 2] = Max(If(tp[OMI], mpv), If(tp[OII], ipv)) + ppp[3 * q + 2];
                }

                dcv = ShiftIn(dcv);
                for (int q = 0; q < nq; q++)
                {
                    dpc[3 * q + 1] = Max(dcv, dpc[3 * q + 1]);
                    dcv = If(tdd[q], dpc[3 * q + 1]);
                }

                for (int j = 1; j < 4; j++)
                {
                    dcv = ShiftIn(dcv);
                    for (int q = 0; q < nq; q++)
                    {
                        dpc[3 * q + 1] = Max(dcv, dpc[3 * q + 1]);
                        dcv = If(tdd[q], dcv);
                    }
                }

                for (int q = 0; q < nq; q++) xEv = Max(xEv, dpc[3 * q + 1]);
                float e = NegInf;
                for (int r = 0; r < 4; r++) if (xEv.GetElement(r) > e) e = xEv.GetElement(r);

                // unihit: E->J = 0 contributes 0.0; the loop and move probabilities of N, J and C are never 0
                float j1 = Math.Max(ox.J[i - 1] + pp.J[i], 0f);
                float c1 = Math.Max(ox.C[i - 1] + pp.C[i], e);
                float n1 = ox.N[i - 1] + pp.N[i];
                Store(ox, i, e, n1, j1, Math.Max(n1, j1), c1, 1f);
            }
        }

        /// <summary><c>p7_OATrace</c> (optacc.c) for a unihit model, in reverse order (end of the sequence first).</summary>
        public List<TraceStep> OptimalAccuracyTrace(SseMatrix pp, SseMatrix ox)
        {
            int i = ox.Length, k = 0, nq = _q;
            const float NegInf = float.NegativeInfinity;
            var tr = new List<TraceStep> { new(StC, k, i) };
            byte s0 = StC;
            int guard = 4 * (ox.Length + _m + 8) + 16;
            while (s0 != StS)
            {
                if (--guard < 0) throw new InvalidOperationException("OA traceback did not terminate.");
                byte s1;
                switch (s0)
                {
                    case StM:
                    {
                        // most desirable choice first in case of a tie
                        float m = Tf(k, OMM) == 0f ? NegInf : Cell(ox, i - 1, k - 1, XM, nq);
                        float ins = Tf(k, OIM) == 0f ? NegInf : Cell(ox, i - 1, k - 1, XI, nq);
                        float d = Tf(k, ODM) == 0f ? NegInf : Cell(ox, i - 1, k - 1, XD, nq);
                        float b = Tf(k, OBM) == 0f ? NegInf : ox.B[i - 1];
                        s1 = StM;
                        if (ins > m) { m = ins; s1 = StI; }
                        if (d > m) { m = d; s1 = StD; }
                        if (b > m) s1 = StB;
                        k--; i--;
                        break;
                    }

                    case StD:
                    {
                        float m = k < 2 || Tf(k - 1, OMD) == 0f ? NegInf : Cell(ox, i, k - 1, XM, nq);
                        float d = k < 2 || OutDd(k - 1) == 0f ? NegInf : Cell(ox, i, k - 1, XD, nq);
                        s1 = m >= d ? StM : StD;
                        k--;
                        break;
                    }

                    case StI:
                    {
                        float m = Tf(k, OMI) == 0f ? NegInf : Cell(ox, i - 1, k, XM, nq);
                        float ins = Tf(k, OII) == 0f ? NegInf : Cell(ox, i - 1, k, XI, nq);
                        s1 = m >= ins ? StM : StI;
                        i--;
                        break;
                    }

                    case StN: s1 = i == 0 ? StS : StN; break;
                    case StC: s1 = ox.C[i - 1] + pp.C[i] > ox.E[i] ? StC : StE; break;
                    case StJ: s1 = ox.J[i - 1] + pp.J[i] > NegInf ? StJ : StE; break;
                    case StB: s1 = ox.N[i] > ox.J[i] ? StN : StJ; break;
                    case StE:
                    {
                        float max = NegInf;
                        s1 = StM;
                        var row = ox.Row(i);
                        for (int q = 0; q < nq; q++)
                        {
                            for (int r = 0; r < 4; r++)
                                if (row[3 * q].GetElement(r) >= max) { max = row[3 * q].GetElement(r); s1 = StM; k = r * nq + q + 1; }
                            for (int r = 0; r < 4; r++)
                                if (row[3 * q + 1].GetElement(r) > max) { max = row[3 * q + 1].GetElement(r); s1 = StD; k = r * nq + q + 1; }
                        }

                        break;
                    }

                    default: throw new InvalidOperationException("OA traceback reached an unexpected state.");
                }

                tr.Add(new TraceStep(s1, k, i));
                if (s1 is StN or StJ or StC && s1 == s0) i--;
                s0 = s1;
            }

            return tr;
        }
    }
    // ---- Test hook (Seqeron.Genomics.Tests): the bits a differential test against an instrumented hmmsearch needs ----

    /// <summary>
    /// The multihit Forward matrix of dsq[start..end] as a 64-bit FNV-1a hash of its bytes (rows 0..Lr, vectors in <c>dpf</c> order, little-endian) and the segment pairs
    /// (sample, sq from/to, hmm from/to) of its 200 stochastic traces.
    /// </summary>
    internal (ulong ForwardHash, List<(int Sample, int SqFrom, int SqTo, int HmmFrom, int HmmTo)> Segments) DebugRegionEnsemble(string sequence, int start, int end)
    {
        int n = sequence.Length;
        var dsq = SseDigitize(sequence);
        var fwd = Sse.NewMatrix(end - start + 1, full: true);
        Sse.Forward(dsq, start, SseLengthModel.For(n, multihit: true), fwd);
        ulong hash = 1469598103934665603UL;
        foreach (byte b in System.Runtime.InteropServices.MemoryMarshal.AsBytes(fwd.Dp.AsSpan())) hash = unchecked((hash ^ b) * 1099511628211UL);
        var segments = SampleRegion(dsq, n, start, end, new float[n + 1], doNull2: true);
        return (hash, segments.ConvertAll(s => (s.Idx, s.I, s.J, s.K, s.M)));
    }
}
