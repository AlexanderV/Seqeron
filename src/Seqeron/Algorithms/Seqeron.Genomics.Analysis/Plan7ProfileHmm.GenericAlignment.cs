namespace Seqeron.Genomics.Analysis;

// The log-space fallback of hmmalign (tracealign.c p7_tracealign_computeTraces): when p7_Decoding overflows single precision in unihit mode, HMMER
// aligns the sequence with generic_fwdback.c p7_GForward / p7_GBackward (p7_FLogsum, float), generic_decoding.c p7_GDecoding and
// generic_optacc.c p7_GOptimalAccuracy / p7_GOATrace. Their tie breaks and E-state predecessors differ from the SSE code, so they are
// reproduced here over the same score tables. Used by AlignSequence (Plan7ProfileHmm.DomainAlignment.cs) only.
public sealed partial class Plan7ProfileHmm
{
    private sealed partial class SseProfile
    {
        private const float FltMin = 1.17549435e-38f; // FLT_MIN

        // One P7_GMX: M, I, D per (i, k) and the special states per row.
        private sealed class GenericMatrix(int length, int m)
        {
            public readonly float[,] M = new float[length + 1, m + 1], I = new float[length + 1, m + 1], D = new float[length + 1, m + 1];
            public readonly float[] E = new float[length + 1], N = new float[length + 1], J = new float[length + 1],
                B = new float[length + 1], C = new float[length + 1];
        }

        /// <summary>
        /// Generic-code optimal-accuracy alignment of dsq[1..length] in unihit local mode. <paramref name="trace"/> is in reverse order,
        /// <paramref name="posterior"/> parallel to it (M and I steps). False when no path emits the sequence.
        /// </summary>
        public bool GenericAlignment(int[] dsq, int length, out List<TraceStep> trace, out float[] posterior)
        {
            trace = [];
            posterior = [];
            int m = _m;
            // p7_ReconfigLength, unihit (nj = 0); E->C = 0, E->J = -inf
            var lengthModel = SseLengthModel.For(length, multihit: false);
            float loop = (float)Math.Log(lengthModel.Loop), move = (float)Math.Log(lengthModel.Move);
            const float NegInf = float.NegativeInfinity;

            // Node transitions exist for k = 1..M-1 only; entry B->M_k is the local entry score.
            float Tsc(int t, int k) => k < 1 || k >= m ? NegInf : _transitionScores[k][t];
            var fwd = new GenericMatrix(length, m);
            var bck = new GenericMatrix(length, m);

            // p7_GForward
            fwd.N[0] = 0f;
            fwd.B[0] = move;
            fwd.E[0] = fwd.C[0] = fwd.J[0] = NegInf;
            for (int k = 0; k <= m; k++) fwd.M[0, k] = fwd.I[0, k] = fwd.D[0, k] = NegInf;
            for (int i = 1; i <= length; i++)
            {
                var msc = MatchScores(dsq[i]);
                float isc = dsq[i] == NonResidue ? NegInf : 0f;
                fwd.M[i, 0] = fwd.I[i, 0] = fwd.D[i, 0] = NegInf;
                float e = NegInf;
                for (int k = 1; k <= m; k++)
                {
                    float sc = FLogsum(
                        FLogsum(fwd.M[i - 1, k - 1] + Tsc(TMM, k - 1), fwd.I[i - 1, k - 1] + Tsc(TIM, k - 1)),
                        FLogsum(fwd.B[i - 1] + _entryScores[k], fwd.D[i - 1, k - 1] + Tsc(TDM, k - 1)));
                    fwd.M[i, k] = sc + msc[k];
                    fwd.I[i, k] = k < m
                        ? FLogsum(fwd.M[i - 1, k] + Tsc(TMI, k), fwd.I[i - 1, k] + Tsc(TII, k)) + isc
                        : NegInf;
                    fwd.D[i, k] = FLogsum(fwd.M[i, k - 1] + Tsc(TMD, k - 1), fwd.D[i, k - 1] + Tsc(TDD, k - 1));
                    e = FLogsum(FLogsum(fwd.M[i, k], fwd.D[i, k]), e);
                }

                fwd.E[i] = e;
                fwd.J[i] = FLogsum(fwd.J[i - 1] + loop, e + NegInf);
                fwd.C[i] = FLogsum(fwd.C[i - 1] + loop, e + 0f);
                fwd.N[i] = fwd.N[i - 1] + loop;
                fwd.B[i] = FLogsum(fwd.N[i] + move, fwd.J[i] + move);
            }

            float overall = fwd.C[length] + move;
            if (!float.IsFinite(overall)) return false;

            // p7_GBackward (row 0 is not read by the decoding)
            bck.J[length] = bck.B[length] = bck.N[length] = NegInf;
            bck.C[length] = move;
            bck.E[length] = bck.C[length] + 0f;
            bck.M[length, m] = bck.D[length, m] = bck.E[length];
            bck.I[length, m] = NegInf;
            for (int k = m - 1; k >= 1; k--)
            {
                bck.M[length, k] = FLogsum(bck.E[length], bck.D[length, k + 1] + Tsc(TMD, k));
                bck.D[length, k] = FLogsum(bck.E[length], bck.D[length, k + 1] + Tsc(TDD, k));
                bck.I[length, k] = NegInf;
            }

            for (int i = length - 1; i >= 1; i--)
            {
                var msc = MatchScores(dsq[i + 1]);
                float isc = dsq[i + 1] == NonResidue ? NegInf : 0f;
                float b = bck.M[i + 1, 1] + _entryScores[1] + msc[1];
                for (int k = 2; k <= m; k++) b = FLogsum(b, bck.M[i + 1, k] + _entryScores[k] + msc[k]);
                bck.B[i] = b;
                bck.J[i] = FLogsum(bck.J[i + 1] + loop, bck.B[i] + move);
                bck.C[i] = bck.C[i + 1] + loop;
                bck.E[i] = FLogsum(bck.J[i] + NegInf, bck.C[i] + 0f);
                bck.N[i] = FLogsum(bck.N[i + 1] + loop, bck.B[i] + move);
                bck.M[i, m] = bck.D[i, m] = bck.E[i];
                bck.I[i, m] = NegInf;
                for (int k = m - 1; k >= 1; k--)
                {
                    bck.M[i, k] = FLogsum(
                        FLogsum(bck.M[i + 1, k + 1] + Tsc(TMM, k) + msc[k + 1], bck.I[i + 1, k] + Tsc(TMI, k) + isc),
                        FLogsum(bck.E[i], bck.D[i, k + 1] + Tsc(TMD, k)));
                    bck.I[i, k] = FLogsum(bck.M[i + 1, k + 1] + Tsc(TIM, k) + msc[k + 1], bck.I[i + 1, k] + Tsc(TII, k) + isc);
                    bck.D[i, k] = FLogsum(
                        bck.M[i + 1, k + 1] + Tsc(TDM, k) + msc[k + 1],
                        FLogsum(bck.D[i, k + 1] + Tsc(TDD, k), bck.E[i]));
                }
            }

            // p7_GDecoding: bck is overwritten with posterior probabilities
            var pp = bck;
            for (int i = 1; i <= length; i++)
            {
                float denom = 0f;
                for (int k = 1; k <= m; k++)
                {
                    pp.M[i, k] = MathF.Exp(fwd.M[i, k] + bck.M[i, k] - overall);
                    denom += pp.M[i, k];
                    pp.I[i, k] = k < m ? MathF.Exp(fwd.I[i, k] + bck.I[i, k] - overall) : 0f;
                    denom += pp.I[i, k];
                    pp.D[i, k] = 0f;
                }

                pp.N[i] = MathF.Exp(fwd.N[i - 1] + bck.N[i] + loop - overall);
                pp.J[i] = MathF.Exp(fwd.J[i - 1] + bck.J[i] + loop - overall);
                pp.C[i] = MathF.Exp(fwd.C[i - 1] + bck.C[i] + loop - overall);
                denom += pp.N[i] + pp.J[i] + pp.C[i];
                denom = (float)(1.0 / denom);
                for (int k = 1; k <= m; k++)
                {
                    pp.M[i, k] *= denom;
                    pp.I[i, k] *= denom;
                }

                pp.N[i] *= denom;
                pp.J[i] *= denom;
                pp.C[i] *= denom;
            }

            GenericOptimalAccuracy(pp, fwd, length, Tsc);
            (trace, posterior) = GenericOptimalAccuracyTrace(pp, fwd, length, Tsc);
            return true;
        }

        // TSCDELTA(s,k) * value in generic_optacc.c: a factor FLT_MIN where the transition does not exist; impl_Init flushes subnormals to zero.
        private static float Gate(float transition, float value)
        {
            if (!float.IsNegativeInfinity(transition)) return value;
            double v = (double)FltMin * value;
            return Math.Abs(v) < FltMin ? 0f : (float)v;
        }

        // p7_GOptimalAccuracy, local unihit; fills <gx> (the Forward matrix is reused, as tracealign.c does).
        private void GenericOptimalAccuracy(GenericMatrix pp, GenericMatrix gx, int length, Func<int, int, float> tsc)
        {
            int m = _m;
            const float NegInf = float.NegativeInfinity;
            gx.N[0] = gx.B[0] = 0f;
            gx.E[0] = gx.C[0] = gx.J[0] = NegInf;
            for (int k = 0; k <= m; k++) gx.M[0, k] = gx.I[0, k] = gx.D[0, k] = NegInf;

            for (int i = 1; i <= length; i++)
            {
                gx.M[i, 0] = gx.I[i, 0] = gx.D[i, 0] = NegInf;
                float e = NegInf;
                for (int k = 1; k <= m; k++)
                {
                    float p = pp.M[i, k];
                    gx.M[i, k] = MathF.Max(
                        MathF.Max(Gate(tsc(TMM, k - 1), gx.M[i - 1, k - 1] + p), Gate(tsc(TIM, k - 1), gx.I[i - 1, k - 1] + p)),
                        MathF.Max(Gate(tsc(TDM, k - 1), gx.D[i - 1, k - 1] + p), Gate(_entryScores[k], gx.B[i - 1] + p)));
                    e = MathF.Max(e, gx.M[i, k]);
                    gx.I[i, k] = k < m
                        ? MathF.Max(Gate(tsc(TMI, k), gx.M[i - 1, k] + pp.I[i, k]), Gate(tsc(TII, k), gx.I[i - 1, k] + pp.I[i, k]))
                        : NegInf;
                    gx.D[i, k] = MathF.Max(Gate(tsc(TMD, k - 1), gx.M[i, k - 1]), Gate(tsc(TDD, k - 1), gx.D[i, k - 1]));
                }

                // only D_M reaches E here (not the other delete states)
                gx.E[i] = e = MathF.Max(e, gx.D[i, m]);
                gx.J[i] = MathF.Max(gx.J[i - 1] + pp.J[i], Gate(NegInf, e)); // E->J does not exist in unihit mode
                gx.C[i] = MathF.Max(gx.C[i - 1] + pp.C[i], e);
                gx.N[i] = gx.N[i - 1] + pp.N[i];
                gx.B[i] = MathF.Max(gx.N[i], gx.J[i]);
            }
        }

        // p7_GOATrace, local unihit, in reverse order.
        private (List<TraceStep> Trace, float[] Posterior) GenericOptimalAccuracyTrace(
            GenericMatrix pp, GenericMatrix gx, int length, Func<int, int, float> tsc)
        {
            int m = _m, i = length, k = 0;
            const float NegInf = float.NegativeInfinity;
            var tr = new List<TraceStep> { new(StC, k, i) };
            var post = new List<float> { 0f };
            byte s0 = StC;
            int guard = 4 * (length + m + 8) + 16;
            while (s0 != StS)
            {
                if (--guard < 0) throw new InvalidOperationException("OA traceback did not terminate.");
                byte s1;
                switch (s0)
                {
                    case StM:
                    {
                        // esl_vec_FArgMax over M, I, D, B: the first of equal maxima
                        float best = Gate(tsc(TMM, k - 1), gx.M[i - 1, k - 1]);
                        s1 = StM;
                        float v = Gate(tsc(TIM, k - 1), gx.I[i - 1, k - 1]);
                        if (v > best) { best = v; s1 = StI; }
                        v = Gate(tsc(TDM, k - 1), gx.D[i - 1, k - 1]);
                        if (v > best) { best = v; s1 = StD; }
                        v = Gate(_entryScores[k], gx.B[i - 1]);
                        if (v > best) s1 = StB;
                        k--; i--;
                        break;
                    }

                    case StD:
                        s1 = Gate(tsc(TMD, k - 1), gx.M[i, k - 1]) >= Gate(tsc(TDD, k - 1), gx.D[i, k - 1]) ? StM : StD;
                        k--;
                        break;
                    case StI:
                        s1 = Gate(tsc(TMI, k), gx.M[i - 1, k]) >= Gate(tsc(TII, k), gx.I[i - 1, k]) ? StM : StI;
                        i--;
                        break;
                    case StN: s1 = i == 0 ? StS : StN; break;
                    case StC: s1 = gx.C[i - 1] + pp.C[i] > gx.E[i] ? StC : StE; break;
                    case StJ: s1 = gx.J[i - 1] + pp.J[i] > Gate(NegInf, gx.E[i]) ? StJ : StE; break;
                    case StB: s1 = gx.N[i] > gx.J[i] ? StN : StJ; break;
                    case StE:
                    {
                        float max = NegInf;
                        s1 = StS;
                        int kmax = 0;
                        for (int c = 1; c <= m; c++)
                        {
                            if (gx.M[i, c] >= max) { max = gx.M[i, c]; s1 = StM; kmax = c; }
                            if (gx.D[i, c] > max) { max = gx.D[i, c]; s1 = StD; kmax = c; }
                        }

                        if (s1 == StS) throw new InvalidOperationException("OA traceback choice failed at E.");
                        k = kmax;
                        break;
                    }

                    default: throw new InvalidOperationException("OA traceback reached an unexpected state.");
                }

                tr.Add(new TraceStep(s1, k, i));
                float probability = 0f;
                if (s1 == StM) probability = pp.M[i, k];
                else if (s1 == StI) probability = pp.I[i, k];
                post.Add(probability);
                if (s1 is StN or StJ or StC && s1 == s0) i--;
                s0 = s1;
            }

            return (tr, post.ToArray());
        }
    }
}
