using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;

namespace Seqeron.Genomics.Alignment;

// ksw_extz2_sse and ksw_extd2_sse of minimap2 (ksw2_extz2_sse.c, ksw2_extd2_sse.c, SSE4.1 code path). The buffers are one byte array laid out exactly like the C `mem` (u, v, x, y, [x2, y2,] s, sf = target, qr = reversed
// query) so that the 16-lane blocks that run past the band read and write the same neighbouring bytes as the C code does. The 16 byte lanes of an __m128i are a Vector128<sbyte> / Vector128<byte> (B09 WP108c, R15-8b:
// the lanes were scalar loops before; the operations are the same, wrap-around adds / subtracts, signed / unsigned maxima, compare masks), the 4 x int32 lanes of the H update a Vector128<int>.
public static partial class Ksw2Aligner
{
    private static byte Sat(int v) => unchecked((byte)v);

    private static sbyte S(byte b) => unchecked((sbyte)b);

    // _mm_loadu_si128 / _mm_storeu_si128 of 16 bytes of the shared buffer (bounds checked: the C code reads and writes the neighbouring bytes of `mem`, never beyond it)
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static Vector128<sbyte> LoadS(byte[] mem, int index) => Vector128.Create(new ReadOnlySpan<byte>(mem, index, 16)).AsSByte();

    // the vectors of the block loops are read and written with Vector128.LoadUnsafe / StoreUnsafe directly (a Debug build does not inline helper methods, which made the kernel 6 times slower there);
    // slli_si128(x, 1) | carry is Vector128.Shuffle(x, {255, 0 .. 14}) | Vector128.CreateScalar(carry): lane 0 = carry byte, lane k = x[k - 1], the carry is the low 32 bits of
    // _mm_cvtsi32_si128: lanes 1..3 are 0 for a byte value, 0xff for the sign extension of a negative int8 (OR-ed over the shifted lanes 1..3)

    // the blocks st_ .. en_ of one anti-diagonal must lie inside the arrays of `tlen_` blocks and the traceback matrix (the C code never leaves them either; a violation is a defect of the port, not a result)
    private static void RowRange(int st_, int en_, int tlen_, byte[]? p, int prBase)
    {
        if (st_ < 0 || en_ >= tlen_ || (p is not null && (prBase + st_ < 0 || ((long)(prBase + en_) + 1) * 16 > p.Length)))
            throw new InvalidOperationException("ksw2: a block of the anti-diagonal lies outside the working arrays.");
    }

    // the scores of one anti-diagonal (the "loop fission" of the C code): s[t..t+15] for t = st0, st0 + 16, ... <= en0 (unaligned, so the last store may run past en0 into the neighbouring bytes, as in C)
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static void FillScores(byte[] mem, int sO, int sfO, int qrr, int st0, int en0, byte m1, byte scMch, byte scMis, byte scN)
    {
        var vm1 = Vector128.Create(m1);
        var vMch = Vector128.Create(scMch);
        var vMis = Vector128.Create(scMis);
        var vN = Vector128.Create(scN);
        for (int t = st0; t <= en0; t += 16)
        {
            var sq = Vector128.Create(new ReadOnlySpan<byte>(mem, sfO + t, 16));
            var stt = Vector128.Create(new ReadOnlySpan<byte>(mem, qrr + t, 16));
            var mask = Vector128.Equals(sq, vm1) | Vector128.Equals(stt, vm1);
            var tmp = Vector128.ConditionalSelect(Vector128.Equals(sq, stt), vMch, vMis);
            Vector128.ConditionalSelect(mask, vN, tmp).CopyTo(new Span<byte>(mem, sO + t, 16));
        }
    }

    // one group of four int32 lanes of the H update (_mm_add_epi32, _mm_cmpgt_epi32, _mm_blendv_epi8)
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void HStep(int[] h, int t, Vector128<int> vv, ref Vector128<int> maxHv, ref Vector128<int> maxTv)
    {
        var h1 = Vector128.Create(new ReadOnlySpan<int>(h, t, 4)) + vv;
        h1.CopyTo(new Span<int>(h, t, 4));
        var gt = Vector128.GreaterThan(h1, maxHv);
        maxHv = Vector128.ConditionalSelect(gt, h1, maxHv);
        maxTv = Vector128.ConditionalSelect(gt, Vector128.Create(t), maxTv);
    }

    // the H update of one anti-diagonal (not ApproxMax): H[t] += v[t] (signed bytes for the dual-affine function, unsigned for the single-affine one, minus qe) for t in [st0, en0), the maximum and its position in 4 lanes
    // (lane k keeps the first group start t where its maximum was reached; the lanes are merged in the order of the C code)
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static void HUpdate(int[] hArr, byte[] mem, int vO, int st0, int en0, bool signedV, int sub, ref int maxH, ref int maxT)
    {
        int en1 = st0 + ((en0 - st0) / 4 * 4);
        var maxHv = Vector128.Create(maxH);
        var maxTv = Vector128.Create(maxT);
        var subV = Vector128.Create(sub);
        int t = st0;
        for (; t + 16 <= en1; t += 16)
        {
            if (signedV)
            {
                var v16 = LoadS(mem, vO + t);
                var lo = Vector128.WidenLower(v16);
                var hi = Vector128.WidenUpper(v16);
                HStep(hArr, t, Vector128.WidenLower(lo) - subV, ref maxHv, ref maxTv);
                HStep(hArr, t + 4, Vector128.WidenUpper(lo) - subV, ref maxHv, ref maxTv);
                HStep(hArr, t + 8, Vector128.WidenLower(hi) - subV, ref maxHv, ref maxTv);
                HStep(hArr, t + 12, Vector128.WidenUpper(hi) - subV, ref maxHv, ref maxTv);
            }
            else
            {
                var v16 = Vector128.Create(new ReadOnlySpan<byte>(mem, vO + t, 16));
                var lo = Vector128.WidenLower(v16);
                var hi = Vector128.WidenUpper(v16);
                HStep(hArr, t, Vector128.WidenLower(lo).AsInt32() - subV, ref maxHv, ref maxTv);
                HStep(hArr, t + 4, Vector128.WidenUpper(lo).AsInt32() - subV, ref maxHv, ref maxTv);
                HStep(hArr, t + 8, Vector128.WidenLower(hi).AsInt32() - subV, ref maxHv, ref maxTv);
                HStep(hArr, t + 12, Vector128.WidenUpper(hi).AsInt32() - subV, ref maxHv, ref maxTv);
            }
        }

        for (; t < en1; t += 4)
        {
            int b0 = vO + t;
            var vv = signedV
                ? Vector128.Create((int)S(mem[b0]), S(mem[b0 + 1]), S(mem[b0 + 2]), S(mem[b0 + 3]))
                : Vector128.Create((int)mem[b0], mem[b0 + 1], mem[b0 + 2], mem[b0 + 3]);
            HStep(hArr, t, vv - subV, ref maxHv, ref maxTv);
        }

        for (int i = 0; i < 4; ++i)
        {
            if (maxH < maxHv.GetElement(i))
            {
                maxH = maxHv.GetElement(i);
                maxT = maxTv.GetElement(i) + i;
            }
        }

        for (; t < en0; ++t)
        {
            hArr[t] += (signedV ? S(mem[vO + t]) : mem[vO + t]) - sub;
            if (hArr[t] > maxH)
            {
                maxH = hArr[t];
                maxT = t;
            }
        }
    }

    /// <summary>
    /// <c>ksw_extz2_sse</c>: extension / global alignment with affine gap cost <c>q + k e</c> by the anti-diagonal 8-bit difference recurrence, band <paramref name="w"/>, Z-drop, end bonus, ambiguous-base scoring
    /// (without <see cref="Ksw2Option.GenericScore"/>: <c>mat[0]</c> match, <c>mat[1]</c> mismatch, <c>mat[m*m-1]</c> wildcard for the last symbol <c>m - 1</c>, which is <c>-e</c> when 0) and CIGAR.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static Ksw2Result ExtendZ2(byte[] query, byte[] target, int m, sbyte[] mat, int q, int e, int w, int zdrop, int endBonus, Ksw2Option flag = Ksw2Option.None)
    {
        CheckInputs(query, target, m, mat);
        CheckGapPenalties(q, e);
        int qlen = query.Length;
        int tlen = target.Length;
        q = (sbyte)q;
        e = (sbyte)e;
        var ez = new Ez();
        if (m <= 0 || qlen <= 0 || tlen <= 0)
            return ez.ToResult();
        int qe = q + e;
        bool withCigar = (flag & Ksw2Option.ScoreOnly) == 0;
        bool approxMax = (flag & Ksw2Option.ApproxMax) != 0;
        byte scMch = Sat(mat[0]);
        byte scMis = Sat(mat[1]);
        byte scN = mat[(m * m) - 1] == 0 ? Sat(-e) : Sat(mat[(m * m) - 1]);
        byte m1 = Sat(m - 1);
        byte maxSc = Sat(mat[0] + ((q + e) * 2));
        byte qv = Sat(q);
        byte qe2v = Sat((q + e) * 2);
        if (w < 0 || w > Math.Max(qlen, tlen))
            w = tlen > qlen ? tlen : qlen;      // a band wider than the matrix is no band (and 2 * w + 1 must not overflow)
        int wl = w;
        int wr = w;
        int tlen_ = (tlen + 15) / 16;
        int nCol = qlen < tlen ? qlen : tlen;
        nCol = (((nCol < w + 1 ? nCol : w + 1) + 15) / 16) + 1;
        int qlen_ = (qlen + 15) / 16;
        int maxScore = mat[0];
        int minScore = mat[1];
        for (int t = 1; t < m * m; ++t)
        {
            maxScore = maxScore > mat[t] ? maxScore : mat[t];
            minScore = minScore < mat[t] ? minScore : mat[t];
        }

        if (-minScore > 2 * (q + e))
            return ez.ToResult();

        var mem = new byte[((tlen_ * 6) + qlen_ + 1) * 16];
        int uO = 0;
        int vO = tlen_ * 16;
        int xO = 2 * tlen_ * 16;
        int yO = 3 * tlen_ * 16;
        int sO = 4 * tlen_ * 16;
        int sfO = 5 * tlen_ * 16;
        int qrO = sfO + (tlen_ * 16);
        int[]? H = null;
        if (!approxMax)
        {
            H = new int[tlen_ * 16];
            Array.Fill(H, NegInf);
        }

        byte[]? p = null;
        int[]? off = null;
        int[]? offEnd = null;
        if (withCigar)
        {
            RequireTraceback("ExtendZ2", ((((long)(qlen + tlen - 1)) * nCol) + 1) * 16);
            p = new byte[((((long)(qlen + tlen - 1)) * nCol) + 1) * 16];
            off = new int[qlen + tlen - 1];
            offEnd = new int[qlen + tlen - 1];
        }

        for (int t = 0; t < qlen; ++t)
            mem[qrO + t] = query[qlen - 1 - t];
        Buffer.BlockCopy(target, 0, mem, sfO, tlen);

        int H0 = 0;
        int lastH0t = 0;
        int lastSt = -1;
        int lastEn = -1;
        bool right = (flag & Ksw2Option.Right) != 0;
        var qe2V = Vector128.Create(unchecked((sbyte)qe2v));
        var maxScV = Vector128.Create(unchecked((sbyte)maxSc));
        var qvV = Vector128.Create(unchecked((sbyte)qv));
        var vZero = Vector128<sbyte>.Zero;
        var vOne = Vector128.Create((sbyte)1);
        var vTwo = Vector128.Create((sbyte)2);
        var v8 = Vector128.Create((sbyte)0x08);
        var v16 = Vector128.Create((sbyte)0x10);
        var shiftIdx = Vector128.Create((byte)255, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14);
        ref byte m0 = ref MemoryMarshal.GetArrayDataReference(mem);
        ref byte pRef = ref (p is null ? ref m0 : ref MemoryMarshal.GetArrayDataReference(p));
        for (int r = 0; r < qlen + tlen - 1; ++r)
        {
            AlignmentCancellation.ThrowIfRequested();       // A3-5: one poll per anti-diagonal
            int st = 0;
            int en = tlen - 1;
            int qrr = qrO + (qlen - 1 - r);
            if (st < r - qlen + 1)
                st = r - qlen + 1;
            if (en > r)
                en = r;
            if (st < ((r - wr + 1) >> 1))
                st = (r - wr + 1) >> 1;
            if (en > ((r + wl) >> 1))
                en = (r + wl) >> 1;
            if (st > en)
            {
                ez.ZDropped = true;
                break;
            }

            int st0 = st;
            int en0 = en;
            st = st / 16 * 16;
            en = (((en + 16) / 16) * 16) - 1;
            int x1;
            int v1;
            if (st > 0)
            {
                if (st - 1 >= lastSt && st - 1 <= lastEn)
                {
                    x1 = S(mem[xO + st - 1]);
                    v1 = S(mem[vO + st - 1]);
                }
                else
                {
                    x1 = v1 = 0;
                }
            }
            else
            {
                x1 = 0;
                v1 = r != 0 ? S(qv) : 0;
            }

            if (en >= r)
            {
                mem[yO + r] = 0;
                mem[uO + r] = r != 0 ? qv : (byte)0;
            }

            // loop fission: the scores first
            if ((flag & Ksw2Option.GenericScore) == 0)
            {
                FillScores(mem, sO, sfO, qrr, st0, en0, m1, scMch, scMis, scN);
            }
            else
            {
                for (int t = st0; t <= en0; ++t)
                    mem[sO + t] = unchecked((byte)mat[(mem[sfO + t] * m) + mem[qrr + t]]);
            }

            uint x1c = unchecked((uint)x1);      // _mm_cvtsi32_si128(int8): sign-extended into the low 32 bits
            uint v1c = unchecked((uint)v1);
            int st_ = st / 16;
            int en_ = en / 16;
            int prBase = (r * nCol) - st_;
            if (withCigar)
            {
                off![r] = st;
                offEnd![r] = en;
            }

            RowRange(st_, en_, tlen_, withCigar ? p : null, prBase);
            for (int t = st_; t <= en_; ++t)
            {
                int bo = t * 16;
                // block1
                var xT = Vector128.LoadUnsafe(ref m0, (nuint)(xO + bo)).AsSByte();
                var vT = Vector128.LoadUnsafe(ref m0, (nuint)(vO + bo)).AsSByte();
                var xt1 = (Vector128.Shuffle(xT.AsByte(), shiftIdx).AsSByte() | Vector128.CreateScalar(x1c).AsSByte());
                x1c = (byte)xT.GetElement(15);
                var vt1 = (Vector128.Shuffle(vT.AsByte(), shiftIdx).AsSByte() | Vector128.CreateScalar(v1c).AsSByte());
                v1c = (byte)vT.GetElement(15);
                var z = Vector128.LoadUnsafe(ref m0, (nuint)(sO + bo)).AsSByte() + qe2V;
                var a = xt1 + vt1;
                var ut = Vector128.LoadUnsafe(ref m0, (nuint)(uO + bo)).AsSByte();
                var b = Vector128.LoadUnsafe(ref m0, (nuint)(yO + bo)).AsSByte() + ut;
                var d = Vector128<sbyte>.Zero;
                if (!withCigar)
                {
                    z = Vector128.Max(z, a);
                }
                else if (!right)
                {
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(a, z), vOne, d);
                    z = Vector128.Max(z, a);
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(b, z), vTwo, d);
                }
                else
                {
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(z, a), vZero, vOne);
                    z = Vector128.Max(z, a);
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(z, b), d, vTwo);
                }

                // block2
                z = Vector128.Max(z.AsByte(), b.AsByte()).AsSByte();                       // _mm_max_epu8
                z = Vector128.Min(z.AsByte(), maxScV.AsByte()).AsSByte();                  // _mm_min_epu8
                (z - vt1).AsByte().StoreUnsafe(ref m0, (nuint)(uO + bo));
                (z - ut).AsByte().StoreUnsafe(ref m0, (nuint)(vO + bo));
                z -= qvV;
                a -= z;
                b -= z;
                if (!withCigar)
                {
                    (Vector128.Max(a, vZero)).AsByte().StoreUnsafe(ref m0, (nuint)(xO + bo));
                    (Vector128.Max(b, vZero)).AsByte().StoreUnsafe(ref m0, (nuint)(yO + bo));
                    continue;
                }

                (Vector128.Max(a, vZero)).AsByte().StoreUnsafe(ref m0, (nuint)(xO + bo));
                (Vector128.Max(b, vZero)).AsByte().StoreUnsafe(ref m0, (nuint)(yO + bo));
                if (!right)
                {
                    d |= Vector128.GreaterThan(a, vZero) & v8;
                    d |= Vector128.GreaterThan(b, vZero) & v16;
                }
                else
                {
                    d |= Vector128.GreaterThanOrEqual(a, vZero) & v8;
                    d |= Vector128.GreaterThanOrEqual(b, vZero) & v16;
                }

                d.AsByte().StoreUnsafe(ref pRef, (nuint)((prBase + t) * 16));
            }

            if (!approxMax)
            {
                int maxH;
                int maxT;
                if (r > 0)
                {
                    maxH = H![en0] = en0 > 0 ? H[en0 - 1] + mem[uO + en0] - qe : H[en0] + mem[vO + en0] - qe;
                    maxT = en0;
                    HUpdate(H, mem, vO, st0, en0, false, qe, ref maxH, ref maxT);
                }
                else
                {
                    H![0] = mem[vO] - qe - qe;
                    maxH = H[0];
                    maxT = 0;
                }

                if (en0 == tlen - 1 && H[en0] > ez.Mte)
                {
                    ez.Mte = H[en0];
                    ez.MteQ = r - en0;
                }

                if (r - st0 == qlen - 1 && H[st0] > ez.Mqe)
                {
                    ez.Mqe = H[st0];
                    ez.MqeT = st0;
                }

                if (ApplyZdrop(ez, true, maxH, r, maxT, zdrop, e))
                    break;
                if (r == qlen + tlen - 2 && en0 == tlen - 1)
                    ez.Score = H[tlen - 1];
            }
            else
            {
                if (r > 0)
                {
                    if (lastH0t >= st0 && lastH0t <= en0 && lastH0t + 1 >= st0 && lastH0t + 1 <= en0)
                    {
                        int d0 = mem[vO + lastH0t] - qe;
                        int d1 = mem[uO + lastH0t + 1] - qe;
                        if (d0 > d1)
                        {
                            H0 += d0;
                        }
                        else
                        {
                            H0 += d1;
                            ++lastH0t;
                        }
                    }
                    else if (lastH0t >= st0 && lastH0t <= en0)
                    {
                        H0 += mem[vO + lastH0t] - qe;
                    }
                    else
                    {
                        ++lastH0t;
                        H0 += mem[uO + lastH0t] - qe;
                    }

                    if ((flag & Ksw2Option.ApproxDrop) != 0 && ApplyZdrop(ez, true, H0, r, lastH0t, zdrop, e))
                        break;
                }
                else
                {
                    H0 = mem[vO] - qe - qe;
                    lastH0t = 0;
                }

                if (r == qlen + tlen - 2 && en0 == tlen - 1)
                    ez.Score = H0;
            }

            lastSt = st;
            lastEn = en;
        }

        if (withCigar)
        {
            bool rev = (flag & Ksw2Option.ReverseCigar) != 0;
            if (!ez.ZDropped && (flag & Ksw2Option.ExtensionOnly) == 0)
            {
                ez.Cigar = Backtrack(true, rev, p!, off!, offEnd, nCol * 16, tlen - 1, qlen - 1);
            }
            else if (!ez.ZDropped && (flag & Ksw2Option.ExtensionOnly) != 0 && ez.Mqe + endBonus > ez.Max)
            {
                ez.ReachEnd = true;
                ez.Cigar = Backtrack(true, rev, p!, off!, offEnd, nCol * 16, ez.MqeT, qlen - 1);
            }
            else if (ez.MaxT >= 0 && ez.MaxQ >= 0)
            {
                ez.Cigar = Backtrack(true, rev, p!, off!, offEnd, nCol * 16, ez.MaxT, ez.MaxQ);
            }
        }

        return ez.ToResult();
    }

    /// <summary>
    /// <c>ksw_extd2_sse</c>: the dual-affine gap cost <c>min(q + k e, q2 + k e2)</c> (the two pieces are swapped when <c>q2 + e2 &lt; q + e</c>), otherwise as <see cref="ExtendZ2"/>.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static Ksw2Result ExtendD2(byte[] query, byte[] target, int m, sbyte[] mat, int q, int e, int q2, int e2, int w, int zdrop, int endBonus, Ksw2Option flag = Ksw2Option.None)
    {
        CheckInputs(query, target, m, mat);
        CheckGapPenalties(q, e);
        CheckSecondGapPenalties(q2, e2);
        int qlen = query.Length;
        int tlen = target.Length;
        q = (sbyte)q;
        e = (sbyte)e;
        q2 = (sbyte)q2;
        e2 = (sbyte)e2;
        var ez = new Ez();
        if (m <= 1 || qlen <= 0 || tlen <= 0)
            return ez.ToResult();
        if (q2 + e2 < q + e)
        {
            (q, q2) = (q2, q);
            (e, e2) = (e2, e);
        }

        int qe = q + e;
        bool withCigar = (flag & Ksw2Option.ScoreOnly) == 0;
        bool approxMax = (flag & Ksw2Option.ApproxMax) != 0;
        byte scMch = Sat(mat[0]);
        byte scMis = Sat(mat[1]);
        byte scN = mat[(m * m) - 1] == 0 ? Sat(-e2) : Sat(mat[(m * m) - 1]);
        byte m1 = Sat(m - 1);
        byte qv = Sat(q);
        byte q2v = Sat(q2);
        byte qev = Sat(q + e);
        byte qe2v = Sat(q2 + e2);
        if (w < 0 || w > Math.Max(qlen, tlen))
            w = tlen > qlen ? tlen : qlen;      // a band wider than the matrix is no band (and 2 * w + 1 must not overflow)
        int wl = w;
        int wr = w;
        int tlen_ = (tlen + 15) / 16;
        int nCol = qlen < tlen ? qlen : tlen;
        nCol = (((nCol < w + 1 ? nCol : w + 1) + 15) / 16) + 1;
        int qlen_ = (qlen + 15) / 16;
        int minScore = mat[1];
        for (int t = 1; t < m * m; ++t)
            minScore = minScore < mat[t] ? minScore : mat[t];
        if (-minScore > 2 * (q + e))
            return ez.ToResult();
        int longThres = e != e2 ? ((q2 - q) / (e - e2)) - 1 : 0;
        if (q2 + e2 + (longThres * e2) > q + e + (longThres * e))
            ++longThres;
        int longDiff = (longThres * (e - e2)) - (q2 - q) - e2;

        var mem = new byte[((tlen_ * 8) + qlen_ + 1) * 16];
        int uO = 0;
        int vO = tlen_ * 16;
        int xO = 2 * tlen_ * 16;
        int yO = 3 * tlen_ * 16;
        int x2O = 4 * tlen_ * 16;
        int y2O = 5 * tlen_ * 16;
        int sO = 6 * tlen_ * 16;
        int sfO = 7 * tlen_ * 16;
        int qrO = sfO + (tlen_ * 16);
        Array.Fill(mem, Sat(-q - e), uO, tlen_ * 16);
        Array.Fill(mem, Sat(-q - e), vO, tlen_ * 16);
        Array.Fill(mem, Sat(-q - e), xO, tlen_ * 16);
        Array.Fill(mem, Sat(-q - e), yO, tlen_ * 16);
        Array.Fill(mem, Sat(-q2 - e2), x2O, tlen_ * 16);
        Array.Fill(mem, Sat(-q2 - e2), y2O, tlen_ * 16);
        int[]? H = null;
        if (!approxMax)
        {
            H = new int[tlen_ * 16];
            Array.Fill(H, NegInf);
        }

        byte[]? p = null;
        int[]? off = null;
        int[]? offEnd = null;
        if (withCigar)
        {
            RequireTraceback("ExtendD2", ((((long)(qlen + tlen - 1)) * nCol) + 1) * 16);
            p = new byte[((((long)(qlen + tlen - 1)) * nCol) + 1) * 16];
            off = new int[qlen + tlen - 1];
            offEnd = new int[qlen + tlen - 1];
        }

        for (int t = 0; t < qlen; ++t)
            mem[qrO + t] = query[qlen - 1 - t];
        Buffer.BlockCopy(target, 0, mem, sfO, tlen);

        int H0 = 0;
        int lastH0t = 0;
        int lastSt = -1;
        int lastEn = -1;
        bool right = (flag & Ksw2Option.Right) != 0;
        var scMchV = Vector128.Create(unchecked((sbyte)scMch));
        var qvV = Vector128.Create(unchecked((sbyte)qv));
        var q2V = Vector128.Create(unchecked((sbyte)q2v));
        var qeV = Vector128.Create(unchecked((sbyte)qev));
        var qe2V = Vector128.Create(unchecked((sbyte)qe2v));
        var vZero = Vector128<sbyte>.Zero;
        var vOne = Vector128.Create((sbyte)1);
        var vTwo = Vector128.Create((sbyte)2);
        var vThree = Vector128.Create((sbyte)3);
        var vFour = Vector128.Create((sbyte)4);
        var v8 = Vector128.Create((sbyte)0x08);
        var v16 = Vector128.Create((sbyte)0x10);
        var v32 = Vector128.Create((sbyte)0x20);
        var v64 = Vector128.Create((sbyte)0x40);
        var shiftIdx = Vector128.Create((byte)255, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14);
        ref byte m0 = ref MemoryMarshal.GetArrayDataReference(mem);
        ref byte pRef = ref (p is null ? ref m0 : ref MemoryMarshal.GetArrayDataReference(p));
        for (int r = 0; r < qlen + tlen - 1; ++r)
        {
            AlignmentCancellation.ThrowIfRequested();       // A3-5: one poll per anti-diagonal
            int st = 0;
            int en = tlen - 1;
            int qrr = qrO + (qlen - 1 - r);
            if (st < r - qlen + 1)
                st = r - qlen + 1;
            if (en > r)
                en = r;
            if (st < ((r - wr + 1) >> 1))
                st = (r - wr + 1) >> 1;
            if (en > ((r + wl) >> 1))
                en = (r + wl) >> 1;
            if (st > en)
            {
                ez.ZDropped = true;
                break;
            }

            int st0 = st;
            int en0 = en;
            st = st / 16 * 16;
            en = (((en + 16) / 16) * 16) - 1;
            int x1;
            int x21;
            int v1;
            int boundary;
            if (r == 0)
                boundary = -q - e;
            else if (r < longThres)
                boundary = -e;
            else
                boundary = r == longThres ? longDiff : -e2;
            if (st > 0)
            {
                if (st - 1 >= lastSt && st - 1 <= lastEn)
                {
                    x1 = S(mem[xO + st - 1]);
                    x21 = S(mem[x2O + st - 1]);
                    v1 = S(mem[vO + st - 1]);
                }
                else
                {
                    x1 = -q - e;
                    x21 = -q2 - e2;
                    v1 = -q - e;
                }
            }
            else
            {
                x1 = -q - e;
                x21 = -q2 - e2;
                v1 = boundary;
            }

            if (en >= r)
            {
                mem[yO + r] = Sat(-q - e);
                mem[y2O + r] = Sat(-q2 - e2);
                mem[uO + r] = Sat(boundary);
            }

            if ((flag & Ksw2Option.GenericScore) == 0)
            {
                FillScores(mem, sO, sfO, qrr, st0, en0, m1, scMch, scMis, scN);
            }
            else
            {
                for (int t = st0; t <= en0; ++t)
                    mem[sO + t] = unchecked((byte)mat[(mem[sfO + t] * m) + mem[qrr + t]]);
            }

            uint x1c = (byte)x1;                  // _mm_cvtsi32_si128((uint8_t) x1)
            uint x21c = (byte)x21;
            uint v1c = (byte)v1;
            int st_ = st / 16;
            int en_ = en / 16;
            int prBase = (r * nCol) - st_;
            if (withCigar)
            {
                off![r] = st;
                offEnd![r] = en;
            }

            RowRange(st_, en_, tlen_, withCigar ? p : null, prBase);
            for (int t = st_; t <= en_; ++t)
            {
                int bo = t * 16;
                var xT = Vector128.LoadUnsafe(ref m0, (nuint)(xO + bo)).AsSByte();
                var vT = Vector128.LoadUnsafe(ref m0, (nuint)(vO + bo)).AsSByte();
                var x2T = Vector128.LoadUnsafe(ref m0, (nuint)(x2O + bo)).AsSByte();
                var xt1 = (Vector128.Shuffle(xT.AsByte(), shiftIdx).AsSByte() | Vector128.CreateScalar(x1c).AsSByte());
                x1c = (byte)xT.GetElement(15);
                var vt1 = (Vector128.Shuffle(vT.AsByte(), shiftIdx).AsSByte() | Vector128.CreateScalar(v1c).AsSByte());
                v1c = (byte)vT.GetElement(15);
                var x2t1 = (Vector128.Shuffle(x2T.AsByte(), shiftIdx).AsSByte() | Vector128.CreateScalar(x21c).AsSByte());
                x21c = (byte)x2T.GetElement(15);
                var z = Vector128.LoadUnsafe(ref m0, (nuint)(sO + bo)).AsSByte();
                var a = xt1 + vt1;
                var ut = Vector128.LoadUnsafe(ref m0, (nuint)(uO + bo)).AsSByte();
                var b = Vector128.LoadUnsafe(ref m0, (nuint)(yO + bo)).AsSByte() + ut;
                var a2 = x2t1 + vt1;
                var b2 = Vector128.LoadUnsafe(ref m0, (nuint)(y2O + bo)).AsSByte() + ut;
                var d = Vector128<sbyte>.Zero;
                if (!withCigar)
                {
                    z = Vector128.Max(z, a);
                    z = Vector128.Max(z, b);
                    z = Vector128.Max(z, a2);
                    z = Vector128.Max(z, b2);
                    z = Vector128.Min(z, scMchV);
                }
                else if (!right)
                {
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(a, z), vOne, d);
                    z = Vector128.Max(z, a);
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(b, z), vTwo, d);
                    z = Vector128.Max(z, b);
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(a2, z), vThree, d);
                    z = Vector128.Max(z, a2);
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(b2, z), vFour, d);
                    z = Vector128.Max(z, b2);
                    z = Vector128.Min(z, scMchV);
                }
                else
                {
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(z, a), vZero, vOne);
                    z = Vector128.Max(z, a);
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(z, b), d, vTwo);
                    z = Vector128.Max(z, b);
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(z, a2), d, vThree);
                    z = Vector128.Max(z, a2);
                    d = Vector128.ConditionalSelect(Vector128.GreaterThan(z, b2), d, vFour);
                    z = Vector128.Max(z, b2);
                    z = Vector128.Min(z, scMchV);
                }

                // block2
                (z - vt1).AsByte().StoreUnsafe(ref m0, (nuint)(uO + bo));
                (z - ut).AsByte().StoreUnsafe(ref m0, (nuint)(vO + bo));
                var tmp = z - qvV;
                a -= tmp;
                b -= tmp;
                tmp = z - q2V;
                a2 -= tmp;
                b2 -= tmp;
                (Vector128.Max(a, vZero) - qeV).AsByte().StoreUnsafe(ref m0, (nuint)(xO + bo));
                (Vector128.Max(b, vZero) - qeV).AsByte().StoreUnsafe(ref m0, (nuint)(yO + bo));
                (Vector128.Max(a2, vZero) - qe2V).AsByte().StoreUnsafe(ref m0, (nuint)(x2O + bo));
                (Vector128.Max(b2, vZero) - qe2V).AsByte().StoreUnsafe(ref m0, (nuint)(y2O + bo));
                if (!withCigar)
                    continue;
                if (!right)
                {
                    d |= Vector128.GreaterThan(a, vZero) & v8;
                    d |= Vector128.GreaterThan(b, vZero) & v16;
                    d |= Vector128.GreaterThan(a2, vZero) & v32;
                    d |= Vector128.GreaterThan(b2, vZero) & v64;
                }
                else
                {
                    d |= Vector128.GreaterThanOrEqual(a, vZero) & v8;
                    d |= Vector128.GreaterThanOrEqual(b, vZero) & v16;
                    d |= Vector128.GreaterThanOrEqual(a2, vZero) & v32;
                    d |= Vector128.GreaterThanOrEqual(b2, vZero) & v64;
                }

                d.AsByte().StoreUnsafe(ref pRef, (nuint)((prBase + t) * 16));
            }

            if (!approxMax)
            {
                int maxH;
                int maxT;
                if (r > 0)
                {
                    maxH = H![en0] = en0 > 0 ? H[en0 - 1] + S(mem[uO + en0]) : H[en0] + S(mem[vO + en0]);
                    maxT = en0;
                    HUpdate(H, mem, vO, st0, en0, true, 0, ref maxH, ref maxT);
                }
                else
                {
                    H![0] = S(mem[vO]) - qe;
                    maxH = H[0];
                    maxT = 0;
                }

                if (en0 == tlen - 1 && H[en0] > ez.Mte)
                {
                    ez.Mte = H[en0];
                    ez.MteQ = r - en0;
                }

                if (r - st0 == qlen - 1 && H[st0] > ez.Mqe)
                {
                    ez.Mqe = H[st0];
                    ez.MqeT = st0;
                }

                if (ApplyZdrop(ez, true, maxH, r, maxT, zdrop, e2))
                    break;
                if (r == qlen + tlen - 2 && en0 == tlen - 1)
                    ez.Score = H[tlen - 1];
            }
            else
            {
                if (r > 0)
                {
                    if (lastH0t >= st0 && lastH0t <= en0 && lastH0t + 1 >= st0 && lastH0t + 1 <= en0)
                    {
                        int d0 = S(mem[vO + lastH0t]);
                        int d1 = S(mem[uO + lastH0t + 1]);
                        if (d0 > d1)
                        {
                            H0 += d0;
                        }
                        else
                        {
                            H0 += d1;
                            ++lastH0t;
                        }
                    }
                    else if (lastH0t >= st0 && lastH0t <= en0)
                    {
                        H0 += S(mem[vO + lastH0t]);
                    }
                    else
                    {
                        ++lastH0t;
                        H0 += S(mem[uO + lastH0t]);
                    }
                }
                else
                {
                    H0 = S(mem[vO]) - qe;
                    lastH0t = 0;
                }

                if ((flag & Ksw2Option.ApproxDrop) != 0 && ApplyZdrop(ez, true, H0, r, lastH0t, zdrop, e2))
                    break;
                if (r == qlen + tlen - 2 && en0 == tlen - 1)
                    ez.Score = H0;
            }

            lastSt = st;
            lastEn = en;
        }

        if (withCigar)
        {
            bool rev = (flag & Ksw2Option.ReverseCigar) != 0;
            if (!ez.ZDropped && (flag & Ksw2Option.ExtensionOnly) == 0)
            {
                ez.Cigar = Backtrack(true, rev, p!, off!, offEnd, nCol * 16, tlen - 1, qlen - 1);
            }
            else if (!ez.ZDropped && (flag & Ksw2Option.ExtensionOnly) != 0 && ez.Mqe + endBonus > ez.Max)
            {
                ez.ReachEnd = true;
                ez.Cigar = Backtrack(true, rev, p!, off!, offEnd, nCol * 16, ez.MqeT, qlen - 1);
            }
            else if (ez.MaxT >= 0 && ez.MaxQ >= 0)
            {
                ez.Cigar = Backtrack(true, rev, p!, off!, offEnd, nCol * 16, ez.MaxT, ez.MaxQ);
            }
        }

        return ez.ToResult();
    }
}
