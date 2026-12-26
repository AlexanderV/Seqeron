using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;

namespace Seqeron.Genomics.Alignment;

// ksw_ll_qinit / ksw_ll_i16 of minimap2 (ksw2_ll_sse.c): Farrar's striped Smith-Waterman with 16-bit lanes, lane by lane (the signed saturating adds, the unsigned saturating subtractions, the signed maxima, the lazy-F loop with its early
// exit and the choice of the end coordinates from the striped layout, including the zero-scored padding lanes past the end of the query), so that the score AND the end coordinates are those of the program.
public static partial class Ksw2Aligner
{
    /// <summary>The result of <see cref="LocalScore"/>: the best local alignment score and the 0-based query / target coordinates of its last base (-1 when the target is empty).</summary>
    public readonly record struct LocalScoreResult(int Score, int QueryEnd, int TargetEnd);

    private sealed class LocalQuery
    {
        internal int QLen, SLen, M;
        internal short[] Qp = [];
    }

    private static LocalQuery LocalQueryInit(int qlen, byte[] query, int m, sbyte[] mat)
    {
        const int p = 8;                       // size 2: 8 int16 lanes per __m128i
        int slen = (qlen + p - 1) / p;
        var q = new LocalQuery { QLen = qlen, SLen = slen, M = m, Qp = new short[slen * m * p] };
        int nlen = slen * p;
        int t = 0;
        for (int a = 0; a < m; ++a)
        {
            for (int i = 0; i < slen; ++i)
            {
                for (int k = i; k < nlen; k += slen)
                    q.Qp[t++] = (short)(k >= qlen ? 0 : mat[(a * m) + query[k]]);
            }
        }

        return q;
    }

    /// <summary>
    /// <c>ksw_ll_i16</c>: the local alignment score (affine gap cost <c>gapo + k * gape</c>) of the query against the target and the coordinates of its end, exactly as the 16-bit striped SSE2 function of ksw2 reports them
    /// (<c>ksw_ll_qinit</c> with size 2). The maximum is taken before the lazy-F correction as in the C code, the row of the best score is the LAST row that reaches it, and the query coordinate is the last cell of the
    /// striped array (segment-major) that holds the maximum.
    /// </summary>
    /// <param name="query">The query (symbols below <paramref name="m"/>).</param>
    /// <param name="target">The target.</param>
    /// <param name="m">Alphabet size.</param>
    /// <param name="mat">The <c>m * m</c> score matrix, indexed <c>mat[target * m + query]</c>.</param>
    /// <param name="gapOpen">Gap open penalty (a gap of length k costs <c>gapOpen + k * gapExtend</c>).</param>
    /// <param name="gapExtend">Gap extension penalty.</param>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    public static LocalScoreResult LocalScore(byte[] query, byte[] target, int m, sbyte[] mat, int gapOpen, int gapExtend)
    {
        CheckInputs(query, target, m, mat);
        var q = LocalQueryInit(query.Length, query, m, mat);
        int slen = q.SLen;
        int tlen = target.Length;
        if (slen == 0 && tlen > 0)
            throw new ArgumentException("ksw_ll_i16 needs a non-empty query for a non-empty target (the C function reads H0[-1]).", nameof(query));
        // three rows of H: the previous row (read), the row being written, and the row of the best score so far (C: memcpy(Hmax, H1) at every improvement, which is O(slen) per row; here the buffer of that row is simply
        // kept and the next row is written into the third one)
        short[][] rows = [new short[slen * 8], new short[slen * 8], new short[slen * 8]];
        int ih0 = 0, imx = 2;
        short[] hmax = rows[imx];
        var e = new short[slen * 8];
        var qp = q.Qp;
        var gapoe = Vector128.Create(unchecked((ushort)(gapOpen + gapExtend)));
        var gape = Vector128.Create(unchecked((ushort)gapExtend));
        int gmax = 0, qe = -1, te = -1;
        ref short qpRef = ref MemoryMarshal.GetArrayDataReference(qp);
        ref short eRef = ref MemoryMarshal.GetArrayDataReference(e);
        var shiftOneLane = Vector128.Create((byte)255, 255, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13);
        for (int i = 0; i < tlen; ++i)
        {
            var f = Vector128<ushort>.Zero;
            var max = Vector128<short>.Zero;
            int sBase = target[i] * slen * 8;
            if (sBase + (slen * 8) > qp.Length)
                throw new InvalidOperationException("ksw2: the query profile row of the target symbol lies outside the profile.");
            int ih1 = 0;
            while (ih1 == ih0 || ih1 == imx)
                ih1++;
            short[] h1 = rows[ih1];
            ref short h0r = ref MemoryMarshal.GetArrayDataReference(rows[ih0]);
            ref short h1r = ref MemoryMarshal.GetArrayDataReference(h1);
            // h = _mm_slli_si128(H0[slen - 1], 2)
            var h = Vector128.Shuffle(Vector128.LoadUnsafe(ref h0r, (nuint)((slen - 1) * 8)).AsByte(), shiftOneLane).AsInt16();
            for (int j = 0; j < slen; ++j)
            {
                nuint vo = (nuint)(j * 8);
                var hv = Vector128.AddSaturate(h, Vector128.LoadUnsafe(ref qpRef, (nuint)sBase + vo));
                var ee = Vector128.LoadUnsafe(ref eRef, vo);
                hv = Vector128.Max(hv, ee);
                hv = Vector128.Max(hv, f.AsInt16());
                max = Vector128.Max(max, hv);
                hv.StoreUnsafe(ref h1r, vo);
                var hu = Vector128.SubtractSaturate(hv.AsUInt16(), gapoe);
                var eu = Vector128.SubtractSaturate(ee.AsUInt16(), gape);
                eu = Vector128.Max(eu.AsInt16(), hu.AsInt16()).AsUInt16();
                eu.AsInt16().StoreUnsafe(ref eRef, vo);
                f = Vector128.Max(Vector128.SubtractSaturate(f, gape).AsInt16(), hu.AsInt16()).AsUInt16();
                h = Vector128.LoadUnsafe(ref h0r, vo);            // h = H0[j] for the next vector (read after the stores, as in C)
            }

            bool done = false;
            for (int k = 0; k < 8 && !done; ++k)
            {
                f = Vector128.Shuffle(f.AsByte(), shiftOneLane).AsUInt16();
                for (int j = 0; j < slen; ++j)
                {
                    nuint vo = (nuint)(j * 8);
                    var hv = Vector128.Max(Vector128.LoadUnsafe(ref h1r, vo), f.AsInt16());
                    hv.StoreUnsafe(ref h1r, vo);
                    var hu = Vector128.SubtractSaturate(hv.AsUInt16(), gapoe);
                    f = Vector128.SubtractSaturate(f, gape);
                    if (!Vector128.GreaterThanAny(f.AsInt16(), hu.AsInt16()))
                    {
                        done = true;
                        break;
                    }
                }
            }

            // __max_8: horizontal signed maximum, then the lane 0 as an unsigned 16-bit value
            short mx = max.GetElement(0);
            for (int l = 1; l < 8; l++)
                mx = Math.Max(mx, max.GetElement(l));
            int imax = (ushort)mx;
            if (imax >= gmax)
            {
                gmax = imax;
                te = i;
                imx = ih1;
                hmax = h1;
            }

            ih0 = ih1;
        }

        for (int i = 0; i < slen * 8; ++i)
        {
            if ((ushort)hmax[i] == gmax)
                qe = (i / 8) + (i % 8 * slen);
        }

        return new LocalScoreResult(gmax, qe, te);
    }
}
