// Port of parasail 2.6 nw/sg/sw *_diag, *_stats_diag and *_trace_diag (BSD-style licence, THIRD-PARTY-NOTICES.md).
// The anti-diagonal vectors are computed lane by lane; lane k of a stripe holds query row i + (N - 1 - k), as in the vector code.
#pragma warning disable S3358, S4143 // the control flow follows the C kernels of parasail
using System.Numerics;
using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Alignment;

internal static partial class ParasailKernels
{
    /// <summary>The lane arithmetic of one width: saturating for 8 and 16 bits, wrapping for 32 and 64 bits.</summary>
    private readonly record struct Lane(long Min, long Max, int Bits)
    {
        public static Lane Of(int bits) => bits switch
        {
            8 => new(sbyte.MinValue, sbyte.MaxValue, 8),
            16 => new(short.MinValue, short.MaxValue, 16),
            32 => new(int.MinValue, int.MaxValue, 32),
            _ => new(long.MinValue, long.MaxValue, 64),
        };

        public long Truncate(long value) => Bits switch
        {
            8 => unchecked((sbyte)value),
            16 => unchecked((short)value),
            32 => unchecked((int)value),
            _ => value,
        };

        public long Add(long a, long b) => Bits <= 16 ? Math.Clamp(a + b, Min, Max) : Truncate(unchecked(a + b));

        public long Subtract(long a, long b) => Bits <= 16 ? Math.Clamp(a - b, Min, Max) : Truncate(unchecked(a - b));
    }

    /// <summary>One lane of an anti-diagonal value with its statistics.</summary>
    private struct Value
    {
        public long H;
        public long M;
        public long S;
        public long L;
    }

    /// <summary>The anti-diagonal kernels: score, score with statistics or (not both) traceback flags, all three modes.</summary>
    private static ParasailRaw Diagonal(ParasailProblem p, int bits, int lanes, bool statistics, bool traced)
    {
        Lane type = Lane.Of(bits);
        bool sw = p.Local, sg = p.SemiGlobal;
        var (s1Beg, s1End, s2Beg, s2End) = p.Ends;

        // The sw kernels with 8-bit values count positions in wrapping 16-bit lanes.
        bool wideIndex = sw && bits == 8;
        Lane index = wideIndex ? Lane.Of(16) : type;
        long Step(long value, long by) => wideIndex ? index.Truncate(unchecked(value + by)) : index.Add(value, by);

        int n1 = p.N1, n2 = p.N2, pad = lanes - 1;
        long open = type.Truncate(p.Open), gap = type.Truncate(p.Gap);
        long negLimit = type.Truncate((-p.Open < p.Matrix.Min ? type.Min + p.Open : type.Min - p.Matrix.Min) + 1);
        long posLimit = type.Truncate(type.Max - p.Matrix.Max - 1);
        var r = ParasailRaw.Create(p, statistics);
        byte[]? trace = traced ? new byte[checked(n1 * n2)] : null;

        int Code(int[] s, int at) => at >= 0 && at < s.Length ? s[at] : 0;

        // The stored row (the values of the last lane of the previous stripe), padded on both sides.
        var rowH = new Value[n2 + 2 * pad];
        var rowF = new Value[n2 + 2 * pad];
        bool zeroPads = statistics && !sw;
        for (int j = -pad; j < n2 + pad; j++)
        {
            ref Value h = ref rowH[j + pad];
            ref Value f = ref rowF[j + pad];
            if (j >= 0 && j < n2)
            {
                h.H = sw || (sg && s2Beg) ? 0 : type.Truncate(-p.Open - (long)j * p.Gap);
                f.H = negLimit;
            }
            else
            {
                h.H = f.H = zeroPads ? 0 : negLimit;
            }
        }

        if (!sw)
            rowH[pad - 1].H = 0;

        long saturationMin = posLimit, saturationMax = negLimit;
        var wh = new Value[lanes];
        var nh = new Value[lanes];
        var e = new Value[lanes];
        var f_ = new Value[lanes];
        var vs2 = new long[lanes];
        var vj = new long[lanes];
        var vi = new long[lanes];
        var iBoundary = new long[lanes];
        long iLimit = index.Truncate(n1), jLimit = index.Truncate(n2);
        long iLimit1 = index.Subtract(iLimit, 1), jLimit1 = index.Subtract(jLimit, 1);
        for (int k = 0; k < lanes; k++)
        {
            int rowOfLane = lanes - 1 - k;
            vi[k] = index.Truncate(rowOfLane);
            iBoundary[k] = sg && s1Beg ? 0 : type.Truncate(-p.Open - (long)rowOfLane * p.Gap);
        }

        long gapN = sg && s1Beg ? 0 : type.Truncate((long)p.Gap * lanes);
        var none = new Value { H = negLimit, M = negLimit, S = negLimit, L = negLimit };

        // nw: the corner; sg: the best of the last row, of the last column, the corner; sw: the best of each lane.
        var maxRow = new Value[lanes];
        var maxColumn = new Value[lanes];
        var corner = new Value[lanes];
        var endI = new long[lanes];
        var endJ = new long[lanes];
        for (int k = 0; k < lanes; k++)
        {
            maxRow[k] = maxColumn[k] = corner[k] = none;
            endI[k] = endJ[k] = negLimit;
        }

        for (int i = 0; i < n1; i += lanes)
        {
            for (int k = 0; k < lanes; k++)
            {
                wh[k] = default;
                nh[k] = default;
                e[k] = default;
                f_[k] = default;
                wh[k].H = nh[k].H = e[k].H = f_[k].H = negLimit;
                if (sw)
                {
                    if (k == lanes - 1)
                        wh[k].H = nh[k].H = 0;
                }
                else if (statistics && !sg)
                {
                    wh[k].H = nh[k].H = 0;
                    e[k].H = f_[k].H = k == lanes - 1 ? negLimit : 0;
                }

                vs2[k] = negLimit;
                vj[k] = index.Truncate(-(lanes - 1 - k));
            }

            if (!sw)
            {
                for (int k = 0; k < lanes - 1; k++)
                {
                    nh[k].H = nh[k + 1].H;
                    wh[k].H = wh[k + 1].H;
                }

                nh[lanes - 1].H = rowH[pad - 1].H;
                wh[lanes - 1].H = sg && s1Beg ? 0 : type.Truncate(-p.Open - (long)i * p.Gap);
                rowH[pad - 1].H = type.Truncate(-p.Open - (long)(i + lanes) * p.Gap);
            }

            for (int j = 0; j < n2 + pad; j++)
            {
                for (int k = 0; k < lanes; k++)
                {
                    int rowOfLane = lanes - 1 - k;
                    int q = i + rowOfLane, d = j - rowOfLane;
                    bool last = k == lanes - 1;
                    Value northWest = nh[k];
                    Value north = last ? rowH[j + pad] : wh[k + 1];
                    Value up = last ? rowF[j + pad] : f_[k + 1];
                    Value west = wh[k];

                    // F (gap from above)
                    long fOpen = type.Subtract(north.H, open), fExtend = type.Subtract(up.H, gap);
                    bool fOpened = fOpen > fExtend;
                    Value f = fOpened ? north : up;
                    f.H = Math.Max(fOpen, fExtend);
                    if (statistics)
                        f.L = type.Add(f.L, 1);

                    // E (gap from the left)
                    long eOpen = type.Subtract(west.H, open), eExtend = type.Subtract(e[k].H, gap);
                    bool eOpened = eOpen > eExtend;
                    Value left = eOpened ? west : e[k];
                    left.H = Math.Max(eOpen, eExtend);
                    if (statistics)
                        left.L = type.Add(left.L, 1);

                    vs2[k] = last ? type.Truncate(Code(p.S2, j)) : vs2[k + 1];
                    long substitution = type.Truncate(p.Sub(q, Code(p.S2, d)));
                    long diagonal = type.Add(northWest.H, substitution);
                    if (sw && traced)
                        diagonal = Math.Max(diagonal, 0);
                    Value current = default;
                    current.H = Math.Max(Math.Max(diagonal, left.H), f.H);
                    if (sw)
                        current.H = Math.Max(current.H, 0);
                    bool fromDiagonal = current.H == diagonal;
                    if (statistics)
                    {
                        if (fromDiagonal)
                        {
                            current.M = type.Add(northWest.M, type.Truncate(Code(p.S1, q)) == vs2[k] ? 1 : 0);
                            current.S = type.Add(northWest.S, substitution > 0 ? 1 : 0);
                            current.L = type.Add(northWest.L, 1);
                        }
                        else
                        {
                            Value source = current.H == f.H ? f : left;
                            current.M = source.M;
                            current.S = source.S;
                            current.L = source.L;
                        }

                        if (sw && current.H == 0)
                            current.M = current.S = current.L = 0;
                    }

                    if (vj[k] == -1)
                    {
                        current.H = sw ? 0 : iBoundary[k];
                        current.M = current.S = current.L = 0;
                        left.H = negLimit;
                        left.M = left.S = left.L = 0;
                        if (!statistics)
                            f.H = negLimit;
                    }

                    nh[k] = north;
                    wh[k] = current;
                    e[k] = left;
                    f_[k] = f;

                    if (j > pad)
                    {
                        saturationMin = Math.Min(saturationMin, current.H);
                        saturationMax = Math.Max(saturationMax, current.H);
                    }

                    if (statistics && j > pad)
                        saturationMax = Math.Max(saturationMax, Math.Max(current.M, Math.Max(current.S, current.L)));

                    bool inside = q < n1 && d >= 0 && d < n2;
                    if (traced && inside)
                    {
                        int t = current.H == diagonal ? (sw && current.H == 0 ? ParasailTraceBits.Zero : ParasailTraceBits.Diag)
                            : current.H == f.H ? ParasailTraceBits.Del : ParasailTraceBits.Ins;
                        t |= eOpened ? ParasailTraceBits.DiagE : ParasailTraceBits.InsE;
                        t |= fOpened ? ParasailTraceBits.DiagF : ParasailTraceBits.DelF;
                        trace![q * n2 + d] = (byte)t;
                    }

                    if (inside && r.ScoreTable is not null)
                    {
                        int at = q * n2 + d;
                        r.ScoreTable[at] = unchecked((int)current.H);
                        if (statistics)
                        {
                            r.MatchTable![at] = unchecked((int)current.M);
                            r.SimilarTable![at] = unchecked((int)current.S);
                            r.LengthTable![at] = unchecked((int)current.L);
                        }
                    }

                    if (inside && r.ScoreRow is not null)
                    {
                        if (q == n1 - 1)
                        {
                            r.ScoreRow[d] = unchecked((int)current.H);
                            if (statistics)
                            {
                                r.MatchRow![d] = unchecked((int)current.M);
                                r.SimilarRow![d] = unchecked((int)current.S);
                                r.LengthRow![d] = unchecked((int)current.L);
                            }
                        }

                        if (d == n2 - 1)
                        {
                            r.ScoreColumn![q] = unchecked((int)current.H);
                            if (statistics)
                            {
                                r.MatchColumn![q] = unchecked((int)current.M);
                                r.SimilarColumn![q] = unchecked((int)current.S);
                                r.LengthColumn![q] = unchecked((int)current.L);
                            }
                        }
                    }

                    if (sw)
                    {
                        bool valid = vj[k] > -1 && vj[k] < jLimit && vi[k] < iLimit;
                        bool equal = current.H == maxRow[k].H, greater = current.H > maxRow[k].H, earlier = vj[k] < endJ[k];
                        if (valid && greater)
                        {
                            maxRow[k] = current;
                            endI[k] = vi[k];
                            endJ[k] = vj[k];
                        }
                        else if (valid && earlier && equal)
                        {
                            maxRow[k].M = current.M;
                            maxRow[k].S = current.S;
                            maxRow[k].L = current.L;
                            endI[k] = vi[k];
                            endJ[k] = vj[k];
                        }
                    }
                    else if (sg)
                    {
                        bool columnValid = vi[k] < iLimit && vj[k] == jLimit1;
                        bool rowValid = vi[k] == iLimit1 && vj[k] > -1 && vj[k] < jLimit;
                        if (rowValid && current.H > maxRow[k].H)
                        {
                            maxRow[k] = current;
                            endJ[k] = vj[k];
                        }

                        if (columnValid && current.H > maxColumn[k].H)
                        {
                            maxColumn[k] = current;
                            endI[k] = vi[k];
                        }

                        if (vi[k] == iLimit1 && vj[k] == jLimit1)
                            corner[k] = current;
                    }
                    else if (vi[k] == iLimit1 && vj[k] == jLimit1)
                    {
                        corner[k] = current;
                    }
                }

                // The last lane feeds the next stripe.
                rowH[j] = wh[0];
                rowF[j] = f_[0];
                for (int k = 0; k < lanes; k++)
                    vj[k] = Step(vj[k], 1);
            }

            for (int k = 0; k < lanes; k++)
            {
                vi[k] = Step(vi[k], lanes);
                iBoundary[k] = type.Subtract(iBoundary[k], gapN);
            }
        }

        long score = negLimit;
        if (sw)
        {
            Value best = none;
            r.EndQuery = 0;
            r.EndReference = 0;
            for (int k = 0; k < lanes; k++)
            {
                Value t = maxRow[k];
                bool take = t.H > score
                    || (t.H == score && (endJ[k] < r.EndReference || (endJ[k] == r.EndReference && endI[k] < r.EndQuery)));
                if (take)
                {
                    score = t.H;
                    best = t;
                    r.EndQuery = unchecked((int)endI[k]);
                    r.EndReference = unchecked((int)endJ[k]);
                }
            }

            if (statistics)
                Copy(best);
        }
        else if (sg)
        {
            Value column = none, row = none, last = none;
            r.EndQuery = n1 - 1;
            r.EndReference = n2 - 1;
            if (!statistics && !traced)
            {
                r.EndQuery = 0;
                r.EndReference = 0;
            }

            long endQuery = r.EndQuery, endReference = r.EndReference;
            for (int k = 0; k < lanes; k++)
            {
                if (maxColumn[k].H > column.H || (maxColumn[k].H == column.H && endI[k] < endQuery))
                {
                    column = maxColumn[k];
                    endQuery = endI[k];
                }

                if (maxRow[k].H > row.H)
                {
                    row = maxRow[k];
                    endReference = endJ[k];
                }

                if (corner[k].H > last.H)
                    last = corner[k];
            }

            Value chosen;
            if (s1End && s2End)
            {
                if (column.H > row.H || (column.H == row.H && endReference == n2 - 1))
                {
                    chosen = column;
                    endReference = n2 - 1;
                }
                else
                {
                    chosen = row;
                    endQuery = n1 - 1;
                }
            }
            else if (s1End)
            {
                chosen = column;
                endReference = n2 - 1;
            }
            else if (s2End)
            {
                chosen = row;
                endQuery = n1 - 1;
            }
            else
            {
                chosen = last;
                endQuery = n1 - 1;
                endReference = n2 - 1;
            }

            score = chosen.H;
            r.EndQuery = unchecked((int)endQuery);
            r.EndReference = unchecked((int)endReference);
            if (statistics)
                Copy(chosen);
        }
        else
        {
            r.EndQuery = n1 - 1;
            r.EndReference = n2 - 1;
            r.Matches = r.Similar = r.Length = statistics ? unchecked((int)negLimit) : 0;
            for (int k = lanes - 1; k >= 0; k--)
            {
                if (corner[k].H > score)
                {
                    score = corner[k].H;
                    if (statistics)
                        Copy(corner[k]);
                }
            }
        }

        r.Score = unchecked((int)score);
        if (saturationMin < negLimit || saturationMax > posLimit)
            r.Saturate();
        r.Trace = trace;
        return r;

        void Copy(Value v)
        {
            r.Matches = unchecked((int)v.M);
            r.Similar = unchecked((int)v.S);
            r.Length = unchecked((int)v.L);
        }
    }
}
