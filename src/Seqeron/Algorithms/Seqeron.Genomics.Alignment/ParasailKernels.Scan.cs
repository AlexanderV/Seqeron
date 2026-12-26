// Port of parasail 2.6 nw/sg/sw *_scan, *_stats_scan and *_trace_scan (BSD-style licence, THIRD-PARTY-NOTICES.md).
#pragma warning disable S3358, S4143 // the control flow follows the C kernels of parasail
using System.Numerics;
using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Alignment;

internal static partial class ParasailKernels
{
    /// <summary>The gap weights of the scan kernels: the cost of a horizontal gap from segment i to the end of its lane (and its length).</summary>
    private static (T[] Gapper, T[] Length) Gappers<TVec, T, TOps>(ParasailProblem p, int segLen)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        var gapper = new T[segLen * TOps.Lanes];
        var length = new T[segLen * TOps.Lanes];
        TVec gapE = TOps.Set1(p.Gap), vOne = TOps.Set1(1);
        TVec vGapper = TOps.Subs(TOps.Zero, TOps.Set1(p.Open)), vLength = vOne;
        for (int i = segLen - 1; i >= 0; i--)
        {
            TOps.Store(vGapper, gapper.AsSpan(i * TOps.Lanes));
            TOps.Store(vLength, length.AsSpan(i * TOps.Lanes));
            vGapper = TOps.Subs(vGapper, gapE);
            vLength = TOps.Adds(vLength, vOne);
        }

        return (gapper, length);
    }

    /// <summary>Score (and, with <paramref name="traced"/>, traceback flags) by the prefix-scan kernel, all three modes.</summary>
    private static ParasailRaw ScanScore<TVec, T, TOps>(ParasailProblem p, bool traced)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        int lanes = TOps.Lanes, n1 = p.N1, n2 = p.N2, open = p.Open, gap = p.Gap;
        bool sw = p.Local, sg = p.SemiGlobal;
        var (_, s1End, _, s2End) = p.Ends;
        int segLen = SegmentLength(n1, lanes), offset = (n1 - 1) % segLen, lastLane = (n1 - 1) / segLen;
        int size = segLen * lanes;
        var r = ParasailRaw.Create(p, false);
        T[][] profile = Profile<T>(p, lanes, p.ProfileValue);
        TVec gapO = TOps.Set1(open), gapE = TOps.Set1(gap), vZero = TOps.Zero;
        long negLimit = NegLimit<T>(p), posLimit = PosLimit<T>(p);
        TVec vNegLimit = TOps.Set1(negLimit), vPosLimit = TOps.Set1(posLimit);
        TVec vNegInfFront = TOps.Insert(vZero, negLimit, 0);
        TVec vSegLenXgap = TOps.Adds(vNegInfFront, TOps.ShiftUp(TOps.Set1(-segLen * (long)gap)));
        TVec vZeroBits = TOps.Set1(ParasailTraceBits.Zero), vIns = TOps.Set1(ParasailTraceBits.Ins), vDel = TOps.Set1(ParasailTraceBits.Del), vDiag = TOps.Set1(ParasailTraceBits.Diag);
        TVec vDiagE = TOps.Set1(ParasailTraceBits.DiagE), vInsE = TOps.Set1(ParasailTraceBits.InsE), vDiagF = TOps.Set1(ParasailTraceBits.DiagF), vDelF = TOps.Set1(ParasailTraceBits.DelF);
        T[] h = new T[size], ht = new T[size], e = new T[size], hMax = new T[size];
        T[]? trace = traced ? new T[checked(size * n2)] : null;
        var (gapper, _) = Gappers<TVec, T, TOps>(p, segLen);
        TVec satMin = vPosLimit, satMax = vNegLimit, vMaxH = vNegLimit, vMaxHUnit = vNegLimit;
        if (sg)
        {
            // long queries and large penalties break the pseudo prefix scan: the check covers the weight one step past each stored one
            for (int i = 0; i < segLen; i++)
                satMin = TOps.Min(satMin, TOps.Subs(TOps.Load(gapper.AsSpan(i * lanes)), gapE));
        }

        long[] boundary = [];
        if (sw)
        {
            Array.Fill(e, T.CreateTruncating(negLimit));
        }
        else
        {
            InitializeColumn<T>(p, segLen, lanes, h, e);
            boundary = Boundary<T>(p);
        }

        long score = negLimit;
        r.EndQuery = sw ? 0 : n1 - 1;
        r.EndReference = sw ? 0 : n2 - 1;
        Span<T> Cell(int i, int j) => trace.AsSpan((j * segLen + i) * lanes);

        for (int j = 0; j < n2; j++)
        {
            T[] vP = profile[p.S2[j]];
            TVec vHp = TOps.ShiftUp(TOps.Load(h.AsSpan(size - lanes)));
            if (!sw)
                vHp = TOps.Insert(vHp, boundary[j], 0);
            TVec vHt = sw ? vZero : TOps.Subs(vNegLimit, TOps.Load(gapper));
            TVec vF = vNegLimit;
            for (int i = 0; i < segLen; i++)
            {
                int at = i * lanes;
                TVec vH = TOps.Load(h.AsSpan(at));
                TVec vE = TOps.Load(e.AsSpan(at));
                TVec vEOpen = TOps.Subs(vH, gapO), vEExt = TOps.Subs(vE, gapE);
                if (traced)
                    TOps.Store(TOps.Blend(vInsE, vDiagE, TOps.Gt(vEOpen, vEExt)), Cell(i, j));
                vE = TOps.Max(vEOpen, vEExt);
                if (traced && !sw)
                    satMin = TOps.Min(satMin, vE);
                vF = TOps.Max(vF, TOps.Adds(vHt, TOps.Load(gapper.AsSpan(at))));
                vHp = TOps.Adds(vHp, TOps.Load(vP.AsSpan(at)));
                vHt = TOps.Max(vE, vHp);
                TOps.Store(vE, e.AsSpan(at));
                TOps.Store(vHt, ht.AsSpan(at));
                TOps.Store(vHp, h.AsSpan(at));
                vHp = vH;
            }

            // pseudo prefix scan on F and H
            vHt = TOps.ShiftUp(vHt);
            if (!sw)
                vHt = TOps.Insert(vHt, boundary[j + 1], 0);
            vF = TOps.Max(vF, TOps.Adds(vHt, TOps.Load(gapper)));
            for (int i = 0; i < lanes - 2; i++)
                vF = TOps.Max(vF, TOps.Adds(TOps.ShiftUp(vF), vSegLenXgap));

            vF = TOps.Adds(TOps.ShiftUp(vF), vNegInfFront);
            TVec vLast = TOps.Max(vF, vHt);
            if (sw)
                vLast = TOps.Max(vLast, vZero);
            for (int i = 0; i < segLen; i++)
            {
                int at = i * lanes;
                TVec vFOpen = TOps.Subs(vLast, gapO), vFExt = TOps.Subs(vF, gapE);
                vF = TOps.Max(vFOpen, vFExt);
                TVec diagonal = TOps.Load(h.AsSpan(at));
                vLast = TOps.Max(TOps.Load(ht.AsSpan(at)), vF);
                if (sw)
                    vLast = TOps.Max(vLast, vZero);
                if (traced)
                {
                    TVec vFBits = TOps.Blend(vDelF, vDiagF, TOps.Gt(vFOpen, vFExt));
                    TVec vT = TOps.Blend(TOps.Blend(vIns, vDel, TOps.Eq(vLast, vF)), vDiag, TOps.Eq(vLast, diagonal));
                    if (sw)
                        vT = TOps.Blend(vT, vZeroBits, TOps.Eq(vLast, vZero));
                    vT = TOps.Or(TOps.Or(vT, TOps.Load(Cell(i, j))), vFBits);
                    TOps.Store(vT, Cell(i, j));
                }

                TOps.Store(vLast, h.AsSpan(at));
                satMin = TOps.Min(satMin, vLast);
                if ((!sw && traced) || sg)
                    satMin = TOps.Min(satMin, vF);
                satMax = TOps.Max(satMax, vLast);
                if (r.ScoreTable is not null)
                    StoreStriped<TVec, T, TOps>(r.ScoreTable, vLast, i, segLen, j, p, 0);
                if (sw)
                    vMaxH = TOps.Max(vLast, vMaxH);
            }

            if (sw)
            {
                if (TOps.Any(TOps.Gt(vMaxH, vMaxHUnit)))
                {
                    score = HorizontalMax<TVec, T, TOps>(vMaxH);
                    vMaxHUnit = TOps.Set1(score);
                    r.EndReference = j;
                    h.CopyTo(hMax, 0);
                }
            }
            else if (sg)
            {
                TVec lastH = TOps.Load(h.AsSpan(offset * lanes));
                bool improved = TOps.Get(lastH, lastLane) > TOps.Get(vMaxH, lastLane);
                vMaxH = TOps.Max(lastH, vMaxH);
                if (improved)
                    r.EndReference = j;
            }

            if (r.ScoreRow is not null)
                r.ScoreRow[j] = (int)TOps.Get(TOps.Load(h.AsSpan(offset * lanes)), lastLane);
        }

        if (r.ScoreColumn is not null)
        {
            for (int i = 0; i < segLen; i++)
                StoreColumn<TVec, T, TOps>(r.ScoreColumn, TOps.Load(h.AsSpan(i * lanes)), i, segLen, p, 0);
        }

        if (sw)
        {
            r.EndQuery = SmallestQueryPosition(hMax, score, segLen, lanes, n1);
        }
        else
        {
            if (sg)
            {
                if (s2End)
                {
                    score = TOps.Get(vMaxH, lastLane);
                    r.EndQuery = n1 - 1;
                }

                if (s1End)
                    SemiGlobalColumn(p, segLen, lanes, h, null, null, null, r, ref score);
            }

            if (!sg || (!s1End && !s2End))
            {
                score = TOps.Get(TOps.Load(h.AsSpan(offset * lanes)), lastLane);
                r.EndReference = n2 - 1;
                r.EndQuery = n1 - 1;
            }
        }

        r.Score = unchecked((int)score);
        if (TOps.Any(TOps.Or(TOps.Gt(vNegLimit, satMin), TOps.Gt(satMax, vPosLimit))))
            r.Saturate();
        if (traced)
            r.Trace = Unstripe(trace!, p, segLen, lanes);
        return r;
    }

    /// <summary>Score with statistics by the prefix-scan kernel, all three modes.</summary>
    private static ParasailRaw ScanStats<TVec, T, TOps>(ParasailProblem p)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        int lanes = TOps.Lanes, n1 = p.N1, n2 = p.N2, open = p.Open, gap = p.Gap;
        bool sw = p.Local, sg = p.SemiGlobal;
        var (_, s1End, _, s2End) = p.Ends;
        int segLen = SegmentLength(n1, lanes), offset = (n1 - 1) % segLen, lastLane = (n1 - 1) / segLen;
        int size = segLen * lanes;
        var r = ParasailRaw.Create(p, true);
        var (profile, profileM, profileS) = StatsProfiles<T>(p, lanes);
        TVec gapO = TOps.Set1(open), gapE = TOps.Set1(gap), vZero = TOps.Zero, vOne = TOps.Set1(1);
        long negLimit = NegLimit<T>(p), posLimit = PosLimit<T>(p);
        TVec vNegLimit = TOps.Set1(negLimit), vPosLimit = TOps.Set1(posLimit);
        TVec vNegInfFront = TOps.Insert(vZero, negLimit, 0);
        TVec vSegLenXgap = TOps.Adds(vNegInfFront, TOps.ShiftUp(TOps.Set1(-segLen * (long)gap)));
        TVec vSegLen = TOps.ShiftUp(TOps.Set1(segLen));
        T[] h = new T[size], hm = new T[size], hs = new T[size], hl = new T[size];
        T[] e = new T[size], em = new T[size], es = new T[size], el = new T[size];
        T[] ht = new T[size], htm = new T[size], hts = new T[size], htl = new T[size];
        T[] hMax = new T[size], hmMax = new T[size], hsMax = new T[size], hlMax = new T[size];
        var (gapper, gapperL) = Gappers<TVec, T, TOps>(p, segLen);
        Array.Fill(e, T.CreateTruncating(negLimit));
        long[] boundary = [];
        if (!sw)
        {
            InitializeColumn<T>(p, segLen, lanes, h, null);
            boundary = Boundary<T>(p);
        }

        TVec satMin = vPosLimit, satMax = vNegLimit, vMaxHUnit = vNegLimit;
        TVec vMaxH = vNegLimit, vMaxHM = vNegLimit, vMaxHS = vNegLimit, vMaxHL = vNegLimit;
        long score = negLimit;
        r.EndQuery = sw ? 0 : n1 - 1;
        r.EndReference = sw ? 0 : n2 - 1;

        for (int j = 0; j < n2; j++)
        {
            int code = p.S2[j];
            T[] vP = profile[code], vPM = profileM[code], vPS = profileS[code];
            TVec vHp = TOps.ShiftUp(TOps.Load(h.AsSpan(size - lanes)));
            TVec vHpM = TOps.ShiftUp(TOps.Load(hm.AsSpan(size - lanes)));
            TVec vHpS = TOps.ShiftUp(TOps.Load(hs.AsSpan(size - lanes)));
            TVec vHpL = TOps.ShiftUp(TOps.Load(hl.AsSpan(size - lanes)));
            if (!sw)
                vHp = TOps.Insert(vHp, boundary[j], 0);
            TVec vHt = sw ? vZero : TOps.Subs(vNegLimit, TOps.Load(gapper));
            TVec vHtM = vZero, vHtS = vZero, vHtL = vZero;
            TVec vF = vNegLimit, vFM = vZero, vFS = vZero, vFL = vZero;
            for (int i = 0; i < segLen; i++)
            {
                int at = i * lanes;
                TVec vH = TOps.Load(h.AsSpan(at)), vHM = TOps.Load(hm.AsSpan(at)), vHS = TOps.Load(hs.AsSpan(at)), vHL = TOps.Load(hl.AsSpan(at));
                TVec vE = TOps.Load(e.AsSpan(at)), vEM = TOps.Load(em.AsSpan(at)), vES = TOps.Load(es.AsSpan(at)), vEL = TOps.Load(el.AsSpan(at));
                TVec vEOpen = TOps.Subs(vH, gapO), vEExt = TOps.Subs(vE, gapE);
                TVec case1 = TOps.Gt(vEOpen, vEExt);
                vE = TOps.Max(vEOpen, vEExt);
                vEM = TOps.Blend(vEM, vHM, case1);
                vES = TOps.Blend(vES, vHS, case1);
                vEL = TOps.Adds(TOps.Blend(vEL, vHL, case1), vOne);
                TVec vGapper = TOps.Adds(vHt, TOps.Load(gapper.AsSpan(at)));
                case1 = TOps.Or(TOps.Gt(vF, vGapper), TOps.Eq(vF, vGapper));
                vF = TOps.Max(vF, vGapper);
                vFM = TOps.Blend(vHtM, vFM, case1);
                vFS = TOps.Blend(vHtS, vFS, case1);
                vFL = TOps.Blend(TOps.Adds(vHtL, TOps.Load(gapperL.AsSpan(at))), vFL, case1);
                vHp = TOps.Adds(vHp, TOps.Load(vP.AsSpan(at)));
                vHpM = TOps.Adds(vHpM, TOps.Load(vPM.AsSpan(at)));
                vHpS = TOps.Adds(vHpS, TOps.Load(vPS.AsSpan(at)));
                vHpL = TOps.Adds(vHpL, vOne);
                case1 = TOps.Gt(vE, vHp);
                vHt = TOps.Max(vE, vHp);
                vHtM = TOps.Blend(vHpM, vEM, case1);
                vHtS = TOps.Blend(vHpS, vES, case1);
                vHtL = TOps.Blend(vHpL, vEL, case1);
                TOps.Store(vE, e.AsSpan(at));
                TOps.Store(vEM, em.AsSpan(at));
                TOps.Store(vES, es.AsSpan(at));
                TOps.Store(vEL, el.AsSpan(at));
                TOps.Store(vHp, h.AsSpan(at));
                TOps.Store(vHpM, hm.AsSpan(at));
                TOps.Store(vHpS, hs.AsSpan(at));
                TOps.Store(vHpL, hl.AsSpan(at));
                TOps.Store(vHt, ht.AsSpan(at));
                TOps.Store(vHtM, htm.AsSpan(at));
                TOps.Store(vHtS, hts.AsSpan(at));
                TOps.Store(vHtL, htl.AsSpan(at));
                vHp = vH;
                vHpM = vHM;
                vHpS = vHS;
                vHpL = vHL;
            }

            // pseudo prefix scan on F and H
            vHt = TOps.ShiftUp(vHt);
            vHtM = TOps.ShiftUp(vHtM);
            vHtS = TOps.ShiftUp(vHtS);
            vHtL = TOps.ShiftUp(vHtL);
            if (!sw)
                vHt = TOps.Insert(vHt, boundary[j + 1], 0);
            {
                TVec vGapper = TOps.Adds(vHt, TOps.Load(gapper));
                TVec case1 = TOps.Or(TOps.Gt(vGapper, vF), TOps.Eq(vGapper, vF));
                vF = TOps.Max(vF, vGapper);
                vFM = TOps.Blend(vFM, vHtM, case1);
                vFS = TOps.Blend(vFS, vHtS, case1);
                vFL = TOps.Blend(vFL, TOps.Adds(vHtL, TOps.Load(gapperL)), case1);
            }

            for (int i = 0; i < lanes - 2; i++)
            {
                TVec vFt = TOps.Adds(TOps.ShiftUp(vF), vSegLenXgap);
                TVec vFtM = TOps.ShiftUp(vFM), vFtS = TOps.ShiftUp(vFS), vFtL = TOps.ShiftUp(vFL);
                TVec case1 = TOps.Or(TOps.Gt(vFt, vF), TOps.Eq(vFt, vF));
                vF = TOps.Max(vF, vFt);
                vFM = TOps.Blend(vFM, vFtM, case1);
                vFS = TOps.Blend(vFS, vFtS, case1);
                vFL = TOps.Blend(vFL, TOps.Adds(vFtL, vSegLen), case1);
            }

            vF = TOps.Adds(TOps.ShiftUp(vF), vNegInfFront);
            vFM = TOps.ShiftUp(vFM);
            vFS = TOps.ShiftUp(vFS);
            vFL = TOps.ShiftUp(vFL);
            TVec first = TOps.Gt(vF, vHt);
            TVec vLast = TOps.Max(vF, vHt);
            if (sw)
                vLast = TOps.Max(vLast, vZero);
            TVec vLastM = TOps.Blend(vHtM, vFM, first);
            TVec vLastS = TOps.Blend(vHtS, vFS, first);
            TVec vLastL = TOps.Blend(vHtL, vFL, first);
            for (int i = 0; i < segLen; i++)
            {
                int at = i * lanes;
                TVec diagonal = TOps.Load(h.AsSpan(at)), diagonalM = TOps.Load(hm.AsSpan(at)), diagonalS = TOps.Load(hs.AsSpan(at)), diagonalL = TOps.Load(hl.AsSpan(at));
                TVec vE = TOps.Load(e.AsSpan(at)), vEM = TOps.Load(em.AsSpan(at)), vES = TOps.Load(es.AsSpan(at)), vEL = TOps.Load(el.AsSpan(at));
                TVec vFOpen = TOps.Subs(vLast, gapO), vFExt = TOps.Subs(vF, gapE);
                vF = TOps.Max(vFOpen, vFExt);
                TVec case1 = TOps.Gt(vFOpen, vFExt);
                vFM = TOps.Blend(vFM, vLastM, case1);
                vFS = TOps.Blend(vFS, vLastS, case1);
                vFL = TOps.Adds(TOps.Blend(vFL, vLastL, case1), vOne);
                vLast = TOps.Max(diagonal, vE);
                vLast = TOps.Max(vLast, vF);
                if (sw)
                    vLast = TOps.Max(vLast, vZero);
                case1 = TOps.Eq(vLast, diagonal);
                TVec case2 = TOps.Eq(vLast, vF);
                vLastM = TOps.Blend(TOps.Blend(vEM, vFM, case2), diagonalM, case1);
                vLastS = TOps.Blend(TOps.Blend(vES, vFS, case2), diagonalS, case1);
                vLastL = TOps.Blend(TOps.Blend(vEL, vFL, case2), diagonalL, case1);
                if (sw)
                {
                    TVec condZero = TOps.Eq(vLast, vZero);
                    vLastM = TOps.AndNot(condZero, vLastM);
                    vLastS = TOps.AndNot(condZero, vLastS);
                    vLastL = TOps.AndNot(condZero, vLastL);
                }

                TOps.Store(vLast, h.AsSpan(at));
                TOps.Store(vLastM, hm.AsSpan(at));
                TOps.Store(vLastS, hs.AsSpan(at));
                TOps.Store(vLastL, hl.AsSpan(at));
                satMin = TOps.Min(satMin, vLast);
                satMax = TOps.Max(satMax, vLast);
                satMax = TOps.Max(satMax, vLastM);
                satMax = TOps.Max(satMax, vLastS);
                satMax = TOps.Max(satMax, vLastL);
                StoreStatsStriped<TVec, T, TOps>(r, vLast, vLastM, vLastS, vLastL, i, segLen, j, p, 0);
                if (sw)
                    vMaxH = TOps.Max(vLast, vMaxH);
            }

            if (sw)
            {
                if (TOps.Any(TOps.Gt(vMaxH, vMaxHUnit)))
                {
                    score = HorizontalMax<TVec, T, TOps>(vMaxH);
                    vMaxHUnit = TOps.Set1(score);
                    r.EndReference = j;
                    h.CopyTo(hMax, 0);
                    hm.CopyTo(hmMax, 0);
                    hs.CopyTo(hsMax, 0);
                    hl.CopyTo(hlMax, 0);
                }
            }
            else if (sg)
            {
                TVec lastH = TOps.Load(h.AsSpan(offset * lanes));
                TVec condMax = TOps.Gt(lastH, vMaxH);
                vMaxH = TOps.Max(vMaxH, lastH);
                vMaxHM = TOps.Blend(vMaxHM, TOps.Load(hm.AsSpan(offset * lanes)), condMax);
                vMaxHS = TOps.Blend(vMaxHS, TOps.Load(hs.AsSpan(offset * lanes)), condMax);
                vMaxHL = TOps.Blend(vMaxHL, TOps.Load(hl.AsSpan(offset * lanes)), condMax);
                if (TOps.Get(condMax, lastLane) != 0)
                    r.EndReference = j;
            }

            StoreStatsRow<TVec, T, TOps>(r, h, hm, hs, hl, offset * lanes, lastLane, j, 0);
        }

        StoreStatsColumn<TVec, T, TOps>(r, h, hm, hs, hl, segLen, p, 0);

        if (sw)
        {
            r.EndQuery = n1;
            for (int i = 0; i < size; i++)
            {
                if (long.CreateTruncating(hMax[i]) != score)
                    continue;
                int q = i / lanes + i % lanes * segLen;
                if (q < r.EndQuery)
                {
                    r.EndQuery = q;
                    r.Matches = int.CreateTruncating(hmMax[i]);
                    r.Similar = int.CreateTruncating(hsMax[i]);
                    r.Length = int.CreateTruncating(hlMax[i]);
                }
            }
        }
        else
        {
            if (sg)
            {
                if (s2End)
                {
                    r.EndQuery = n1 - 1;
                    score = TOps.Get(vMaxH, lastLane);
                    r.Matches = (int)TOps.Get(vMaxHM, lastLane);
                    r.Similar = (int)TOps.Get(vMaxHS, lastLane);
                    r.Length = (int)TOps.Get(vMaxHL, lastLane);
                }

                if (s1End)
                    SemiGlobalColumn(p, segLen, lanes, h, hm, hs, hl, r, ref score);
            }

            if (!sg || (!s1End && !s2End))
            {
                r.EndReference = n2 - 1;
                r.EndQuery = n1 - 1;
                score = TOps.Get(TOps.Load(h.AsSpan(offset * lanes)), lastLane);
                r.Matches = (int)TOps.Get(TOps.Load(hm.AsSpan(offset * lanes)), lastLane);
                r.Similar = (int)TOps.Get(TOps.Load(hs.AsSpan(offset * lanes)), lastLane);
                r.Length = (int)TOps.Get(TOps.Load(hl.AsSpan(offset * lanes)), lastLane);
            }
        }

        r.Score = unchecked((int)score);
        if (TOps.Any(TOps.Or(TOps.Gt(vNegLimit, satMin), TOps.Gt(satMax, vPosLimit))))
            r.Saturate();
        return r;
    }
}
