// Port of parasail 2.6 nw/sg/sw *_striped, *_stats_striped and *_trace_striped (BSD-style licence, THIRD-PARTY-NOTICES.md).
#pragma warning disable S3358, S4143 // the control flow follows the C kernels of parasail
using System.Numerics;
using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Alignment;

internal static partial class ParasailKernels
{
    /// <summary>Global and semi-global score, striped.</summary>
    private static ParasailRaw StripedScoreEnds<TVec, T, TOps>(ParasailProblem p)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        int lanes = TOps.Lanes, n1 = p.N1, n2 = p.N2, open = p.Open, gap = p.Gap;
        bool sg = p.SemiGlobal;
        var (_, s1End, s2Beg, s2End) = p.Ends;
        int segLen = SegmentLength(n1, lanes), offset = (n1 - 1) % segLen, lastLane = (n1 - 1) / segLen;
        var r = ParasailRaw.Create(p, false);
        T[][] profile = Profile<T>(p, lanes, p.ProfileValue);
        TVec gapO = TOps.Set1(open), gapE = TOps.Set1(gap);
        long negLimit = NegLimit<T>(p), posLimit = PosLimit<T>(p);
        TVec vNegLimit = TOps.Set1(negLimit), vPosLimit = TOps.Set1(posLimit);
        var hStore = new T[segLen * lanes];
        var hLoad = new T[segLen * lanes];
        var e = new T[segLen * lanes];
        InitializeColumn<T>(p, segLen, lanes, hStore, e);
        long[] boundary = Boundary<T>(p);
        TVec satMin = vPosLimit, satMax = vNegLimit, vMaxH = vNegLimit;
        long score = negLimit;
        r.EndQuery = n1 - 1;
        r.EndReference = n2 - 1;

        for (int j = 0; j < n2; j++)
        {
            TVec vF = vNegLimit;
            TVec vH = TOps.ShiftUp(TOps.Load(hStore.AsSpan((segLen - 1) * lanes)));
            (hLoad, hStore) = (hStore, hLoad);
            vH = TOps.Insert(vH, boundary[j], 0);
            T[] vP = profile[p.S2[j]];
            for (int i = 0; i < segLen; i++)
            {
                vH = TOps.Adds(vH, TOps.Load(vP.AsSpan(i * lanes)));
                TVec vE = TOps.Load(e.AsSpan(i * lanes));
                vH = TOps.Max(vH, vE);
                vH = TOps.Max(vH, vF);
                TOps.Store(vH, hStore.AsSpan(i * lanes));
                satMax = TOps.Max(satMax, vH);
                satMin = TOps.Min(satMin, vH);
                satMin = TOps.Min(satMin, vE);
                satMin = TOps.Min(satMin, vF);
                if (r.ScoreTable is not null)
                    StoreStriped<TVec, T, TOps>(r.ScoreTable, vH, i, segLen, j, p, 0);
                vH = TOps.Subs(vH, gapO);
                vE = TOps.Subs(vE, gapE);
                vE = TOps.Max(vE, vH);
                TOps.Store(vE, e.AsSpan(i * lanes));
                vF = TOps.Subs(vF, gapE);
                vF = TOps.Max(vF, vH);
                vH = TOps.Load(hLoad.AsSpan(i * lanes));
            }

            // Lazy-F loop
            bool settled = false;
            for (int k = 0; k < lanes && !settled; k++)
            {
                long tmp = Clamp<T>(sg && s2Beg ? -open : boundary[j + 1] - open);
                vF = TOps.Insert(TOps.ShiftUp(vF), tmp, 0);
                for (int i = 0; i < segLen; i++)
                {
                    vH = TOps.Load(hStore.AsSpan(i * lanes));
                    vH = TOps.Max(vH, vF);
                    TOps.Store(vH, hStore.AsSpan(i * lanes));
                    satMin = TOps.Min(satMin, vH);
                    satMax = TOps.Max(satMax, vH);
                    if (r.ScoreTable is not null)
                        StoreStriped<TVec, T, TOps>(r.ScoreTable, vH, i, segLen, j, p, 0);
                    vH = TOps.Subs(vH, gapO);
                    vF = TOps.Subs(vF, gapE);
                    if (!TOps.Any(TOps.Gt(vF, vH)))
                    {
                        settled = true;
                        break;
                    }
                }
            }

            TVec last = TOps.Load(hStore.AsSpan(offset * lanes));
            if (sg)
            {
                bool improved = TOps.Get(last, lastLane) > TOps.Get(vMaxH, lastLane);
                vMaxH = TOps.Max(last, vMaxH);
                if (improved)
                    r.EndReference = j;
            }

            if (r.ScoreRow is not null)
                r.ScoreRow[j] = (int)TOps.Get(last, lastLane);
        }

        if (r.ScoreColumn is not null)
        {
            for (int i = 0; i < segLen; i++)
                StoreColumn<TVec, T, TOps>(r.ScoreColumn, TOps.Load(hStore.AsSpan(i * lanes)), i, segLen, p, 0);
        }

        if (sg)
        {
            if (s2End)
            {
                score = TOps.Get(vMaxH, lastLane);
                r.EndQuery = n1 - 1;
            }

            if (s1End)
                SemiGlobalColumn(p, segLen, lanes, hStore, null, null, null, r, ref score);
        }

        if (!sg || (!s1End && !s2End))
        {
            score = TOps.Get(TOps.Load(hStore.AsSpan(offset * lanes)), lastLane);
            r.EndReference = n2 - 1;
            r.EndQuery = n1 - 1;
        }

        r.Score = unchecked((int)score);
        if (TOps.Any(TOps.Or(TOps.Gt(vNegLimit, satMin), TOps.Gt(satMax, vPosLimit))))
            r.Saturate();
        return r;
    }

    /// <summary>The first column of the striped (and scan) global / semi-global kernels: H and, one gap opening below it, E.</summary>
    private static void InitializeColumn<T>(ParasailProblem p, int segLen, int lanes, T[] h, T[]? e)
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
    {
        bool free = p.SemiGlobal && p.Ends.S1Begin;
        for (int i = 0; i < segLen; i++)
        {
            for (int s = 0; s < lanes; s++)
            {
                long tmp = free ? 0 : -p.Open - (long)p.Gap * ((long)s * segLen + i);
                h[i * lanes + s] = T.CreateTruncating(Clamp<T>(tmp));
                if (e is not null)
                    e[i * lanes + s] = T.CreateTruncating(Clamp<T>(tmp - p.Open));
            }
        }
    }

    private static long[] Boundary<T>(ParasailProblem p)
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
    {
        bool free = p.SemiGlobal && p.Ends.S2Begin;
        var boundary = new long[p.N2 + 1];
        for (int i = 1; i <= p.N2; i++)
            boundary[i] = Clamp<T>(free ? 0 : -p.Open - (long)p.Gap * (i - 1));
        return boundary;
    }

    /// <summary>Local score, striped; 8- and 16-bit lanes use the biased variant (the lane minimum stands for zero).</summary>
    private static ParasailRaw StripedScoreLocal<TVec, T, TOps>(ParasailProblem p)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        int lanes = TOps.Lanes, n1 = p.N1, n2 = p.N2;
        bool biased = Unsafe.SizeOf<T>() <= 2;
        long bias = biased ? MinOf<T>() : 0;
        int segLen = SegmentLength(n1, lanes), offset = (n1 - 1) % segLen, lastLane = (n1 - 1) / segLen;
        var r = ParasailRaw.Create(p, false);
        T[][] profile = Profile<T>(p, lanes, p.ProfileValue);
        TVec gapO = TOps.Set1(p.Open), gapE = TOps.Set1(p.Gap), vZero = TOps.Zero, vBias = TOps.Set1(bias);
        var hStore = new T[segLen * lanes];
        var hLoad = new T[segLen * lanes];
        var hMax = new T[segLen * lanes];
        var e = new T[segLen * lanes];
        Array.Fill(hStore, T.CreateTruncating(bias));
        Array.Fill(e, T.CreateTruncating(biased ? bias : -p.Open));
        long score = biased ? bias : NegInfOf<T>();
        TVec vMaxH = TOps.Set1(score), vMaxHUnit = TOps.Set1(score);
        long maxp = Trunc<T>(MaxOf<T>() - Trunc<T>(p.Matrix.Max + 1));
        TVec insertMask = TOps.Insert(vZero, -1, 0);
        int j;
        for (j = 0; j < n2; j++)
        {
            TVec vF = biased ? vBias : vZero;
            TVec vH = TOps.ShiftUp(TOps.Load(hStore.AsSpan((segLen - 1) * lanes)));
            if (biased)
                vH = TOps.Blend(vH, vBias, insertMask);
            T[] vP = profile[p.S2[j]];
            if (r.EndReference == j - 2)
                (hMax, hLoad, hStore) = (hLoad, hStore, hMax);
            else
                (hLoad, hStore) = (hStore, hLoad);

            for (int i = 0; i < segLen; i++)
            {
                vH = TOps.Adds(vH, TOps.Load(vP.AsSpan(i * lanes)));
                TVec vE = TOps.Load(e.AsSpan(i * lanes));
                vH = TOps.Max(vH, vE);
                vH = TOps.Max(vH, vF);
                if (!biased)
                    vH = TOps.Max(vH, vZero);
                TOps.Store(vH, hStore.AsSpan(i * lanes));
                if (r.ScoreTable is not null)
                    StoreStriped<TVec, T, TOps>(r.ScoreTable, vH, i, segLen, j, p, bias);
                vMaxH = TOps.Max(vH, vMaxH);
                vH = TOps.Subs(vH, gapO);
                vE = TOps.Subs(vE, gapE);
                vE = TOps.Max(vE, vH);
                TOps.Store(vE, e.AsSpan(i * lanes));
                vF = TOps.Subs(vF, gapE);
                vF = TOps.Max(vF, vH);
                vH = TOps.Load(hLoad.AsSpan(i * lanes));
            }

            bool settled = false;
            for (int k = 0; k < lanes && !settled; k++)
            {
                vF = TOps.ShiftUp(vF);
                if (biased)
                    vF = TOps.Blend(vF, vBias, insertMask);
                for (int i = 0; i < segLen; i++)
                {
                    vH = TOps.Load(hStore.AsSpan(i * lanes));
                    vH = TOps.Max(vH, vF);
                    TOps.Store(vH, hStore.AsSpan(i * lanes));
                    if (r.ScoreTable is not null)
                        StoreStriped<TVec, T, TOps>(r.ScoreTable, vH, i, segLen, j, p, bias);
                    vMaxH = TOps.Max(vH, vMaxH);
                    vH = TOps.Subs(vH, gapO);
                    vF = TOps.Subs(vF, gapE);
                    if (!TOps.Any(TOps.Gt(vF, vH)))
                    {
                        settled = true;
                        break;
                    }
                }
            }

            if (r.ScoreRow is not null)
                r.ScoreRow[j] = unchecked((int)(TOps.Get(TOps.Load(hStore.AsSpan(offset * lanes)), lastLane) - bias));

            if (TOps.Any(TOps.Gt(vMaxH, vMaxHUnit)))
            {
                score = HorizontalMax<TVec, T, TOps>(vMaxH);
                if (score > maxp)
                {
                    r.Saturated = true;
                    break;
                }

                vMaxHUnit = TOps.Set1(score);
                r.EndReference = j;
            }
        }

        if (r.ScoreColumn is not null)
        {
            for (int i = 0; i < segLen; i++)
                StoreColumn<TVec, T, TOps>(r.ScoreColumn, TOps.Load(hStore.AsSpan(i * lanes)), i, segLen, p, bias);
        }

        if (score == MaxOf<T>())
            r.Saturated = true;

        if (r.Saturated)
        {
            score = MaxOf<T>();
            r.EndQuery = 0;
            r.EndReference = 0;
        }
        else
        {
            T[] best = ColumnOf(r.EndReference, j, hStore, hLoad, hMax);
            r.EndQuery = SmallestQueryPosition(best, score, segLen, lanes, n1 - 1);
        }

        r.Score = unchecked((int)(score - bias));
        return r;
    }

    /// <summary>The saved column of the best score: the last one, the one before it or the copy taken when the score last rose.</summary>
    private static T[] ColumnOf<T>(int end, int columns, T[] last, T[] previous, T[] best)
    {
        if (end == columns - 1)
            return last;
        return end == columns - 2 ? previous : best;
    }

    private static int SmallestQueryPosition<T>(T[] h, long score, int segLen, int lanes, int start)
        where T : unmanaged, IBinaryInteger<T>
    {
        int endQuery = start;
        for (int i = 0; i < segLen * lanes; i++)
        {
            if (long.CreateTruncating(h[i]) == score)
            {
                int q = i / lanes + i % lanes * segLen;
                if (q < endQuery)
                    endQuery = q;
            }
        }

        return endQuery;
    }

    /// <summary>Global and semi-global score with statistics, striped.</summary>
    private static ParasailRaw StripedStatsEnds<TVec, T, TOps>(ParasailProblem p)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        int lanes = TOps.Lanes, n1 = p.N1, n2 = p.N2, open = p.Open, gap = p.Gap;
        bool sg = p.SemiGlobal;
        var (_, s1End, s2Beg, s2End) = p.Ends;
        int segLen = SegmentLength(n1, lanes), offset = (n1 - 1) % segLen, lastLane = (n1 - 1) / segLen;
        int size = segLen * lanes;
        var r = ParasailRaw.Create(p, true);
        var (profile, profileM, profileS) = StatsProfiles<T>(p, lanes);
        TVec gapO = TOps.Set1(open), gapE = TOps.Set1(gap), vZero = TOps.Zero, vOne = TOps.Set1(1);
        long negLimit = NegLimit<T>(p), posLimit = PosLimit<T>(p);
        TVec vNegLimit = TOps.Set1(negLimit), vPosLimit = TOps.Set1(posLimit);
        T[] hStore = new T[size], hLoad = new T[size], hmStore = new T[size], hmLoad = new T[size];
        T[] hsStore = new T[size], hsLoad = new T[size], hlStore = new T[size], hlLoad = new T[size];
        T[] e = new T[size], em = new T[size], es = new T[size], el = new T[size];
        InitializeColumn<T>(p, segLen, lanes, hStore, e);
        Array.Fill(el, T.One);
        long[] boundary = Boundary<T>(p);
        TVec satMin = vPosLimit, satMax = vNegLimit;
        TVec vMaxH = vNegLimit, vMaxHM = vNegLimit, vMaxHS = vNegLimit, vMaxHL = vNegLimit;
        long score = negLimit;
        r.EndQuery = n1 - 1;
        r.EndReference = n2 - 1;

        for (int j = 0; j < n2; j++)
        {
            TVec vF = vNegLimit, vFM = vZero, vFS = vZero, vFL = vOne;
            TVec vH = TOps.ShiftUp(TOps.Load(hStore.AsSpan(size - lanes)));
            TVec vHM = TOps.ShiftUp(TOps.Load(hmStore.AsSpan(size - lanes)));
            TVec vHS = TOps.ShiftUp(TOps.Load(hsStore.AsSpan(size - lanes)));
            TVec vHL = TOps.ShiftUp(TOps.Load(hlStore.AsSpan(size - lanes)));
            vH = TOps.Insert(vH, boundary[j], 0);
            int code = p.S2[j];
            T[] vP = profile[code], vPM = profileM[code], vPS = profileS[code];
            (hLoad, hStore) = (hStore, hLoad);
            (hmLoad, hmStore) = (hmStore, hmLoad);
            (hsLoad, hsStore) = (hsStore, hsLoad);
            (hlLoad, hlStore) = (hlStore, hlLoad);

            for (int i = 0; i < segLen; i++)
            {
                int at = i * lanes;
                TVec vE = TOps.Load(e.AsSpan(at)), vEM = TOps.Load(em.AsSpan(at)), vES = TOps.Load(es.AsSpan(at)), vEL = TOps.Load(el.AsSpan(at));
                TVec vHDag = TOps.Adds(vH, TOps.Load(vP.AsSpan(at)));
                vH = TOps.Max(vHDag, vE);
                vH = TOps.Max(vH, vF);
                TOps.Store(vH, hStore.AsSpan(at));
                TVec case1 = TOps.Eq(vH, vHDag), case2 = TOps.Eq(vH, vF);
                vHM = TOps.Blend(TOps.Blend(vEM, vFM, case2), TOps.Adds(vHM, TOps.Load(vPM.AsSpan(at))), case1);
                TOps.Store(vHM, hmStore.AsSpan(at));
                vHS = TOps.Blend(TOps.Blend(vES, vFS, case2), TOps.Adds(vHS, TOps.Load(vPS.AsSpan(at))), case1);
                TOps.Store(vHS, hsStore.AsSpan(at));
                vHL = TOps.Blend(TOps.Blend(vEL, vFL, case2), TOps.Adds(vHL, vOne), case1);
                TOps.Store(vHL, hlStore.AsSpan(at));
                satMin = TOps.Min(satMin, vH);
                satMax = TOps.Max(satMax, vH);
                satMax = TOps.Max(satMax, vHM);
                satMax = TOps.Max(satMax, vHS);
                satMax = TOps.Max(satMax, vHL);
                StoreStatsStriped<TVec, T, TOps>(r, vH, vHM, vHS, vHL, i, segLen, j, p, 0);
                TVec vEFOpen = TOps.Subs(vH, gapO), vEExt = TOps.Subs(vE, gapE);
                vE = TOps.Max(vEFOpen, vEExt);
                case1 = TOps.Gt(vEFOpen, vEExt);
                vEM = TOps.Blend(vEM, vHM, case1);
                vES = TOps.Blend(vES, vHS, case1);
                vEL = TOps.Blend(TOps.Adds(vEL, vOne), TOps.Adds(vHL, vOne), case1);
                TOps.Store(vE, e.AsSpan(at));
                TOps.Store(vEM, em.AsSpan(at));
                TOps.Store(vES, es.AsSpan(at));
                TOps.Store(vEL, el.AsSpan(at));
                TVec vFExt = TOps.Subs(vF, gapE);
                vF = TOps.Max(vEFOpen, vFExt);
                case1 = TOps.Gt(vEFOpen, vFExt);
                vFM = TOps.Blend(vFM, vHM, case1);
                vFS = TOps.Blend(vFS, vHS, case1);
                vFL = TOps.Blend(TOps.Adds(vFL, vOne), TOps.Adds(vHL, vOne), case1);
                vH = TOps.Load(hLoad.AsSpan(at));
                vHM = TOps.Load(hmLoad.AsSpan(at));
                vHS = TOps.Load(hsLoad.AsSpan(at));
                vHL = TOps.Load(hlLoad.AsSpan(at));
            }

            bool settled = false;
            for (int k = 0; k < lanes && !settled; k++)
            {
                TVec vHp = TOps.Load(hLoad.AsSpan(size - lanes));
                long tmp = Clamp<T>(sg && s2Beg ? -open : boundary[j + 1] - open);
                vHp = TOps.Insert(TOps.ShiftUp(vHp), boundary[j], 0);
                vF = TOps.Insert(TOps.ShiftUp(vF), tmp, 0);
                vFM = TOps.ShiftUp(vFM);
                vFS = TOps.ShiftUp(vFS);
                vFL = TOps.Insert(TOps.ShiftUp(vFL), 1, 0);
                for (int i = 0; i < segLen; i++)
                {
                    int at = i * lanes;
                    vHp = TOps.Adds(vHp, TOps.Load(vP.AsSpan(at)));
                    vH = TOps.Load(hStore.AsSpan(at));
                    vH = TOps.Max(vH, vF);
                    TOps.Store(vH, hStore.AsSpan(at));
                    TVec cond = TOps.AndNot(TOps.Eq(vH, vHp), TOps.Eq(vH, vF));
                    vHM = TOps.Blend(TOps.Load(hmStore.AsSpan(at)), vFM, cond);
                    TOps.Store(vHM, hmStore.AsSpan(at));
                    vHS = TOps.Blend(TOps.Load(hsStore.AsSpan(at)), vFS, cond);
                    TOps.Store(vHS, hsStore.AsSpan(at));
                    vHL = TOps.Blend(TOps.Load(hlStore.AsSpan(at)), vFL, cond);
                    TOps.Store(vHL, hlStore.AsSpan(at));
                    satMin = TOps.Min(satMin, vH);
                    satMax = TOps.Max(satMax, vH);
                    satMax = TOps.Max(satMax, vHM);
                    satMax = TOps.Max(satMax, vHS);
                    satMax = TOps.Max(satMax, vHL);
                    StoreStatsStriped<TVec, T, TOps>(r, vH, vHM, vHS, vHL, i, segLen, j, p, 0);
                    TVec vEFOpen = TOps.Subs(vH, gapO), vFExt = TOps.Subs(vF, gapE);
                    if (!TOps.Any(TOps.Or(TOps.Gt(vFExt, vEFOpen), TOps.Eq(vFExt, vEFOpen))))
                    {
                        settled = true;
                        break;
                    }
                    vF = vFExt;
                    cond = TOps.Gt(vEFOpen, vFExt);
                    vFM = TOps.Blend(vFM, vHM, cond);
                    vFS = TOps.Blend(vFS, vHS, cond);
                    vFL = TOps.Blend(TOps.Adds(vFL, vOne), TOps.Adds(vHL, vOne), cond);
                    vHp = TOps.Load(hLoad.AsSpan(at));
                }
            }

            if (sg)
            {
                TVec lastH = TOps.Load(hStore.AsSpan(offset * lanes));
                TVec condMax = TOps.Gt(lastH, vMaxH);
                vMaxH = TOps.Blend(vMaxH, lastH, condMax);
                vMaxHM = TOps.Blend(vMaxHM, TOps.Load(hmStore.AsSpan(offset * lanes)), condMax);
                vMaxHS = TOps.Blend(vMaxHS, TOps.Load(hsStore.AsSpan(offset * lanes)), condMax);
                vMaxHL = TOps.Blend(vMaxHL, TOps.Load(hlStore.AsSpan(offset * lanes)), condMax);
                if (TOps.Get(condMax, lastLane) != 0)
                    r.EndReference = j;
            }

            StoreStatsRow<TVec, T, TOps>(r, hStore, hmStore, hsStore, hlStore, offset * lanes, lastLane, j, 0);
        }

        StoreStatsColumn<TVec, T, TOps>(r, hStore, hmStore, hsStore, hlStore, segLen, p, 0);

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
                SemiGlobalColumn(p, segLen, lanes, hStore, hmStore, hsStore, hlStore, r, ref score);
        }

        if (!sg || (!s1End && !s2End))
        {
            r.EndReference = n2 - 1;
            r.EndQuery = n1 - 1;
            score = TOps.Get(TOps.Load(hStore.AsSpan(offset * lanes)), lastLane);
            r.Matches = (int)TOps.Get(TOps.Load(hmStore.AsSpan(offset * lanes)), lastLane);
            r.Similar = (int)TOps.Get(TOps.Load(hsStore.AsSpan(offset * lanes)), lastLane);
            r.Length = (int)TOps.Get(TOps.Load(hlStore.AsSpan(offset * lanes)), lastLane);
        }

        r.Score = unchecked((int)score);
        if (TOps.Any(TOps.Or(TOps.Gt(vNegLimit, satMin), TOps.Gt(satMax, vPosLimit))))
            r.Saturate();
        return r;
    }

    private static (T[][] Score, T[][] Matches, T[][] Similar) StatsProfiles<T>(ParasailProblem p, int lanes)
        where T : unmanaged, IBinaryInteger<T>
    {
        T[][] score = Profile<T>(p, lanes, p.ProfileValue);
        T[][] matches = Profile<T>(p, lanes, (k, j) => j < p.S1.Length && k == p.S1[j] ? 1 : 0);
        T[][] similar = Profile<T>(p, lanes, (k, j) => Trunc<T>(p.ProfileValue(k, j)) > 0 ? 1 : 0);
        return (score, matches, similar);
    }

    private static void StoreStatsStriped<TVec, T, TOps>(ParasailRaw r, TVec h, TVec m, TVec s, TVec l, int i, int segLen, int j, ParasailProblem p, long bias)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        if (r.ScoreTable is null)
            return;
        StoreStriped<TVec, T, TOps>(r.MatchTable!, m, i, segLen, j, p, bias);
        StoreStriped<TVec, T, TOps>(r.SimilarTable!, s, i, segLen, j, p, bias);
        StoreStriped<TVec, T, TOps>(r.LengthTable!, l, i, segLen, j, p, bias);
        StoreStriped<TVec, T, TOps>(r.ScoreTable, h, i, segLen, j, p, bias);
    }

    private static void StoreStatsRow<TVec, T, TOps>(ParasailRaw r, T[] h, T[] m, T[] s, T[] l, int at, int lastLane, int j, long bias)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        if (r.ScoreRow is null)
            return;
        r.ScoreRow[j] = unchecked((int)(TOps.Get(TOps.Load(h.AsSpan(at)), lastLane) - bias));
        r.MatchRow![j] = unchecked((int)(TOps.Get(TOps.Load(m.AsSpan(at)), lastLane) - bias));
        r.SimilarRow![j] = unchecked((int)(TOps.Get(TOps.Load(s.AsSpan(at)), lastLane) - bias));
        r.LengthRow![j] = unchecked((int)(TOps.Get(TOps.Load(l.AsSpan(at)), lastLane) - bias));
    }

    private static void StoreStatsColumn<TVec, T, TOps>(ParasailRaw r, T[] h, T[] m, T[] s, T[] l, int segLen, ParasailProblem p, long bias)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        if (r.ScoreColumn is null)
            return;
        for (int i = 0; i < segLen; i++)
        {
            int at = i * TOps.Lanes;
            StoreColumn<TVec, T, TOps>(r.ScoreColumn, TOps.Load(h.AsSpan(at)), i, segLen, p, bias);
            StoreColumn<TVec, T, TOps>(r.MatchColumn!, TOps.Load(m.AsSpan(at)), i, segLen, p, bias);
            StoreColumn<TVec, T, TOps>(r.SimilarColumn!, TOps.Load(s.AsSpan(at)), i, segLen, p, bias);
            StoreColumn<TVec, T, TOps>(r.LengthColumn!, TOps.Load(l.AsSpan(at)), i, segLen, p, bias);
        }
    }

    /// <summary>Local score with statistics, striped; 8- and 16-bit lanes use the biased variant.</summary>
    private static ParasailRaw StripedStatsLocal<TVec, T, TOps>(ParasailProblem p)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        int lanes = TOps.Lanes, n1 = p.N1, n2 = p.N2, open = p.Open;
        bool biased = Unsafe.SizeOf<T>() <= 2;
        long bias = biased ? MinOf<T>() : 0;
        int segLen = SegmentLength(n1, lanes), offset = (n1 - 1) % segLen, lastLane = (n1 - 1) / segLen;
        int size = segLen * lanes;
        var r = ParasailRaw.Create(p, true);
        var (profile, profileM, profileS) = StatsProfiles<T>(p, lanes);
        TVec gapO = TOps.Set1(open), gapE = TOps.Set1(p.Gap), vZero = TOps.Zero, vOne = TOps.Set1(1), vBias = TOps.Set1(bias);
        TVec vBias1 = TOps.Adds(vBias, vOne);
        T[] hStore = new T[size], hLoad = new T[size], hmStore = new T[size], hmLoad = new T[size];
        T[] hsStore = new T[size], hsLoad = new T[size], hlStore = new T[size], hlLoad = new T[size];
        T[] hMax = new T[size], hmMax = new T[size], hsMax = new T[size], hlMax = new T[size];
        T[] e = new T[size], em = new T[size], es = new T[size], el = new T[size];
        T tBias = T.CreateTruncating(bias);
        Array.Fill(hStore, tBias);
        Array.Fill(hmStore, tBias);
        Array.Fill(hsStore, tBias);
        Array.Fill(hlStore, tBias);
        Array.Fill(e, T.CreateTruncating(biased ? bias : -open));
        Array.Fill(em, tBias);
        Array.Fill(es, tBias);
        Array.Fill(el, T.CreateTruncating(bias + 1));
        long score = biased ? bias : NegInfOf<T>();
        long matches = score, similar = score, length = score;
        TVec vMaxH = biased ? vBias : vZero, vMaxHUnit = vMaxH;
        TVec satMax = biased ? vBias : vZero, vPosLimit = TOps.Set1(MaxOf<T>());
        long maxp = Trunc<T>(MaxOf<T>() - Trunc<T>(p.Matrix.Max + 1));
        TVec insertMask = TOps.Insert(vZero, -1, 0);
        int j;
        for (j = 0; j < n2; j++)
        {
            TVec vF = biased ? vBias : vZero, vFM = vF, vFS = vF, vFL = biased ? vBias1 : vOne;
            TVec vH = TOps.ShiftUp(TOps.Load(hStore.AsSpan(size - lanes)));
            TVec vHM = TOps.ShiftUp(TOps.Load(hmStore.AsSpan(size - lanes)));
            TVec vHS = TOps.ShiftUp(TOps.Load(hsStore.AsSpan(size - lanes)));
            TVec vHL = TOps.ShiftUp(TOps.Load(hlStore.AsSpan(size - lanes)));
            if (biased)
            {
                vH = TOps.Blend(vH, vBias, insertMask);
                vHM = TOps.Blend(vHM, vBias, insertMask);
                vHS = TOps.Blend(vHS, vBias, insertMask);
                vHL = TOps.Blend(vHL, vBias, insertMask);
            }

            int code = p.S2[j];
            T[] vP = profile[code], vPM = profileM[code], vPS = profileS[code];
            if (r.EndReference == j - 2)
            {
                (hMax, hLoad, hStore) = (hLoad, hStore, hMax);
                (hmMax, hmLoad, hmStore) = (hmLoad, hmStore, hmMax);
                (hsMax, hsLoad, hsStore) = (hsLoad, hsStore, hsMax);
                (hlMax, hlLoad, hlStore) = (hlLoad, hlStore, hlMax);
            }
            else
            {
                (hLoad, hStore) = (hStore, hLoad);
                (hmLoad, hmStore) = (hmStore, hmLoad);
                (hsLoad, hsStore) = (hsStore, hsLoad);
                (hlLoad, hlStore) = (hlStore, hlLoad);
            }

            for (int i = 0; i < segLen; i++)
            {
                int at = i * lanes;
                TVec vE = TOps.Load(e.AsSpan(at)), vEM = TOps.Load(em.AsSpan(at)), vES = TOps.Load(es.AsSpan(at)), vEL = TOps.Load(el.AsSpan(at));
                TVec vHDag = TOps.Adds(vH, TOps.Load(vP.AsSpan(at)));
                if (!biased)
                    vHDag = TOps.Max(vHDag, vZero);
                vH = TOps.Max(vHDag, vE);
                vH = TOps.Max(vH, vF);
                TOps.Store(vH, hStore.AsSpan(at));
                TVec condZero = TOps.Eq(vH, biased ? vBias : vZero);
                TVec case1 = TOps.Eq(vH, vHDag), case2 = TOps.Eq(vH, vF);
                vHM = TOps.Blend(TOps.Blend(vEM, vFM, case2), TOps.Adds(vHM, TOps.Load(vPM.AsSpan(at))), case1);
                vHM = TOps.Blend(vHM, biased ? vBias : vZero, condZero);
                TOps.Store(vHM, hmStore.AsSpan(at));
                vHS = TOps.Blend(TOps.Blend(vES, vFS, case2), TOps.Adds(vHS, TOps.Load(vPS.AsSpan(at))), case1);
                vHS = TOps.Blend(vHS, biased ? vBias : vZero, condZero);
                TOps.Store(vHS, hsStore.AsSpan(at));
                vHL = TOps.Blend(TOps.Blend(vEL, vFL, case2), TOps.Adds(vHL, vOne), case1);
                vHL = TOps.Blend(vHL, biased ? vBias : vZero, condZero);
                TOps.Store(vHL, hlStore.AsSpan(at));
                satMax = TOps.Max(satMax, vHM);
                satMax = TOps.Max(satMax, vHS);
                satMax = TOps.Max(satMax, vHL);
                StoreStatsStriped<TVec, T, TOps>(r, vH, vHM, vHS, vHL, i, segLen, j, p, bias);
                vMaxH = TOps.Max(vH, vMaxH);
                TVec vEFOpen = TOps.Subs(vH, gapO), vEExt = TOps.Subs(vE, gapE);
                vE = TOps.Max(vEFOpen, vEExt);
                case1 = TOps.Gt(vEFOpen, vEExt);
                vEM = TOps.Blend(vEM, vHM, case1);
                vES = TOps.Blend(vES, vHS, case1);
                vEL = TOps.Blend(TOps.Adds(vEL, vOne), TOps.Adds(vHL, vOne), case1);
                TOps.Store(vE, e.AsSpan(at));
                TOps.Store(vEM, em.AsSpan(at));
                TOps.Store(vES, es.AsSpan(at));
                TOps.Store(vEL, el.AsSpan(at));
                TVec vFExt = TOps.Subs(vF, gapE);
                vF = TOps.Max(vEFOpen, vFExt);
                case1 = TOps.Gt(vEFOpen, vFExt);
                vFM = TOps.Blend(vFM, vHM, case1);
                vFS = TOps.Blend(vFS, vHS, case1);
                vFL = TOps.Blend(TOps.Adds(vFL, vOne), TOps.Adds(vHL, vOne), case1);
                vH = TOps.Load(hLoad.AsSpan(at));
                vHM = TOps.Load(hmLoad.AsSpan(at));
                vHS = TOps.Load(hsLoad.AsSpan(at));
                vHL = TOps.Load(hlLoad.AsSpan(at));
            }

            bool settled = false;
            for (int k = 0; k < lanes && !settled; k++)
            {
                TVec vHp = TOps.ShiftUp(TOps.Load(hLoad.AsSpan(size - lanes)));
                vF = TOps.ShiftUp(vF);
                vFM = TOps.ShiftUp(vFM);
                vFS = TOps.ShiftUp(vFS);
                vFL = TOps.ShiftUp(vFL);
                if (biased)
                {
                    vHp = TOps.Blend(vHp, vBias, insertMask);
                    vF = TOps.Blend(vF, vBias, insertMask);
                    vFM = TOps.Blend(vFM, vBias, insertMask);
                    vFS = TOps.Blend(vFS, vBias, insertMask);
                    vFL = TOps.Blend(vFL, vBias1, insertMask);
                }
                else
                {
                    vF = TOps.Insert(vF, -open, 0);
                    vFL = TOps.Insert(vFL, 1, 0);
                }

                for (int i = 0; i < segLen; i++)
                {
                    int at = i * lanes;
                    vHp = TOps.Adds(vHp, TOps.Load(vP.AsSpan(at)));
                    if (!biased)
                        vHp = TOps.Max(vHp, vZero);
                    vH = TOps.Load(hStore.AsSpan(at));
                    vH = TOps.Max(vH, vF);
                    TOps.Store(vH, hStore.AsSpan(at));
                    TVec cond = TOps.AndNot(TOps.Eq(vH, vHp), TOps.Eq(vH, vF));
                    vHM = TOps.Blend(TOps.Load(hmStore.AsSpan(at)), vFM, cond);
                    TOps.Store(vHM, hmStore.AsSpan(at));
                    vHS = TOps.Blend(TOps.Load(hsStore.AsSpan(at)), vFS, cond);
                    TOps.Store(vHS, hsStore.AsSpan(at));
                    vHL = TOps.Blend(TOps.Load(hlStore.AsSpan(at)), vFL, cond);
                    TOps.Store(vHL, hlStore.AsSpan(at));
                    satMax = TOps.Max(satMax, vHM);
                    satMax = TOps.Max(satMax, vHS);
                    satMax = TOps.Max(satMax, vHL);
                    StoreStatsStriped<TVec, T, TOps>(r, vH, vHM, vHS, vHL, i, segLen, j, p, bias);
                    vMaxH = TOps.Max(vH, vMaxH);
                    TVec vEFOpen = TOps.Subs(vH, gapO), vFExt = TOps.Subs(vF, gapE);
                    if (!TOps.Any(TOps.Or(TOps.Gt(vFExt, vEFOpen), TOps.And(TOps.Eq(vFExt, vEFOpen), TOps.Gt(vFExt, biased ? vBias : vZero)))))
                    {
                        settled = true;
                        break;
                    }
                    vF = vFExt;
                    cond = TOps.Gt(vEFOpen, vFExt);
                    vFM = TOps.Blend(vFM, vHM, cond);
                    vFS = TOps.Blend(vFS, vHS, cond);
                    vFL = TOps.Blend(TOps.Adds(vFL, vOne), TOps.Adds(vHL, vOne), cond);
                    vHp = TOps.Load(hLoad.AsSpan(at));
                }
            }

            StoreStatsRow<TVec, T, TOps>(r, hStore, hmStore, hsStore, hlStore, offset * lanes, lastLane, j, bias);

            if (TOps.Any(TOps.Gt(vMaxH, vMaxHUnit)))
            {
                score = HorizontalMax<TVec, T, TOps>(vMaxH);
                if (score > maxp)
                {
                    r.Saturated = true;
                    break;
                }

                vMaxHUnit = TOps.Set1(score);
                r.EndReference = j;
            }
        }

        StoreStatsColumn<TVec, T, TOps>(r, hStore, hmStore, hsStore, hlStore, segLen, p, bias);

        if (score == MaxOf<T>() || TOps.Any(TOps.Eq(satMax, vPosLimit)))
            r.Saturated = true;

        if (r.Saturated)
        {
            score = matches = similar = length = 0;
            r.EndQuery = 0;
            r.EndReference = 0;
        }
        else
        {
            T[] best = ColumnOf(r.EndReference, j, hStore, hLoad, hMax);
            T[] bestM = ColumnOf(r.EndReference, j, hmStore, hmLoad, hmMax);
            T[] bestS = ColumnOf(r.EndReference, j, hsStore, hsLoad, hsMax);
            T[] bestL = ColumnOf(r.EndReference, j, hlStore, hlLoad, hlMax);
            r.EndQuery = n1;
            for (int i = 0; i < size; i++)
            {
                if (long.CreateTruncating(best[i]) != score)
                    continue;
                int q = i / lanes + i % lanes * segLen;
                if (q < r.EndQuery)
                {
                    r.EndQuery = q;
                    matches = long.CreateTruncating(bestM[i]);
                    similar = long.CreateTruncating(bestS[i]);
                    length = long.CreateTruncating(bestL[i]);
                }
            }
        }

        r.Score = unchecked((int)(score - bias));
        r.Matches = unchecked((int)(matches - bias));
        r.Similar = unchecked((int)(similar - bias));
        r.Length = unchecked((int)(length - bias));
        return r;
    }

    /// <summary>Traceback flags, striped, all three modes.</summary>
    private static ParasailRaw StripedTrace<TVec, T, TOps>(ParasailProblem p)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        int lanes = TOps.Lanes, n1 = p.N1, n2 = p.N2, open = p.Open, gap = p.Gap;
        bool sw = p.Local, sg = p.SemiGlobal;
        var (_, s1End, s2Beg, s2End) = p.Ends;
        int segLen = SegmentLength(n1, lanes), offset = (n1 - 1) % segLen, lastLane = (n1 - 1) / segLen;
        int size = segLen * lanes;
        var r = ParasailRaw.Create(p, false);
        T[][] profile = Profile<T>(p, lanes, p.ProfileValue);
        TVec gapO = TOps.Set1(open), gapE = TOps.Set1(gap), vZero = TOps.Zero;
        long negLimit = NegLimit<T>(p), posLimit = PosLimit<T>(p);
        TVec vNegLimit = TOps.Set1(negLimit), vPosLimit = TOps.Set1(posLimit);
        long inserted = sw ? NegInfOf<T>() : negLimit;
        TVec vZeroBits = TOps.Set1(ParasailTraceBits.Zero), vIns = TOps.Set1(ParasailTraceBits.Ins), vDel = TOps.Set1(ParasailTraceBits.Del), vDiag = TOps.Set1(ParasailTraceBits.Diag);
        TVec vDiagE = TOps.Set1(ParasailTraceBits.DiagE), vInsE = TOps.Set1(ParasailTraceBits.InsE), vDiagF = TOps.Set1(ParasailTraceBits.DiagF), vDelF = TOps.Set1(ParasailTraceBits.DelF);
        TVec vZeroMask = TOps.Set1(ParasailTraceBits.ZeroMask), vFMask = TOps.Set1(ParasailTraceBits.FMask);
        T[] hStore = new T[size], hLoad = new T[size], hMax = new T[size], e = new T[size], eaStore = new T[size], eaLoad = new T[size], ht = new T[size];
        var trace = new T[checked(size * n2)];
        long[] boundary = [];
        long score;
        if (sw)
        {
            Array.Fill(e, T.CreateTruncating(-open));
            Array.Fill(eaStore, T.CreateTruncating(-open));
            score = NegInfOf<T>();
            r.EndQuery = 0;
            r.EndReference = 0;
        }
        else
        {
            InitializeColumn<T>(p, segLen, lanes, hStore, e);
            e.CopyTo(eaStore, 0);
            boundary = Boundary<T>(p);
            score = negLimit;
            r.EndQuery = n1 - 1;
            r.EndReference = n2 - 1;
        }

        TVec satMin = vPosLimit, satMax = vNegLimit, vMaxH = sw ? vZero : vNegLimit, vMaxHUnit = vZero;
        long maxp = Trunc<T>(MaxOf<T>() - Trunc<T>(p.Matrix.Max + 1));
        for (int i = 0; i < segLen; i++)
            TOps.Store(vDiagE, trace.AsSpan(i * lanes));

        Span<T> Cell(int i, int j) => trace.AsSpan((j * segLen + i) * lanes);

        int column;
        for (column = 0; column < n2; column++)
        {
            int j = column;
            TVec vF = sw ? TOps.Subs(vZero, gapO) : vNegLimit;
            TVec vH = TOps.ShiftUp(TOps.Load(hStore.AsSpan(size - lanes)));
            if (!sw)
                vH = TOps.Insert(vH, boundary[j], 0);
            T[] vP = profile[p.S2[j]];
            if (sw && r.EndReference == j - 2)
                (hMax, hLoad, hStore) = (hLoad, hStore, hMax);
            else
                (hLoad, hStore) = (hStore, hLoad);
            (eaLoad, eaStore) = (eaStore, eaLoad);

            TVec vEFOpen = vZero, vFExt = vZero;
            for (int i = 0; i < segLen; i++)
            {
                int at = i * lanes;
                TVec vE = TOps.Load(e.AsSpan(at));
                TVec vHDag = TOps.Adds(vH, TOps.Load(vP.AsSpan(at)));
                if (sw)
                    vHDag = TOps.Max(vHDag, vZero);
                vH = TOps.Max(vHDag, vE);
                vH = TOps.Max(vH, vF);
                TOps.Store(vH, hStore.AsSpan(at));
                if (!sw)
                {
                    satMax = TOps.Max(satMax, vH);
                    satMin = TOps.Min(satMin, vH);
                    satMin = TOps.Min(satMin, vE);
                    satMin = TOps.Min(satMin, vF);
                }

                TVec all = TOps.Load(Cell(i, j));
                TVec case1 = TOps.Eq(vH, vHDag), case2 = TOps.Eq(vH, vF);
                TVec diagonal = sw ? TOps.Blend(vDiag, vZeroBits, TOps.Eq(vH, vZero)) : vDiag;
                TVec vT = TOps.Blend(TOps.Blend(vIns, vDel, case2), diagonal, case1);
                TOps.Store(vT, ht.AsSpan(at));
                TOps.Store(TOps.Or(vT, all), Cell(i, j));
                if (sw)
                    vMaxH = TOps.Max(vH, vMaxH);
                vEFOpen = TOps.Subs(vH, gapO);
                TVec vEExt = TOps.Subs(vE, gapE);
                vE = TOps.Max(vEFOpen, vEExt);
                TOps.Store(vE, e.AsSpan(at));
                TVec vEa = TOps.Load(eaLoad.AsSpan(at));
                TVec vEaExt = TOps.Subs(vEa, gapE);
                vEa = TOps.Max(vEFOpen, vEaExt);
                TOps.Store(vEa, eaStore.AsSpan(at));
                if (j + 1 < n2)
                    TOps.Store(TOps.Blend(vInsE, vDiagE, TOps.Gt(vEFOpen, vEaExt)), Cell(i, j + 1));
                vFExt = TOps.Subs(vF, gapE);
                vF = TOps.Max(vEFOpen, vFExt);
                if (i + 1 < segLen)
                {
                    TVec next = TOps.Load(Cell(i + 1, j));
                    TOps.Store(TOps.Or(TOps.Blend(vDelF, vDiagF, TOps.Gt(vEFOpen, vFExt)), next), Cell(i + 1, j));
                }

                vH = TOps.Load(hLoad.AsSpan(at));
            }

            TVec vFaExt = vFExt, vFa = vF;
            bool settled = false;
            for (int k = 0; k < lanes && !settled; k++)
            {
                long tmp = -open;
                if (!sw)
                    tmp = Clamp<T>(sg && s2Beg ? -open : boundary[j + 1] - open);
                TVec vHp = TOps.ShiftUp(TOps.Load(hLoad.AsSpan(size - lanes)));
                if (!sw)
                    vHp = TOps.Insert(vHp, boundary[j], 0);
                vEFOpen = TOps.Insert(TOps.ShiftUp(vEFOpen), tmp, 0);
                vFExt = TOps.Insert(TOps.ShiftUp(vFExt), inserted, 0);
                vF = TOps.Insert(TOps.ShiftUp(vF), tmp, 0);
                vFaExt = TOps.Insert(TOps.ShiftUp(vFaExt), inserted, 0);
                vFa = TOps.Insert(TOps.ShiftUp(vFa), tmp, 0);
                for (int i = 0; i < segLen; i++)
                {
                    int at = i * lanes;
                    vH = TOps.Load(hStore.AsSpan(at));
                    vH = TOps.Max(vH, vF);
                    TOps.Store(vH, hStore.AsSpan(at));
                    if (!sw)
                    {
                        satMin = TOps.Min(satMin, vH);
                        satMax = TOps.Max(satMax, vH);
                    }

                    vHp = TOps.Adds(vHp, TOps.Load(vP.AsSpan(at)));
                    if (sw)
                        vHp = TOps.Max(vHp, vZero);
                    TVec cond = TOps.AndNot(TOps.Eq(vH, vHp), TOps.Eq(vH, vF));
                    TVec all = TOps.Load(Cell(i, j));
                    TVec vT = TOps.Blend(TOps.Load(ht.AsSpan(at)), vDel, cond);
                    TOps.Store(vT, ht.AsSpan(at));
                    all = TOps.And(all, vZeroMask);
                    TOps.Store(TOps.Or(all, vT), Cell(i, j));
                    if (sw)
                        vMaxH = TOps.Max(vH, vMaxH);
                    all = TOps.Load(Cell(i, j));
                    TVec vFBits = TOps.Blend(vDelF, vDiagF, TOps.Gt(vEFOpen, vFaExt));
                    TOps.Store(TOps.Or(TOps.And(all, vFMask), vFBits), Cell(i, j));
                    vEFOpen = TOps.Subs(vH, gapO);
                    vFExt = TOps.Subs(vF, gapE);
                    TVec vEa = TOps.Load(eaLoad.AsSpan(at));
                    TVec vEaExt = TOps.Subs(vEa, gapE);
                    vEa = TOps.Max(vEFOpen, vEaExt);
                    TOps.Store(vEa, eaStore.AsSpan(at));
                    if (j + 1 < n2)
                        TOps.Store(TOps.Blend(vInsE, vDiagE, TOps.Gt(vEFOpen, vEaExt)), Cell(i, j + 1));
                    if (!TOps.Any(TOps.Or(TOps.Gt(vFExt, vEFOpen), TOps.Eq(vFExt, vEFOpen))))
                    {
                        settled = true;
                        break;
                    }
                    vF = vFExt;
                    vFaExt = TOps.Subs(vFa, gapE);
                    vFa = TOps.Max(vEFOpen, vFaExt);
                    vHp = TOps.Load(hLoad.AsSpan(at));
                }
            }

            if (sw)
            {
                if (TOps.Any(TOps.Gt(vMaxH, vMaxHUnit)))
                {
                    score = HorizontalMax<TVec, T, TOps>(vMaxH);
                    if (score > maxp)
                    {
                        r.Saturated = true;
                        break;
                    }

                    vMaxHUnit = TOps.Set1(score);
                    r.EndReference = j;
                }
            }
            else if (sg)
            {
                TVec lastH = TOps.Load(hStore.AsSpan(offset * lanes));
                bool improved = TOps.Get(lastH, lastLane) > TOps.Get(vMaxH, lastLane);
                vMaxH = TOps.Max(lastH, vMaxH);
                if (improved)
                    r.EndReference = j;
            }
        }

        if (sw)
        {
            if (score == MaxOf<T>())
                r.Saturated = true;
            if (r.Saturated)
            {
                score = 0;
                r.EndQuery = 0;
                r.EndReference = 0;
            }
            else
            {
                T[] best = ColumnOf(r.EndReference, column, hStore, hLoad, hMax);
                r.EndQuery = SmallestQueryPosition(best, score, segLen, lanes, n1 - 1);
            }

            r.Score = unchecked((int)score);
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
                    SemiGlobalColumn(p, segLen, lanes, hStore, null, null, null, r, ref score);
            }

            if (!sg || (!s1End && !s2End))
            {
                score = TOps.Get(TOps.Load(hStore.AsSpan(offset * lanes)), lastLane);
                r.EndReference = n2 - 1;
                r.EndQuery = n1 - 1;
            }

            r.Score = unchecked((int)score);
            if (TOps.Any(TOps.Or(TOps.Gt(vNegLimit, satMin), TOps.Gt(satMax, vPosLimit))))
                r.Saturate();
        }

        r.Trace = Unstripe(trace, p, segLen, lanes);
        return r;
    }
}
