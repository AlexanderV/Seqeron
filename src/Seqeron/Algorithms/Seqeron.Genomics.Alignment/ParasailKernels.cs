// Port of the alignment kernels of parasail 2.6 (Jeff Daily; Copyright (c) 2015 Battelle Memorial Institute, BSD-style licence, THIRD-PARTY-NOTICES.md).
// J. Daily, "Parasail: SIMD C library for global, semi-global, and local pairwise sequence alignments", BMC Bioinformatics 17:81, 2016.
#pragma warning disable S3358, S4143 // the control flow follows the C kernels of parasail
using System.Numerics;
using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Alignment;

/// <summary>The inputs of one kernel run: the encoded sequences (parasail mapper codes), the matrix, the gap penalties and the variant.</summary>
internal sealed class ParasailProblem
{
    public required ParasailMatrix Matrix { get; init; }

    /// <summary>The codes of the query; for a position-specific matrix the codes of the query residues (statistics), possibly empty.</summary>
    public required int[] S1 { get; init; }

    public required int[] S2 { get; init; }

    /// <summary>The number of query positions (the rows of a position-specific matrix).</summary>
    public required int N1 { get; init; }

    public int N2 => S2.Length;

    public required int Open { get; init; }

    public required int Gap { get; init; }

    public required ParasailMode Mode { get; init; }

    public ParasailEndGaps Ends { get; init; }

    public bool Table { get; init; }

    public bool RowCol { get; init; }

    /// <summary>A striped trace run keeps the padding rows of its last vector (the trace then has a multiple of the lanes as its rows).</summary>
    public bool KeepTracePadding { get; init; }

    public bool Local => Mode == ParasailMode.Local;

    public bool SemiGlobal => Mode == ParasailMode.SemiGlobal;

    /// <summary>The score of query position <paramref name="i"/> against reference code <paramref name="k"/> (row = query, column = reference; the order of the scalar and anti-diagonal kernels).</summary>
    public int Sub(int i, int k) => Matrix.IsPssm
        ? Matrix.Values[Matrix.Size * Math.Min(i, N1 - 1) + k]
        : Matrix.Values[Matrix.Size * (i < N1 ? S1[i] : 0) + k];

    /// <summary>The value of the striped query profile for reference code <paramref name="k"/> at query position <paramref name="j"/> (row = reference, column = query: the order of the striped and scan kernels).</summary>
    public long ProfileValue(int k, int j) => Matrix.IsPssm
        ? Matrix.Values[Matrix.Size * j + Matrix.ProfileColumn(k)]
        : Matrix.Values[Matrix.Size * k + S1[j]];
}

/// <summary>The outputs of one kernel run.</summary>
internal sealed class ParasailRaw
{
    public int Score;
    public int EndQuery;
    public int EndReference;
    public int Matches;
    public int Similar;
    public int Length;
    public bool Saturated;
    public bool HasStatistics;

    // [query * N2 + reference]
    public int[]? ScoreTable;
    public int[]? MatchTable;
    public int[]? SimilarTable;
    public int[]? LengthTable;

    public int[]? ScoreRow;
    public int[]? ScoreColumn;
    public int[]? MatchRow;
    public int[]? MatchColumn;
    public int[]? SimilarRow;
    public int[]? SimilarColumn;
    public int[]? LengthRow;
    public int[]? LengthColumn;

    /// <summary>The traceback flags, [query * N2 + reference].</summary>
    public byte[]? Trace;

    public static ParasailRaw Create(ParasailProblem p, bool statistics)
    {
        var r = new ParasailRaw { HasStatistics = statistics };
        if (p.Table)
        {
            r.ScoreTable = new int[checked(p.N1 * p.N2)];
            if (statistics)
            {
                r.MatchTable = new int[p.N1 * p.N2];
                r.SimilarTable = new int[p.N1 * p.N2];
                r.LengthTable = new int[p.N1 * p.N2];
            }
        }

        if (p.RowCol)
        {
            r.ScoreRow = new int[p.N2];
            r.ScoreColumn = new int[p.N1];
            if (statistics)
            {
                r.MatchRow = new int[p.N2];
                r.MatchColumn = new int[p.N1];
                r.SimilarRow = new int[p.N2];
                r.SimilarColumn = new int[p.N1];
                r.LengthRow = new int[p.N2];
                r.LengthColumn = new int[p.N1];
            }
        }

        return r;
    }

    /// <summary>The end of a saturated vector run: flag set, score and ends zero (statistics zero).</summary>
    public void Saturate()
    {
        Saturated = true;
        Score = 0;
        Matches = Similar = Length = 0;
        EndQuery = EndReference = 0;
    }
}

/// <summary>The bit values of a parasail traceback cell (<c>parasail.h</c>).</summary>
internal static class ParasailTraceBits
{
    public const int Zero = 0;
    public const int Ins = 1;
    public const int Del = 2;
    public const int Diag = 4;
    public const int DiagE = 8;
    public const int InsE = 16;
    public const int DiagF = 32;
    public const int DelF = 64;
    public const int ZeroMask = 120;
    public const int FMask = 31;
}

/// <summary>The kernels. The vectorized ones are generic over the vector width and lane type; see the partial files (striped, scan, anti-diagonal, scalar).</summary>
internal static partial class ParasailKernels
{
    private const int NegInf32 = int.MinValue / 2;

    private static long MinOf<T>() where T : IBinaryInteger<T>, IMinMaxValue<T> => long.CreateTruncating(T.MinValue);

    private static long MaxOf<T>() where T : IBinaryInteger<T>, IMinMaxValue<T> => long.CreateTruncating(T.MaxValue);

    /// <summary>The C conversion to the lane type.</summary>
    private static long Trunc<T>(long value) where T : IBinaryInteger<T> => long.CreateTruncating(T.CreateTruncating(value));

    private static long Clamp<T>(long value) where T : IBinaryInteger<T>, IMinMaxValue<T> => value < MinOf<T>() ? MinOf<T>() : Trunc<T>(value);

    private static long NegLimit<T>(ParasailProblem p) where T : IBinaryInteger<T>, IMinMaxValue<T> =>
        Trunc<T>(unchecked((-p.Open < p.Matrix.Min ? MinOf<T>() + p.Open : MinOf<T>() - p.Matrix.Min) + 1));

    private static long PosLimit<T>(ParasailProblem p) where T : IBinaryInteger<T>, IMinMaxValue<T> => Trunc<T>(unchecked(MaxOf<T>() - p.Matrix.Max - 1));

    /// <summary>parasail <c>NEG_INF</c> of the lane type.</summary>
    private static long NegInfOf<T>() where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T> => Unsafe.SizeOf<T>() <= 2 ? MinOf<T>() : MinOf<T>() / 2;

    private static int SegmentLength(int n1, int lanes) => (n1 + lanes - 1) / lanes;

    /// <summary>A striped query profile: for reference code k the vectors of segment i hold query positions i + lane * segLen (zero past the end).</summary>
    private static T[][] Profile<T>(ParasailProblem p, int lanes, Func<int, int, long> value)
        where T : unmanaged, IBinaryInteger<T>
    {
        int segLen = SegmentLength(p.N1, lanes);
        var profile = new T[p.Matrix.Size][];
        for (int k = 0; k < profile.Length; k++)
        {
            var row = new T[segLen * lanes];
            for (int i = 0; i < segLen; i++)
            {
                for (int s = 0; s < lanes; s++)
                {
                    int j = i + s * segLen;
                    row[i * lanes + s] = j >= p.N1 ? T.Zero : T.CreateTruncating(value(k, j));
                }
            }

            profile[k] = row;
        }

        return profile;
    }

    private static void StoreStriped<TVec, T, TOps>(int[] table, TVec v, int i, int segLen, int j, ParasailProblem p, long bias)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        for (int s = 0; s < TOps.Lanes; s++)
        {
            int q = s * segLen + i;
            if (q < p.N1)
                table[q * p.N2 + j] = unchecked((int)(TOps.Get(v, s) - bias));
        }
    }

    private static void StoreColumn<TVec, T, TOps>(int[] column, TVec v, int i, int segLen, ParasailProblem p, long bias)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        for (int s = 0; s < TOps.Lanes; s++)
        {
            int q = s * segLen + i;
            if (q < p.N1)
                column[q] = unchecked((int)(TOps.Get(v, s) - bias));
        }
    }

    /// <summary>The dense trace of a striped trace array laid out as segLen vectors per reference position.</summary>
    private static byte[] Unstripe<T>(T[] trace, ParasailProblem p, int segLen, int lanes)
        where T : unmanaged, IBinaryInteger<T>
    {
        int rows = p.KeepTracePadding ? segLen * lanes : p.N1;
        var dense = new byte[checked(rows * p.N2)];
        for (int q = 0; q < rows; q++)
        {
            for (int j = 0; j < p.N2; j++)
                dense[q * p.N2 + j] = byte.CreateTruncating(trace[((long)j * segLen + q % segLen) * lanes + q / segLen]);
        }

        return dense;
    }

    private static long HorizontalMax<TVec, T, TOps>(TVec v)
        where TVec : struct
        where T : unmanaged, IBinaryInteger<T>, IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        long max = TOps.Get(v, 0);
        for (int s = 1; s < TOps.Lanes; s++)
            max = Math.Max(max, TOps.Get(v, s));
        return max;
    }

    /// <summary>The semi-global column search of the striped and scan kernels: the best value of the last reference column, lanes in memory order (parasail's <c>s1_end</c> loop).</summary>
    private static void SemiGlobalColumn<T>(ParasailProblem p, int segLen, int lanes, T[] h, T[]? m, T[]? s, T[]? l, ParasailRaw r, ref long score)
        where T : unmanaged, IBinaryInteger<T>
    {
        for (int i = 0; i < segLen * lanes; i++)
        {
            int q = i / lanes + i % lanes * segLen;
            if (q >= p.N1)
                continue;
            long t = long.CreateTruncating(h[i]);
            bool better = t > score;
            if (better)
            {
                score = t;
                r.EndReference = p.N2 - 1;
            }
            else if (!(t == score && r.EndReference == p.N2 - 1 && q < r.EndQuery))
            {
                continue;
            }

            r.EndQuery = q;
            if (m is not null)
            {
                r.Matches = int.CreateTruncating(m[i]);
                r.Similar = int.CreateTruncating(s![i]);
                r.Length = int.CreateTruncating(l![i]);
            }
        }
    }
}
