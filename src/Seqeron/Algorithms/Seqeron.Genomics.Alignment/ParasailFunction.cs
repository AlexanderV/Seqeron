// The function names, the dispatch and the saturating (_sat) sequence follow parasail 2.6 (BSD-style licence, THIRD-PARTY-NOTICES.md).
#pragma warning disable S3358 // the name grammar reads as one chain of suffixes
using System.Runtime.Intrinsics;

namespace Seqeron.Genomics.Alignment;

/// <summary>The instruction set of a parasail kernel. Only the vector width matters to the results: 128 bits (SSE2, SSE4.1, AltiVec, NEON) or 256 bits (AVX2). The kernels here run on any processor.</summary>
public enum ParasailInstructionSet
{
    /// <summary>256-bit vectors (<c>_avx2_256</c>), the choice of parasail's dispatcher on current x86 processors.</summary>
    Avx2,

    /// <summary>128-bit vectors (<c>_sse41_128</c>).</summary>
    Sse41,

    /// <summary>128-bit vectors (<c>_sse2_128</c>).</summary>
    Sse2,

    /// <summary>128-bit vectors (<c>_altivec_128</c>).</summary>
    AltiVec,

    /// <summary>128-bit vectors (<c>_neon_128</c>).</summary>
    Neon,
}

/// <summary>The way a parasail function walks the dynamic program.</summary>
public enum ParasailVectorization
{
    /// <summary>The scalar row-wise functions (<c>parasail_sw</c>, <c>sw_stats</c>, <c>sw_trace</c> ...).</summary>
    Scalar,

    /// <summary>The prefix-scan functions (<c>_scan</c>), scalar without a width.</summary>
    Scan,

    /// <summary>Farrar's striped functions (<c>_striped</c>).</summary>
    Striped,

    /// <summary>The anti-diagonal functions (<c>_diag</c>).</summary>
    Diagonal,

    /// <summary>The experimental <c>sw_blocked</c> functions.</summary>
    Blocked,

    /// <summary><c>parasail_nw_banded</c>.</summary>
    Banded,
}

/// <summary>
/// One function of parasail's library, by its name: <c>{nw|sw|sg|sg_qb|...}[_stats][_table|_rowcol|_trace][_scan|_striped|_diag][_profile][_sse2_128|_sse41_128|_avx2_256|_altivec_128|_neon_128][_8|_16|_32|_64|_sat]</c>,
/// with or without <c>parasail_</c> (<c>sg_flags</c> takes the free end gaps as an argument), plus <c>sw_blocked</c> and <c>nw_banded</c>. <see cref="Run"/> gives the result of that function: the same score, end coordinates, statistics, tables, traceback flags and saturation flag.
/// </summary>
public sealed class ParasailFunction
{
    private static readonly string[] Bases = ["nw", "sw", "sg", "sg_qb", "sg_qe", "sg_db", "sg_de", "sg_qx", "sg_dx", "sg_qb_db", "sg_qb_de", "sg_qe_db", "sg_qe_de", "sg_flags"];

    private static readonly (string Suffix, ParasailInstructionSet Set)[] InstructionSets =
    [
        ("_sse2_128", ParasailInstructionSet.Sse2), ("_sse41_128", ParasailInstructionSet.Sse41), ("_avx2_256", ParasailInstructionSet.Avx2),
        ("_altivec_128", ParasailInstructionSet.AltiVec), ("_neon_128", ParasailInstructionSet.Neon),
    ];

    private ParasailFunction()
    {
    }

    /// <summary>The name, with the <c>parasail_</c> prefix.</summary>
    public string Name { get; private init; } = string.Empty;

    /// <summary>Global, local or semi-global.</summary>
    public ParasailMode Mode { get; private init; }

    /// <summary>The free end gaps of a semi-global function.</summary>
    public ParasailEndGaps Ends { get; private init; }

    /// <summary>A <c>sg_flags</c> function: the free end gaps are arguments of <see cref="Run"/>, not part of the name.</summary>
    public bool TakesEndGaps { get; private init; }

    /// <summary>A <c>_stats</c> function.</summary>
    public bool Statistics { get; private init; }

    /// <summary>A <c>_table</c> function.</summary>
    public bool Table { get; private init; }

    /// <summary>A <c>_rowcol</c> function.</summary>
    public bool RowCol { get; private init; }

    /// <summary>A <c>_trace</c> function.</summary>
    public bool Trace { get; private init; }

    /// <summary>A <c>_profile</c> function (the same results as the function without it).</summary>
    public bool Profile { get; private init; }

    /// <summary>The kernel family.</summary>
    public ParasailVectorization Vectorization { get; private init; }

    /// <summary>The integer width in bits of a vector function (8, 16, 32 or 64; 0 for the scalar functions and for <c>_sat</c>).</summary>
    public int Width { get; private init; }

    /// <summary>A <c>_sat</c> function: 8 bits, again with 16 if that saturated, again with 32 if that did.</summary>
    public bool Saturating { get; private init; }

    /// <summary>The instruction set the name asks for, or null when the dispatcher chooses.</summary>
    public ParasailInstructionSet? InstructionSet { get; private init; }

    /// <summary>The function of this name.</summary>
    /// <exception cref="ArgumentException">parasail has no function of the name.</exception>
    public static ParasailFunction Parse(string name) =>
        TryParse(name, out var function) ? function! : throw new ArgumentException($"'{name}' is not a parasail function name.", nameof(name));

    /// <summary>The function of this name (case-sensitive, with or without <c>parasail_</c>), or false.</summary>
    public static bool TryParse(string? name, out ParasailFunction? function)
    {
        function = null;
        if (name is null)
            return false;
        string rest = name.StartsWith("parasail_", StringComparison.Ordinal) ? name["parasail_".Length..] : name;
        string canonical = "parasail_" + rest;

        bool Cut(string suffix)
        {
            if (!rest.EndsWith(suffix, StringComparison.Ordinal))
                return false;
            rest = rest[..^suffix.Length];
            return true;
        }

        if (rest is "nw_banded" or "nw_banded_table" or "nw_banded_rowcol")
        {
            function = new ParasailFunction
            {
                Name = canonical,
                Mode = ParasailMode.Global,
                Vectorization = ParasailVectorization.Banded,
                Table = rest.EndsWith("_table", StringComparison.Ordinal),
                RowCol = rest.EndsWith("_rowcol", StringComparison.Ordinal),
            };
            return true;
        }

        int width = Cut("_8") ? 8 : Cut("_16") ? 16 : Cut("_32") ? 32 : Cut("_64") ? 64 : 0;
        bool saturating = width == 0 && Cut("_sat");
        ParasailInstructionSet? set = null;
        foreach (var (suffix, value) in InstructionSets)
        {
            if (Cut(suffix))
            {
                set = value;
                break;
            }
        }

        bool vector = width != 0 || saturating;
        if (set is not null && !vector)
            return false;
        bool profile = Cut("_profile");
        ParasailVectorization vectorization = Cut("_scan") ? ParasailVectorization.Scan
            : Cut("_striped") ? ParasailVectorization.Striped
            : Cut("_diag") ? ParasailVectorization.Diagonal
            : Cut("_blocked") ? ParasailVectorization.Blocked
            : ParasailVectorization.Scalar;
        bool table = Cut("_table");
        bool rowcol = !table && Cut("_rowcol");
        bool trace = !table && !rowcol && Cut("_trace");
        bool stats = Cut("_stats");
        if (!Bases.Contains(rest) || (stats && trace) || (profile && !(vector && vectorization is ParasailVectorization.Scan or ParasailVectorization.Striped)))
            return false;
        bool valid = vectorization switch
        {
            ParasailVectorization.Scalar => !vector,
            ParasailVectorization.Scan => true,
            ParasailVectorization.Blocked => rest == "sw" && !stats && !trace && set == ParasailInstructionSet.Sse41 && width is 16 or 32,
            _ => vector,
        };
        if (!valid)
            return false;

        var mode = rest == "nw" ? ParasailMode.Global : rest == "sw" ? ParasailMode.Local : ParasailMode.SemiGlobal;
        ParasailEndGaps ends = default;
        bool flags = rest == "sg_flags";
        if (flags && saturating)
            return false; // declared in parasail.h, but no parasail library defines them
        if (mode == ParasailMode.SemiGlobal && !flags && !ParasailEndGaps.TryParse(rest, out ends))
            return false;
        function = new ParasailFunction
        {
            Name = canonical,
            Mode = mode,
            Ends = ends,
            TakesEndGaps = flags,
            Statistics = stats,
            Table = table,
            RowCol = rowcol,
            Trace = trace,
            Profile = profile,
            Vectorization = vectorization,
            Width = width,
            Saturating = saturating,
            InstructionSet = set,
        };
        return true;
    }

    /// <summary>
    /// Runs the function.
    /// </summary>
    /// <param name="query">Sequence 1; with a position-specific matrix only the statistics, the traceback and <c>sw_blocked</c> read it, and it may otherwise be empty.</param>
    /// <param name="reference">Sequence 2.</param>
    /// <param name="open">Penalty of the first gap position (&gt;= 0).</param>
    /// <param name="gap">Penalty of each further gap position (&gt;= 0).</param>
    /// <param name="matrix">The scoring matrix.</param>
    /// <param name="ends">For a semi-global function: the free end gaps instead of those of the name; required for the <c>sg_flags</c> functions.</param>
    /// <param name="instructionSet">The vector width when the name does not give one.</param>
    /// <param name="bandWidth">The band of <c>nw_banded</c> (&gt; 0).</param>
    /// <exception cref="ArgumentException">An empty sequence, a negative penalty, a letter the matrix refuses, or an argument the function does not take.</exception>
    public ParasailResult Run(string query, string reference, int open, int gap, ParasailMatrix matrix, ParasailEndGaps? ends = null,
        ParasailInstructionSet instructionSet = ParasailInstructionSet.Avx2, int bandWidth = 0)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(matrix);
        if (open < 0 || gap < 0)
            throw new ArgumentException("The gap penalties must not be negative.");
        if (ends is not null && Mode != ParasailMode.SemiGlobal)
            throw new ArgumentException($"{Name} is not a semi-global function; it takes no end-gap flags.", nameof(ends));
        if (ends is null && TakesEndGaps)
            throw new ArgumentException($"{Name} takes the free end gaps as an argument.", nameof(ends));
        if (Vectorization == ParasailVectorization.Banded ? bandWidth <= 0 : bandWidth != 0)
            throw new ArgumentException("nw_banded, and only it, takes a band width, which must be positive.", nameof(bandWidth));

        bool needsQuery = !matrix.IsPssm || Statistics || Trace || Vectorization == ParasailVectorization.Blocked;
        int[] s1 = matrix.Encode(query), s2 = matrix.Encode(reference);
        if (s2.Length == 0 || (needsQuery && s1.Length == 0))
            throw new ArgumentException("Both sequences must be non-empty.");
        if (matrix.IsPssm && needsQuery && s1.Length != matrix.Length)
            throw new ArgumentException("With a position-specific matrix the query is the one it describes, one letter per row.", nameof(query));
        if (matrix.IsPssm && matrix.Length == 0)
            throw new ArgumentException("The position-specific matrix has no rows.", nameof(matrix));

        var problem = new ParasailProblem
        {
            Matrix = matrix,
            S1 = s1,
            S2 = s2,
            N1 = matrix.IsPssm ? matrix.Length : s1.Length,
            Open = open,
            Gap = gap,
            Mode = Mode,
            Ends = Mode == ParasailMode.SemiGlobal ? ends ?? Ends : default,
            Table = Table,
            RowCol = RowCol,
        };

        ParasailResult result;
        ParasailRaw raw;
        switch (Vectorization)
        {
            case ParasailVectorization.Scalar:
                byte[]? flags = Trace ? new byte[checked(problem.N1 * s2.Length)] : null;
                result = ParasailAligner.Run(s1, s2, open, gap, matrix, Mode, problem.Ends, new ParasailOutput(Statistics, Table, RowCol), flags);
                return Trace ? result with { Trace = new ParasailTrace(query, reference, matrix, Mode, result.EndQuery, result.EndReference, problem.N1, s2.Length, flags!) } : result;

            case ParasailVectorization.Banded:
                raw = ParasailKernels.Banded(problem, bandWidth);
                break;

            case ParasailVectorization.Blocked:
                if (matrix.IsPssm || matrix.Size > 24)
                    throw new ArgumentException("sw_blocked takes a square matrix of at most 24 columns.", nameof(matrix));
                raw = ParasailKernels.Blocked(problem, Width);
                break;

            default:
                var set = InstructionSet ?? instructionSet;
                if (Width == 0 && !Saturating)
                {
                    raw = ParasailKernels.ScalarScanRun(problem, Statistics, Trace);
                    break;
                }

                bool wide = set == ParasailInstructionSet.Avx2;
                raw = ParasailKernels.Run(problem, Vectorization, Saturating ? 8 : Width, wide, Statistics, Trace);
                if (Saturating && raw.Saturated)
                    raw = ParasailKernels.Run(problem, Vectorization, 16, wide, Statistics, Trace);
                if (Saturating && raw.Saturated)
                    raw = ParasailKernels.Run(problem, Vectorization, 32, wide, Statistics, Trace);
                break;
        }

        return ToResult(raw, query, reference, problem);
    }

    private ParasailResult ToResult(ParasailRaw raw, string query, string reference, ParasailProblem p)
    {
        int n2 = p.N2;
        static int[,]? Square(int[]? flat, int columns)
        {
            if (flat is null)
                return null;
            var table = new int[flat.Length / columns, columns];
            Buffer.BlockCopy(flat, 0, table, 0, flat.Length * sizeof(int));
            return table;
        }

        var tables = raw.ScoreTable is null
            ? null
            : new ParasailTables(Square(raw.ScoreTable, n2)!, Square(raw.MatchTable, n2), Square(raw.SimilarTable, n2), Square(raw.LengthTable, n2));
        var rowCol = raw.ScoreRow is null
            ? null
            : new ParasailRowCol(raw.ScoreRow, raw.ScoreColumn!, raw.MatchRow, raw.MatchColumn, raw.SimilarRow, raw.SimilarColumn, raw.LengthRow, raw.LengthColumn);
        return new ParasailResult(raw.Score, raw.EndQuery, raw.EndReference,
            raw.HasStatistics ? raw.Matches : null, raw.HasStatistics ? raw.Similar : null, raw.HasStatistics ? raw.Length : null, tables, rowCol)
        {
            Saturated = raw.Saturated,
            Trace = raw.Trace is null ? null : new ParasailTrace(query, reference, p.Matrix, Mode, raw.EndQuery, raw.EndReference, p.N1, n2, raw.Trace),
        };
    }

    /// <inheritdoc/>
    public override string ToString() => Name;
}

internal static partial class ParasailKernels
{
    internal static ParasailRaw ScalarScanRun(ParasailProblem p, bool statistics, bool traced) => ScalarScan(p, statistics, traced);

    /// <summary>One vector kernel of the given family and integer width over 128- or 256-bit vectors.</summary>
    internal static ParasailRaw Run(ParasailProblem p, ParasailVectorization family, int width, bool wide, bool statistics, bool traced)
    {
        if (family == ParasailVectorization.Diagonal)
            return Diagonal(p, width, (wide ? 256 : 128) / width, statistics, traced);
        return (width, wide) switch
        {
            (8, false) => Run<Vector128<sbyte>, sbyte, ParasailSimd128<sbyte>>(p, family, statistics, traced),
            (16, false) => Run<Vector128<short>, short, ParasailSimd128<short>>(p, family, statistics, traced),
            (32, false) => Run<Vector128<int>, int, ParasailSimd128<int>>(p, family, statistics, traced),
            (64, false) => Run<Vector128<long>, long, ParasailSimd128<long>>(p, family, statistics, traced),
            (8, true) => Run<Vector256<sbyte>, sbyte, ParasailSimd256<sbyte>>(p, family, statistics, traced),
            (16, true) => Run<Vector256<short>, short, ParasailSimd256<short>>(p, family, statistics, traced),
            (32, true) => Run<Vector256<int>, int, ParasailSimd256<int>>(p, family, statistics, traced),
            (64, true) => Run<Vector256<long>, long, ParasailSimd256<long>>(p, family, statistics, traced),
            _ => throw new ArgumentOutOfRangeException(nameof(width)),
        };
    }

    private static ParasailRaw Run<TVec, T, TOps>(ParasailProblem p, ParasailVectorization family, bool statistics, bool traced)
        where TVec : struct
        where T : unmanaged, System.Numerics.IBinaryInteger<T>, System.Numerics.IMinMaxValue<T>
        where TOps : struct, IParasailSimd<TVec, T>
    {
        if (family == ParasailVectorization.Scan)
            return statistics ? ScanStats<TVec, T, TOps>(p) : ScanScore<TVec, T, TOps>(p, traced);
        if (traced)
            return StripedTrace<TVec, T, TOps>(p);
        if (!statistics)
            return p.Local ? StripedScoreLocal<TVec, T, TOps>(p) : StripedScoreEnds<TVec, T, TOps>(p);
        if (!p.Local)
            return StripedStatsEnds<TVec, T, TOps>(p);
        if (p.Table || p.RowCol)
            return StripedStatsLocal<TVec, T, TOps>(p);

        // parasail's sw_stats_striped without table or rowcol (FASTSTATS): the score program finds the end, the statistics program then runs on the two prefixes.
        ParasailRaw end = StripedScoreLocal<TVec, T, TOps>(p);
        if (end.Saturated)
            return end;
        var prefix = new ParasailProblem
        {
            Matrix = p.Matrix,
            S1 = p.Matrix.IsPssm ? p.S1 : p.S1[..(end.EndQuery + 1)],
            S2 = p.S2[..(end.EndReference + 1)],
            N1 = p.Matrix.IsPssm ? p.N1 : end.EndQuery + 1,
            Open = p.Open,
            Gap = p.Gap,
            Mode = p.Mode,
        };
        ParasailRaw result = StripedStatsLocal<TVec, T, TOps>(prefix);
        result.EndQuery = end.EndQuery;
        result.EndReference = end.EndReference;
        return result;
    }
}
