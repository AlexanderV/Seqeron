// Port of parasail 2.6.2 src/pssw.c, the functions that emulate the SSW library (BSD-style licence, THIRD-PARTY-NOTICES.md).

namespace Seqeron.Genomics.Alignment;

/// <summary>The integer widths a <see cref="ParasailSswProfile"/> is made for (the <c>score_size</c> of <c>parasail_ssw_init</c>).</summary>
public enum ParasailSswScoreSize
{
    /// <summary>8 bits only (score_size 0): no result where 8 bits saturate.</summary>
    Bits8 = 0,

    /// <summary>16 bits only (score_size 1).</summary>
    Bits16 = 1,

    /// <summary>8 bits, and 16 bits where 8 saturate (score_size 2, what <c>parasail_ssw</c> uses).</summary>
    Both = 2,
}

/// <summary>A <c>parasail_result_ssw_t</c>: the local alignment of <c>parasail_ssw</c>.</summary>
/// <param name="Score">parasail <c>score1</c>, an unsigned 16-bit number.</param>
/// <param name="ReferenceBegin">parasail <c>ref_begin1</c>, 0-based.</param>
/// <param name="ReferenceEnd">parasail <c>ref_end1</c>, 0-based and inclusive.</param>
/// <param name="ReadBegin">parasail <c>read_begin1</c>, 0-based (the read is the query; negative where a position-specific matrix lets the reverse pass end behind the forward one).</param>
/// <param name="ReadEnd">parasail <c>read_end1</c>, 0-based and inclusive.</param>
/// <param name="Cigar">parasail <c>cigar</c> (<c>cigarLen</c> values <c>length &lt;&lt; 4 | code</c>, codes <c>MIDNSHP=XB</c>): <c>=</c>, <c>X</c>, <c>I</c> (read only), <c>D</c> (reference only).</param>
public sealed record ParasailSswResult(int Score, int ReferenceBegin, int ReferenceEnd, int ReadBegin, int ReadEnd, IReadOnlyList<uint> Cigar)
{
    /// <summary>The CIGAR as text (<c>parasail_cigar_decode</c>).</summary>
    public string CigarText => AlignmentResultCoordinates.RunText([.. Cigar.Select(c => ("MIDNSHP=XB"[(int)(c & 15)], (int)(c >> 4)))]);
}

/// <summary>
/// The SSW-library emulation of parasail: <c>parasail_ssw_init</c> (the constructor) and <c>parasail_ssw_profile</c> (<see cref="Align"/>). A local alignment is found in three runs of the striped Smith-Waterman
/// kernels: forward for the score and the end, backwards over the two prefixes for the begin, and with traceback over the aligned part for the CIGAR; each tries 8 bits and then 16. Unlike the SSW library no
/// secondary score is computed.
/// </summary>
/// <remarks>
/// With a position-specific matrix the reverse and the traceback runs use the rows of the matrix from the first one (they are not reversed or cut), and the traceback table is read with the segment length of the
/// shorter part; the port gives what parasail reads from its table and refuses the calls in which parasail would read outside the table or the query.
/// </remarks>
public sealed class ParasailSswProfile
{
    private readonly int[] _codes;
    private readonly bool _has8, _has16;

    /// <summary><c>parasail_ssw_init</c>.</summary>
    /// <param name="query">The read (parasail <c>s1</c>); with a position-specific matrix one letter per row of the matrix.</param>
    /// <param name="matrix">The scoring matrix.</param>
    /// <param name="scoreSize">The widths tried.</param>
    /// <param name="instructionSet">The vector width of the dispatcher: results depend on it (saturation, tie breaks).</param>
    /// <exception cref="ArgumentException">An empty query, or a letter the matrix refuses.</exception>
    public ParasailSswProfile(string query, ParasailMatrix matrix, ParasailSswScoreSize scoreSize = ParasailSswScoreSize.Both, ParasailInstructionSet instructionSet = ParasailInstructionSet.Avx2)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(matrix);
        if (!Enum.IsDefined(scoreSize))
            throw new ArgumentOutOfRangeException(nameof(scoreSize), "parasail_ssw_init makes a profile for the score sizes 0, 1 and 2 only.");
        if (!Enum.IsDefined(instructionSet))
            throw new ArgumentOutOfRangeException(nameof(instructionSet));
        _codes = matrix.Encode(query);
        if (_codes.Length == 0)
            throw new ArgumentException("The query must be non-empty.", nameof(query));
        if (matrix.IsPssm && _codes.Length != matrix.Length)
            throw new ArgumentException("With a position-specific matrix the query is the one it describes, one letter per row.", nameof(query));
        Query = query;
        Matrix = matrix;
        InstructionSet = instructionSet;
        _has8 = scoreSize != ParasailSswScoreSize.Bits16;
        _has16 = scoreSize != ParasailSswScoreSize.Bits8;
    }

    /// <summary>The query.</summary>
    public string Query { get; }

    /// <summary>The scoring matrix.</summary>
    public ParasailMatrix Matrix { get; }

    /// <summary>The instruction set.</summary>
    public ParasailInstructionSet InstructionSet { get; }

    /// <summary><c>parasail_ssw_profile</c>: the alignment of the query with <paramref name="reference"/>, or null where parasail returns NULL (every width it may use saturates).</summary>
    /// <param name="reference">The reference (parasail <c>s2</c>).</param>
    /// <param name="open">Penalty of the first gap position (&gt;= 0).</param>
    /// <param name="gap">Penalty of each further gap position (&gt;= 0).</param>
    /// <exception cref="ArgumentException">An empty reference, a negative penalty, or a letter the matrix refuses.</exception>
    /// <exception cref="InvalidOperationException">parasail would read outside its traceback table or the query (position-specific matrices).</exception>
    public ParasailSswResult? Align(string reference, int open, int gap)
    {
        ArgumentNullException.ThrowIfNull(reference);
        if (open < 0 || gap < 0)
            throw new ArgumentException("The gap penalties must not be negative.");
        int[] codes = Matrix.Encode(reference);
        if (codes.Length == 0)
            throw new ArgumentException("The reference must be non-empty.", nameof(reference));

        bool has8 = _has8;
        ParasailRaw? Run(int[] s1, int[] s2, bool traced)
        {
            var problem = new ParasailProblem
            {
                Matrix = Matrix,
                S1 = s1,
                S2 = s2,
                N1 = Matrix.IsPssm ? Matrix.Length : s1.Length,
                Open = open,
                Gap = gap,
                Mode = ParasailMode.Local,
                KeepTracePadding = traced && Matrix.IsPssm,
            };
            bool wide = InstructionSet == ParasailInstructionSet.Avx2;
            if (has8)
            {
                var r = ParasailKernels.Run(problem, ParasailVectorization.Striped, 8, wide, statistics: false, traced);
                if (!r.Saturated)
                    return r;
                has8 = false;                                   // the later runs do not try 8 bits again
            }

            if (_has16)
            {
                var r = ParasailKernels.Run(problem, ParasailVectorization.Striped, 16, wide, statistics: false, traced);
                if (!r.Saturated)
                    return r;
            }

            return null;
        }

        if (Run(_codes, codes, traced: false) is not { } forward)
            return null;
        if (Run(Reversed(_codes, forward.EndQuery + 1), Reversed(codes, forward.EndReference + 1), traced: false) is not { } reverse)
            return null;
        int readBegin = forward.EndQuery - reverse.EndQuery, referenceBegin = forward.EndReference - reverse.EndReference;
        int readLength = reverse.EndQuery + 1, referenceLength = reverse.EndReference + 1;
        int[] part = Matrix.IsPssm ? _codes : _codes[readBegin..(readBegin + readLength)];
        if (Run(part, codes[referenceBegin..(referenceBegin + referenceLength)], traced: true) is not { } final)
            return null;
        var cigar = Trace(final, reference.Substring(referenceBegin, referenceLength), readBegin, readLength, has8 ? 8 : 16).GetCigar()
            ?? throw new InvalidOperationException("parasail's traceback flags form no path.");
        return new ParasailSswResult((ushort)forward.Score, referenceBegin, forward.EndReference, readBegin, forward.EndQuery, cigar.Encode());
    }

    private static int[] Reversed(int[] codes, int length)
    {
        var reversed = codes[..length];
        Array.Reverse(reversed);
        return reversed;
    }

    // the traceback of the last run as parasail_result_get_cigar reads it: with &s1[readBegin] and the length of the aligned part
    private ParasailTrace Trace(ParasailRaw final, string reference, int readBegin, int readLength, int width)
    {
        int rows = final.Trace!.Length / reference.Length;
        if (!Matrix.IsPssm)
            return new ParasailTrace(Query.Substring(readBegin, readLength), reference, Matrix, ParasailMode.Local, final.EndQuery, final.EndReference, rows, reference.Length, final.Trace);

        // the table has the rows of the whole matrix (and their padding), the call names the length of the aligned part
        int walked = Math.Max(readLength, final.EndQuery + 1);
        var read = new char[walked];
        for (int i = 0; i < walked; i++)
        {
            int at = readBegin + i;
            read[i] = (uint)at < (uint)Query.Length ? Query[at] : '\0';        // the NUL of a C string; other reads outside are refused below
        }

        int lanes = (InstructionSet == ParasailInstructionSet.Avx2 ? 256 : 128) / width;
        var table = new ParasailTrace(Query, reference, Matrix, ParasailMode.Local, final.EndQuery, final.EndReference, rows, reference.Length, final.Trace);
        var trace = table.Misread(new string(read), reference, walked, lanes, readLength);
        if (!trace.PairsWithin(-readBegin, Query.Length - readBegin))       // the index behind the query is the NUL of a C string
            throw new InvalidOperationException("parasail reads outside the query: the traceback of this position-specific alignment has no defined value.");
        return trace;
    }
}

/// <summary><c>parasail_ssw</c>: the SSW-library emulation in one call (a profile for 8 and 16 bits and one alignment; see <see cref="ParasailSswProfile"/>).</summary>
public static class ParasailSsw
{
    /// <summary>The local alignment of <paramref name="query"/> with <paramref name="reference"/>, or null where parasail returns NULL (16 bits saturate).</summary>
    /// <param name="query">The read (parasail <c>s1</c>).</param>
    /// <param name="reference">The reference (parasail <c>s2</c>).</param>
    /// <param name="open">Penalty of the first gap position (&gt;= 0).</param>
    /// <param name="gap">Penalty of each further gap position (&gt;= 0).</param>
    /// <param name="matrix">The scoring matrix.</param>
    /// <param name="instructionSet">The vector width of the dispatcher.</param>
    public static ParasailSswResult? Align(string query, string reference, int open, int gap, ParasailMatrix matrix, ParasailInstructionSet instructionSet = ParasailInstructionSet.Avx2) =>
        new ParasailSswProfile(query, matrix, ParasailSswScoreSize.Both, instructionSet).Align(reference, open, gap);
}
