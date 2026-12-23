// Port of parasail 2.6 cigar_template.c and traceback_template.c (BSD-style licence, THIRD-PARTY-NOTICES.md).
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The CIGAR of a parasail traceback (<c>parasail_result_get_cigar</c>): <c>=</c> and <c>X</c> for identical and different pairs, <c>I</c> for a query residue against a gap, <c>D</c> for a reference residue against a gap,
/// with the 0-based positions at which the alignment begins.
/// </summary>
/// <param name="Operations">The runs, first to last.</param>
/// <param name="BeginQuery">parasail <c>beg_query</c>.</param>
/// <param name="BeginReference">parasail <c>beg_ref</c>.</param>
public sealed record ParasailCigar(IReadOnlyList<(char Op, int Length)> Operations, int BeginQuery, int BeginReference)
{
    private const string Codes = "MIDNSHP=XB";

    /// <summary>The runs in the BAM encoding of parasail (<c>length &lt;&lt; 4 | code</c>, codes <c>MIDNSHP=XB</c>).</summary>
    public uint[] Encode() => [.. Operations.Select(o => (uint)o.Length << 4 | (uint)Codes.IndexOf(o.Op))];

    /// <summary>The text (<c>parasail_cigar_decode</c>), empty for an empty alignment.</summary>
    public override string ToString() => AlignmentResultCoordinates.RunText(Operations);
}

/// <summary>The three rows of a parasail traceback (<c>parasail_result_get_traceback</c>).</summary>
/// <param name="Query">The query row (<c>-</c> for gaps).</param>
/// <param name="Comparison">The match character, the positive or negative substitution character, or a space at a gap.</param>
/// <param name="Reference">The reference row.</param>
public sealed record ParasailTraceback(string Query, string Comparison, string Reference);

/// <summary>
/// The traceback flags of a <c>_trace</c> function with what is needed to walk them: the CIGAR, the aligned rows and the text of <c>parasail_traceback_generic</c>. A method returns null where parasail's function fails (the
/// flags of a saturated result need not form a path, and a semi-global result whose end lies on neither edge has none).
/// </summary>
public sealed class ParasailTrace
{
    private readonly byte[] _flags;

    internal ParasailTrace(string query, string reference, ParasailMatrix matrix, ParasailMode mode, int endQuery, int endReference, int queryLength, int referenceLength, byte[] flags)
    {
        Query = query;
        Reference = reference;
        Matrix = matrix;
        Mode = mode;
        EndQuery = endQuery;
        EndReference = endReference;
        QueryLength = queryLength;
        ReferenceLength = referenceLength;
        _flags = flags;
    }

    /// <summary>The query.</summary>
    public string Query { get; }

    /// <summary>The reference.</summary>
    public string Reference { get; }

    /// <summary>The scoring matrix.</summary>
    public ParasailMatrix Matrix { get; }

    /// <summary>Global, local or semi-global.</summary>
    public ParasailMode Mode { get; }

    /// <summary>The query end of the result.</summary>
    public int EndQuery { get; }

    /// <summary>The reference end of the result.</summary>
    public int EndReference { get; }

    /// <summary>The rows of the trace table.</summary>
    public int QueryLength { get; }

    /// <summary>The columns of the trace table.</summary>
    public int ReferenceLength { get; }

    /// <summary>The flags of cell (query <paramref name="i"/>, reference <paramref name="j"/>): parasail's <c>PARASAIL_INS</c> 1, <c>DEL</c> 2, <c>DIAG</c> 4, <c>DIAG_E</c> 8, <c>INS_E</c> 16, <c>DIAG_F</c> 32, <c>DEL_F</c> 64.</summary>
    public int this[int i, int j]
    {
        get
        {
            if ((uint)i >= (uint)QueryLength)
                throw new ArgumentOutOfRangeException(nameof(i));
            if ((uint)j >= (uint)ReferenceLength)
                throw new ArgumentOutOfRangeException(nameof(j));
            return _flags[i * ReferenceLength + j];
        }
    }

    // The same flags read against other strings: parasail_aligner prints the records it read (or the query of a PSSM), not the packed buffer it aligned.
    internal ParasailTrace WithSequences(string query, string reference) => new(query, reference, Matrix, Mode, EndQuery, EndReference, QueryLength, ReferenceLength, _flags);

    // The flags as parasail's functions read them when the caller gives another length of sequence 1 (parasail_aligner does so with a position-specific matrix: the length of a record instead of the length of the matrix).
    // A striped table (lanes > 0) is then indexed with another segment length; a cell outside the table (or in its padding rows, unless the table holds them) is marked unknown, and a walk that reads it throws.
    // claimedLength is the length the segment length follows from where the walk itself may start beyond it (parasail_ssw_profile with a position-specific matrix); by default it is queryLength, the rows of the walk.
    internal ParasailTrace Misread(string query, string reference, int queryLength, int lanes, int? claimedLength = null)
    {
        int columns = ReferenceLength;
        var flags = new byte[checked(queryLength * columns)];
        int segment = lanes > 0 ? (QueryLength + lanes - 1) / lanes : 0;
        int claimed = lanes > 0 ? ((claimedLength ?? queryLength) + lanes - 1) / lanes : 0;
        for (int i = 0; i < queryLength; i++)
        {
            for (int j = 0; j < columns; j++)
            {
                int row = i, column = j;
                if (lanes > 0)
                {
                    long at = (long)j * claimed * lanes + (long)(i % claimed) * lanes + i / claimed;
                    column = (int)Math.Min(at / ((long)segment * lanes), columns);
                    int rest = (int)(at % ((long)segment * lanes));
                    row = rest % lanes * segment + rest / lanes;
                }

                flags[i * columns + j] = row < QueryLength && column < columns ? _flags[row * columns + column] : Unknown;
            }
        }

        return new ParasailTrace(query, reference, Matrix, Mode, EndQuery, EndReference, queryLength, columns, flags);
    }

    // whether every residue pair of the walk has its query position in lowest ... highest (false for a walk that fails)
    internal bool PairsWithin(int lowest, int highest) => Walk() is { } walk && walk.Steps.TrueForAll(s => s.Kind != Step.Pair || (s.I >= lowest && s.I <= highest));

    private const byte Unknown = 0x80;

    private enum Step
    {
        /// <summary>A query residue against a reference residue.</summary>
        Pair,

        /// <summary>A reference residue against a gap.</summary>
        ReferenceOnly,

        /// <summary>A query residue against a gap.</summary>
        QueryOnly,
    }

    /// <summary>
    /// The path from the end of the result back to its start. <c>Boundary</c> steps are the gaps that lead to the corner once an edge is reached; the CIGAR keeps them for every mode, the rows not for a local alignment.
    /// </summary>
    private (List<(Step Kind, int I, int J, bool Boundary)> Steps, int BeginQuery, int BeginReference)? Walk()
    {
        int i = EndQuery, j = EndReference;
        var steps = new List<(Step, int, int, bool)>();
        if (Mode == ParasailMode.SemiGlobal)
        {
            // the free end gaps after the end cell
            if (EndQuery + 1 == QueryLength)
            {
                for (int k = ReferenceLength - 1; k > j; k--)
                    steps.Add((Step.ReferenceOnly, -1, k, false));
            }
            else if (EndReference + 1 == ReferenceLength)
            {
                for (int k = QueryLength - 1; k > i; k--)
                    steps.Add((Step.QueryOnly, k, -1, false));
            }
            else
            {
                return null;
            }
        }

        int where = ParasailTraceBits.Diag;
        while (i >= 0 || j >= 0)
        {
            if (i < 0)
            {
                for (; j >= 0; j--)
                    steps.Add((Step.ReferenceOnly, -1, j, true));
                break;
            }

            if (j < 0)
            {
                for (; i >= 0; i--)
                    steps.Add((Step.QueryOnly, i, -1, true));
                break;
            }

            int flags = _flags[i * ReferenceLength + j];
            if ((flags & Unknown) != 0)
                throw new InvalidOperationException("The walk leaves the traceback table.");
            if (where == ParasailTraceBits.Diag)
            {
                if ((flags & ParasailTraceBits.Diag) != 0)
                    steps.Add((Step.Pair, i--, j--, false));
                else if ((flags & ParasailTraceBits.Ins) != 0)
                    where = ParasailTraceBits.Ins;
                else if ((flags & ParasailTraceBits.Del) != 0)
                    where = ParasailTraceBits.Del;
                else
                    break;
            }
            else if (where == ParasailTraceBits.Ins)
            {
                steps.Add((Step.ReferenceOnly, -1, j--, false));
                if ((flags & ParasailTraceBits.DiagE) != 0)
                    where = ParasailTraceBits.Diag;
                else if ((flags & ParasailTraceBits.InsE) == 0)
                    return null;
            }
            else
            {
                steps.Add((Step.QueryOnly, i--, -1, false));
                if ((flags & ParasailTraceBits.DiagF) != 0)
                    where = ParasailTraceBits.Diag;
                else if ((flags & ParasailTraceBits.DelF) == 0)
                    return null;
            }
        }

        return (steps, i + 1, j + 1);
    }

    private static string Aliases(string? aliases, bool caseSensitive)
    {
        if (aliases is null)
            return string.Empty;
        if (aliases.Length % 2 != 0 || aliases.Length >= 256)
            throw new ArgumentException("The alias pairs need an even number of fewer than 256 characters.", nameof(aliases));
        return caseSensitive ? aliases : SequenceCase.ToUpperAscii(aliases);
    }

    // parasail compares every adjacent pair of the alias string (also across the given pairs).
    private static bool Matches(char a, char b, bool equal, string aliases)
    {
        for (int k = 0; k < aliases.Length; k++)
        {
            char next = k + 1 < aliases.Length ? aliases[k + 1] : '\0';
            if (aliases[k] == a)
                equal |= next == b;
            else if (next == a)
                equal |= aliases[k] == b;
        }

        return equal;
    }

    /// <summary><c>parasail_result_get_cigar_extra</c>.</summary>
    /// <param name="caseSensitive">Compare letters as they are (parasail ignores case by default).</param>
    /// <param name="aliases">Pairs of letters that count as identical (<c>alphabet_aliases</c>).</param>
    public ParasailCigar? GetCigar(bool caseSensitive = false, string? aliases = null)
    {
        string pairs = Aliases(aliases, caseSensitive);
        if (Walk() is not { } walk)
            return null;
        var runs = new List<(char Op, int Length)>();
        for (int k = walk.Steps.Count - 1; k >= 0; k--)
        {
            var (kind, i, j, _) = walk.Steps[k];
            char op;
            if (kind == Step.Pair)
            {
                char a = Query[i], b = Reference[j];
                if (!caseSensitive)
                {
                    a = SequenceCase.ToUpperAscii(a);
                    b = SequenceCase.ToUpperAscii(b);
                }

                op = Matches(a, b, a == b, pairs) ? '=' : 'X';
            }
            else
            {
                op = kind == Step.QueryOnly ? 'I' : 'D';
            }

            if (runs.Count > 0 && runs[^1].Op == op)
                runs[^1] = (op, runs[^1].Length + 1);
            else
                runs.Add((op, 1));
        }

        return new ParasailCigar(runs, walk.BeginQuery, walk.BeginReference);
    }

    /// <summary><c>parasail_result_get_traceback_extra</c>.</summary>
    /// <param name="match">The comparison character of identical letters.</param>
    /// <param name="positive">The character of different letters with a positive score.</param>
    /// <param name="negative">The character of the other pairs.</param>
    /// <param name="caseSensitive">Compare letters as they are.</param>
    /// <param name="aliases">Pairs of letters that count as identical.</param>
    public ParasailTraceback? GetTraceback(char match = '|', char positive = ':', char negative = '.', bool caseSensitive = false, string? aliases = null) =>
        Rows(match, positive, negative, caseSensitive, aliases)?.Traceback;

    // the three rows with the numbers of gap columns the walk put into the query and into the reference (a '-' of a sequence itself is not one of them)
    private (ParasailTraceback Traceback, int QueryGaps, int ReferenceGaps)? Rows(char match, char positive, char negative, bool caseSensitive, string? aliases)
    {
        string pairs = Aliases(aliases, caseSensitive);
        // a negative end (the anti-diagonal functions on a query shorter than the vector) makes parasail write outside its buffers
        if (EndQuery < 0 || EndReference < 0 || Walk() is not { } walk)
            return null;
        int queryGaps = 0, referenceGaps = 0;
        var query = new StringBuilder();
        var comparison = new StringBuilder();
        var reference = new StringBuilder();
        for (int k = walk.Steps.Count - 1; k >= 0; k--)
        {
            var (kind, i, j, boundary) = walk.Steps[k];
            if (boundary && Mode == ParasailMode.Local)
                continue;
            if (kind == Step.Pair)
            {
                char a = Query[i], b = Reference[j];
                bool equal = caseSensitive ? a == b : SequenceCase.ToUpperAscii(a) == SequenceCase.ToUpperAscii(b);
                query.Append(a);
                reference.Append(b);
                int row = Matrix.IsPssm ? i : Matrix.Code(a);
                if (Matches(a, b, equal, pairs))
                    comparison.Append(match);
                else
                    comparison.Append(Matrix.Score(row, Matrix.Code(b)) > 0 ? positive : negative);
            }
            else
            {
                if (kind == Step.QueryOnly)
                    referenceGaps++;
                else
                    queryGaps++;
                query.Append(kind == Step.QueryOnly ? Query[i] : '-');
                reference.Append(kind == Step.ReferenceOnly ? Reference[j] : '-');
                comparison.Append(' ');
            }
        }

        return (new ParasailTraceback(query.ToString(), comparison.ToString(), reference.ToString()), queryGaps, referenceGaps);
    }

    /// <summary>
    /// The text of <c>parasail_traceback_generic_extra2</c>: blocks of <paramref name="width"/> columns with the names, the positions, the comparison row and, with <paramref name="statistics"/>, the length, identity,
    /// similarity, gaps and <paramref name="score"/>.
    /// </summary>
    public string? Format(string queryName, string referenceName, int score, char match = '|', char positive = ':', char negative = '.', int width = 50, int nameWidth = 14, bool statistics = true,
        int integerWidth = 7, bool caseSensitive = false, string? aliases = null)
    {
        ArgumentNullException.ThrowIfNull(queryName);
        ArgumentNullException.ThrowIfNull(referenceName);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(width);
        if (Rows(match, positive, negative, caseSensitive, aliases) is not { } rows)
            return null;

        var (q, a, d) = (rows.Traceback.Query, rows.Traceback.Comparison, rows.Traceback.Reference);
        int length = a.Length;
        integerWidth = Math.Max(integerWidth, ((long)QueryLength + ReferenceLength).ToString(CultureInfo.InvariantCulture).Length);
        long queryIndex = 0, referenceIndex = 0;
        if (Mode == ParasailMode.Local)
        {
            queryIndex = EndQuery + 1L - length + rows.QueryGaps;
            referenceIndex = EndReference + 1L - length + rows.ReferenceGaps;
        }

        var sb = new StringBuilder();
        int column = Math.Max(nameWidth, 0);
        string Name(string name) => name.Length > column ? name[..column] : name.PadRight(column);
        string Number(long value) => value.ToString(CultureInfo.InvariantCulture).PadLeft(integerWidth);
        long identical = 0, similar = 0, gaps = 0;
        for (int at = 0; at < length; at += width)
        {
            int n = Math.Min(width, length - at);
            sb.Append('\n').Append(Name(referenceName)).Append(' ').Append(Number(referenceIndex + 1)).Append(' ');
            for (int k = 0; k < n; k++)
            {
                if (d[at + k] != '-')
                    referenceIndex++;
                sb.Append(d[at + k]);
            }

            sb.Append(' ').Append(Number(referenceIndex)).Append('\n');
            sb.Append(' ', Math.Max(nameWidth + 1 + integerWidth + 1, 0));
            for (int k = 0; k < n; k++)
            {
                char c = a[at + k];
                if (c == match)
                {
                    identical++;
                    similar++;
                }
                else if (c == positive)
                {
                    similar++;
                }
                else if (c != negative && c == ' ')
                {
                    gaps++;
                }

                sb.Append(c);
            }

            sb.Append('\n').Append(Name(queryName)).Append(' ').Append(Number(queryIndex + 1)).Append(' ');
            for (int k = 0; k < n; k++)
            {
                if (q[at + k] != '-')
                    queryIndex++;
                sb.Append(q[at + k]);
            }

            sb.Append(' ').Append(Number(queryIndex)).Append('\n');
        }

        if (statistics)
        {
            string Percent(long value) => (length == 0 ? "-nan" : CFormat.Fixed(100.0 * value / length, 1)).PadLeft(4);
            sb.Append('\n').Append(CultureInfo.InvariantCulture, $"Length: {length}\n");
            sb.Append(CultureInfo.InvariantCulture, $"Identity:   {Number(identical)}/{length} ({Percent(identical)}%)\n");
            sb.Append(CultureInfo.InvariantCulture, $"Similarity: {Number(similar)}/{length} ({Percent(similar)}%)\n");
            sb.Append(CultureInfo.InvariantCulture, $"Gaps:       {Number(gaps)}/{length} ({Percent(gaps)}%)\n");
            sb.Append(CultureInfo.InvariantCulture, $"Score: {score}\n");
        }

        return sb.ToString();
    }
}
