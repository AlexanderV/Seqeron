// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S1066
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The labels and the conversion table that <c>ajMatrixNewAsym</c> / <c>ajMatrixfNewAsym</c> (<c>ajmatrices.c</c>) and <c>ajSeqcvtNewStrAsym</c> (<c>ajseq.c</c>) make of a matrix file, and the two passes over the text of the file that
/// <c>ajMatrixNewFile</c> and <c>ajMatrixfNewFile</c> have in common (B09 WP112b, F445): the first pass counts the row labels (the first word of every line but the first that is neither a comment nor empty), the second reads the label line
/// and the rows. The conversion table maps the first character of every column label, in either case, to the position of the label + 1 (a later label with the same first character takes the code over); the row of a label is the position + 1 of
/// the first row label that equals it. The matrix has (rows + 1) x (columns + 1) cells: row and column 0 are the padding that holds zeros.
/// </summary>
public abstract class EmbossLabelledMatrix : IEmbossScoring
{
    private readonly string[] _columnLabels;
    private readonly string[] _rowLabels;
    private readonly int[] _table = new int[256];

    /// <summary>Creates the labels and the conversion table (<c>ajSeqcvtNewStrAsym</c>).</summary>
    /// <param name="name">The name the matrix was asked for.</param>
    /// <param name="columns">The column labels (the first line of the file).</param>
    /// <param name="rows">The row labels (the first word of every other line).</param>
    protected EmbossLabelledMatrix(string name, string[] columns, string[] rows)
    {
        Name = name;
        _columnLabels = columns;
        _rowLabels = rows;
        for (int i = 0; i < columns.Length; i++)
        {
            char c = columns[i].Length > 0 ? columns[i][0] : '\0';
            if (c < 128)
            {
                _table[char.ToUpperInvariant(c)] = i + 1;
                _table[char.ToLowerInvariant(c)] = i + 1;
            }
        }
    }

    /// <inheritdoc />
    public string Name { get; }

    /// <summary>The number of row labels (the lines after the first line) the first pass counted: the matrix has this many rows + 1.</summary>
    public int RowCount => _rowLabels.Length;

    /// <summary>The number of column labels.</summary>
    public int ColumnCount => _columnLabels.Length;

    /// <inheritdoc />
    public int Size => _columnLabels.Length + 1;

    /// <inheritdoc />
    public string Codes => string.Concat(_columnLabels.Select(l => l.Length > 0 ? l[0] : '\0'));

    /// <summary><c>ajSeqcvtGetCodeK</c>: the position of the column label that starts with the character (1 ...), 0 when there is none.</summary>
    public int CodeK(char ch) => ch < 256 ? _table[ch] : 0;

    /// <inheritdoc />
    public abstract float Score(int m1, int m2);

    /// <summary>The exception of a read of a row that the matrix does not have.</summary>
    protected InvalidOperationException OutOfRows(int m1) =>
        new($"The matrix '{Name}' has {RowCount + 1} rows (the row labels of the file + 1): the program reads the row {m1} past the array of rows (valgrind: invalid read), it has no defined result.");

    /// <summary>The value of a cell of the matrix (the row and the column exist).</summary>
    protected abstract float CellAt(int row, int column);

    /// <inheritdoc />
    public SubstitutionMatrix ToSubstitutionMatrix()
    {
        // the characters that have a code, upper case, in the order of their codes (a code that no character reaches is dropped)
        var chars = new List<(int Code, char Ch)>();
        for (char c = '\0'; c < 128; c++)
        {
            if (_table[c] != 0 && !char.IsAsciiLetterLower(c))
                chars.Add((_table[c], c));
        }

        chars.Sort((x, y) => x.Code.CompareTo(y.Code));
        if (chars.Count == 0)
            chars.Add((0, '\u0001'));
        string alphabet = string.Concat(chars.Select(x => x.Ch));
        var scores = new int[chars.Count, chars.Count];
        for (int i = 0; i < chars.Count; i++)
        {
            for (int j = 0; j < chars.Count; j++)
            {
                int a = chars[i].Code, b = chars[j].Code;
                if (a != 0 && b != 0 && a <= RowCount)
                    scores[i, j] = (int)Math.Round(CellAt(a, b));
            }
        }

        return new SubstitutionMatrix(Name, alphabet, scores);
    }

    // ---------------------------------------------------------------------------------------------------------------- the file

    /// <summary>
    /// The two passes of <c>ajMatrixNewFile</c> / <c>ajMatrixfNewFile</c> over the text of the file; null when the file has no label line.
    /// </summary>
    /// <param name="name">The name of the matrix.</param>
    /// <param name="text">The text of the file.</param>
    /// <param name="warn">The message of <c>ajWarn</c>.</param>
    /// <param name="create">Makes the matrix of the labels (the column labels of the first line, the row labels of the first pass).</param>
    /// <param name="fillRow">Reads the scores of a row: the matrix, the row (the position of its label + 1), the column labels, the line (white space cut: <c>ajStrRemoveWhiteExcess</c>) and its label.</param>
    protected static T? ReadFile<T>(string name, string text, Action<string> warn, Func<string, string[], string[], T> create, Action<T, int, string[], string, string> fillRow)
        where T : EmbossLabelledMatrix
    {
        var lines = Lines(text);
        // the first pass: the row labels (the first word of every line but the first that is neither a comment nor empty)
        var rowLabels = new List<string>();
        bool first = true;
        foreach (string line in lines)
        {
            if (line[0] == '#' || line[0] == '\n')
                continue;
            if (first)
                first = false;
            else
                rowLabels.Add(FirstWord(line));
        }

        T? ret = null;
        string[] order = [];
        first = true;
        foreach (string raw in lines)
        {
            string buffer = RemoveWhiteExcess(raw);
            if (buffer.Length == 0 || buffer[0] == '#')
                continue;
            if (first)
            {
                order = Tokens(buffer, " :\t\n");
                ret = create(name, order, [.. rowLabels]);
                first = false;
                continue;
            }

            string label = FirstWord(buffer);
            int k = Array.IndexOf(ret!._rowLabels, label) + 1;
            if (k == 0)
                warn("Sequence character string not found in ajSeqcvtGetCodeS");
            fillRow(ret, k, order, buffer, label);
        }

        return ret is { ColumnCount: > 0 } ? ret : null;
    }

    /// <summary><c>ajSeqcvtGetCodeAsymS</c>: the position of the first column label equal to the string (1 ...).</summary>
    protected static int ColumnCodeOf(string[] order, int i) => Array.IndexOf(order, order[i]) + 1;

    // ajReadline: the lines with their newline; a last line without one is a line as well
    internal static List<string> Lines(string text)
    {
        var lines = new List<string>();
        int pos = 0;
        while (pos < text.Length)
        {
            int nl = text.IndexOf('\n', pos);
            if (nl < 0)
            {
                lines.Add(text[pos..]);
                break;
            }

            lines.Add(text.Substring(pos, nl - pos + 1));
            pos = nl + 1;
        }

        return lines;
    }

    // ajFmtScanC "%S": the first word (a run of characters that are not white space after leading white space)
    internal static string FirstWord(string line)
    {
        int i = 0;
        while (i < line.Length && IsSpace(line[i]))
            i++;
        int start = i;
        while (i < line.Length && !IsSpace(line[i]))
            i++;
        return line[start..i];
    }

    private static bool IsSpace(char c) => c is ' ' or '\t' or '\n' or '\r' or '\f' or '\v';

    /// <summary><c>ajStrRemoveWhiteExcess</c>: tabs, newlines and carriage returns become blanks; leading and trailing blanks go and every run of blanks becomes one.</summary>
    public static string RemoveWhiteExcess(string s)
    {
        var sb = new StringBuilder(s.Length);
        bool pendingSpace = false;
        foreach (char ch in s)
        {
            char c = ch is '\t' or '\n' or '\r' ? ' ' : ch;
            if (c == ' ')
            {
                pendingSpace = sb.Length > 0;
                continue;
            }

            if (pendingSpace)
                sb.Append(' ');
            pendingSpace = false;
            sb.Append(c);
        }

        return sb.ToString();
    }

    // ajSysFuncStrtok / ajStrTokenNextParseC: the runs of characters that are not delimiters
    internal static string[] Tokens(string s, string delimiters)
    {
        var tokens = new List<string>();
        int i = 0;
        while (i < s.Length)
        {
            while (i < s.Length && delimiters.Contains(s[i], StringComparison.Ordinal))
                i++;
            if (i >= s.Length)
                break;
            int start = i;
            while (i < s.Length && !delimiters.Contains(s[i], StringComparison.Ordinal))
                i++;
            tokens.Add(s[start..i]);
        }

        return [.. tokens];
    }
}
