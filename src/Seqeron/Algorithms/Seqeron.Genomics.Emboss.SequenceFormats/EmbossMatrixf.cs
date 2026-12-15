// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S1066
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// A comparison matrix with real scores, as <c>ajMatrixfNewFile</c> (<c>ajmatrices.c</c>) reads it from a data file (B09 WP111, F439): the first line that is neither a comment nor empty lists the column labels, every following one a row label and
/// its scores; the matrix is indexed by the position of the row (1 ...) and, for a column, by the position of its label (the conversion table <c>ajSeqcvtNewStrAsym</c> maps the first character of a label, in either case, to that position);
/// a pair that is not in the matrix scores 0 (the padding row and column 0, and the cells the file does not set). The data file is looked up as <c>ajDatafileNewInNameS</c> does: the work directory, <c>.embossdata/</c>, then the data directory of the program.
/// </summary>
public sealed partial class EmbossMatrixf
{
    private readonly string[] _columnLabels;
    private readonly string[] _rowLabels;
    private readonly int[] _table = new int[256];

    /// <summary>The name the matrix was asked for (the file name).</summary>
    public string Name { get; }

    /// <summary><c>Matrixf</c>: (rows + 1) x (columns + 1) scores; the row of a pair is its row position + 1 and the column the position of its label + 1.</summary>
    public float[][] Matrix { get; }

    /// <summary>The number of row labels (the lines after the first line) the first pass counted: the matrix has this many rows + 1.</summary>
    public int RowCount => _rowLabels.Length;

    /// <summary>The number of column labels.</summary>
    public int ColumnCount => _columnLabels.Length;

    private EmbossMatrixf(string name, string[] columns, string[] rows)
    {
        Name = name;
        _columnLabels = columns;
        _rowLabels = rows;
        Matrix = new float[rows.Length + 1][];
        for (int i = 0; i < Matrix.Length; i++)
            Matrix[i] = new float[columns.Length + 1];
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

    /// <summary><c>ajSeqcvtGetCodeK</c>: the position of the column label that starts with the character (1 ...), 0 when there is none.</summary>
    public int CodeK(char ch) => ch < 256 ? _table[ch] : 0;

    /// <summary>The text of the data file <paramref name="name"/> (the work directory, <c>.embossdata/</c>, the data directory), null when the lookup finds none.</summary>
    /// <exception cref="NotSupportedException">The name is a file of the data directory whose contents this port does not hold.</exception>
    public static string? FindText(string name, IReadOnlyDictionary<string, string> files)
    {
        if (name.Length == 0)
            return null;
        if (files.TryGetValue(name, out string? text))
            return text;
        if (files.TryGetValue(".embossdata/" + name, out text))
            return text;
        if (SubstitutionMatrix.BuiltInNames.Contains(name, StringComparer.Ordinal) && SubstitutionMatrix.TryGet(name, out var m))
            return FileText(m);
        foreach (var (n, t) in ExtraFiles)
        {
            if (n == name)
                return t;
        }

        if (OtherDataFiles.Contains(name, StringComparer.Ordinal))
            throw new NotSupportedException($"'{name}' is a data file of the EMBOSS data directory that is not a comparison matrix; the program reads it as one, the port does not hold its contents.");
        return null;
    }

    /// <summary>The text of a comparison matrix of the data directory that <see cref="SubstitutionMatrix"/> does not hold (<c>Epprofile</c>, <c>ENUC.4.2</c>: the labels and the numbers); null for any other name.</summary>
    public static string? ExtraMatrixText(string name)
    {
        foreach (var (n, t) in ExtraFiles)
        {
            if (n == name)
                return t;
        }

        return null;
    }

    /// <summary>The name is a file of the data directory that is no comparison matrix of the table: a program that reads it as a matrix (<c>-matrixfile EGC.0</c>) reads whatever it holds, the port does not hold its contents.</summary>
    public static bool IsUnheldDataFile(string name) => OtherDataFiles.Contains(name, StringComparer.Ordinal);

    // the label line and one line per row, as the data files of the matrices have them
    private static string FileText(SubstitutionMatrix m)
    {
        var sb = new StringBuilder();
        sb.Append(' ').Append(string.Join(' ', m.Alphabet.Select(c => c.ToString()))).Append('\n');
        for (int i = 0; i < m.Alphabet.Length; i++)
        {
            sb.Append(m.Alphabet[i]);
            for (int j = 0; j < m.Alphabet.Length; j++)
                sb.Append(' ').Append(m.ScoreAt(i, j).ToString(CultureInfo.InvariantCulture));
            sb.Append('\n');
        }

        return sb.ToString();
    }

    /// <summary>
    /// <c>ajMatrixfNewFile</c>: reads the matrix; null when the file is not found or has no label line.
    /// </summary>
    /// <param name="name">The file name.</param>
    /// <param name="files">The files of the work directory by name.</param>
    /// <param name="warn">The message of <c>ajWarn</c> (a row label the conversion table does not know).</param>
    /// <exception cref="EmbossProgramFatalException">A row has fewer scores than the label line has labels, or a score is no number (<c>ajArrFloatLine</c>).</exception>
    public static EmbossMatrixf? NewFile(string name, IReadOnlyDictionary<string, string> files, Action<string> warn)
    {
        string? text = FindText(name, files);
        return text is null ? null : Parse(name, text, warn);
    }

    /// <summary><see cref="NewFile"/> for the text of the file.</summary>
    public static EmbossMatrixf? Parse(string name, string text, Action<string> warn)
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

        EmbossMatrixf? ret = null;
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
                ret = new EmbossMatrixf(name, order, [.. rowLabels]);
                first = false;
                continue;
            }

            string label = FirstWord(buffer);
            int k = Array.IndexOf(ret!._rowLabels, label) + 1;
            if (k == 0)
                warn("Sequence character string not found in ajSeqcvtGetCodeS");
            string rest = buffer[Math.Min(label.Length, buffer.Length)..];
            float[] scores = FloatLine(rest, order.Length);
            for (int i = 0; i < order.Length; i++)
            {
                int col = Array.IndexOf(order, order[i]) + 1;
                ret.Matrix[k][col] = scores[i];
            }
        }

        return ret is { ColumnCount: > 0 } ? ret : null;
    }

    // ajReadline: the lines with their newline; a last line without one is a line as well
    private static List<string> Lines(string text)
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
    private static string FirstWord(string line)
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
    private static string[] Tokens(string s, string delimiters)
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

    // ajArrFloatLine(line, " :\t\n", 1, cols)
    private static float[] FloatLine(string line, int cols)
    {
        string tmp = RemoveWhiteExcess(line);
        var tokens = Tokens(tmp, " :\t\n");
        var ret = new float[cols];
        for (int i = 0; i < cols; i++)
        {
            if (i >= tokens.Length)
                throw new EmbossProgramFatalException($"\n   EMBOSS An error in ajarr.c at line 2432:\nToken missing {i + 1} of {cols} expected in line:\n{line}");
            if (!CStr.ToFloat(tokens[i], out ret[i]))
                throw new EmbossProgramFatalException($"\n   EMBOSS An error in ajarr.c at line 2436:\nBad float conversion {i + 1} of {cols} ({tokens[i]}) in line:\n{line}");
        }

        return ret;
    }
}
