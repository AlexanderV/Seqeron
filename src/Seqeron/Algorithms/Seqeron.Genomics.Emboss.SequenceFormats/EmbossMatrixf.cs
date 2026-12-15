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
public sealed partial class EmbossMatrixf : EmbossLabelledMatrix
{
    /// <summary><c>Matrixf</c>: (rows + 1) x (columns + 1) scores; the row of a pair is its row position + 1 and the column the position of its label + 1.</summary>
    public float[][] Matrix { get; }

    private EmbossMatrixf(string name, string[] columns, string[] rows)
        : base(name, columns, rows)
    {
        Matrix = new float[rows.Length + 1][];
        for (int i = 0; i < Matrix.Length; i++)
            Matrix[i] = new float[columns.Length + 1];
    }

    /// <summary><c>matrix[m1][m2]</c> of <c>ajMatrixfGetMatrix</c>.</summary>
    /// <exception cref="InvalidOperationException">The row is beyond the rows of the matrix.</exception>
    public override float Score(int m1, int m2) => m1 >= Matrix.Length ? throw OutOfRows(m1) : Matrix[m1][m2];

    /// <inheritdoc />
    protected override float CellAt(int row, int column) => Matrix[row][column];

    /// <summary>The text of the data file <paramref name="name"/> (the work directory, <c>.embossdata/</c>, the data directory), null when the lookup finds none.</summary>
    /// <exception cref="NotSupportedException">The name is a file of the data directory whose contents this port does not hold.</exception>
    public static string? FindText(string name, IReadOnlyDictionary<string, string> files)
    {
        if (name.Length == 0)
            return null;
        if (files.TryGetValue(name, out string? text))
            return text;
        if (IsWorkDirectory(name, files))
            throw new EmbossProgramFatalException($"\n   EMBOSS An error in ajfileio.c at line 289:\nError reading from file '{name}' ferror:1 21: Is a directory\n");      // fopen opens a directory, the first read fails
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
            throw new NotSupportedException($"'{name}' is a data file of the EMBOSS data directory that is not a comparison matrix; the program reads it as one, the port does not hold its contents (the 77 files whose messages quote a line of the file: owner decision O-13, B09 WP111 Leftovers L1).");
        return null;
    }

    // the name is the work directory or a directory of it (./ and a trailing / are as typed)
    private static bool IsWorkDirectory(string name, IReadOnlyDictionary<string, string> files)
    {
        string trimmed = name;
        while (trimmed.StartsWith("./", StringComparison.Ordinal))
            trimmed = trimmed[2..];
        trimmed = trimmed.TrimEnd('/');
        if (trimmed.Length == 0 || trimmed == ".")
            return true;
        return EmbossReportArgs.ExistingDirectories(files).Contains(trimmed) || files.Keys.Any(k => k.StartsWith(trimmed + "/", StringComparison.Ordinal));
    }

    /// <summary>The text of a matrix file of the data directory that <see cref="SubstitutionMatrix"/> does not hold (<c>Epprofile</c>, <c>ENUC.4.2</c> and the nine data files that the matrix readers read all the same: the labels and the numbers); null for any other name.</summary>
    public static string? ExtraMatrixText(string name)
    {
        foreach (var (n, t) in ExtraFiles)
        {
            if (n == name)
                return t;
        }

        return null;
    }

    /// <summary>The name is a file of the data directory that is no comparison matrix of the table: a program that reads it as a matrix (<c>-matrixfile EGC.0</c>) reads whatever it holds. The port holds the contents of nine of them (<see cref="ExtraMatrixText"/>: the files whose numbers the matrix readers take); every program that reads such a file in its own format (<c>tfscan -custom</c>, <c>showseq -mfile</c>) still has none.</summary>
    public static bool IsUnheldDataFile(string name) => OtherDataFiles.Contains(name, StringComparer.Ordinal);

    // the label line and one line per row, as the data files of the matrices have them
    internal static string FileText(SubstitutionMatrix m)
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
    public static EmbossMatrixf? Parse(string name, string text, Action<string> warn) =>
        ReadFile(name, text, warn, (n, c, r) => new EmbossMatrixf(n, c, r), (m, k, order, buffer, label) =>
        {
            // the label is cut off: ajArrFloatLine reads the columns 1 ... cols of the rest of the line
            string rest = buffer[Math.Min(label.Length, buffer.Length)..];
            float[] scores = FloatLine(rest, order.Length);
            for (int i = 0; i < order.Length; i++)
                m.Matrix[k][ColumnCodeOf(order, i)] = scores[i];
        });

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
