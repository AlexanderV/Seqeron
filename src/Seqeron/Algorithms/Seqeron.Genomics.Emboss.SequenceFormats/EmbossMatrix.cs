// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// A comparison matrix with integer scores, as <c>ajMatrixNewFile</c> (<c>ajmatrices.c</c>) reads it from a data file (B09 WP112b, F445): the same two passes as the real-valued <see cref="EmbossMatrixf"/>, but the scores of a row are the
/// tokens 2 ... columns + 1 of the whole line (the first token is taken to be the label, whatever the delimiters <c>" :\t\n"</c> make of it) converted by <c>ajStrToInt</c>, and the rest of the line is not looked at. A file that is no matrix
/// is read all the same: <c>Esig.euk</c> has the labels <c>Sample 161 aligned sequences</c> and four scores of every row (the real numbers behind them are never read), <c>tp400_prot</c> one column and its second token.
/// </summary>
public sealed class EmbossMatrix : EmbossLabelledMatrix
{
    /// <summary><c>Matrix</c>: (rows + 1) x (columns + 1) scores; the row of a pair is its row position + 1 and the column the position of its label + 1.</summary>
    public int[][] Matrix { get; }

    private EmbossMatrix(string name, string[] columns, string[] rows)
        : base(name, columns, rows)
    {
        Matrix = new int[rows.Length + 1][];
        for (int i = 0; i < Matrix.Length; i++)
            Matrix[i] = new int[columns.Length + 1];
    }

    /// <summary><c>matrix[m1][m2]</c> of <c>ajMatrixGetMatrix</c>.</summary>
    /// <exception cref="InvalidOperationException">The row is beyond the rows of the matrix.</exception>
    public override float Score(int m1, int m2) => m1 >= Matrix.Length ? throw OutOfRows(m1) : Matrix[m1][m2];

    /// <inheritdoc />
    protected override float CellAt(int row, int column) => Matrix[row][column];

    /// <summary>
    /// <c>ajMatrixNewFile</c>: reads the matrix; null when the file is not found or has no label line.
    /// </summary>
    /// <param name="name">The file name.</param>
    /// <param name="files">The files of the work directory by name.</param>
    /// <param name="warn">The message of <c>ajWarn</c> (a row label the conversion table does not know).</param>
    /// <exception cref="EmbossProgramFatalException">A row has fewer tokens than the label line has labels + 1, or a score is no integer (<c>ajArrIntLine</c>).</exception>
    public static EmbossMatrix? NewFile(string name, IReadOnlyDictionary<string, string> files, Action<string> warn)
    {
        string? text = EmbossMatrixf.FindText(name, files);
        return text is null ? null : Parse(name, text, warn);
    }

    /// <summary><see cref="NewFile"/> for the text of the file.</summary>
    public static EmbossMatrix? Parse(string name, string text, Action<string> warn) =>
        ReadFile(name, text, warn, (n, c, r) => new EmbossMatrix(n, c, r), (m, k, order, buffer, label) =>
        {
            int[] scores = IntLine(buffer, order.Length);
            for (int i = 0; i < order.Length; i++)
                m.Matrix[k][ColumnCodeOf(order, i)] = scores[i];
        });

    // ajArrIntLine(buffer, " :\t\n", 2, cols + 1)
    private static int[] IntLine(string line, int cols)
    {
        var tokens = Tokens(line, " :\t\n");
        var ret = new int[cols];
        for (int i = 0; i < cols; i++)
        {
            if (i + 1 >= tokens.Length)
                throw new EmbossProgramFatalException($"\n   EMBOSS An error in ajarr.c at line 2372:\nToken missing {i + 2} of {cols + 1} expected in line:\n{line}");
            if (!CStr.ToInt(tokens[i + 1], out ret[i]))
                throw new EmbossProgramFatalException($"\n   EMBOSS An error in ajarr.c at line 2376:\nBad integer array conversion {i + 2} of {cols + 1} ({tokens[i + 1]}) in line:\n{line}");
        }

        return ret;
    }
}
