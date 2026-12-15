// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// What the programs and the library functions of EMBOSS 6.6.0 do with a comparison matrix (<c>AjPMatrix</c> / <c>AjPMatrixf</c> and its <c>AjPSeqCvt</c>): a residue is converted to a code by the conversion table of the matrix
/// (<c>ajSeqcvtGetCodeK</c>: the position + 1 of the column label that starts with the character, in either case, 0 for any other character) and the score of two residues is <c>matrix[code1][code2]</c>
/// (B09 WP112b, F445). The matrix of a data file is read by <see cref="EmbossMatrix"/> (<c>ajMatrixNewFile</c>, integer scores) or <see cref="EmbossMatrixf"/> (<c>ajMatrixfNewFile</c>, real scores); a comparison matrix of the table
/// (<see cref="SubstitutionMatrix"/>) is the <see cref="SubstitutionScoring"/>.
/// </summary>
public interface IEmbossScoring
{
    /// <summary>The name the matrix was asked for (the file name: <c>ajMatrixGetName</c>).</summary>
    string Name { get; }

    /// <summary><c>ajMatrixGetSize</c>: the number of column labels + 1 (the padding row and column 0 hold zeros).</summary>
    int Size { get; }

    /// <summary><c>ajMatrixGetCodes</c>: the first character of every column label, in the case of the file.</summary>
    string Codes { get; }

    /// <summary>The number of row labels: the rows 1 ... RowCount of the matrix exist, a row beyond them does not (a program that reads it reads past the array: the reference program has no defined result).</summary>
    int RowCount { get; }

    /// <summary><c>ajSeqcvtGetCodeK</c>: the code of a residue (0 = the matrix does not know it).</summary>
    int CodeK(char ch);

    /// <summary><c>matrix[m1][m2]</c>.</summary>
    /// <exception cref="InvalidOperationException">The row <paramref name="m1"/> is beyond the rows of the matrix (the program reads past the array of row pointers; valgrind: invalid read).</exception>
    float Score(int m1, int m2);

    /// <summary>The comparison matrix as a table of integer scores over characters (the consumers that know no codes): the characters whose code is not 0, upper case, in the order of their codes; a code no character reaches (a label whose first character a later label has too) is a character of the private use area. Real scores are rounded.</summary>
    SubstitutionMatrix ToSubstitutionMatrix();
}

/// <summary>A comparison matrix of the table (<see cref="SubstitutionMatrix"/>) as the matrix of the library reads it from its data file: the codes are the positions + 1 of the letters.</summary>
public sealed class SubstitutionScoring : IEmbossScoring
{
    private readonly SubstitutionMatrix _matrix;
    private readonly string _alphabet;
    private readonly float[] _scores;

    /// <summary>The matrix of the table.</summary>
    public SubstitutionScoring(SubstitutionMatrix matrix)
    {
        ArgumentNullException.ThrowIfNull(matrix);
        _matrix = matrix;
        _alphabet = matrix.Alphabet;
        int n = _alphabet.Length;
        _scores = new float[n * n];
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
                _scores[(i * n) + j] = matrix.TryGetValue(_alphabet[i], _alphabet[j], out decimal v) ? (float)v : 0f;
        }
    }

    /// <summary>The table the scoring was made from.</summary>
    public SubstitutionMatrix Matrix => _matrix;

    /// <inheritdoc />
    public string Name => _matrix.Name;

    /// <inheritdoc />
    public int Size => _alphabet.Length + 1;

    /// <inheritdoc />
    public string Codes => _alphabet;

    /// <inheritdoc />
    public int RowCount => _alphabet.Length;

    /// <inheritdoc />
    public int CodeK(char ch)
    {
        int i = _alphabet.IndexOf(char.ToUpperInvariant(ch), StringComparison.Ordinal);
        return i < 0 ? 0 : i + 1;
    }

    /// <inheritdoc />
    public float Score(int m1, int m2)
    {
        if (m1 == 0 || m2 == 0)
            return 0f;
        return _scores[((m1 - 1) * _alphabet.Length) + m2 - 1];
    }

    /// <inheritdoc />
    public SubstitutionMatrix ToSubstitutionMatrix() => _matrix;
}
