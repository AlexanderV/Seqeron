// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAligner;

/// <summary>
/// The EMBOSS <c>AjPMatrixf</c> + <c>AjPSeqCvt</c> pair: the single-precision score of two residues through the matrix's own symbol codes. A residue that is not in the matrix (the program's conversion table
/// maps it to a symbol that scores 0) has the extra code <see cref="UnknownCode"/>; both cases of a letter have the same code. One table serves needle, water, supermatcher, needleall and the similarity count.
/// </summary>
public sealed class EmbossScoreTable
{
    private readonly string? _alphabet;
    private readonly IEmbossScoring? _scoring;
    private readonly int _rows;
    private readonly int _cols;
    private readonly float[] _sub;

    public EmbossScoreTable(SubstitutionMatrix matrix)
    {
        ArgumentNullException.ThrowIfNull(matrix);
        _alphabet = matrix.Alphabet;
        _rows = _cols = _alphabet.Length + 1;
        _sub = new float[_rows * _cols];
        for (int i = 0; i < _alphabet.Length; i++)
            for (int j = 0; j < _alphabet.Length; j++)
                _sub[(i * _cols) + j] = matrix.TryGetScore(_alphabet[i], _alphabet[j], out int sc) ? sc : 0;
    }

    /// <summary>
    /// The table of a matrix as the library reads it from its data file (<c>ajMatrixfNewFile</c>: <see cref="EmbossMatrixf"/>, or any <see cref="IEmbossScoring"/>): a residue has the code of the conversion table of the matrix (0 = the matrix does not know it:
    /// row and column 0 hold zeros) and the score of two codes is <c>sub[m1][m2]</c>; a code beyond the rows of the matrix is a read past the array (<see cref="InvalidOperationException"/>: the reference program has no defined result).
    /// A comparison matrix of the table (<see cref="SubstitutionScoring"/>) gives the table of <see cref="EmbossScoreTable(SubstitutionMatrix)"/>.
    /// </summary>
    public EmbossScoreTable(IEmbossScoring scoring)
    {
        ArgumentNullException.ThrowIfNull(scoring);
        if (scoring is SubstitutionScoring table)
        {
            var t = new EmbossScoreTable(table.Matrix);
            _alphabet = t._alphabet;
            _rows = t._rows;
            _cols = t._cols;
            _sub = t._sub;
            return;
        }

        _scoring = scoring;
        _rows = scoring.RowCount + 1;
        _cols = scoring.Size;
        _sub = new float[_rows * _cols];
        for (int i = 0; i < _rows; i++)
            for (int j = 0; j < _cols; j++)
                _sub[(i * _cols) + j] = scoring.Score(i, j);
    }

    /// <summary>The code of a residue that the matrix does not contain.</summary>
    public int UnknownCode => _alphabet is null ? 0 : _alphabet.Length;

    /// <summary>The matrix symbol code of a residue (<c>ajSeqcvtGetCodeK</c>).</summary>
    public int Code(char c)
    {
        if (_scoring is not null)
            return _scoring.CodeK(c);
        int k = _alphabet!.IndexOf(char.ToUpperInvariant(c), StringComparison.Ordinal);
        return k < 0 ? _alphabet.Length : k;
    }

    /// <summary>The codes of every residue of a sequence.</summary>
    public int[] Codes(string s)
    {
        var r = new int[s.Length];
        for (int i = 0; i < r.Length; i++)
            r[i] = Code(s[i]);
        return r;
    }

    /// <summary>The score of two symbol codes.</summary>
    public float Score(int x, int y)
    {
        if (x >= _rows)
            throw new InvalidOperationException($"The matrix has {_rows} rows: the program reads the row {x} past the array of rows (valgrind: invalid read), it has no defined result.");
        return _sub[(x * _cols) + y];
    }

    /// <summary>The score of two residues.</summary>
    public float Score(char a, char b) => Score(Code(a), Code(b));
}
