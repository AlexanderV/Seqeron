// SPDX-License-Identifier: GPL-2.0-or-later
// Derived from T-Coffee 13.41 (https://github.com/cbcrg/tcoffee), Copyright (C) Centre National de la Recherche Scientifique (CNRS), Cedric Notredame; GPL-2.0-or-later. ProbCons 1.12 (public domain) is hosted here too.
// Part of Seqeron.Genomics.TCoffee, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.TCoffee;

using Seqeron.Genomics.ClustalW;
using static Seqeron.Genomics.ClustalW.ClustalWAligner;

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Alignment.SequenceAligner;

/// <summary>
/// The triangular score vectors <c>blosum62mt</c> / <c>blosum50mt</c> of T-Coffee 13.41 (<c>matrices.h</c>), over the 23 letters
/// "abcdefghiklmnpqrstvwxyz" (row a holds a + 1 cells). Transcribed by a script from the Debian source package, 276 values each.
/// </summary>
internal static class TcMatrixTables
{
    // blosum62mt is the canonical BLOSUM62 (EBLOSUM62) on the 23 letters of the header: cell for cell equal (pinned by TCoffeeBlosum62Mt_VersusCanonical_WP97_Tests),
    // so it is derived from SubstitutionMatrix.Blosum62 and not kept as a second literal.
    public static readonly int[] Blosum62Mt = BuildBlosum62Mt();

    private static int[] BuildBlosum62Mt()
    {
        const string letters = "abcdefghiklmnpqrstvwxyz";
        var triangle = new int[(letters.Length * (letters.Length + 1)) / 2];
        for (int a = 0; a < letters.Length; a++)
            for (int b = 0; b <= a; b++)
                triangle[(a * a + a) / 2 + b] = SubstitutionMatrix.Blosum62.GetScore(char.ToUpperInvariant(letters[a]), char.ToUpperInvariant(letters[b]));
        return triangle;
    }

    public static readonly int[] Blosum50Mt =
    {
        5, -2, 5, -1, -3, 13, -2, 5, -4, 8, -1, 1, -3, 2, 6, -3, -4, -2, -5, -3, 8, 0, -1,
        -3, -1, -3, -4, 8, -2, 0, -3, -1, 0, -1, -2, 10, -1, -4, -2, -4, -4, 0, -4, -4, 5, -1,
        0, -3, -1, 1, -4, -2, 0, -3, 6, -2, -4, -2, -4, -3, 1, -4, -3, 2, -3, 5, -1, -3, -2,
        -4, -2, 0, -3, -1, 2, -2, 3, 7, -1, 4, -2, 2, 0, -4, 0, 1, -3, 0, -4, -2, 7, -1,
        -2, -4, -1, -1, -4, -2, -2, -3, -1, -4, -3, -2, 10, -1, 0, -3, 0, 2, -4, -2, 1, -3, 2,
        -2, 0, 0, -1, 7, -2, -1, -4, -2, 0, -3, -3, 0, -4, 3, -3, -2, -1, -3, 1, 7, 1, 0,
        -1, 0, -1, -3, 0, -1, -3, 0, -3, -2, 1, -1, 0, -1, 5, 0, 0, -1, -1, -1, -2, -2, -2,
        -1, -1, -1, -1, 0, -1, -1, -1, 2, 5, 0, -4, -1, -4, -3, -1, -4, -4, 4, -3, 1, 1, -3,
        -3, -3, -3, -2, 0, 5, -3, -5, -5, -5, -3, 1, -3, -3, -3, -3, -2, -1, -4, -4, -1, -3, -4,
        -3, -3, 15, -1, -1, -2, -1, -1, -2, -2, -1, -1, -1, -1, -1, -1, -2, -1, -1, -1, 0, -1, -3,
        -1, -2, -3, -3, -3, -2, 4, -3, 2, -1, -2, -1, 0, -2, -3, -1, -1, -2, -2, -1, 2, -1, 8,
        -1, 2, -3, 1, 5, -4, -2, 0, -3, 1, -3, -1, 0, -1, 4, 0, 0, -1, -3, -2, -1, -2, 5,
    };
}
