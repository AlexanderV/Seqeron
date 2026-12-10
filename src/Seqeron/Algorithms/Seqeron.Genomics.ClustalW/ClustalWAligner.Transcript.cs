// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.ClustalW;

public static partial class ClustalWAligner
{
    /// <summary>The distance of a pair of the pairwise stage and what the program prints about it: the percent identity of the full stage or the result of the fast stage.</summary>
    internal readonly record struct ClustalWPairOutcome(double Distance, float? FullIdentity, ClustalWQuickPairwiseResult? Quick)
    {
        public static ClustalWPairOutcome Of((double Distance, float? Identity) full) => new(full.Distance, full.Identity, null);

        public static ClustalWPairOutcome Of(ClustalWQuickPairwiseResult quick) => new(quick.Distance, null, quick);

        /// <summary>Prints the pair's line (<see cref="ClustalWProcess.ReportFullPair"/> / <see cref="ClustalWProcess.ReportQuickPair"/>).</summary>
        public void Report(ClustalWProcess? process, int i, int j)
        {
            if (Quick != null)
                process?.ReportQuickPair(i, j, Quick);
            else
                process?.ReportFullPair(i, j, FullIdentity);
        }
    }

    /// <summary>
    /// <c>Alignment::alignScore</c> (the "Alignment Score N" the program prints after every multiple alignment): the BLOSUM45 x 100 score (<c>SubMatrix::getAlnScoreMatrix</c>) of the columns of every pair of rows
    /// (the sum is not reset between pairs, the last column of a row is not scored: the loop stops at <c>size - 1</c> of a vector that holds the residues from index 1), minus <c>100 * gapOpen * countGaps</c>
    /// (single precision, truncated to an integer), the total divided by 100.
    /// </summary>
    internal static int ClustalWAlignScore(IReadOnlyList<int[]> rows, float gapOpen)
    {
        var matrix = CwObjectiveMatrix.Value;
        int score = 0;
        for (int seq1 = 1; seq1 <= rows.Count; seq1++)
        {
            for (int seq2 = 1; seq2 < seq1; seq2++)
            {
                var a = rows[seq1 - 1];
                var b = rows[seq2 - 1];
                int len1 = a.Length;
                int len2 = b.Length;
                for (int i = 1; i < len1 && i < len2; i++)
                {
                    int res1 = a[i - 1];
                    int res2 = b[i - 1];
                    if (res1 >= 0 && res1 <= CwMaxAa && res2 >= 0 && res2 <= CwMaxAa)
                        score += matrix[res1, res2];
                }

                int ngaps = ClustalWCountGaps(a, b, len1);
                score = (int)((float)score - 100f * gapOpen * (float)ngaps);
            }
        }

        return score / 100;
    }

    // Alignment::countGaps: the number of gap openings of the first row against the second over columns 1 .. len - 1
    private static int ClustalWCountGaps(int[] a, int[] b, int len)
    {
        var q = new int[len + 2];
        var r = new int[len + 2];
        int g = 0;
        for (int i = 1; i < len; i++)
        {
            int qq = a[i - 1] > CwMaxAa ? 1 : 0;
            int rr = b[i - 1] > CwMaxAa ? 1 : 0;
            if ((q[i - 1] <= r[i - 1] && qq != 0 && 1 - rr != 0) || (q[i - 1] >= r[i - 1] && 1 - qq != 0 && rr != 0))
                g++;
            q[i] = qq != 0 ? q[i - 1] + 1 : 0;
            r[i] = rr != 0 ? r[i - 1] + 1 : 0;
        }

        return g;
    }
}
