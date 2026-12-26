// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.

// B09 WP97 F388 (answer to B10-to-B09-requests item 2, "grep for duplicate EMBOSS merger / overlap ports"): the GPL port EmbossPairwisePrograms.Merger
// (embAlignPathCalc + embAlignWalkNWMatrix in single precision, with the program's errbounds traceback) and the MIT OverlapAlignment.OverlapMode.AllEndsFree
// (exact three-state Gotoh in double) compute the same alignment in the regime EMBOSS is used in and differ where EMBOSS's own program is not an exact optimiser.
// Measured on seeded random DNA with EDNAFULL (3000 pairs each):
//   gap open / extend 50/5, 10/0.5, 12/4 : identical region, rows and offsets in 3000 / 3000 pairs, three times;
//   gap open = extend (3/3)              : 373 pairs differ, fractional gaps (7.3/0.7, float32 sums) : 195 pairs differ - always in favour of the exact
//                                          optimiser (OverlapAlignment's score is never below the program's).
// Decision: both stay. The port has to reproduce the program's results for ANY accepted penalty (merger 6.6.0 oracle, 400 pairs), including its float32 quirks (the GPL assembly could call the MIT one, but then
// 373 + 195 of 6000 pairs above would change); OverlapAlignment is the exact algorithm (ABySS / assembly use). The numbers
// above are the standing proof that they cannot be merged without changing one of the two oracle-locked behaviours.

using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class EmbossMerger_VersusOverlapAlignment_WP97_Tests
{
    private static (int Total, int Same, int OverlapBelow) Compare(double gapOpen, double gapExtend)
    {
        var rng = new Random(777);
        string Rand(int n) => new([.. Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)])]);
        int total = 0, same = 0, below = 0;
        for (int t = 0; t < 3000; t++)
        {
            string a = Rand(rng.Next(2, 24)), b = Rand(rng.Next(2, 24));
            if (t % 2 == 0)
            {
                int k = rng.Next(1, Math.Min(a.Length, b.Length) + 1);
                b = a[^k..] + Rand(rng.Next(0, 8));
            }

            var m = EmbossPairwisePrograms.Merger(a, b, null, gapOpen, gapExtend);
            var o = OverlapAlignment.Align(a.ToLowerInvariant(), b.ToLowerInvariant(), OverlapAlignment.OverlapMode.AllEndsFree, OverlapAlignment.Scoring.EdnaFull(-gapOpen, -gapExtend))!;
            total++;
            if (o.Score < m.Score - 1e-3)
                below++;
            if (o.AlignedA == m.AlignedA.Replace('.', '-') && o.AlignedB == m.AlignedB.Replace('.', '-') && o.StartA == m.StartA && o.StartB == m.StartB)
                same++;
        }

        return (total, same, below);
    }

    [TestCase(50.0, 5.0)]
    [TestCase(10.0, 0.5)]
    [TestCase(12.0, 4.0)]
    public void DefaultRegime_PortAndOverlapAlignmentAreIdentical(double gapOpen, double gapExtend)
    {
        var (total, same, below) = Compare(gapOpen, gapExtend);

        Assert.Multiple(() =>
        {
            Assert.That(same, Is.EqualTo(total));
            Assert.That(below, Is.EqualTo(0));
        });
    }

    [TestCase(3.0, 3.0, 2627)]
    [TestCase(7.3, 0.7, 2805)]
    public void OutsideTheRegime_ExactOptimiserIsNeverWorse(double gapOpen, double gapExtend, int expectedSame)
    {
        var (_, same, below) = Compare(gapOpen, gapExtend);

        Assert.Multiple(() =>
        {
            Assert.That(same, Is.EqualTo(expectedSame));
            Assert.That(below, Is.EqualTo(0), "OverlapAlignment is the exact optimum; the program's single-precision walk can be below it");
        });
    }
}
