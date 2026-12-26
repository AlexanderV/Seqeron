// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
// B09 WP110e (R15-9e, F435): the case `start1 > start2 > 0` of embAlignReportGlobal (the `b[-1]` read of merger) cannot be reached.

using Seqeron.Genomics.Emboss.PairwiseAlignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// The walk of <c>merger</c> (<c>embAlignWalkNWMatrix</c>) ends when one coordinate has become -1 (only a diagonal step takes a coordinate there: the first row and column of the compass matrix are diagonal and a gap step stops at index 0),
/// so at least one start of the alignment is 0 and neither the unaligned-head loop with the index <c>i - nc</c> after <c>++nc</c> (the <c>b[-1]</c> / <c>a[-1]</c> read of <c>embAlignReportGlobal</c>) nor the warnings of <c>merger_Merge</c>
/// ("The region of alignment only starts at position ...", "There is an equal amount of unaligned sequence ...") can be reached. The installed program confirms it (31 694 reports of scripts/alignment/probe_merger_starts.py, none with both starts above 0);
/// this test locks the same property of the port's walk, which the 620-row oracle of the command-line program already compares byte for byte.
/// </summary>
[TestFixture]
public class EmbossMerger_WalkStarts_Tests
{
    [Test]
    public void Merger_OneStartOfTheWalkIsAlwaysZero_AndNoWarningIsPossible_RandomPairs()
    {
        var rnd = new Random(20261215);
        int pairs = 0, onlyA = 0, onlyB = 0, none = 0;
        var failures = new List<string>();
        (double Open, double Extend)[] penalties = [(50, 5), (10, 0.5), (0, 0), (1, 1), (100, 10), (3, 0), (0, 5), (20, 2)];
        for (int i = 0; i < 6000; i++)
        {
            string alphabet = rnd.Next(4) switch { 0 => "AC", 1 => "AT", _ => "ACGT" };
            string Random(int n) => new([.. Enumerable.Range(0, n).Select(_ => alphabet[rnd.Next(alphabet.Length)])]);
            int la = rnd.Next(1, rnd.Next(3) == 0 ? 120 : 30), lb = rnd.Next(1, rnd.Next(3) == 0 ? 120 : 30);
            string a = Random(la), b;
            if (rnd.Next(2) == 0)
            {
                int from = rnd.Next(la), to = rnd.Next(from + 1, la + 1);
                int[] flank = [0, 1, 3, 12];
                b = Random(flank[rnd.Next(4)]) + a[from..to] + Random(flank[rnd.Next(4)]);
            }
            else
            {
                b = Random(lb);
            }

            var (open, extend) = penalties[rnd.Next(penalties.Length)];
            var r = EmbossPairwisePrograms.Merger(a, b, null, open, extend);
            pairs++;
            if (r.StartA > 0 && r.StartB > 0)
                failures.Add($"{a} / {b} ({open}/{extend}): starts {r.StartA}, {r.StartB}");
            else if (r.StartA > 0)
                onlyA++;
            else if (r.StartB > 0)
                onlyB++;
            else
                none++;
            if (r.Warnings.Count != 0)
                failures.Add($"{a} / {b} ({open}/{extend}): warnings {string.Join('|', r.Warnings)}");
        }

        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(5)));
        Assert.That(onlyA, Is.GreaterThan(500), "pairs whose first sequence has an unaligned head");
        Assert.That(onlyB, Is.GreaterThan(500), "pairs whose second sequence has an unaligned head");
        Assert.That(none, Is.GreaterThan(50));
        Assert.That(pairs, Is.EqualTo(6000));
    }
}
