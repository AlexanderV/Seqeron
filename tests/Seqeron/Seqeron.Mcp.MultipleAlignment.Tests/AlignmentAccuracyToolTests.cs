// SPDX-License-Identifier: GPL-3.0-or-later
// Wrappers of the copyleft multiple-alignment assemblies (Kalign 3.3.5, GPL-3.0-or-later and others).
// Part of Seqeron.Mcp.MultipleAlignment, licensed under the GNU General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Mcp.MultipleAlignment.Tools;

namespace Seqeron.Mcp.MultipleAlignment.Tests;

/// <summary>tcoffee_aln_compare, probcons_compare / project / makegnuplot (B09 WP116, R15-16): the tools delegate to the library; the oracle comparisons live in the library tests.</summary>
[TestFixture]
public class AlignmentAccuracyToolTests
{
    private static Dictionary<string, string> Files() => new()
    {
        ["ref.fa"] = ">a\nACDEFG\n>b\nACDEFG\n",
        ["test.fa"] = ">a\nACDEFG-\n>b\nACD-EFG\n",
    };

    [Test]
    public void TCoffeeAlnCompare_HalfOfTheReferencePairs()
    {
        var r = MultipleAlignmentTools.TCoffeeAlnCompare(["-al1", "ref.fa", "-al2", "test.fa"], Files());
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.Zero, r.Stderr);
            Assert.That(r.Scores!.Total.Percent, Is.EqualTo(new[] { 50.0 }));
            Assert.That(r.Scores.Total.Pairs, Is.EqualTo(12), "the program counts a pair once for each of its two sequences");
            Assert.That(r.Stdout, Does.Contain("ref           2         100.0    50.0 [100.0]   [   12]"));
            Assert.That(MultipleAlignmentTools.TCoffeeAlnCompare(["-al1", "missing.fa", "-al2", "test.fa"], Files()).ExitCode, Is.EqualTo(1));
            Assert.Throws<ArgumentException>(() => MultipleAlignmentTools.TCoffeeAlnCompare(null!));
        });
    }

    [Test]
    public void ProbConsCompare_PairsAndColumns()
    {
        var pairs = MultipleAlignmentTools.ProbConsCompare(["test.fa", "ref.fa"], Files());
        var columns = MultipleAlignmentTools.ProbConsCompare(["test.fa", "ref.fa", "-col"], Files());
        Assert.Multiple(() =>
        {
            // 3 of the 6 reference pairs (and columns) are among the 5 pairs / 7 columns of the test alignment
            Assert.That(pairs.Stdout, Is.EqualTo("ref 3 6 5 0.5 0.6\n"));
            Assert.That(columns.Stdout, Is.EqualTo("ref 3 6 7 0.5 0.428571\n"));
            Assert.That(MultipleAlignmentTools.ProbConsCompare(["test.fa"], Files()).ExitCode, Is.EqualTo(1));
            Assert.Throws<ArgumentException>(() => MultipleAlignmentTools.ProbConsCompare(null!));
        });
    }

    [Test]
    public void ProbConsProject_AndMakeGnuPlot_ReturnTheirFiles()
    {
        var project = MultipleAlignmentTools.ProbConsProject(["test.fa"], Files());
        var plot = MultipleAlignmentTools.ProbConsMakeGnuPlot(["scores"], new Dictionary<string, string> { ["scores"] = "100\n50\n0\n" });
        Assert.Multiple(() =>
        {
            Assert.That(project.Files["a-b.fasta"], Is.EqualTo(">a\nACDEFG-\n>b\nACD-EFG\n"));
            Assert.That(plot.Files["temporary_gnuplot_script"], Does.Contain("set xr [1:3]\n").And.EndWith("plot \"scores\" title \"predicted\" with histeps lt 1 lw 3\n"));
            Assert.Throws<ArgumentException>(() => MultipleAlignmentTools.ProbConsProject(null!));
            Assert.Throws<ArgumentException>(() => MultipleAlignmentTools.ProbConsMakeGnuPlot(null!));
        });
    }
}
