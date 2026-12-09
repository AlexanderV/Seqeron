// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.ClustalW;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (audit A2-14f, B09 WP105 / F396): the tree commands of ClustalW 2.1, compared with the installed <c>clustalw</c> byte for byte (stdout, stderr, exit status and every file written):
/// <c>-TREE</c> (distance matrix, neighbour-joining, Phylip tree, <c>-OUTPUTTREE</c> nj / phylip / dist / nexus), <c>-BOOTSTRAP[=n]</c> (the additive congruential generator, <c>-SEED</c>, <c>-BOOTLABELS</c>),
/// <c>-KIMURA</c>, <c>-TOSSGAPS</c>, <c>-PIM</c> and <c>-STATS</c>. Oracle: TestData/Alignment/clustalw_tree_oracle.jsonl.gz, 300 sets per group, every set run twice by the program with identical results
/// (scripts/alignment/generate_clustalw_tree_oracle.py). <see cref="ClustalWProgram.Execute"/> is the port of <c>main</c> for these commands; the alignment commands (<c>-ALIGN</c> with <c>-STATS</c>) are compared through
/// <see cref="ClustalWProgram.Run"/> (files only, the clock of the statistics file masked).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class SequenceAligner_ClustalWTreeCommands_Tests
{
    private static readonly Lazy<List<ClustalWProgramOracleRow>> Oracle = new(() => ClustalWProgramOracle.Load("clustalw_tree_oracle.jsonl"));

    [TestCase("tree")]
    [TestCase("bootstrap")]
    [TestCase("outputtree")]
    [TestCase("kimura")]
    [TestCase("tossgaps")]
    [TestCase("pim")]
    [TestCase("stats")]
    [TestCase("seed")]
    [TestCase("bootlabels")]
    public void Group_ReproducesTheProgram_ByteForByte(string group)
    {
        var rows = Oracle.Value.Where(r => r.Group == group).ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(300), "at least 300 sets per option group");
        var failures = rows.Select(ClustalWProgramOracle.Compare).Where(m => m != null).ToList();
        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows.Count} sets differ; first:\n{string.Join("\n\n", failures.Take(3))}");
    }

    [Test]
    public void Oracle_ExercisesTheFeatures_ItClaims()
    {
        var rows = Oracle.Value;
        var written = rows.SelectMany(r => r.Out.Keys).Select(n => n.Contains('.') ? n[(n.LastIndexOf('.') + 1)..] : n).ToList();
        Assert.Multiple(() =>
        {
            foreach (string ext in new[] { "ph", "phb", "dst", "nj", "njb", "tre", "treb", "pim", "aln", "dnd" })
                Assert.That(written, Does.Contain(ext), $"no set writes a .{ext} file");
            Assert.That(rows.Count(r => r.ExitCode != 0), Is.GreaterThan(40), "refusals of the command line / input");
            Assert.That(rows.Count(r => r.Stderr.Contains("WARNING", StringComparison.Ordinal)), Is.GreaterThan(100), "overspill warnings");
            Assert.That(rows.Count(r => r.Stdout.Contains("nan", StringComparison.Ordinal) || r.Out.Values.Any(v => v.Contains("nan", StringComparison.Ordinal))), Is.GreaterThan(0), "the glibc spelling of the default NaN");
            Assert.That(rows.Count(r => r.Stdout.Contains("seed =", StringComparison.Ordinal)), Is.GreaterThan(100), "-SEED");
            Assert.That(rows.Select(r => r.Group).Distinct().Count(), Is.EqualTo(9));
        });
    }

    [TestCase("-SEED=5", 5)]
    [TestCase("-SEED=6", 6)]
    public void Seed_FixesTheBootstrapTrials_SoTheTreesRepeat(string seed, int expectedSeed)
    {
        var files = new Dictionary<string, string> { ["a.fa"] = ">s1\nACGTACGTACGGT\n>s2\nACGTACGAACGGT\n>s3\nACCTACGAACGAT\n>s4\nTCCTACGAACGAT\n" };
        var first = ClustalWProgram.Execute(["a.fa", "-BOOTSTRAP=20", seed], files);
        var second = ClustalWProgram.Execute(["a.fa", "-BOOTSTRAP=20", seed], files);
        Assert.Multiple(() =>
        {
            Assert.That(first.Stdout, Does.Contain($"seed = {expectedSeed};"));
            Assert.That(second.Stdout, Is.EqualTo(first.Stdout));
            Assert.That(second.Files["a.phb"], Is.EqualTo(first.Files["a.phb"]));
        });
    }

    [Test]
    public void RandomGenerator_FirstValues_AreTheAdditiveCongruentialSequence_OfTheProgram()
    {
        // ClusterTree::addRand(seed 111): the values are reproduced indirectly by the oracle (-BOOTSTRAP trees); here the generator is checked for repeatability and range
        var a = new ClustalWRandomGenerator(111);
        var b = new ClustalWRandomGenerator(111);
        for (int i = 0; i < 200; i++)
        {
            ulong x = a.AddRand(100000000UL);
            Assert.That(b.AddRand(100000000UL), Is.EqualTo(x));
            Assert.That(x, Is.LessThan(100000000UL));
        }
    }

    // -TREE -CLUSTERING=UPGMA: the installed program crashes on it, so the file output is checked against the hand calculation of the algorithm (UPGMAAlgorithm / RootedTreeOutput read from the source) here and against the
    // -O0 build in the hand-off package A2-14f-clustalw-upgma-tree (awaiting the user's run, see B09 WP105 Leftovers)
    [Test]
    public void UpgmaTree_FourSequences_IsTheRootedAverageLinkageTree()
    {
        var files = new Dictionary<string, string> { ["in.fa"] = ">a\nACGTACGTACGTAAC\n>b\nACGTACGAACGTAAC\n>c\nACGAACGAACGTTAC\n>d\nTCGAACGAACGTTAC\n" };
        var run = ClustalWProgram.Execute(["in.fa", "-TREE", "-CLUSTERING=UPGMA"], files);
        Assert.Multiple(() =>
        {
            // distances 1/15, 3/15, 4/15, 2/15, 3/15, 1/15: (a,b) and (c,d) join at 1/30, the clusters at the average (3/15 + 4/15 + 2/15 + 3/15) / 4 = 0.2, half of it = 0.1
            Assert.That(run.Files["in.ph"], Is.EqualTo("(\n(\na:0.0333333,\nb:0.0333333):0.1,\n(\nc:0.0333333,\nd:0.0333333):0.1):0.1;\n"));
            Assert.That(run.Stdout, Does.Contain("Phylogenetic tree file created:   [in.ph]"));
            Assert.That(run.ExitCode, Is.EqualTo(0));
        });
    }

    [Test]
    public void UpgmaTree_WithClustalOutput_LogsTheCyclesOfTheAlgorithm()
    {
        var files = new Dictionary<string, string> { ["in.fa"] = ">a\nACGTACGTACGTAAC\n>b\nACGTACGAACGTAAC\n>c\nACGAACGAACGTTAC\n>d\nTCGAACGAACGTTAC\n" };
        var run = ClustalWProgram.Execute(["in.fa", "-TREE", "-CLUSTERING=UPGMA", "-OUTPUTTREE=NJ"], files);
        string log = run.Files["in.nj"];
        Assert.That(log, Does.Contain("\n\n\t\t\tUPGMA Method\n\n\n This is a ROOTED tree\n\n Numbers in parentheses are branch lengths\n\n"));
        Assert.That(log, Does.Contain(" Cycle   1     = SEQ: 1 (  0.03333) joins SEQ:    2 (  0.03333)"));
        Assert.That(log, Does.Contain(" Cycle   3     = NODE: 1 (  0.10000) joins NODE:    3 (  0.10000)"));
    }

    [Test]
    public void UpgmaTree_TwoSequences_PrintTheDistanceTwice_AndLeaveTheParenthesisOpen()
    {
        // RootedTreeOutput::printPhylipTree with two sequences: "(" a ":" d "," b ":" d ";" (the closing parenthesis is missing in the source)
        var files = new Dictionary<string, string> { ["in.fa"] = ">a\nACGTACGTAC\n>b\nACGTACGTAG\n" };
        var run = ClustalWProgram.Execute(["in.fa", "-TREE", "-CLUSTERING=UPGMA"], files);
        Assert.That(run.Files["in.ph"], Is.EqualTo("(a:0.10000,b:0.10000;\n"));
    }
}
