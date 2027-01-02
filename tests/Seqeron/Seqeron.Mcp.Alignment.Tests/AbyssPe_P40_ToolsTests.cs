using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

// B10 P40: abyss_pe with single-end reads only, goal and stageOptions. Expected values: real abyss-pe 2.3.7
// `abyss-pe name=x k=21 j=1 B=100k se=se.fa FAC_OPTIONS=-t0` (the example of docs/mcp/tools/alignment/abyss_pe.md).

[TestFixture]
public class AbyssPe_P40_ToolsTests
{
    private static readonly string[] Reads =
    [
        "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGT",
        "CCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGC",
        "TAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAAT",
        "TTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAG",
        "ACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGG",
        "TGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAAC",
        "CGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCT",
    ];

    private const string Unitig = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCT";

    private static AbyssPeResultDto Run(string goal = "default", AbyssPeStageOptions? stages = null) => AlignmentTools.AbyssPe(
        [], [], 21, singleReads: [.. Reads, .. Reads], bloomSize: "100k", name: "x", goal: goal, stageOptions: stages);

    [Test]
    public void SingleEndReadsOnly_UnitigsAndStatsWithFacOptions()
    {
        var result = Run(stages: new AbyssPeStageOptions { Fac = new AbyssPeFacStageOptions { MinLength = 0 } });

        Assert.Multiple(() =>
        {
            Assert.That(result.Unitigs, Is.EqualTo(">0 90 280 read:s1\n" + Unitig + "\n"));
            Assert.That(result.Contigs, Is.Empty);
            Assert.That(result.Scaffolds, Is.Empty);
            Assert.That(result.Stats, Is.EqualTo("n\tn:0\tL50\tmin\tN75\tN50\tN25\tE-size\tmax\tsum\tname\n1\t1\t1\t90\t90\t90\t90\t90\t90\t90\tx-unitigs.fa\n"));
        });
    }

    [Test]
    public void Goals_UnitigsHasNoStats_ScaffoldsBuildsEveryLevel()
    {
        var unitigs = Run("unitigs");
        var scaffolds = Run("scaffolds");

        Assert.Multiple(() =>
        {
            Assert.That(unitigs.Stats, Is.Empty);
            Assert.That(scaffolds.Scaffolds, Does.Contain(Unitig));
            Assert.That(scaffolds.Stats, Does.Contain("x-unitigs.fa").And.Not.Contain("x-contigs.fa").And.Not.Contain("x-scaffolds.fa"));
        });
    }

    [Test]
    public void InvalidGoalOrNoReads_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => Run("bam"), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => AlignmentTools.AbyssPe([], [], 21), NUnit.Framework.Throws.ArgumentException);
        });
    }
}
