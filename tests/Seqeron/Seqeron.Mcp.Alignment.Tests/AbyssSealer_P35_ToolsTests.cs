// B10 P35: abyss_sealer, abyss_fatoagp, abyss_long_seq_dist and the scaftigs / seal-scaffolds goals of abyss_pe.

using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class AbyssSealerToolsTests
{
    private const string Genome = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTCAGA";

    private static string[] Reads() => Enumerable.Range(0, 23).SelectMany(i => new[] { Genome.Substring(2 * i, 20), Genome.Substring(2 * i, 20) }).ToArray();

    [Test]
    public void AbyssSealer_ClosesTheGapAsTheBinary()
    {
        var r = AlignmentTools.AbyssSealer(">s\n" + Genome[..28] + "NNNNNNNN" + Genome[36..] + "\n", Reads(), "4k", [9], flankLength: 20);
        Assert.Multiple(() =>
        {
            Assert.That(r.Scaffolds, Is.EqualTo(">s \n" + Genome + "\n"));
            Assert.That(r.Merged, Does.StartWith(">s_28_8\n"));
            Assert.That((r.GapsFound, r.GapsClosed), Is.EqualTo((1, 1)));
            Assert.That(r.Log, Does.Contain("1 unique gaps closed for k9\n"));
        });
    }

    [Test]
    public void AbyssSealer_WithoutBloomSize_Fails() =>
        Assert.That(() => AlignmentTools.AbyssSealer(">s\nACGTNNACGT\n", Reads()), Throws.ArgumentException);

    [Test]
    public void AbyssFatoAgp_ReturnsTheScriptRows()
    {
        string scaffold = string.Concat(Enumerable.Repeat("ACGT", 60)) + new string('N', 12) + "ACGTACGTAC" + "nnnnn" + string.Concat(Enumerable.Repeat("GGCC", 20));
        var r = AlignmentTools.AbyssFatoAgp(">0\n" + scaffold + "\n");
        Assert.That(r.Agp.Split('\n')[1], Is.EqualTo("scaffold0\t241\t267\t2\tN\t27\tscaffold\tyes\tpaired-ends"));
    }

    [Test]
    public void AbyssLongSeqDist_LinksTwoContigs()
    {
        string dot = AlignmentTools.AbyssLongSeqDist(
            ["@SQ\tSN:c1\tLN:1000", "@SQ\tSN:c2\tLN:1000", "r\t0\tc1\t501\t60\t500M500S\t*\t0\t0\t*\t*", "r\t0\tc2\t1\t60\t500S500M\t*\t0\t0\t*\t*"], 21);
        Assert.That(dot, Does.Contain("\"c1+\" -> \"c2+\"").And.Contain("d=200"));
    }
}
