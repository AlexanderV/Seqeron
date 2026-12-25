using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R32c: <c>bwa_bwasw</c> delegates to <see cref="BwaMemIndex.AlignBwaSw"/> (compared with the real <c>bwa bwasw</c> 0.7.17 in the Genomics tests).</summary>
[TestFixture]
public class BwaSwToolTests
{
    private const string Genome = "ACGTTGCAGGATCCAGTACGATTTACGCAGGACTAGCATCAGGTTCAACGGATTACAGGCATGAGCCACCG";

    [Test]
    public void SingleEnd_ReturnsTheLineOfRealBwaBwasw()
    {
        var result = AlignmentTools.BwaSw(["r"], [Genome], [Genome.Substring(5, 50)]);
        Assert.Multiple(() =>
        {
            Assert.That(result.Header, Is.EqualTo(new[] { "@SQ\tSN:r\tLN:71" }));
            Assert.That(result.Records.Single().Sam, Is.EqualTo(
                "read1\t0\tr\t6\t20\t50M\t*\t0\t0\tGCAGGATCCAGTACGATTTACGCAGGACTAGCATCAGGTTCAACGGATTA\t*\tAS:i:50\tXS:i:0\tXF:i:3\tXE:i:1\tNM:i:0"));
        });
    }

    [Test]
    public void PairedEndAndOptions_AreThoseOfTheLibrary()
    {
        string[] first = [Genome.Substring(0, 40)], second = [Genome.Substring(20, 40)];
        var result = AlignmentTools.BwaSw(["g"], [Genome], first, second, matchScore: 2, hardClip: true, markSecondary: true);
        var index = new BwaMemIndex(["g"], [Genome]);
        var expected = index.AlignBwaSwPaired([(new BwaMemRead("read1", first[0]), new BwaMemRead("read1", second[0]))],
            new BwaSwOptions { MatchScore = 2, HardClip = true, MarkSecondary = true });
        Assert.That(result.Records.Select(r => r.Sam), Is.EqualTo(expected.SelectMany(r => r).Select(r => r.ToSamLine())));
        Assert.That(result.Records.Select(r => r.Mate).Distinct(), Is.EqualTo(new[] { 1, 2 }));
    }

    [Test]
    public void InvalidInput_Throws()
    {
        Assert.That(() => AlignmentTools.BwaSw(["g"], [Genome], [""]), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => AlignmentTools.BwaSw(["g"], [Genome], ["ACGT"], zBest: 0), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => AlignmentTools.BwaSw(["g"], [Genome], ["ACGT"], qualities: ["II"]), NUnit.Framework.Throws.ArgumentException);
    }
}
