using NUnit.Framework;
using Seqeron.Mcp.Parsers.Tools;

namespace Seqeron.Mcp.Parsers.Tests;

[TestFixture]
public class BedMergeTests
{
    [Test]
    public void BedMerge_Schema_ValidatesCorrectly()
    {
        var validBed = "chr1\t100\t200";
        Assert.DoesNotThrow(() => ParsersTools.BedMerge(validBed));
        Assert.Throws<ArgumentException>(() => ParsersTools.BedMerge(""));
        Assert.Throws<ArgumentException>(() => ParsersTools.BedMerge(null!));
    }

    [Test]
    public void BedMerge_Binding_MergesOverlapping()
    {
        var bed = "chr1\t100\t200\nchr1\t150\t250\nchr1\t400\t500";
        var result = ParsersTools.BedMerge(bed);

        Assert.That(result.OriginalCount, Is.EqualTo(3));
        Assert.That(result.MergedCount, Is.EqualTo(2)); // First two merge, third separate
        Assert.That(result.Records[0].ChromStart, Is.EqualTo(100));
        Assert.That(result.Records[0].ChromEnd, Is.EqualTo(250)); // Merged
        Assert.That(result.Records[1].ChromStart, Is.EqualTo(400));
    }

    [Test]
    public void BedMerge_Binding_KeepsSeparateChromosomes()
    {
        var bed = "chr1\t100\t200\nchr2\t100\t200";
        var result = ParsersTools.BedMerge(bed);

        Assert.That(result.MergedCount, Is.EqualTo(2)); // Different chroms, no merge
    }

    [Test]
    public void BedMerge_Binding_MergesAdjacent()
    {
        var bed = "chr1\t100\t200\nchr1\t200\t300"; // Adjacent (end == start)
        var result = ParsersTools.BedMerge(bed);

        Assert.That(result.MergedCount, Is.EqualTo(1));
        Assert.That(result.Records[0].ChromStart, Is.EqualTo(100));
        Assert.That(result.Records[0].ChromEnd, Is.EqualTo(300));
    }

    [Test]
    public void BedMerge_Binding_MaxDistanceAndStrand_DelegateToBedtoolsSemantics()
    {
        // bedtools merge -d 5: chr1 0 30; bedtools merge -s -c 6 -o distinct: 0 30 + / 5 20 - / 25 40 - / 31 35 +.
        var d5 = ParsersTools.BedMerge("chr1\t0\t10\nchr1\t10\t20\nchr1\t25\t30", maxDistance: 5);
        Assert.That(d5.Records.Select(r => (r.ChromStart, r.ChromEnd)), Is.EqualTo(new[] { (0, 30) }));

        var s = ParsersTools.BedMerge(
            "chr1\t0\t10\ta\t0\t+\nchr1\t5\t20\tb\t0\t-\nchr1\t8\t30\tc\t0\t+\nchr1\t25\t40\td\t0\t-\nchr1\t31\t35\te\t0\t+",
            strandSpecific: true);
        Assert.That(s.Records.Select(r => (r.ChromStart, r.ChromEnd, r.Strand)),
            Is.EqualTo(new[] { (0, 30, "+"), (5, 20, "-"), (25, 40, "-"), (31, 35, "+") }));
        Assert.That(s.Records.All(r => r.Name == null), Is.True, "merged intervals are BED3(+strand), as in bedtools");
    }

    [Test]
    public void BedMerge_Format_Bed6ReadsNarrowPeak()
    {
        var result = ParsersTools.BedMerge("chr1\t9356\t9456\t.\t0\t.\t182\t5.0945\t-1\t50", format: "bed6");
        Assert.That(result.OriginalCount, Is.EqualTo(1));
        Assert.That(result.Records[0].ChromEnd, Is.EqualTo(9456));
    }
}
