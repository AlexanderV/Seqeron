using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// Audit A2-12. Zero-length expectations are the output of bedtools 2.31.1 (<c>merge</c>, <c>intersect</c>,
/// <c>subtract</c>) on the same records; strict-score accept / reject lists are those of UCSC <c>bedToBigBed</c> 2.10.
/// </summary>
[TestFixture]
[Category("IO")]
public class BedParser_ZeroLength_StrictScore_Tests
{
    private static List<BedParser.BedRecord> Bed(string text) => BedParser.Parse(text).ToList();

    private static string[] Text(IEnumerable<BedParser.BedRecord> records) =>
        records.Select(r => $"{r.ChromStart}-{r.ChromEnd}").ToArray();

    private const string A = "c\t10\t20\ta\nc\t20\t20\tz\nc\t30\t40\tb\n";
    private const string B = "c\t15\t25\tB\n";

    [Test]
    public void MergeOverlapping_Widened_MatchesBedtools()
    {
        Assert.That(Text(BedParser.MergeOverlapping(Bed(A), 0, false, widenZeroLength: true)),
            Is.EqualTo(new[] { "10-21", "30-40" }));
        Assert.That(Text(BedParser.MergeOverlapping(Bed("c\t0\t0\tz0\nc\t1\t5\tx\nc\t50\t50\ty\n"), 0, false, true)),
            Is.EqualTo(new[] { "-1-5", "50-50" }));
        Assert.That(Text(BedParser.MergeOverlapping(Bed(A), 0, false, widenZeroLength: false)),
            Is.EqualTo(new[] { "10-20", "30-40" }));
    }

    [Test]
    public void Intersect_Widened_MatchesBedtools()
    {
        Assert.That(Text(BedParser.Intersect(Bed(A), Bed(B), false, widenZeroLength: true)),
            Is.EqualTo(new[] { "15-20", "20-20" }));
        Assert.That(Text(BedParser.Intersect(Bed(B), Bed(A), false, widenZeroLength: true)),
            Is.EqualTo(new[] { "15-20", "19-21" }));
    }

    [Test]
    public void Subtract_Widened_MatchesBedtools()
    {
        Assert.That(Text(BedParser.Subtract(Bed(A), Bed(B), widenZeroLength: true)),
            Is.EqualTo(new[] { "10-15", "30-40" }));
        Assert.That(Text(BedParser.Subtract(Bed(B), Bed(A), widenZeroLength: true)),
            Is.EqualTo(new[] { "21-25" }));
    }

    private static int Count(string score, BedParser.BedScoreRule rule) =>
        BedParser.Parse($"c\t1\t5\tn\t{score}\t+\n", BedParser.BedFormat.Auto, rule).Count();

    [TestCase("0")]
    [TestCase("1000")]
    [TestCase("007")]
    [TestCase("-0")]
    [TestCase("0000000001000")]
    public void StrictScore_AcceptsWhatBedToBigBedAccepts(string score) =>
        Assert.That(Count(score, BedParser.BedScoreRule.Strict), Is.EqualTo(1));

    [TestCase("1001")]
    [TestCase("-1")]
    [TestCase("1.5")]
    [TestCase(".")]
    [TestCase("+5")]
    [TestCase("1e2")]
    [TestCase("")]
    [TestCase("2147483648")]
    [TestCase(" 5")]
    public void StrictScore_RejectsWhatBedToBigBedRejects(string score)
    {
        Assert.That(Count(score, BedParser.BedScoreRule.Strict), Is.Zero);
        Assert.That(Count(score, BedParser.BedScoreRule.Lenient), Is.EqualTo(1));
    }
}
