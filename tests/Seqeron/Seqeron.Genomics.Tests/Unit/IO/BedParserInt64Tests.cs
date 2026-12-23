using Seqeron.Genomics.IO;
using static Seqeron.Genomics.IO.BedParser;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// 64-bit BED coordinates (audit A1-17). Expected intervals are the output of bedtools 2.31.1
/// (<c>CHRPOS = int64_t</c>); <c>intersect</c> was run with <c>-sorted</c> because its binned index does not cover
/// such positions.
/// </summary>
[TestFixture]
[Category("IO")]
public class BedParserInt64Tests
{
    private const string A = "chr1\t3000000000\t5000000000\ta\nchr1\t4000000000\t9223372036854775807\tb";
    private const string B = "chr1\t4999999999\t6000000000\tq";

    private static (long, long, string?)[] Coords(IEnumerable<BedRecord> records) =>
        records.Select(r => (r.ChromStart, r.ChromEnd, r.Name)).ToArray();

    [Test]
    public void Parse_CoordinatesAboveInt32_AreKept()
    {
        var records = Parse(A).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(Coords(records), Is.EqualTo(new (long, long, string?)[]
                { (3_000_000_000, 5_000_000_000, "a"), (4_000_000_000, long.MaxValue, "b") }));
            Assert.That(records[0].Length, Is.EqualTo(2_000_000_000));
        });
    }

    [TestCase("chr1\t1\t9223372036854775808")]   // bedtools: rejects a coordinate above int64
    [TestCase("chr1\t10\t18446744073709551615")]
    public void Parse_AboveInt64_IsRejected(string line)
    {
        Assert.That(Parse(line), Is.Empty);
    }

    [Test]
    public void MergeAndIntersect_MatchBedtools()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Coords(MergeOverlapping(Parse(A))),
                Is.EqualTo(new (long, long, string?)[] { (3_000_000_000, long.MaxValue, null) }));
            Assert.That(Coords(Intersect(Parse(A), Parse(B))), Is.EqualTo(new (long, long, string?)[]
                { (4_999_999_999, 5_000_000_000, "a"), (4_999_999_999, 6_000_000_000, "b") }));
        });
    }

    [Test]
    public void ExpandIntervals_MatchesBedtoolsSlop_AndSaturates()
    {
        // bedtools slop -l 100 -r 7000000000 -g (chr1 9000000000)
        var slopped = ExpandIntervals(Parse("chr1\t3000000000\t5000000000\ta"), 100, 7_000_000_000).Single();
        var saturated = ExpandIntervals(Parse(A), 0, long.MaxValue).Last();

        Assert.Multiple(() =>
        {
            Assert.That((slopped.ChromStart, slopped.ChromEnd), Is.EqualTo((2_999_999_900L, 12_000_000_000L)));
            Assert.That(saturated.ChromEnd, Is.EqualTo(long.MaxValue));
        });
    }

    [Test]
    public void Bed12_BlocksStatisticsCoverageAndRoundTrip()
    {
        const string line =
            "chr1\t5000000000\t12000000000\tg\t0\t+\t5000000000\t12000000000\t0\t2\t3000000000,1000000000\t0,6000000000";
        var record = Parse(line).Single();
        var writer = new StringWriter();
        WriteToStream(writer, new[] { record }, BedFormat.BED12);

        Assert.Multiple(() =>
        {
            Assert.That(writer.ToString(), Is.EqualTo(line + "\n"));
            Assert.That(Coords(ExpandBlocks(record)), Is.EqualTo(new (long, long, string?)[]
                { (5_000_000_000, 8_000_000_000, "g_block1"), (11_000_000_000, 12_000_000_000, "g_block2") }));
            Assert.That(Coords(GetIntrons(record)), Is.EqualTo(new (long, long, string?)[]
                { (8_000_000_000, 11_000_000_000, "g_intron1") }));
            Assert.That(GetTotalBlockLength(record), Is.EqualTo(4_000_000_000));
            Assert.That(CalculateStatistics(new[] { record }).MaxLength, Is.EqualTo(7_000_000_000));
            Assert.That(FilterByRegion(new[] { record }, "chr1", 11_999_999_999, 13_000_000_000), Has.Exactly(1).Items);
            Assert.That(FilterByLength(new[] { record }, 7_000_000_001), Is.Empty);
            Assert.That(CalculateCoverage(new[] { record }, "chr1", 4_999_999_999, 5_000_000_001),
                Is.EqualTo(new (long, int)[] { (4_999_999_999, 0), (5_000_000_000, 1) }));
            Assert.That(ExtractSequence(record, "ACGT"), Is.Empty);
        });
    }

    [Test]
    public void Bed12_BlockSizeNearInt64Max_DoesNotOverflow()
    {
        // start + size would wrap around; the block leaves the feature, so the line is invalid.
        const string line =
            "chr1\t0\t100\tg\t0\t+\t0\t0\t0\t2\t10,9223372036854775807\t0,50";

        Assert.That(Parse(line), Is.Empty);
    }

    [Test]
    public void SequenceIO_BedEntry_HoldsInt64()
    {
        var entry = SequenceIO.ParseBedString(A).Last();

        Assert.Multiple(() =>
        {
            Assert.That((entry.Start, entry.End), Is.EqualTo((4_000_000_000L, long.MaxValue)));
            Assert.That(SequenceIO.ToBed(new[] { entry }),
                Does.StartWith("chr1\t4000000000\t9223372036854775807\tb"));
        });
    }
}
