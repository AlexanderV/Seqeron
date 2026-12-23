using System.IO.Compression;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// Audit A2-13: zoom levels, total summary, extra name indexes and autoSql. The fixture was written by UCSC
/// <c>bedToBigBed</c> v2.10 (<c>-type=bed6+2 -as -blockSize=4 -itemsPerSlot=4 -extraIndex=name,geneId</c>);
/// expected values are the output of <c>bigBedSummary</c>, <c>bigBedNamedItems</c>, <c>bigBedInfo</c> and
/// pyBigWig 0.3.30 on it. autoSql rejections are those of <c>bedToBigBed -as</c>.
/// </summary>
[TestFixture]
[Category("IO")]
public class BigBedReader_Summaries_AutoSql_Tests
{
    private const string Fixture =
        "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";

    private static BigBedReader Open()
    {
        using var gzip = new GZipStream(new MemoryStream(Convert.FromBase64String(Fixture)), CompressionMode.Decompress);
        var output = new MemoryStream();
        gzip.CopyTo(output);
        output.Position = 0;
        return new BigBedReader(output);
    }

    [Test]
    public void ZoomLevelsAndTotalSummary_MatchKentAndPyBigWig()
    {
        using var reader = Open();

        Assert.That(reader.ZoomLevels.Select(z => z.ReductionLevel), Is.EqualTo(new long[] { 158, 632, 2528 }));
        Assert.That(reader.ReadTotalSummary(), Is.EqualTo(new BigBedTotalSummary(1681, 1, 11, 9640, 64020)));
    }

    // The stored zoom records summarise the same depth signal as the total summary (kent bbiSummary), so over a whole
    // level they add up to the bigBedInfo totals above.
    [TestCase(0)]
    [TestCase(1)]
    [TestCase(2)]
    public void ReadZoomRecords_OfAWholeLevel_AddUpToTheTotalSummary(int level)
    {
        using var reader = Open();

        var records = reader.Chromosomes.SelectMany(c => reader.ReadZoomRecords(level, c.Name, 0, c.Size)).ToList();

        Assert.That(new BigBedTotalSummary(records.Sum(r => r.ValidCount), records.Min(r => r.Min),
                records.Max(r => r.Max), records.Sum(r => (double)r.Sum), records.Sum(r => (double)r.SumSquares)),
            Is.EqualTo(new BigBedTotalSummary(1681, 1, 11, 9640, 64020)));
        Assert.That(reader.ReadZoomRecords(level, "chrUnknown", 0, 10), Is.Empty);
        Assert.Throws<ArgumentOutOfRangeException>(() => reader.ReadZoomRecords(3, "chr1", 0, 10));
    }

    // kent bedAsDef(bedDefinedCount, fieldCount): the standard BED column names, then field<n+1> per extra column.
    [Test]
    public void ForBed_NamesTheStandardAndExtraColumns() =>
        Assert.That(AutoSqlDefinition.ForBed(6, 8).Columns.Select(c => c.Name),
            Is.EqualTo(new[] { "chrom", "chromStart", "chromEnd", "name", "score", "strand", "field8", "field9" }));

    // "bigBedSummary t.bb chrom start end bins -type=type"; null stands for "n/a". %g keeps 6 significant digits.
    [TestCase("chr1", 0, 2000, BigBedSummaryType.Coverage, "0.7 1 1 1 0.4525")]
    [TestCase("chr1", 0, 2000, BigBedSummaryType.Mean, "4.69376 6.79294 5.99003 6.52256 3.22393")]
    [TestCase("chr1", 0, 2000, BigBedSummaryType.Min, "1 3 4 1 1")]
    [TestCase("chr1", 0, 2000, BigBedSummaryType.Max, "10 11 8 9 9")]
    [TestCase("chr1", 0, 2000, BigBedSummaryType.Std, "2.16123 2.45236 0.973098 1.51278 2.50427")]
    [TestCase("chr1", 0, 20000, BigBedSummaryType.Mean, "5.79169 n/a n/a n/a")]
    [TestCase("chr1", 150, 450, BigBedSummaryType.Mean, "3.5 5.26 7.77")]
    [TestCase("chr1", 150, 450, BigBedSummaryType.Std, "0.659047 1.13369 1.32463")]
    [TestCase("chr2", 0, 1000, BigBedSummaryType.Coverage, "0.04 n/a")]
    public void Summarize_MatchesBigBedSummary(string chrom, int start, int end, BigBedSummaryType type, string expected)
    {
        using var reader = Open();
        var values = expected.Split(' ');

        var actual = reader.Summarize(chrom, start, end, values.Length, type)!;

        Assert.That(actual.Select(v => v?.ToString("G6", System.Globalization.CultureInfo.InvariantCulture) ?? "n/a"),
            Is.EqualTo(values));
    }

    [Test]
    public void Summarize_RegionWithoutData_IsNull()
    {
        using var reader = Open();

        Assert.That(reader.Summarize("chr1", 10000, 20000, 2), Is.Null);
    }

    [Test]
    public void QueryByName_UsesTheExtraIndexes()
    {
        using var reader = Open();

        Assert.That(reader.GetIndexedFields(), Is.EqualTo(new[] { "name", "geneId" }));
        Assert.That(reader.QueryByName("p3").Select(i => i.Start), Is.EquivalentTo(new long[] { 155, 1423 }));
        Assert.That(reader.QueryByName("G3", "geneId").Select(i => i.Start),
            Is.EquivalentTo(new long[] { 155, 344, 429, 610, 784, 1018, 1239, 1422, 1561 }));
        Assert.That(reader.QueryByName("none"), Is.Empty);
        Assert.Throws<ArgumentException>(() => reader.QueryByName("x", "score"));
    }

    [Test]
    public void AutoSql_NamesAndValidatesFields()
    {
        using var reader = Open();
        var item = reader.QueryByName("z").Single();

        Assert.That(reader.GetFieldNames(), Is.EqualTo(new[]
            { "chrom", "chromStart", "chromEnd", "name", "score", "strand", "geneId", "levels" }));
        Assert.That(reader.GetNamedFields(item).Single(f => f.Key == "levels").Value, Is.EqualTo("1,2,3,"));
        Assert.That(reader.ValidateItem(item), Is.Empty);
    }

    private const string Table =
        "table t \"t\" ( string chrom; \"c\" uint chromStart; \"s\" uint chromEnd; \"e\" string name; \"n\" " +
        "uint num; \"n\" int[2] pair; \"p\" char[3] code; \"c\" )";

    [TestCase("3", "1,2,", "abcd", true)]
    [TestCase("4294967295", "1,2,", "a", true)]
    [TestCase("4294967296", "1,2,", "a", false)]
    [TestCase("-1", "1,2,", "a", false)]
    [TestCase("0x10", "1,2,", "a", false)]
    [TestCase("3", "1,", "a", false)]
    [TestCase("3", "1,2,3,", "a", false)]
    [TestCase("3", "1,x,", "a", false)]
    public void AutoSqlValidate_AgreesWithBedToBigBed(string num, string pair, string code, bool valid)
    {
        var errors = AutoSqlDefinition.Parse(Table).Validate(new[] { "chr1", "1", "5", "n", num, pair, code });

        Assert.That(errors.Count == 0, Is.EqualTo(valid), string.Join("; ", errors));
    }
}
