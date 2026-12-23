using System.IO.Compression;
using NUnit.Framework;
using Seqeron.Mcp.Parsers.Tools;

namespace Seqeron.Mcp.Parsers.Tests;

// B20 audit R2-WP2: bigbed_read, bcf_read, vcf_query_region, tabix_query.
// Fixtures: TestData/Htslib of Seqeron.Genomics.Tests (htslib 1.24) and a bedToBigBed file; expected values
// from pysam 0.24.1 and pyBigWig 0.3.30 / bigBedToBed.
[TestFixture]
public class BinaryFileToolTests
{
    /// <summary>zlib-compressed, little-endian file (gzip + base64).</summary>
    private const string BigBed =
        "H4sIAAAAAAAC/91Xe0xbVRg/bemlva04t8R1GM3d5e0jFNYYHk4eZXPwR90EDYagLaXQC6W36W2BbIsBBAaGmCnLMrFDskUmbiPN" +
        "dEoMuo7HQByI2f4gBAcjZHNjyjIMxLgsntN7b3v7gMS4vzxJ+53vfL/vcb7zOwe6/KD9SAQQg1EJ8I6sCFZWSFkZBZRALWLnpRwm" +
        "H35auHkxuSJH8hHG6ttkrNS3DyYgyVoBOIGD/8VwGMosJqLO9nKRiXHgZO6evJRUwmZxMoSjjiaMTsZB1xBG2uKssTIkTsCR6P1m" +
        "HHbKWkkYzXa6JpNgB6lFGs3QNSYW6qSsDhZS6DDYHV4c6Z0G2/dYy7koJJySwhRWQ42Jz0CQOkNAcMZI2/1WGBzprN1oNthLUkpR" +
        "GAMfHSZHiiCAw0wZqwXVFSEd+gTW6EUJamRRpoBIdhNjsteafBgtbaGddhaA7GUW2litpZ1WB1dLLlqAvYUrPlSJH1XKehRSB01M" +
        "pg/OIDU83N9oiOfhXjWwn7RD2E+oseZy2omoUGuwOH128i2ksfYkHMxPdmX6qXM/i5tkw4+8cnIyB8pXkMz+j6T8qGOiXgwlurPo" +
        "/klCEGIAd5sCJNzthkoq2MkpIt6KRk+ryKt473zbNmQVsXCUACRW/xEQl7v1oN5l1Ov1C+LF5A6l8k6r63gF5pp17cVc8U9jrr29" +
        "vRlYRnbXtWlP9pisLb3xWNzRgvOJSQVFtiXN9V0mADIH8HU2xL7GxauDZTqJbrdOK5GosY9dWAYxQo0AUN0vTWMxaSPjnumhq56j" +
        "1hFqou8nqqzKQ1F6D+WhZGXLNvGBFl3cmf4UCejsxH5hPcyGCv0MNnLniusWLOs4huktHmqcquoZlue96YpXAue30lEILW8AMcTU" +
        "gmbp+i0N0Gp1hZJndcTzSxpY4i6dpBciykDTgOJTlebCfJypl4mOVqlsd+3Rz3jAGXkTLCCiqMdIfTksj93pAeP5ixojABl9UbkL" +
        "58yxYkG70MC9x8L2lH9tRYID4zFofANPdCIIw/s+kob3+RMCUwUJh0T+WLW+dVFIvO+wzckmCpPnNY5KWgGuXCA/4OyxQTH4mpph" +
        "Tf0cJlUQo1nir3mBs78giCEC/p4gPwXXC1K4p3emL/B7e4mzp3N2mZC60poOZfUnjcpW7BBx0+PZf3PI1jMsBa9mS5O81GiIMmBY" +
        "jPrs5eeadruyVSDhmsTgYwQZvbbSvv/gzz96pvVPDlV9tnQ4RwW6O/EXEUKvbzPPXKocPuUcI4/dYFLVmpn33bMJ6e9uwcDFrxRb" +
        "WcyM2/xryoenmeS8xO9vl+vN7kjDxdftPxBK8PVd/C8Ws5CWsZ47tNpd8lTBSvoOVfS9nOLfO13JMglwx+ELLGZf/Q2mOrJyslP2" +
        "+bpLqXxijTi3lj+1vVnkLsHHuFSX315tzon5++SRuUM6DG54y3sPDiBIF6kQ8WSVbUBW/k98OLKimftU/5U6md+CdN73rCzUh39p" +
        "5mWhh4Z8Y+R+H2E8/e2O2Uq53wfpvjzy8GRFz5s4MpiMfonqiOfsOwREE9ZU3HBpMCsylGhona/PEBlKeGHtstGT0y1BGH6d30vf" +
        "BjH4fQ7IDy9NcpgYQQy0zvfhfpBd+tgIv7V7fa7gt7nTUzzhH0LE+RJ88fGSULoBCfn/JzciIWrCQzx8U9SKjUlYrgglIfL9QhH4" +
        "/gnj3VP8uxcTkXBVvjkJt+ObkxCRQI2HklBIjjfwwMMXhandGYTZaCzD3wn/ACrr78IsDAAA";

    private string _directory = null!;
    private string _bigBed = null!;

    [OneTimeSetUp]
    public void WriteBigBed()
    {
        _directory = Directory.CreateTempSubdirectory("seqeron-mcp-bin-").FullName;
        _bigBed = Path.Combine(_directory, "items.bb");
        using var gzip = new GZipStream(new MemoryStream(Convert.FromBase64String(BigBed)), CompressionMode.Decompress);
        using var file = File.Create(_bigBed);
        gzip.CopyTo(file);
    }

    [OneTimeTearDown]
    public void RemoveDirectory() => Directory.Delete(_directory, recursive: true);

    private static string Fixture(string name) => Path.Combine(AppContext.BaseDirectory, "Htslib", name);

    [Test]
    public void BigBedRead_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.BigBedRead(""));
        Assert.Throws<ArgumentException>(() => ParsersTools.BigBedRead(Path.Combine(_directory, "missing.bb")));
        Assert.Throws<ArgumentException>(() => ParsersTools.BigBedRead(Fixture("variants.bcf")));
        Assert.Throws<ArgumentException>(() => ParsersTools.BigBedRead(_bigBed, start: 1));
        Assert.Throws<ArgumentException>(() => ParsersTools.BigBedRead(_bigBed, "chr1", 5, 4));
        Assert.Throws<ArgumentException>(() => ParsersTools.BigBedRead(_bigBed, "chr1", -1));
        Assert.Throws<ArgumentException>(() => ParsersTools.BigBedRead(_bigBed, maxRecords: 0));
    }

    [Test]
    public void BigBedRead_Binding_ReturnsHeaderAndItems()
    {
        var all = ParsersTools.BigBedRead(_bigBed);

        Assert.That((all.Version, all.FieldCount, all.DefinedFieldCount, all.ItemCount), Is.EqualTo((4, 14, 12, 6L)));
        Assert.That(all.Chromosomes.Select(c => (c.Name, c.Size)),
            Is.EqualTo(new[] { ("chr1", 100_000L), ("chr10", 5000L), ("chr2", 4_000_000_000L) }));
        Assert.That(all.AutoSql, Does.StartWith("table wp6Test"));
        Assert.That((all.Count, all.Truncated), Is.EqualTo((6, false)));

        var region = ParsersTools.BigBedRead(_bigBed, "chr1", 450, 901);
        Assert.That(region.Items.Select(i => (i.Start, i.End, i.Rest[0])),
            Is.EqualTo(new[] { (10L, 500L, "g1"), (450L, 900L, "g2"), (900L, 950L, "g3") }));

        var cut = ParsersTools.BigBedRead(_bigBed, maxRecords: 2);
        Assert.That((cut.Count, cut.Truncated), Is.EqualTo((2, true)));
    }

    [Test]
    public void BcfRead_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.BcfRead(""));
        Assert.Throws<ArgumentException>(() => ParsersTools.BcfRead(Path.Combine(_directory, "missing.bcf")));
        Assert.Throws<ArgumentException>(() => ParsersTools.BcfRead(_bigBed));
        Assert.Throws<ArgumentException>(() => ParsersTools.BcfRead(Fixture("variants.bcf"), 0));
    }

    [Test]
    public void BcfRead_Binding_EqualsPysam()
    {
        var result = ParsersTools.BcfRead(Fixture("variants.bcf"), 3);

        Assert.That((result.Count, result.Truncated), Is.EqualTo((3, true)));
        Assert.That(result.SampleNames, Is.EqualTo(new[] { "NA1", "NA2", "NA3" }));
        var record = result.Records[1];
        Assert.That((record.Chrom, record.Pos, record.Ref, record.Qual), Is.EqualTo(("chr1", 100, "A", (double?)29.1)));
        Assert.That(record.Alt, Is.EqualTo(new[] { "G", "T" }));
        Assert.That(record.Samples![0]["GT"], Is.EqualTo("0|1"));
        Assert.That(record.Samples[0]["AD"], Is.EqualTo("5,7,."));
        Assert.That(ParsersTools.BcfRead(Fixture("variants.bcf"), 5000).Count, Is.EqualTo(2510));
    }

    [Test]
    public void VcfQueryRegion_Schema_ValidatesCorrectly()
    {
        var vcf = Fixture("variants.vcf.gz");
        Assert.Throws<ArgumentException>(() => ParsersTools.VcfQueryRegion("", "chr1"));
        Assert.Throws<ArgumentException>(() => ParsersTools.VcfQueryRegion(vcf, ""));
        Assert.Throws<ArgumentException>(() => ParsersTools.VcfQueryRegion(vcf, "chr1", 0));
        Assert.Throws<ArgumentException>(() => ParsersTools.VcfQueryRegion(vcf, "chr1", 10, 9));
        Assert.Throws<ArgumentException>(() => ParsersTools.VcfQueryRegion(vcf, "chr1", indexPath: Fixture("none.tbi")));
        Assert.Throws<ArgumentException>(() => ParsersTools.VcfQueryRegion(_bigBed, "chr1")); // no index next to it
    }

    [TestCase("variants.vcf.gz")]
    [TestCase("variants.bcf")]
    public void VcfQueryRegion_Binding_EqualsPysamFetch(string file)
    {
        var result = ParsersTools.VcfQueryRegion(Fixture(file), "chr1", 300, 450);

        Assert.That(result.Records.Select(r => (r.Pos, r.Ref)), Is.EqualTo(new[] { (300, "C"), (400, "N") }));
        Assert.That(ParsersTools.VcfQueryRegion(Fixture(file), "nope").Count, Is.Zero);
    }

    [Test]
    public void TabixQuery_Schema_ValidatesCorrectly()
    {
        var gff = Fixture("genes.gff.gz");
        Assert.Throws<ArgumentException>(() => ParsersTools.TabixQuery("", "c1"));
        Assert.Throws<ArgumentException>(() => ParsersTools.TabixQuery(gff, ""));
        Assert.Throws<ArgumentException>(() => ParsersTools.TabixQuery(gff, "c1", 0));
        Assert.Throws<ArgumentException>(() => ParsersTools.TabixQuery(gff, "c1", 10, 9));
        Assert.Throws<ArgumentException>(() => ParsersTools.TabixQuery(gff, "c1", maxRecords: 0));
        Assert.Throws<ArgumentException>(() => ParsersTools.TabixQuery(Fixture("variants.bcf"), "chr1")); // BCF index
    }

    [Test]
    public void TabixQuery_Binding_EqualsPysamFetch()
    {
        var result = ParsersTools.TabixQuery(Fixture("genes.gff.gz"), "c1", 500, 600);

        Assert.That(result.SequenceNames, Is.EqualTo(new[] { "c1", "c2" }));
        Assert.That(result.HeaderLines, Is.EqualTo(new[] { "##gff-version 3" }));
        Assert.That(result.Lines, Is.EqualTo(new[]
        {
            "c1\tsrc\tgene\t77\t577\t.\t+\t.\tID=g0",
            "c1\tsrc\tgene\t128\t628\t.\t+\t.\tID=g1",
            "c1\tsrc\tgene\t556\t30556\t.\t+\t.\tID=g2"
        }));
        Assert.That(ParsersTools.TabixQuery(Fixture("genes.gff.gz"), "c1", 500, 600, maxRecords: 1).Truncated, Is.True);
    }
}
