using NUnit.Framework;
using Seqeron.Mcp.Parsers.Tools;

namespace Seqeron.Mcp.Parsers.Tests;

/// <summary>R2-WP3 (audit A2-10..A2-14): the options the MCP wrappers expose delegate to the library.</summary>
[TestFixture]
public class Round2FidelityToolTests
{
    [Test]
    public void GffParse_ReturnsGapBlocks()
    {
        var result = ParsersTools.GffParse("chr3\t.\tMatch\t1\t23\t.\t.\t.\tID=m;Target=EST23 1 21;Gap=M8 D3 M6 I1 M6\n");

        Assert.That(result.Records.Single().GapBlocks!.Select(b => (b.Code, b.ReferenceStart, b.TargetStart)).Take(2),
            Is.EqualTo(new[] { ("M", (int?)1, (int?)1), ("D", (int?)9, (int?)null) }));
    }

    [Test]
    public void GffConvert_KeepDocumentLines_KeepsCommentsInGtf()
    {
        const string gtf = "c\ts\texon\t1\t9\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n# tail\n";

        Assert.That(ParsersTools.GffConvert(gtf, "gtf", "gtf").Content, Does.Not.Contain("# tail"));
        Assert.That(ParsersTools.GffConvert(gtf, "gtf", "gtf", keepDocumentLines: true).Content, Is.EqualTo(gtf));
    }

    [Test]
    public void BedParse_StrictScore_RejectsOutOfRange()
    {
        const string bed = "c\t1\t5\tn\t1001\n";

        Assert.That(ParsersTools.BedParse(bed).Count, Is.EqualTo(1));
        Assert.That(ParsersTools.BedParse(bed, strictScore: true).Count, Is.Zero);
    }

    [Test]
    public void BedMerge_WidenZeroLength_MatchesBedtools()
    {
        const string bed = "c\t10\t20\ta\nc\t20\t20\tz\n";

        Assert.That(ParsersTools.BedMerge(bed, widenZeroLength: true).Records.Single().ChromEnd, Is.EqualTo(21));
        Assert.That(ParsersTools.BedMerge(bed).Records.Single().ChromEnd, Is.EqualTo(20));
    }

    [Test]
    public void VcfValidate_ReportsHeaderViolations()
    {
        var result = ParsersTools.VcfValidate(
            "##fileformat=VCFv4.3\n##FILTER=<ID=q10>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");

        Assert.That(result.Diagnostics.Single().Kind, Is.EqualTo("MissingMetaAttribute"));
    }
}
