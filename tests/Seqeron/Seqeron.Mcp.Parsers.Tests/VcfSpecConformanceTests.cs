using NUnit.Framework;
using Seqeron.Mcp.Parsers.Tools;

namespace Seqeron.Mcp.Parsers.Tests;

/// <summary>PARSE-VCF-001: the VCF tools follow htslib semantics (bcftools 1.19 values).</summary>
[TestFixture]
public class VcfSpecConformanceTests
{
    [TestCase("GTC", "GTCT", "Insertion", 1)]
    [TestCase("AT", "GT", "SNP", 0)]
    [TestCase("A", ".", "Reference", 0)]
    [TestCase("A", "<DEL>", "Symbolic", 0)]
    public void VcfClassify_FollowsHtslib(string reference, string alt, string type, int length)
    {
        var result = ParsersTools.VcfClassify(reference, alt);

        Assert.Multiple(() =>
        {
            Assert.That(result.VariantType, Is.EqualTo(type));
            Assert.That(result.LengthDifference, Is.EqualTo(length));
        });
    }

    [TestCase("0", true, false, false)]
    [TestCase("1/1/1", false, true, false)]
    [TestCase("./1", false, false, false)]
    public void GenotypeTools_DelegateToLibrary(string genotype, bool homRef, bool homAlt, bool het)
    {
        Assert.Multiple(() =>
        {
            Assert.That(ParsersTools.VcfIsHomRef(genotype).Result, Is.EqualTo(homRef));
            Assert.That(ParsersTools.VcfIsHomAlt(genotype).Result, Is.EqualTo(homAlt));
            Assert.That(ParsersTools.VcfIsHet(genotype).Result, Is.EqualTo(het));
        });
    }

    [Test]
    public void VcfFilter_SnpAndMnp_UseAnyAltAllele()
    {
        const string vcf = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
                           "1\t30\t.\tA\tAT,G\t.\t.\t.\n1\t98\t.\tAC\tGT\t.\t.\t.";

        Assert.Multiple(() =>
        {
            Assert.That(ParsersTools.VcfFilter(vcf, "snp").Records.Select(r => r.Pos), Is.EqualTo(new[] { 30 }));
            Assert.That(ParsersTools.VcfFilter(vcf, "mnp").Records.Select(r => r.Pos), Is.EqualTo(new[] { 98 }));
        });
    }

    // bcftools 1.24 view -r 1:100-100 --regions-overlap 1 / 0 / 2.
    [TestCase("record", "90,97,100")]
    [TestCase("pos", "100")]
    [TestCase("variant", "90,97,100")]
    public void VcfFilter_Region_SelectsByOverlapMode(string mode, string expected)
    {
        const string vcf = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
                           "1\t90\t.\tACGTACGTACG\tA\t.\t.\t.\n1\t97\t.\tACGT\tACCA\t.\t.\t.\n1\t100\t.\tA\tG\t.\t.\t.";

        var result = ParsersTools.VcfFilter(vcf, chrom: "1", start: 100, end: 100, regionsOverlap: mode);

        Assert.That(string.Join(',', result.Records.Select(r => r.Pos)), Is.EqualTo(expected));
    }

    [Test]
    public void VcfFilter_Region_RequiresChromAndKnownMode()
    {
        const string vcf = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t1\t.\tA\tG\t.\t.\t.";

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => ParsersTools.VcfFilter(vcf, start: 1));
            Assert.Throws<ArgumentException>(() => ParsersTools.VcfFilter(vcf, chrom: "1", start: 1, regionsOverlap: "3"));
        });
    }
}
