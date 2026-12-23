using NUnit.Framework;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// VCF 4.5 base modifications, <c>Number=M</c> (audit A3-13). Source: VCFv4.5 specification (samtools/hts-specs
/// VCFv4.5.tex), "Individual format field format" and the four example records, the GT key (implicit first phasing
/// indicator) and the reserved keys M/DPM/ADM. Neither htslib nor vcf-validator checks these counts, so the
/// specification's own examples are the oracle.
/// </summary>
[TestFixture]
public class VcfParser_BaseModification_Tests
{
    private static string Vcf(string reference, string alt, string format, string sample, string version = "v4.5") =>
        $"##fileformat=VCF{version}\n##contig=<ID=chr,length=1000>\n" +
        "##ALT=<ID=DEL,Description=\"d\">\n" +
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"d\">\n" +
        "##FORMAT=<ID=M5mC,Number=M,Type=Float,Description=\"d\">\n" +
        "##FORMAT=<ID=M5hmC,Number=M,Type=Float,Description=\"d\">\n" +
        "##FORMAT=<ID=M6mA,Number=M,Type=Float,Description=\"d\">\n" +
        "##FORMAT=<ID=MxaoN,Number=M,Type=Float,Description=\"d\">\n" +
        "##FORMAT=<ID=DPM17802U,Number=M,Type=Integer,Description=\"d\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n" +
        $"chr\t10\t.\t{reference}\t{alt}\t.\t.\t.\t{format}\t{sample}\n";

    private static VcfParser.VcfDiagnosticKind[] Kinds(string content) =>
        VcfParser.Validate(content).Select(d => d.Kind).ToArray();

    // The four example records of the specification.
    [TestCase("C", "A", "GT:M5mC", "0/1:0.95")]
    [TestCase("C", "CTAG", "GT:M5mC", "0/1:0,0.5,0.7")]
    [TestCase("C", ".", "GT:M5mC:M5hmC", "0|0:0.9,0:0,0.1")]
    [TestCase("C", "A,T,G,ACG", "GT:M5mC", "/3|1/0|4|0/0/3/1:0.25,0.1,0.5,0.6,.")]
    // Counting rules of the same section.
    [TestCase("C", ".", "GT:M5mC", "0/0:0.5")]            // unphased repeats are encoded once
    [TestCase("C", ".", "GT:M5mC", "0|0:0.5,0.4")]        // phased alleles each
    [TestCase("CGA", ".", "GT:M5mC", "0:0.1,0.2")]        // "an allele of CGA has 2 M5mC values"
    [TestCase("CGA", ".", "GT:M6mA", "0:0.1")]            // A or T (either strand)
    [TestCase("CGA", ".", "GT:MxaoN", "0:0,0,0,0,0,0")]   // N: both strands of every base
    [TestCase("T", "<DEL>", "GT:DPM17802U", "0/1:7")]     // U = T; a symbolic allele has no bases
    [TestCase("C", "*", "GT:M5mC", "1|2:0.5")]            // index 2 does not exist (reported by GT), count not told
    [TestCase("C", "A", "GT:M5mC", "1/1:.")]              // no base can carry it: the field is missing
    [TestCase("C", "A", "GT:M5mC", "./.:.")]
    [TestCase("N", ".", "GT:M5mC", "0:0.5")]              // an N may or may not be a C: not told
    [TestCase("T", "<*>", "GT:M5mC", "0/0:0.5,0.5,0.5")]  // reference block: values of the whole block
    public void Validate_AcceptsTheCountsOfTheSpecification(string reference, string alt, string format, string sample) =>
        Assert.That(Kinds(Vcf(reference, alt, format, sample)).Where(k => k is VcfParser.VcfDiagnosticKind.ValueCount or
                VcfParser.VcfDiagnosticKind.ValueOutOfRange),
            Is.Empty);

    [TestCase("C", "A", "GT:M5mC", "0/1:0.95,0.1")]
    [TestCase("C", "CTAG", "GT:M5mC", "0/1:0.5,0.7")]
    [TestCase("C", ".", "GT:M5mC", "0|0:0.9")]
    [TestCase("C", ".", "GT:M5mC", "/0/0:0.9,0.9")]
    [TestCase("C", ".", "GT:M5mC", "|0/0:0.9")]           // first allele phased, second unphased: two entries
    [TestCase("C", "A,T,G,ACG", "GT:M5mC", "/3|1/0|4|0/0/3/1:0.25,0.1,0.5,0.6")]
    [TestCase("CGA", ".", "GT:MxaoN", "0:0,0,0")]
    [TestCase("C", "A", "GT:M5mC", "1/1:0.5")]
    public void Validate_ReportsAWrongNumberOfValues(string reference, string alt, string format, string sample) =>
        Assert.That(Kinds(Vcf(reference, alt, format, sample)), Is.EqualTo(new[] { VcfParser.VcfDiagnosticKind.ValueCount }));

    [Test]
    public void Validate_BaseModificationNeedsGtAndAFractionInZeroToOne()
    {
        var withoutGt = VcfParser.Validate(Vcf("C", ".", "M5mC", "0.5"));
        Assert.That(withoutGt.Select(d => (d.Kind, d.Field)),
            Is.EqualTo(new[] { (VcfParser.VcfDiagnosticKind.InvalidGenotype, "GT") }));
        Assert.That(Kinds(Vcf("C", ".", "GT:M5mC", "0:1.5")),
            Is.EqualTo(new[] { VcfParser.VcfDiagnosticKind.ValueOutOfRange }));
        // DPM is a read depth, not a fraction.
        Assert.That(Kinds(Vcf("T", ".", "GT:DPM17802U", "0:12")), Is.Empty);
    }

    [Test]
    public void Validate_NumberMIdEndsWithABase()
    {
        var content = Vcf("C", ".", "GT", "0").Replace("ID=M6mA,", "ID=METH,");
        Assert.That(VcfParser.Validate(content).Select(d => (d.Kind, d.Field)),
            Is.EqualTo(new[] { (VcfParser.VcfDiagnosticKind.InvalidMetaValue, "METH") }));
    }
}
