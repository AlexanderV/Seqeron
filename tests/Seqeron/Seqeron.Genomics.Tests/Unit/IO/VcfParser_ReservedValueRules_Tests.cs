using NUnit.Framework;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// SVTYPE, SVLEN, AA, END and VCF 4.5 reserved definitions in VcfParser.Validate (F134-F136). Sources: VCF 4.1-4.5
/// specifications and EBI vcf_validator 0.10.2 (record.cpp strict_validation_info_predefined_tags), run on the same
/// records; where the two differ the case says so.
/// </summary>
[TestFixture]
public class VcfParser_ReservedValueRules_Tests
{
    private static string Vcf(string version, string meta, params string[] records) =>
        $"##fileformat=VCF{version}\n##contig=<ID=1,length=100000>\n{meta}" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" + (records[0].Split('\t').Length > 8 ? "\tFORMAT\tS" : "") + "\n" +
        string.Concat(records.Select(r => r + "\n"));

    private static string Info(string id, string number, string type) =>
        $"##INFO=<ID={id},Number={number},Type={type},Description=\"d\">\n";

    private static string Format(string id, string number, string type) =>
        $"##FORMAT=<ID={id},Number={number},Type={type},Description=\"d\">\n";

    private static readonly string Meta =
        Info("AA", "1", "String") + Info("END", "1", "Integer") + Info("SVTYPE", "1", "String") +
        Info("SVLEN", ".", "Integer") + Info("IMPRECISE", "0", "Flag") + Info("XX", ".", "String");

    private static string Record(string reference, string alt, string info) => $"1\t100\t.\t{reference}\t{alt}\t.\t.\t{info}";

    private static string[] Fields(string content) =>
        VcfParser.Validate(content)
            .Where(d => d.Kind is VcfParser.VcfDiagnosticKind.InvalidStructuralVariant or
                VcfParser.VcfDiagnosticKind.InvalidCharacter)
            .Select(d => d.Field).ToArray();

    // vcf-validator: SVTYPE is one of BND, CNV, DEL, DUP, INS, INV in 4.1-4.4. '.' is the missing value, which it
    // rejects although the specification allows it for any field.
    [TestCase("v4.1", "DEL", true)]
    [TestCase("v4.2", "BND", true)]
    [TestCase("v4.3", "TRA", false)]
    [TestCase("v4.3", "DEL:ME", false)]
    [TestCase("v4.4", "del", false)]
    [TestCase("v4.5", "CNV", true)]
    [TestCase("v4.5", "XYZ", false)]
    [TestCase("v4.3", ".", true)]
    public void Validate_SvTypeValueList(string version, string type, bool valid) =>
        Assert.That(Fields(Vcf(version, Meta, Record("A", "C", "SVTYPE=" + type))),
            valid ? Is.Empty : Is.EqualTo(new[] { "SVTYPE" }));

    // Before 4.4: SVLEN = len(ALT) - len(REF) for base alleles; >= 0 for <INS>, <DUP>, <= 0 for <DEL> (4.1 spec
    // "Longer ALT alleles have positive values"; vcf-validator agrees). '.' is missing.
    [TestCase("v4.1", "A", "ACG", "2", true)]
    [TestCase("v4.2", "A", "ACG", "3", false)]
    [TestCase("v4.3", "CGTGGATGCGGGGAC", "C", "-14", true)] // the specification's example
    [TestCase("v4.3", "ACG", "A", "2", false)]
    [TestCase("v4.3", "A", "<DEL>", "-5", true)]
    [TestCase("v4.3", "A", "<DEL>", "5", false)]
    [TestCase("v4.2", "A", "<INS:ME:L1>", "-5", false)]
    [TestCase("v4.2", "A", "<DUP:TANDEM>", "76", true)]
    [TestCase("v4.3", "A", "<INV>", "-5", true)]
    [TestCase("v4.3", "A", "ACG,AC", "2,1", true)]
    [TestCase("v4.3", "A", "ACG,AC", "2,2", false)]
    [TestCase("v4.3", "A", "ACG,AC", "9", true)] // not one value per ALT: not compared, as vcf-validator
    [TestCase("v4.3", "A", "ACG", ".", true)]
    [TestCase("v4.4", "A", "<DEL>", "5", true)]  // 4.4: the absolute value
    [TestCase("v4.4", "A", "ACG", "3", true)]    // 4.4: "should" be '.', only a warning
    public void Validate_SvLengthBefore44(string version, string reference, string alt, string length, bool valid) =>
        Assert.That(Fields(Vcf(version, Meta, Record(reference, alt, "SVLEN=" + length))).Where(f => f == "SVLEN"),
            valid ? Is.Empty : Is.EqualTo(new[] { "SVLEN" }));

    // AA: vcf-validator's pattern excludes ',', ';' and '='; VCF 4.1 / 4.2 allow no white space in INFO values.
    // A '=' in another value is in vcf-validator's passing corpus and is not reported.
    [TestCase("v4.3", "AA=a=b", "AA")]
    [TestCase("v4.4", "AA=.", null)]
    [TestCase("v4.1", "AA=a b", "AA")]
    [TestCase("v4.2", "XX=a b", "XX")]
    [TestCase("v4.3", "XX=a b", null)]
    [TestCase("v4.3", "XX=a=b", null)]
    public void Validate_InfoValueCharacters(string version, string info, string? field) =>
        Assert.That(Fields(Vcf(version, Meta, Record("A", "C", info))),
            field == null ? Is.Empty : Is.EqualTo(new[] { field }));

    // Before 4.5, as vcf-validator: END is checked when the record says IMPRECISE=0 (its passing corpus has SNVs
    // with END=0 and END=2184). VCF 4.5: END "must be set to the maximum end reference position".
    [TestCase("v4.3", "AC", "A", "END=101;IMPRECISE=0", true)]
    [TestCase("v4.3", "A", "C", "END=105;IMPRECISE=0", false)]
    [TestCase("v4.1", "A", "<DEL>", "END=105;IMPRECISE=0", false)]
    [TestCase("v4.4", "A", "<DEL>", "END=105;IMPRECISE=0", true)] // 4.4: POS + SVLEN
    [TestCase("v4.3", "A", "C", "END=2184", true)]
    [TestCase("v4.5", "A", "C", "END=100", true)]
    [TestCase("v4.5", "A", "C", "END=105", false)]
    [TestCase("v4.5", "A", "<DEL>", "END=105;SVLEN=5", true)]
    [TestCase("v4.5", "A", "<DEL>", "END=104;SVLEN=5", false)]
    [TestCase("v4.5", "A", "<DEL>,<DUP>", "END=110;SVLEN=5,10", true)] // the longest allele
    [TestCase("v4.5", "A", "<INS>", "END=100;SVLEN=50", true)]
    [TestCase("v4.5", "A", "<DEL>", "END=105", true)]                  // no SVLEN: the end is open
    public void Validate_End(string version, string reference, string alt, string info, bool valid) =>
        Assert.That(Fields(Vcf(version, Meta, Record(reference, alt, info))).Where(f => f == "END"),
            valid ? Is.Empty : Is.EqualTo(new[] { "END" }));

    // FORMAT LEN 7 at POS 100 ends the block at 106.
    [TestCase("106", true)]
    [TestCase("100", false)]
    public void Validate_EndOfReferenceBlocks45(string end, bool valid)
    {
        var record = $"1\t100\t.\tA\t<*>\t.\t.\tEND={end}\tLEN\t7";
        var content = Vcf("v4.5", Meta + Format("LEN", "1", "Integer"), record);

        Assert.That(Fields(content).Where(f => f == "END"), valid ? Is.Empty : Is.EqualTo(new[] { "END" }));
    }

    // VCF 4.5 tables "Reserved INFO keys" / "Reserved genotype keys" and the structural variant header lines.
    [TestCase("INFO", "MQ", "1", "Float", true)]
    [TestCase("INFO", "MQ", "1", "Integer", false)]
    [TestCase("INFO", "SB", "4", "Integer", true)]
    [TestCase("INFO", "SB", "1", "Integer", false)]
    [TestCase("INFO", "SVLEN", "A", "Integer", true)]
    [TestCase("INFO", "SVLEN", ".", "Integer", false)]
    [TestCase("INFO", "CN", "1", "Integer", false)]
    [TestCase("FORMAT", "MQ", "1", "Integer", true)]
    [TestCase("FORMAT", "CN", "1", "Integer", false)]
    [TestCase("FORMAT", "LEN", "1", "Integer", true)]
    [TestCase("FORMAT", "LAA", ".", "Integer", true)]
    [TestCase("FORMAT", "LAD", "LR", "Integer", true)]
    [TestCase("FORMAT", "LAD", "R", "Integer", false)]
    [TestCase("FORMAT", "LEC", "LA", "Integer", true)]
    [TestCase("FORMAT", "LPL", "LG", "Integer", true)]
    [TestCase("FORMAT", "PP", "G", "Float", false)]
    [TestCase("FORMAT", "M5mC", "M", "Float", true)]
    [TestCase("FORMAT", "M5mC", "1", "Float", false)]
    [TestCase("FORMAT", "DPM27551C", "M", "Integer", true)]
    [TestCase("FORMAT", "ADM27551C", "M", "Float", false)]
    [TestCase("FORMAT", "M27551C", "M", "Float", true)]
    public void Validate_Version45Definitions(string key, string id, string number, string type, bool valid)
    {
        var definition = $"##{key}=<ID={id},Number={number},Type={type},Description=\"d\">\n";
        var content = Vcf("v4.5", definition, Record("A", "C", "."));

        Assert.That(VcfParser.Validate(content).Select(d => d.Kind),
            valid ? Is.Empty : Is.EqualTo(new[] { VcfParser.VcfDiagnosticKind.ReservedKeyMismatch }));
    }

    private static readonly string LocalMeta =
        Format("GT", "1", "String") + Format("LAA", ".", "Integer") + Format("LAD", "LR", "Integer") +
        Format("LEC", "LA", "Integer") + Format("LPL", "LG", "Integer");

    private static IEnumerable<string> Local(string format, string sample) =>
        VcfParser.Validate(Vcf("v4.5", LocalMeta, $"1\t100\t.\tG\tA,C,T,<*>\t.\t.\t.\t{format}\t{sample}"))
            .Select(d => d.Kind + ":" + d.Field);

    // VCF 4.5 local alleles (the specification's example "REF G, ALT A,C,T,<*>").
    [TestCase("GT:LAA:LAD:LPL", "2/4:2,4:20,30,10:90,80,0,100,110,120", null)]
    [TestCase("GT:LAA:LAD:LPL", "0/0::30:0", null)]
    [TestCase("GT:LAA:LAD:LEC", "0/1:3:15,25:4", null)]
    [TestCase("GT:LAA:LAD", "2/4:2,4:20,30", "ValueCount:LAD")]
    [TestCase("GT:LAA:LEC", "2/4:2,4:1,2,3", "ValueCount:LEC")]
    [TestCase("GT:LAA:LPL", "0/3:3:40,0", "ValueCount:LPL")]
    [TestCase("GT:LAD", "0/0:30", "InvalidGenotype:LAA")]
    [TestCase("GT:LAD:LAA", "2/4:20,30,10:2,4", "InvalidGenotype:LAA")]
    [TestCase("GT:LAA", "0/0:5", "InvalidGenotype:LAA")]
    [TestCase("GT:LAA", "0/0:2,2", "InvalidGenotype:LAA")]
    public void Validate_LocalAlleles45(string format, string sample, string? expected) =>
        Assert.That(Local(format, sample), expected == null ? Is.Empty : Is.EqualTo(new[] { expected }));
}
