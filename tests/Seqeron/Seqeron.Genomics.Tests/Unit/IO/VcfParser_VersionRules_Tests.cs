using NUnit.Framework;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// Version-dependent rules of VcfParser.Validate (F125, F126): reserved keys of VCF 4.1-4.4, header lines and the
/// structural variant, tandem repeat and phase-set rules of VCF 4.4. Verdicts were compared with EBI
/// vcf_validator 0.10.2; the cases it accepts although the specification says "must" are named in the report.
/// </summary>
[TestFixture]
public class VcfParser_VersionRules_Tests
{
    private static string Vcf(string version, params string[] meta) =>
        "##fileformat=VCF" + version + "\n" + string.Concat(meta.Select(m => m + "\n")) +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    private static string Field(string key, string id, string number, string type) =>
        $"##{key}=<ID={id},Number={number},Type={type},Description=\"d\">";

    private static IEnumerable<VcfParser.VcfDiagnosticKind> Kinds(string content) =>
        VcfParser.Validate(content).Select(d => d.Kind).Distinct();

    // vcf-validator inc/vcf/file_structure.hpp: info_v41_v42 / info_v43 / info_v44, format_*.
    [TestCase("v4.1", "INFO", "AF", "1", "Float", false)]
    [TestCase("v4.1", "INFO", "AD", "1", "Integer", true)]   // AD is reserved from 4.3
    [TestCase("v4.2", "INFO", "MQ", "1", "Float", true)]     // any Type, Number=1
    [TestCase("v4.2", "INFO", "MQ", "2", "Float", false)]
    [TestCase("v4.2", "FORMAT", "CNL", ".", "Float", true)]
    [TestCase("v4.2", "FORMAT", "GLE", "1", "String", false)]
    [TestCase("v4.3", "FORMAT", "CNL", ".", "Float", false)]    // Number=G from 4.3
    [TestCase("v4.3", "INFO", "AD", "1", "Integer", false)]
    [TestCase("v4.3", "INFO", "CN", "A", "Float", false)]
    [TestCase("v4.4", "INFO", "CN", "A", "Float", true)]
    [TestCase("v4.4", "INFO", "CN", "1", "Integer", false)]
    [TestCase("v4.4", "INFO", "SVLEN", ".", "Integer", false)]
    [TestCase("v4.4", "FORMAT", "CN", "1", "Float", true)]
    [TestCase("v4.4", "FORMAT", "PSL", "P", "String", true)]
    [TestCase("v4.3", "FORMAT", "XX", "P", "String", false)] // Number=P exists from 4.4
    [TestCase("v4.4", "FORMAT", "XX", "P", "String", true)]
    [TestCase("v4.4", "INFO", "XX", "P", "String", false)]
    [TestCase("v4.5", "FORMAT", "XX", "LR", "Integer", true)]
    [TestCase("v4.5", "FORMAT", "XXC", "M", "Float", true)] // 4.5: an M ID ends with A, C, G, T, U or N
    public void Validate_FieldDefinitionsFollowTheVersion(
        string version, string key, string id, string number, string type, bool valid) =>
        Assert.That(VcfParser.Validate(Vcf(version, Field(key, id, number, type))), valid ? Is.Empty : Is.Not.Empty);


    // Specification §1.4 and vcf-validator (meta_entry.cpp, vcf*.ragel).
    [TestCase("v4.3", "##ALT=<ID=DEL:ME:ALU,Description=\"d\">", true)]
    [TestCase("v4.3", "##ALT=<ID=BND:X,Description=\"d\">", true)]
    [TestCase("v4.4", "##ALT=<ID=BND:X,Description=\"d\">", false)]
    [TestCase("v4.1", "##ALT=<ID=MOB:ALU,Description=\"d\">", false)]
    [TestCase("v4.1", "##ALT=<ID=NON_REF,Description=\"d\">", true)]
    [TestCase("v4.2", "##assembly=ftp://h/a.fa", true)]
    [TestCase("v4.2", "##assembly=url", false)]
    [TestCase("v4.3", "##assembly=<ftp://h/a.fa>", false)]
    [TestCase("v4.3", "##pedigreeDB=http://123.0.1.2:8080/db", true)]
    [TestCase("v4.2", "##pedigreeDB=<ftp://user@host:8080/db?a=1>", true)]
    [TestCase("v4.4", "##pedigreeDB=<file:///data/ped.db>", true)]
    [TestCase("v4.4", "##pedigreeDB=<db>", false)]
    [TestCase("v4.3", "##META=<ID=Assay,Type=String,Number=.,Values=[WholeGenome, Exome]>", true)]
    [TestCase("v4.4", "##META=<ID=Assay,Number=1,Type=String,Values=[a]>", false)]
    [TestCase("v4.4", "##META=<ID=Assay,Number=.,Type=Integer,Values=[a]>", false)]
    [TestCase("v4.3", "##META=<ID=Assay,Number=.,Type=String>", false)]
    [TestCase("v4.3", "##META=<ID=Assay,Number=.,Type=String,Values=[Whole Genome]>", false)]
    [TestCase("v4.2", "##SAMPLE=<ID=S1,Genomes=G1;G2,Mixture=.3;.7,Description=\"d\">", true)]
    [TestCase("v4.2", "##SAMPLE=<ID=S1>", false)]
    [TestCase("v4.3", "##SAMPLE=<ID=S1>", true)]
    [TestCase("v4.3", "##SAMPLE=<ID=S/1>", false)]
    [TestCase("v4.1", "##PEDIGREE=<Name_0=G0-ID,Name_1=G1-ID>", true)]
    [TestCase("v4.2", "##PEDIGREE=<Name_0=a/b>", false)]
    [TestCase("v4.3", "##PEDIGREE=<ID=c,Mother=m,Father=f>", true)]
    [TestCase("v4.3", "##PEDIGREE=<ID=t,Original=g>", true)]
    [TestCase("v4.4", "##PEDIGREE=<ID=s,Name_1=a,Name_2=b>", true)]
    [TestCase("v4.4", "##PEDIGREE=<ID=c,Father=f>", false)]
    [TestCase("v4.3", "##PEDIGREE=<ID=t>", false)]
    [TestCase("v4.3", "##PEDIGREE=<Name_0=G0>", false)]
    public void Validate_HeaderLineRules(string version, string line, bool valid) =>
        Assert.That(VcfParser.Validate(Vcf(version, line)), valid ? Is.Empty : Is.Not.Empty);

    // VCF 4.4 §3 (structural variant INFO keys, tandem repeats) and §1.6.2 (PSL / PSO).
    [TestCase("<DEL>", "SVLEN=5;SVCLAIM=D", "", true)]
    [TestCase("<DEL>", "SVLEN=5", "", false)]
    [TestCase("<DEL>", "SVCLAIM=D", "", false)]
    [TestCase("<DUP>", "SVLEN=5;SVCLAIM=.", "", false)]
    [TestCase("<CNV>", "SVLEN=5", "", true)]
    [TestCase("<CNV>", "SVLEN=5;SVCLAIM=J", "", false)]
    [TestCase("<INV>", "SVLEN=5;SVCLAIM=DJ", "", true)]
    [TestCase("<INS>", "SVLEN=5;SVCLAIM=D", "", false)]
    [TestCase("<R>", "SVLEN=.;SVCLAIM=D", "", false)]
    [TestCase("G[2:5[", "SVCLAIM=DJ", "", false)]
    [TestCase("G[2:5[", "SVCLAIM=J", "", true)]
    [TestCase("<BND:X>", ".", "", false)]
    [TestCase("<MOB:ALU>", ".", "", false)]
    [TestCase("<CNV:TR>", "SVLEN=30;RUS=CAG;RUL=3;RUC=10;RB=30", "", true)]
    [TestCase("<CNV:TR>", "SVLEN=30", "", false)]
    [TestCase("<CNV:TR>", "SVLEN=30;RN=2;RUS=CAG,TG", "", true)]
    [TestCase("<CNV:TR>", "SVLEN=30;RN=2;RUS=CAG", "", false)]
    [TestCase("<CNV:TR>", "SVLEN=30;RUS=CAG;RUL=2", "", false)]
    [TestCase("<CNV:TR>", "SVLEN=30;RUS=CXG", "", false)]
    [TestCase("<CNV:TR>", "SVLEN=30;RUS=CAG;RUC=10;CIRUC=-1,1", "", true)]
    [TestCase("<CNV:TR>", "SVLEN=30;RUS=CAG;RUC=10;CIRUC=-1", "", false)]
    [TestCase("<CNV:TR>", "SVLEN=30;RUS=CAG;CIRUC=-1,1", "", false)]
    [TestCase("<CNV:TR>", "SVLEN=30;RUS=CAG;RB=30;CIRB=1,2", "", false)]
    [TestCase("<CNV:TR>", "SVLEN=30;RUS=CAG;RUC=2;RUB=3,3", "", true)]
    [TestCase("<CNV:TR>", "SVLEN=30;RUS=CAG;RUC=2;RUB=3", "", false)]
    [TestCase("<CNV:TR>", "SVLEN=30;RUS=CAG;RUB=3", "", false)]
    [TestCase("<DEL>", "SVLEN=5;SVCLAIM=D;CIPOS=-1,1;CIEND=0,0", "", true)]
    [TestCase("<DEL>", "SVLEN=5;SVCLAIM=D;CIPOS=-1", "", false)]
    [TestCase("<DEL>", "SVLEN=5;SVCLAIM=D;CIPOS=1,2", "", false)]
    [TestCase("<DEL>", "SVLEN=5;SVCLAIM=D;CIEND=-2,-1", "", false)]
    [TestCase("<INS:ME>", "SVLEN=5;MEINFO=a,1,2", "", false)]
    [TestCase("<DEL>,<DUP>", "SVLEN=5,6;SVCLAIM=D,D", "GT:CN 1/2:1", false)]
    [TestCase("<DEL>,<DUP>", "SVLEN=5,5;SVCLAIM=D,D", "GT:CN 1/2:1", true)]
    [TestCase("A", ".", "GT:CICN 0/1:0,1", false)]
    [TestCase("A", ".", "GT:PSL 0|1:a,b", true)]
    [TestCase("A", ".", "GT:PSL 0/1:a,.", false)]
    [TestCase("A", ".", "GT:PSL |0/1:a,.", true)]
    [TestCase("A", ".", "GT:PSL 0|1:a", false)]
    [TestCase("A", ".", "GT:PS:PSL 0|1:5:a,b", false)]
    [TestCase("A", ".", "GT:PSL:PSO 0|1:a,.:1,2", false)]
    [TestCase("A", ".", "GT:PSL:PSO 0|1:a,.:1,.", true)]
    public void Validate_Vcf44StructuralVariantAndPhasingRules(string alt, string info, string format, bool valid)
    {
        var keys = info.Split(';').Select(e => e.Split('=')[0]).Where(k => k != ".")
            .Select(k => (Key: "INFO", Id: k))
            .Concat(format.Length == 0 ? [] : format.Split(' ')[0].Split(':').Select(k => (Key: "FORMAT", Id: k)));
        var meta = keys.Select(k => k.Id == "IMPRECISE"
            ? Field(k.Key, k.Id, "0", "Flag")
            : Field(k.Key, k.Id, Definition(k.Key, k.Id).Number, Definition(k.Key, k.Id).Type)).ToArray();
        var content = Vcf("v4.4", meta) + $"1\t100\t.\tT\t{alt}\t.\t.\t{info}\n";
        if (format.Length > 0)
        {
            content = content.Replace("\tINFO\n", "\tINFO\tFORMAT\tS\n").TrimEnd('\n') +
                      "\t" + format.Replace(' ', '\t') + "\n";
        }

        Assert.That(VcfParser.Validate(content), valid ? Is.Empty : Is.Not.Empty);
    }

    private static (string Number, string Type) Definition(string key, string id) => id switch
    {
        "SVLEN" => ("A", "Integer"),
        "SVCLAIM" => ("A", "String"),
        "RN" => ("A", "Integer"),
        "RUS" or "MEINFO" => (".", "String"),
        "RUC" or "CIRUC" => (".", "Float"),
        "GT" => ("1", "String"),
        "CN" => ("1", "Float"),
        "CICN" => ("2", "Float"),
        "PS" => ("1", "Integer"),
        "PSL" => ("P", "String"),
        "PSO" => ("P", "Integer"),
        _ => (".", "Integer")
    };

    // Rules of the 4.4 specification do not apply to earlier versions.
    [Test]
    public void Validate_Vcf43SymbolicAllele_NeedsNoSvLength()
    {
        var content = Vcf("v4.3") + "1\t100\t.\tT\t<DEL>\t.\t.\t.\n";

        Assert.That(VcfParser.Validate(content), Is.Empty);
    }

    [Test]
    public void Validate_ReportsStructuralVariantAndPhasingKinds()
    {
        var content = Vcf("v4.4", Field("FORMAT", "GT", "1", "String"), Field("FORMAT", "PSL", "P", "String"))
            .Replace("\tINFO\n", "\tINFO\tFORMAT\tS\n") + "1\t100\t.\tT\t<DEL>\t.\t.\t.\tGT:PSL\t0/1:a,.\n";

        Assert.That(Kinds(content), Is.EquivalentTo(new[]
        {
            VcfParser.VcfDiagnosticKind.InvalidStructuralVariant, VcfParser.VcfDiagnosticKind.InvalidPhasing
        }));
    }
}
