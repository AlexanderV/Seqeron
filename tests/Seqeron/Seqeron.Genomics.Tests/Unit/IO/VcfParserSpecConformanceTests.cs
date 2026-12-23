using System.IO.Compression;
using System.Text;
using VcfRecord = Seqeron.Genomics.IO.VcfParser.VcfRecord;
using VariantType = Seqeron.Genomics.IO.VcfParser.VariantType;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// PARSE-VCF-001 conformance: expected values come from the VCF v4.3 specification and were computed with
/// bcftools 1.19 / htslib (bcftools query %TYPE, stats, view -g, +fill-tags) and pysam 0.24.1.
/// </summary>
[TestFixture]
public class VcfParserSpecConformanceTests
{
    private static string Tabs(string text) => string.Join('\n',
        text.Replace("\r", "").Split('\n').Select(l => l.StartsWith("##")
            ? l
            : string.Join('\t', l.Split(' ', StringSplitOptions.RemoveEmptyEntries))));

    // The example of VCF v4.3 §1.1.
    private static readonly string SpecExample = Tabs("""
        ##fileformat=VCFv4.3
        ##fileDate=20090805
        ##contig=<ID=20,length=62435964,assembly=B36,md5=f126cdf8a6e0c7f379d618ff66beb2da,species="Homo sapiens",taxonomy=x>
        ##contig=<ID=21,length=46944323>
        ##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of Samples With Data">
        ##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP membership, build 129">
        ##FILTER=<ID=q10,Description="Quality below 10">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM POS ID REF ALT QUAL FILTER INFO FORMAT NA00001 NA00002 NA00003
        20 14370 rs6054257 G A 29 PASS NS=3;DB GT:GQ:DP:HQ 0|0:48:1:51,51 1|0:48:8:51,51 1/1:43:5:.,.
        20 17330 . T A 3 q10 NS=3 GT:GQ:DP:HQ 0|0:49:3:58,50 0|1:3:5:65,3 0/0:41:3
        20 1110696 rs6040355 A G,T 67 PASS NS=2 GT:GQ:DP:HQ 1|2:21:6:23,27 2|1:2:0:18,2 2/2:35:4
        20 1230237 . T . 47 PASS NS=3 GT:GQ:DP:HQ 0|0:54:7:56,60 0|0:48:4:51,51 0/0:61:2
        20 1234567 microsat1 GTC G,GTCT 50 PASS NS=3 GT:GQ:DP 0/1:35:4 0/2:17:2 1/1:40:3
        """);

    private static List<VcfRecord> Records(string vcf) => VcfParser.Parse(vcf).ToList();

    private static VcfRecord Allele(string reference, string alt, string? info = null) =>
        Records($"1\t100\t.\t{reference}\t{alt}\t.\t.\t{info ?? "."}").Single();

    private static string Write(IEnumerable<VcfRecord> records, VcfParser.VcfHeader? header = null)
    {
        using var writer = new StringWriter { NewLine = "\n" };
        VcfParser.WriteToStream(writer, records, header);
        return writer.ToString();
    }

    [Test]
    public void SpecExample_Statistics_MatchBcftoolsStats()
    {
        var records = Records(SpecExample);
        var stats = VcfParser.CalculateStatistics(records);

        Assert.Multiple(() =>
        {
            Assert.That(stats.TotalVariants, Is.EqualTo(5));
            Assert.That(stats.SnpCount, Is.EqualTo(3), "number of SNPs: 3 (the no-ALT record is not a SNP)");
            Assert.That(stats.IndelCount, Is.EqualTo(1));
            Assert.That(stats.ComplexCount, Is.EqualTo(0), "microsat1 GTC>G,GTCT is an indel, not 'other'");
            Assert.That(VcfParser.CalculateTiTvRatio(records), Is.EqualTo(1.0), "TSTV ts=2 tv=2");
            Assert.That(VcfParser.ClassifyVariant(records[3]), Is.EqualTo(VariantType.Reference));
            Assert.That(VcfParser.ClassifyVariant(records[4], 0), Is.EqualTo(VariantType.Deletion));
            Assert.That(VcfParser.ClassifyVariant(records[4], 1), Is.EqualTo(VariantType.Insertion));
            Assert.That(VcfParser.CalculateAlleleFrequency(records.Skip(2).Take(1)), Is.EqualTo(2.0 / 6).Within(1e-12));
            Assert.That(VcfParser.CalculateAlleleFrequency(records.Skip(2).Take(1), 1), Is.EqualTo(4.0 / 6).Within(1e-12));
        });
    }

    // bcftools query -f '%TYPE' (htslib bcf_set_variant_type).
    [TestCase("GTC", "GTCT", VariantType.Insertion)]
    [TestCase("GTC", "G", VariantType.Deletion)]
    [TestCase("AT", "GT", VariantType.SNP)]
    [TestCase("TA", "TG", VariantType.SNP)]
    [TestCase("AC", "GT", VariantType.MNP)]
    [TestCase("AT", "ATG", VariantType.Insertion)]
    [TestCase("A", "TG", VariantType.Complex)]
    [TestCase("ACG", "TG", VariantType.Complex)]
    [TestCase("AT", "G", VariantType.Complex)]
    [TestCase("A", ".", VariantType.Reference)]
    [TestCase("A", "<NON_REF>", VariantType.Reference)]
    [TestCase("A", "<*>", VariantType.Reference)]
    [TestCase("A", "<DEL>", VariantType.Symbolic)]
    [TestCase("A", "G]17:198982]", VariantType.Symbolic)]
    [TestCase("A", "A.", VariantType.Symbolic)]
    public void ClassifyVariant_MatchesHtslib(string reference, string alt, VariantType expected) =>
        Assert.That(VcfParser.ClassifyVariant(Allele(reference, alt)), Is.EqualTo(expected));

    [Test]
    public void TypeFilters_UseEveryAltAllele_AsBcftoolsView()
    {
        // bcftools view -v snps / -v indels both select this record.
        var records = Records("1\t30\t.\tA\tAT,G\t.\t.\t.");

        Assert.Multiple(() =>
        {
            Assert.That(VcfParser.FilterSNPs(records), Has.Exactly(1).Items);
            Assert.That(VcfParser.FilterIndels(records), Has.Exactly(1).Items);
            Assert.That(VcfParser.FilterByType(records, VariantType.SNP), Has.Exactly(1).Items);
        });
    }

    [Test]
    public void TiTv_IgnoresNAndSymbolic_AndUsesDifferingBaseOfPaddedSnp()
    {
        // ts: A>G, AT>GT, TA>TG; tv: A>C; N and * are not counted (bcftools stats: acgt2int < 0).
        var records = Records("1\t1\t.\tA\tG\t.\t.\t.\n1\t2\t.\tAT\tGT\t.\t.\t.\n1\t3\t.\tTA\tTG\t.\t.\t.\n" +
                              "1\t4\t.\tA\tN,*,C\t.\t.\t.\n1\t5\t.\tN\tA\t.\t.\t.");

        Assert.That(VcfParser.CalculateTiTvRatio(records), Is.EqualTo(3.0));
    }

    [Test]
    public void SubstitutionClassifier_AllPairs()
    {
        var transitions = new[] { "AG", "GA", "CT", "TC" };
        foreach (var r in "ACGTacgtN")
        {
            foreach (var a in "ACGTacgtN")
            {
                var pair = $"{r}{a}".ToUpperInvariant();
                var expected = pair.Contains('N') || pair[0] == pair[1] ? SubstitutionClass.Other
                    : transitions.Contains(pair) ? SubstitutionClass.Transition
                    : SubstitutionClass.Transversion;
                Assert.That(SubstitutionClassifier.Classify(r, a), Is.EqualTo(expected), $"{r}>{a}");
            }
        }
    }

    // htslib bcf_gt_type (bcftools view -g hom|het|miss): any ploidy; a missing allele is neither.
    [TestCase("0", true, false, false)]
    [TestCase("1", false, true, false)]
    [TestCase("0/0/0", true, false, false)]
    [TestCase("1/1/1", false, true, false)]
    [TestCase("0/0/1", false, false, true)]
    [TestCase("1/2", false, false, true)]
    [TestCase("./0", false, false, false)]
    [TestCase("./1", false, false, false)]
    [TestCase(".", false, false, false)]
    [TestCase("|0|1", false, false, true)] // VCF 4.4 leading phasing indicator
    public void Genotype_Zygosity_MatchesHtslib(string gt, bool homRef, bool homAlt, bool het)
    {
        Assert.Multiple(() =>
        {
            Assert.That(VcfParser.IsHomRefGenotype(gt), Is.EqualTo(homRef));
            Assert.That(VcfParser.IsHomAltGenotype(gt), Is.EqualTo(homAlt));
            Assert.That(VcfParser.IsHetGenotype(gt), Is.EqualTo(het));
        });
    }

    [Test]
    public void AlleleFrequency_CountsCalledAllelesOfPartialGenotypes_AsFillTags()
    {
        // bcftools +fill-tags: AC=1 AN=3.
        var record = Records("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n" +
                             "1\t1\t.\tA\tG\t.\t.\t.\tGT\t./1\t0/0");

        Assert.That(VcfParser.CalculateAlleleFrequency(record), Is.EqualTo(1.0 / 3).Within(1e-12));
    }

    [Test]
    public void KeysAndIdentifiers_AreCaseSensitive()
    {
        var records = Records("chr1\t1\t.\tA\tG\t.\tpass\tAA=x;aa=y");

        Assert.Multiple(() =>
        {
            Assert.That(records[0].Info["AA"], Is.EqualTo("x"));
            Assert.That(records[0].Info["aa"], Is.EqualTo("y"));
            Assert.That(VcfParser.FilterPassing(records), Is.Empty);
            Assert.That(VcfParser.FilterByChrom(records, "CHR1"), Is.Empty);
            Assert.That(VcfParser.FilterByRegion(records, "CHR1", 1, 10), Is.Empty);
        });
    }

    [TestCase("inf", double.PositiveInfinity)]
    [TestCase("-Infinity", double.NegativeInfinity)]
    [TestCase("NaN", double.NaN)]
    [TestCase("1.5e-3", 0.0015)]
    public void Qual_AcceptsSpecFloatForms(string text, double expected) =>
        Assert.That(Records($"1\t1\t.\tA\tG\t{text}\t.\t.")[0].Qual, Is.EqualTo(expected));

    [Test]
    public void NegativePosition_IsRejected_TelomereZeroAccepted()
    {
        var records = Records("1\t-5\t.\tA\tG\t.\t.\t.\n1\t0\t.\tA\tG\t.\t.\t.");

        Assert.That(records.Select(r => r.Pos), Is.EqualTo(new[] { 0 }));
    }

    [TestCase("<DEL>", "SVTYPE=DEL;END=321887;SVLEN=-205", 205)]
    [TestCase("<DEL>", "END=130", 30)]
    [TestCase("<INS:ME:L1>", "SVLEN=6027", 6027)]
    [TestCase("<DEL>", ".", 0)]
    [TestCase("*", ".", 0)]
    [TestCase(".", ".", 0)]
    public void VariantLength_SymbolicAlleles_FromSvlenOrEnd(string alt, string info, int expected) =>
        Assert.That(VcfParser.GetVariantLength(Allele("A", alt, info)), Is.EqualTo(expected));

    [Test]
    public void AlleleDepth_MissingValue_IsNotFabricated()
    {
        var record = Records("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n" +
                             "1\t1\t.\tA\tG\t.\t.\t.\tGT:AD\t0/1:.\t0/1:3,.")[0];

        Assert.Multiple(() =>
        {
            Assert.That(VcfParser.GetAlleleDepth(record, 0), Is.Null);
            Assert.That(VcfParser.GetAlleleDepthValues(record, 1), Is.EqualTo(new int?[] { 3, null }));
            Assert.That(VcfParser.GetAlleleDepth(record, 1), Is.EqualTo(new[] { 3, 0 }));
            Assert.That(VcfParser.GetGenotype(record, -1), Is.Null);
        });
    }

    [Test]
    public void ParseWithHeader_WithoutColumnLine_KeepsFirstDataLine()
    {
        var (_, records) = VcfParser.ParseWithHeader("##fileformat=VCFv4.3\n1\t1\t.\tA\tG\t.\t.\t.\n1\t2\t.\tA\tG\t.\t.\t.");

        Assert.That(records.Select(r => r.Pos), Is.EqualTo(new[] { 1, 2 }));
    }

    [Test]
    public void Write_RoundTrip_KeepsEveryMetaLineAndExtraAttributes()
    {
        var (header, records) = VcfParser.ParseWithHeader(SpecExample);
        var expected = SpecExample.Split('\n').Where(l => l.StartsWith("##")).ToArray();

        var written = Write(records, header).Split('\n');

        Assert.That(written.Where(l => l.StartsWith("##")), Is.EqualTo(expected));
    }

    [Test]
    public void Write_ModifiedHeader_OverridesStoredLines()
    {
        var (header, records) = VcfParser.ParseWithHeader(SpecExample);
        var changed = header with
        {
            FilterFields = [new VcfParser.VcfFilterField("q10", "a \"quoted\" \\ text"), new("s50", "added")],
            InfoFields = []
        };

        var text = Write(records, changed);
        var reparsed = VcfParser.ParseWithHeader(text).Header;

        Assert.Multiple(() =>
        {
            Assert.That(text, Does.Contain("""##FILTER=<ID=q10,Description="a \"quoted\" \\ text">"""));
            Assert.That(text, Does.Not.Contain("##INFO="));
            Assert.That(reparsed.FilterFields, Is.EqualTo(changed.FilterFields));
            Assert.That(reparsed.MetaLines!.Count(l => l.StartsWith("##contig=")), Is.EqualTo(2));
        });
    }

    [Test]
    public void Write_RecordWithoutGenotypes_InSampleFile_WritesMissingColumns()
    {
        // pysam writes FORMAT "." and "." per sample for such a record.
        var (header, _) = VcfParser.ParseWithHeader(SpecExample);
        var site = Allele("A", "G");

        var line = Write([site], header).TrimEnd('\n').Split('\n')[^1];

        Assert.That(line, Is.EqualTo("1\t100\t.\tA\tG\t.\t.\t.\t.\t.\t.\t."));
        Assert.That(VcfParser.GetGenotype(VcfParser.ParseWithHeader(Write([site], header)).Records.Single(), 0), Is.Null);
    }

    [Test]
    public void Write_QualKeepsPrecision_AndStringValueTrueIsNotTurnedIntoFlag()
    {
        var (header, records) = VcfParser.ParseWithHeader(
            "##fileformat=VCFv4.3\n##INFO=<ID=S,Number=1,Type=String,Description=\"s\">\n" +
            "##INFO=<ID=F,Number=0,Type=Flag,Description=\"f\">\n" +
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t1\t.\tA\tG\t0.001\t.\tS=true;F\n1\t2\t.\tA\tG\t29\t.\t.");

        var text = Write(records, header);

        Assert.That(text, Does.Contain("1\t1\t.\tA\tG\t0.001\t.\tS=true;F\n"));
        Assert.That(text, Does.Contain("1\t2\t.\tA\tG\t29\t.\t.\n"));
    }

    [Test]
    public void ParseFile_ReadsGzipCompressedVcf()
    {
        var path = Path.GetTempFileName();
        try
        {
            using (var gzip = new GZipStream(File.Create(path), CompressionMode.Compress))
                gzip.Write(Encoding.UTF8.GetBytes(SpecExample));

            Assert.That(VcfParser.ParseFile(path).Count(), Is.EqualTo(5));
            Assert.That(VcfParser.ParseFileWithHeader(path).Header.SampleNames, Has.Count.EqualTo(3));
        }
        finally
        {
            File.Delete(path);
        }
    }

    [Test]
    public void SequenceIo_ParsesThroughTheSameRules()
    {
        var records = SequenceIO.ParseVcfString("1\t1\t.\tA\tG,T\tinf\tq10;s50\tAA=x;aa=y\tGT\t0/1\n1\t-1\t.\tA\tG\t.\t.\t.").ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(1));
            Assert.That(records[0].Alternatives, Is.EqualTo(new[] { "G", "T" }));
            Assert.That(records[0].Quality, Is.EqualTo(double.PositiveInfinity));
            Assert.That(records[0].Filter, Is.EqualTo("q10;s50"));
            Assert.That(records[0].Info.Keys, Is.EquivalentTo(new[] { "AA", "aa" }));
            Assert.That(records[0].SampleData, Is.EqualTo(new[] { "0/1" }));
        });
    }
}
