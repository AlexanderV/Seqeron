using System.IO.Compression;
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// <c>rgi bwt -a bwa</c> (META-RESIST-001, B17 WP29). The expected values are the SAM of bwa 0.7.17-r1188 run with the command
/// lines of RGI's app/BWT.py (arpcard/rgi c3b6446; <c>bwa mem</c>, and <c>bwa mem -M</c> for unpaired reads) and the reports
/// BWT.py wrote, collected by tools/review/oracles/B17/rgi_bwa_fixture.py.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_RgiBwtBwa_Tests
{
    private static JsonElement Fixture()
    {
        using var stream = typeof(MetagenomicsAnalyzer_RgiBwtBwa_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.RgiBwt.bwa_mem_cases.json.gz")
            ?? throw new InvalidOperationException("Missing embedded resource bwa_mem_cases.");
        using var zip = new GZipStream(stream, CompressionMode.Decompress);
        using var document = JsonDocument.Parse(zip);
        return document.RootElement.Clone();
    }

    private static string Map(JsonElement test)
    {
        static List<MetagenomicsAnalyzer.KmaRead> Reads(JsonElement list)
            => list.EnumerateArray()
                .Select(r => new MetagenomicsAnalyzer.KmaRead(r[1].GetString()!, r[2].GetString()) { Name = r[0].GetString() })
                .ToList();

        var mates = test.GetProperty("mates");
        return MetagenomicsAnalyzer.BwaMapReadsToSam(
            test.GetProperty("database").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)),
            Reads(test.GetProperty("reads")),
            mates.ValueKind == JsonValueKind.Null ? null : Reads(mates),
            test.GetProperty("threads").GetInt32());
    }

    private static IEnumerable<int> SamCases => Enumerable.Range(0, Fixture().GetProperty("sam").GetArrayLength());

    [TestCaseSource(nameof(SamCases))]
    public void BwaMapReadsToSam_GivesTheSamOfBwaMem(int number)
    {
        var test = Fixture().GetProperty("sam")[number];

        var sam = Map(test).Split('\n').Where(l => l.Length > 0 && !l.StartsWith("@PG", StringComparison.Ordinal));

        Assert.That(sam, Is.EqualTo(test.GetProperty("sam").EnumerateArray().Select(l => l.GetString()!)),
            test.GetProperty("features").ToString());
    }

    [TestCase(0, TestName = "RgiBwtReport_PairedReadsMappedByBwa_GivesTheReportsOfRgi")]
    [TestCase(1, TestName = "RgiBwtReport_UnpairedReadsMappedByBwa_GivesTheReportsOfRgi")]
    public void RgiBwtReport_ReadsMappedByBwa_GivesTheReportsOfRgi(int number)
    {
        var test = Fixture().GetProperty("rgi")[number];
        var wildcard = test.GetProperty("wildcard");

        var result = MetagenomicsAnalyzer.RgiBwtReport(Map(test), test.GetProperty("card").GetString()!, options:
            new MetagenomicsAnalyzer.RgiBwtOptions
            {
                Aligner = MetagenomicsAnalyzer.RgiBwtAligner.Bwa,
                IncludeOtherModels = test.GetProperty("other").GetBoolean(),
                WildcardIndex = wildcard.GetString(),
            });

        var reports = test.GetProperty("reports");
        Assert.Multiple(() =>
        {
            Assert.That(result.AlleleMappingJson, Is.EqualTo(reports.GetProperty("allele_mapping_data.json").GetString()));
            Assert.That(result.AlleleMappingData, Is.EqualTo(reports.GetProperty("allele_mapping_data.txt").GetString()));
            Assert.That(result.GeneMappingData, Is.EqualTo(reports.GetProperty("gene_mapping_data.txt").GetString()));
            Assert.That(result.ReferenceMappingStats, Is.EqualTo(reports.GetProperty("reference_mapping_stats.txt").GetString()));
            Assert.That(result.OverallMappingStats, Is.EqualTo(reports.GetProperty("overall_mapping_stats.txt").GetString()));
            Assert.That(result.ArtifactsMappingStats, Is.EqualTo(reports.GetProperty("artifacts_mapping_stats.txt").GetString()));
        });
    }

    [Test]
    public void BwaMapReadsToSam_NamesAndUnpairedReads()
    {
        const string gene = "ATGACCGTTAGCAGGTTCAAGCTGATCCGTAACGGTCACTGGATCCAGTTGGACAAGCCGTATGCTAGCTTAGGCATCGAACCGGTTAACAGGCTCTAGACTGCATGGCAATTCGATAA";
        var read = new MetagenomicsAnalyzer.KmaRead(gene[..70]);

        var lines = MetagenomicsAnalyzer.BwaMapReadsToSam([("tet A description", gene)], [read, read with { Name = "q/1 x" }])
            .Split('\n', StringSplitOptions.RemoveEmptyEntries);

        Assert.That(lines, Has.Length.EqualTo(4));
        Assert.Multiple(() =>
        {
            Assert.That(lines[0], Is.EqualTo("@SQ\tSN:tet\tLN:119"));
            Assert.That(lines[2], Does.StartWith("read1\t0\ttet\t1\t60\t70M\t*\t0\t0\t"));
            Assert.That(lines[3], Does.StartWith("q\t0\ttet\t1\t60\t70M\t"));
        });
    }

    // bwa 0.7.17-r1188 "bwa mem -M" on a read against (ATT)62: the chains of the repeat share reference positions, and the
    // suboptimal score (XS) depends on which of them mem_chain's B-tree (kbtree.h) hands to a new seed.
    [Test]
    public void BwaMapReadsToSam_TandemRepeatReference_GivesTheSuboptimalScoreOfBwa()
    {
        const string read =
            "TACNCTTACTNTAATTAGTGTTATTATTATGGTTANTATTATTATNATAATAATAATAATAATAATAATAATAATAATAATAATAATAATAATAATANTAATAATAATAA" +
            "TAATAATAATANTAATAATAATNATAATAATAATAATAATAATAATAANAATAATAATAATAATAATAATAATAATAATAATAATAATAATAATNATAATAATAATAATA" +
            "ATAATAATAAT";
        string reference = string.Concat(Enumerable.Repeat("ATT", 62));

        var record = MetagenomicsAnalyzer.BwaMapReadsToSam([("ref", reference)], [new MetagenomicsAnalyzer.KmaRead(read)])
            .Split('\n', StringSplitOptions.RemoveEmptyEntries)[^1].Split('\t');

        Assert.Multiple(() =>
        {
            Assert.That(record[1], Is.EqualTo("16"));
            Assert.That(record[3], Is.EqualTo("1"));
            Assert.That(record[5], Is.EqualTo("185M46S"));
            Assert.That(record[13..], Is.EqualTo(new[] { "AS:i:175", "XS:i:55" }));
        });
    }

    [Test]
    public void BwaMapReadsToSam_WrongInput_Throws()
    {
        var read = new MetagenomicsAnalyzer.KmaRead("ACGT");
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.BwaMapReadsToSam(null!, [read]));
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.BwaMapReadsToSam([("g", "ACGT")], null!));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BwaMapReadsToSam([], [read]));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BwaMapReadsToSam([("g", "")], [read]));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.BwaMapReadsToSam([("g", "ACGT")], [read], threads: 0));
        });
    }
}
