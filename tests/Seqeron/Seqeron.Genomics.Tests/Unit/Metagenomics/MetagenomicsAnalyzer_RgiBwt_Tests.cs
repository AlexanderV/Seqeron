using System.IO.Compression;
using System.Text.Json;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// <c>rgi bwt</c> (META-RESIST-001, B17 WP27). The expected values are the outputs of KMA 1.4.14 and of RGI's unmodified
/// app/BWT.py (arpcard/rgi c3b6446), collected by tools/review/oracles/B17/kma_sam_fixture.py.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_RgiBwt_Tests
{
    private static JsonElement Fixture(string name)
    {
        using var stream = typeof(MetagenomicsAnalyzer_RgiBwt_Tests).Assembly
            .GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.RgiBwt.{name}.json.gz")
            ?? throw new InvalidOperationException($"Missing embedded resource {name}.");
        using var zip = new GZipStream(stream, CompressionMode.Decompress);
        using var document = JsonDocument.Parse(zip);
        return document.RootElement.Clone();
    }

    private static List<MetagenomicsAnalyzer.KmaRead> Reads(JsonElement list, string mate)
        => list.EnumerateArray()
            .Select((r, i) => new MetagenomicsAnalyzer.KmaRead(r[0].GetString()!, r[1].GetString()) { Name = $"r{i}{mate}" })
            .ToList();

    private static IEnumerable<string> Lines(string text, char skip)
        => text.Split('\n').Where(l => l.Length > 0 && l[0] != skip);

    private static IEnumerable<string> Expected(JsonElement expected, string name)
        => expected.GetProperty(name).EnumerateArray().Select(l => l.GetString()!);

    private static IEnumerable<int> KmaCases => Enumerable.Range(0, Fixture("kma_sam_cases").GetArrayLength());

    [TestCaseSource(nameof(KmaCases))]
    public void KmaMapReadsToSam_GivesTheFilesOfKma(int number)
    {
        var test = Fixture("kma_sam_cases")[number];
        var database = test.GetProperty("database").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!));
        var mates = test.GetProperty("mates");
        bool interleaved = mates.ValueKind == JsonValueKind.Null;

        var result = MetagenomicsAnalyzer.KmaMapReadsToSam(database, Reads(test.GetProperty("reads"), interleaved ? "" : "/1"),
            interleaved ? null : Reads(mates, "/2"));

        var expected = test.GetProperty("expected");
        string features = test.GetProperty("features").ToString();
        Assert.Multiple(() =>
        {
            // The @PG line holds kma's command line.
            Assert.That(Lines(result.Sam, '\0').Where(l => !l.StartsWith("@PG", StringComparison.Ordinal)),
                Is.EqualTo(Expected(expected, "sam")), features);
            Assert.That(Lines(result.Res, '#'), Is.EqualTo(Expected(expected, "res")), features);
            Assert.That(Lines(result.Fsa, '#'), Is.EqualTo(Expected(expected, "fsa")), features);
            Assert.That(Lines(result.Vcf, '#'), Is.EqualTo(Expected(expected, "vcf")), features);
        });
    }

    private static IEnumerable<int> RgiCases => Enumerable.Range(0, Fixture("rgi_bwt_cases").GetArrayLength());

    [TestCaseSource(nameof(RgiCases))]
    public void RgiBwtReport_GivesTheReportsOfRgi(int number)
    {
        var test = Fixture("rgi_bwt_cases")[number];
        var files = test.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);
        var reports = test.GetProperty("reports");
        var settings = files["options.txt"].Split('\n', StringSplitOptions.RemoveEmptyEntries)
            .Select(l => l.Split('=')).ToDictionary(p => p[0], p => p[1]);
        var aligner = Enum.Parse<MetagenomicsAnalyzer.RgiBwtAligner>(settings["aligner"], ignoreCase: true);
        var kma = aligner == MetagenomicsAnalyzer.RgiBwtAligner.Kma
            ? new MetagenomicsAnalyzer.RgiBwtKmaFiles(files["kma.res"], files["kma.fsa"], files["kma.vcf"])
            : null;

        var result = MetagenomicsAnalyzer.RgiBwtReport(files["out.temp.sam"], files["card.json"], kma,
            new MetagenomicsAnalyzer.RgiBwtOptions
            {
                Aligner = aligner,
                IncludeOtherModels = settings["other"] == "1",
                WildcardIndex = settings["wildcard"] == "1" ? files["index-for-model-sequences.txt"] : null,
                Baits = settings["baits"] == "1"
                    ? new MetagenomicsAnalyzer.RgiBwtBaits(files["baits_genes.sam"], files["reads_baits.sam"])
                    : null,
            });

        var actual = new Dictionary<string, string?>
        {
            ["allele_mapping_data.json"] = result.AlleleMappingJson,
            ["allele_mapping_data.txt"] = result.AlleleMappingData,
            ["gene_mapping_data.txt"] = result.GeneMappingData,
            ["reference_mapping_stats.txt"] = result.ReferenceMappingStats,
            ["overall_mapping_stats.txt"] = result.OverallMappingStats,
            ["artifacts_mapping_stats.txt"] = result.ArtifactsMappingStats,
            ["baits_mapping_stats.txt"] = result.BaitsMappingStats,
        };
        Assert.Multiple(() =>
        {
            foreach (var report in reports.EnumerateObject())
                Assert.That(actual[report.Name], Is.EqualTo(report.Value.GetString()), report.Name);
        });
    }

    [Test]
    public void KmaMapReadsToSam_ThenRgiBwtReport_CountsTheReadsOfTheAllele()
    {
        // A 120 bp reference read twice from each end by two proper pairs.
        const string gene = "ATGACCGTTAGCAGGTTCAAGCTGATCCGTAACGGTCACTGGATCCAGTTGGACAAGCCGTATGCTAGCTTAGGCATCGAACCGGTTAACAGGCTCTAGACTGCATGGCAATTCGATAA";
        const string name = "gb|X|+|0-120|ARO:3000001|tet(A)";
        const string card = """
            {"1": {"model_id": "1", "ARO_accession": "3000001", "model_name": "tet(A)", "model_type": "protein homolog model",
                   "ARO_category": {}}}
            """;
        var first = new MetagenomicsAnalyzer.KmaRead(gene[..70]);
        var second = new MetagenomicsAnalyzer.KmaRead(DnaSequence.GetReverseComplementString(gene[50..]));

        var kma = MetagenomicsAnalyzer.KmaMapReadsToSam([(name, gene)], [first, first], [second, second]);
        var report = MetagenomicsAnalyzer.RgiBwtReport(kma.Sam, card,
            new MetagenomicsAnalyzer.RgiBwtKmaFiles(kma.Res, kma.Fsa, kma.Vcf));

        Assert.That(report.Alleles, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(report.Alleles[0].AroTerm, Is.EqualTo("tet(A)"));
            Assert.That(Lines(kma.Sam, '@').Count(), Is.EqualTo(4));
            Assert.That(Lines(kma.Res, '#').Single().Split('\t')[0], Is.EqualTo(name));
        });
    }
}
