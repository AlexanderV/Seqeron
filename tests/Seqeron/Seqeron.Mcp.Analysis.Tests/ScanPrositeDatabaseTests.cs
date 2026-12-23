using NUnit.Framework;
using Seqeron.Genomics.Tests.Helpers;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>scan_prosite_database</c> MCP tool. Expected hits: ps_scan.pl 1.91 on prosite_excerpt.dat
/// (prosite_database_ps_scan_oracle.tsv of Seqeron.Genomics.Tests), positions minus 1.
/// </summary>
[TestFixture]
public class ScanPrositeDatabaseTests
{
    private const string Protein = "MKRGDNFTAACCCRGDPKPQQFFGLM";

    private string _database = null!;

    [OneTimeSetUp]
    public void WriteDatabase()
    {
        _database = Path.GetTempFileName();
        File.WriteAllText(_database, OracleData.ReadAllText("prosite_excerpt.dat"));
    }

    [OneTimeTearDown]
    public void DeleteDatabase() => File.Delete(_database);

    private static string Format(ScanPrositeDatabaseResult result) =>
        string.Join(" ", result.Hits.Select(h => $"{h.Accession}:{h.Start}-{h.End}"));

    [Test]
    public void ScanPrositeDatabase_Schema_ValidatesCorrectly()
    {
        string empty = Path.GetTempFileName();
        try
        {
            Assert.Multiple(() =>
            {
                Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeDatabase("", _database));
                Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeDatabase(null!, _database));
                Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeDatabase("RGD", " "));
                Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeDatabase("RGD", _database + ".missing"));
                Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeDatabase("RGD", empty));
                Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeDatabase("RGD", _database, accessions: ["PS99999"]));
                Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeDatabase("RGD", _database, accessions: ["SYN00001"]));
            });
        }
        finally
        {
            File.Delete(empty);
        }
    }

    [Test]
    public void ScanPrositeDatabase_Defaults_EqualPsScan()
    {
        var result = AnalysisTools.ScanPrositeDatabase(Protein, _database);

        Assert.Multiple(() =>
        {
            Assert.That(Format(result),
                Is.EqualTo("PS00001:5-8 PS00016:2-4 PS00016:13-15 PS00267:21-25 SYN00002:9-12 SYN00004:0-1"));
            Assert.That((result.EntriesRead, result.PatternsScanned, result.FrequentPatternsSkipped, result.ProfilesNotScanned),
                Is.EqualTo((8, 7, 0, 1)));
            var hit = result.Hits[0];
            Assert.That((hit.Sequence, hit.Id, hit.Description, hit.Documentation, hit.SkipFlag),
                Is.EqualTo(("NFTA", "ASN_GLYCOSYLATION", "N-glycosylation site.", "PDOC00001", true)));
            // Statistics of the hit = those of the pattern itself (information content: N 4.32, {P} 0.07, [ST] 3.32, {P} 0.07 bits).
            var single = AnalysisTools.FindMotifByProsite(Protein, "N-{P}-[ST]-{P}").Items[0];
            Assert.That((hit.Score, hit.EValue), Is.EqualTo((single.Score, single.EValue)));
        });
    }

    [Test]
    public void ScanPrositeDatabase_SkipFrequent_EqualsPsScanS()
    {
        var result = AnalysisTools.ScanPrositeDatabase(Protein, _database, skipFrequent: true);

        Assert.Multiple(() =>
        {
            Assert.That(Format(result), Is.EqualTo("PS00267:21-25 SYN00002:9-12"));
            Assert.That((result.PatternsScanned, result.FrequentPatternsSkipped), Is.EqualTo((4, 3)));
        });
    }

    [Test]
    public void ScanPrositeDatabase_Accessions_EqualPsScanP()
    {
        var result = AnalysisTools.ScanPrositeDatabase(Protein, _database, accessions: ["PS00016"]);

        Assert.Multiple(() =>
        {
            Assert.That(Format(result), Is.EqualTo("PS00016:2-4 PS00016:13-15"));
            Assert.That((result.EntriesRead, result.PatternsScanned, result.ProfilesNotScanned), Is.EqualTo((8, 1, 0)));
        });
    }

    [Test]
    public void ScanPrositeDatabase_MatchingOptions_EqualPsScan()
    {
        const string withUnknown = "MKNNSTSAACCACXDXXQKRGX";

        Assert.Multiple(() =>
        {
            Assert.That(Format(AnalysisTools.ScanPrositeDatabase(withUnknown, _database, true, null, true, true)), // -s -g -v
                Is.EqualTo("SYN00002:8-9 SYN00002:11-12"));
            Assert.That(Format(AnalysisTools.ScanPrositeDatabase("NDAAEKA", _database, allowIncludes: true)),
                Is.EqualTo("SYN00003:0-5 SYN00003:1-5"));
            Assert.That(Format(AnalysisTools.ScanPrositeDatabase(withUnknown, _database, accessions: ["SYN00002"])),
                Is.EqualTo("SYN00002:8-10"));
            Assert.That(Format(AnalysisTools.ScanPrositeDatabase(withUnknown, _database, accessions: ["SYN00002"], maxUnknownResidues: 0)),
                Is.EqualTo("SYN00002:8-10 SYN00002:11-12"));
            Assert.That(Format(AnalysisTools.ScanPrositeDatabase(withUnknown, _database, accessions: ["SYN00002"], maxUnknownResidues: 1)),
                Is.EqualTo("SYN00002:8-10 SYN00002:11-13"));
        });
    }
}
