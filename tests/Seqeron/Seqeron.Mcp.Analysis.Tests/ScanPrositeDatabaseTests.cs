using System.Globalization;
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
                Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeDatabase("RGD", _database, accessions: ["SYN00001"], scanProfiles: false));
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
            Assert.That((result.EntriesRead, result.PatternsScanned, result.FrequentPatternsSkipped, result.ProfilesScanned, result.ProfilesNotScanned),
                Is.EqualTo((8, 7, 0, 1, 0)));
            Assert.That(result.ProfileHits, Is.Empty);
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

    // ps_scan.pl -l -1 --pfscan pfscan (pftools 2.3): SYN00001 3-5 score 9.500 level 0; 10-12 score 6.500 level -1.
    [Test]
    public void ScanPrositeDatabase_Profiles_EqualPsScan()
    {
        const string protein = "MKWCWRGDNWXW";

        var counted = AnalysisTools.ScanPrositeDatabase(protein, _database);
        var weak = AnalysisTools.ScanPrositeDatabase(protein, _database, accessions: ["SYN00001"], profileLevel: -1);
        var off = AnalysisTools.ScanPrositeDatabase(protein, _database, scanProfiles: false);
        var frequent = AnalysisTools.ScanPrositeDatabase(protein, _database, skipFrequent: true);

        Assert.Multiple(() =>
        {
            Assert.That(Format(counted), Is.EqualTo("PS00016:5-7 SYN00004:0-1"));
            var hit = counted.ProfileHits.Single();
            Assert.That((hit.Start, hit.End, hit.Sequence, hit.Accession, hit.Id, hit.RawScore, hit.Level, hit.LevelTag),
                Is.EqualTo((2, 4, "WCW", "SYN00001", "SYN_PROFILE", 300, 0, "")));
            Assert.That(hit.NormalizedScore, Is.EqualTo(9.5).Within(1e-6));
            Assert.That((hit.ProfileStart, hit.ProfileEnd, hit.Alignment), Is.EqualTo((1, 3, "WCW")));

            Assert.That(weak.Hits, Is.Empty);
            Assert.That((weak.PatternsScanned, weak.ProfilesScanned, weak.ProfilesNotScanned), Is.EqualTo((0, 1, 0)));
            Assert.That(weak.ProfileHits.Select(h => (h.Start, h.End, h.Level)), Is.EqualTo(new[] { (2, 4, 0), (9, 11, -1) }));

            Assert.That((off.ProfilesScanned, off.ProfilesNotScanned, off.ProfileHits.Length), Is.EqualTo((0, 1, 0)));
            Assert.That((frequent.ProfilesScanned, frequent.ProfilesNotScanned), Is.EqualTo((0, 1)));
        });
    }

    // ps_scan.pl 1.91 with pfscan 2.3 on artificial profiles (prosite_profile_ps_scan_oracle.py); --nopp = postProcessProfiles: false.
    [TestCase("", 0, true, 134)]
    [TestCase("--nopp", 0, false, 131)]
    [TestCase("-l -1", -1, true, 173)]
    [TestCase("-l -1 --nopp", -1, false, 191)]
    public void ScanPrositeDatabase_PostProcessing_EqualsPsScan(string psScanOptions, int profileLevel, bool postProcess, int hitCount)
    {
        string[] expected = OracleData.ReadLines("prosite_profile_synthetic_ps_scan_oracle.tsv")
            .Where(line => line.StartsWith(psScanOptions + "\t", StringComparison.Ordinal)).ToArray();
        string database = Path.GetTempFileName();
        try
        {
            File.WriteAllText(database, OracleData.ReadAllText("prosite_profile_synthetic.dat"));
            var actual = new List<string>();
            foreach (string record in OracleData.ReadAllText("prosite_profile_sequences.fa").Split('>', StringSplitOptions.RemoveEmptyEntries))
            {
                string[] lines = record.Split('\n');
                var result = AnalysisTools.ScanPrositeDatabase(
                    string.Concat(lines.Skip(1)), database, profileLevel: profileLevel, postProcessProfiles: postProcess);
                actual.AddRange(result.ProfileHits.Select(h => string.Create(CultureInfo.InvariantCulture,
                    $"{psScanOptions}\t{lines[0].Split(' ')[0]}\t{h.Accession}\t{h.Start + 1}\t{h.End + 1}\t{h.NormalizedScore:F3}\t{h.Level}\t{h.LevelTag}")));
            }

            Assert.Multiple(() =>
            {
                Assert.That(expected, Has.Length.EqualTo(hitCount));
                Assert.That(actual, Is.EquivalentTo(expected));
            });
        }
        finally
        {
            File.Delete(database);
        }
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

    private static string WriteTemp(string resource)
    {
        string path = Path.GetTempFileName();
        File.WriteAllText(path, OracleData.ReadAllText(resource));
        return path;
    }

    // ps_scan.pl 1.93 with pfscan 2.3 on synthetic data (tools/review/oracles/B14/prosite_postprocessing_options_oracle.py).
    [TestCase("-r -b", 0, false, null, false)]
    [TestCase("-r -b -l 1", 1, false, null, false)]
    [TestCase("-r -b -s", 0, true, null, false)]
    [TestCase("-m -a", 0, false, null, true)]
    [TestCase("-m -f SYN00051", 0, false, "SYN00051", false)]
    [TestCase("-m -f SYN00052 -l -1", -1, false, "SYN00052", false)]
    public void ScanPrositeDatabase_EvaluatorFollowAndRepeatOptions_EqualPsScan(
        string psScanOptions, int level, bool skipFrequent, string? follow, bool repeatRulesForAll)
    {
        string[] expected = OracleData.ReadLines("prosite_options_ps_scan_oracle.tsv")
            .Where(line => line.StartsWith(psScanOptions + "\t", StringComparison.Ordinal)).ToArray();
        bool evaluate = psScanOptions.Contains("-b");
        string database = WriteTemp("prosite_options_synthetic.dat");
        string evaluator = WriteTemp("prosite_options_evaluator.dat");
        try
        {
            var actual = new List<string>();
            foreach (string record in OracleData.ReadAllText("prosite_options_sequences.fa").Split('>', StringSplitOptions.RemoveEmptyEntries))
            {
                string[] lines = record.Split('\n');
                var result = AnalysisTools.ScanPrositeDatabase(
                    string.Concat(lines.Skip(1)).Trim(), database, skipFrequent, scanProfiles: !evaluate, profileLevel: level,
                    evaluatorPath: evaluate ? evaluator : null, postProcessingAccessions: follow is null ? null : [follow],
                    repeatRulesForAllProfiles: repeatRulesForAll);
                string name = lines[0].Trim();
                if (evaluate)
                {
                    actual.AddRange(result.Hits.Select(h =>
                        $"{psScanOptions}\t{name}\t{h.Accession}\t{h.Start + 1}\t{h.End + 1}\t\t{h.LevelTag}\t"));
                }
                else
                {
                    actual.AddRange(result.ProfileHits.Select(h => string.Create(CultureInfo.InvariantCulture,
                        $"{psScanOptions}\t{name}\t{h.Accession}\t{h.Start + 1}\t{h.End + 1}\t{h.Level}\t{h.LevelTag}\t{h.NormalizedScore:F3}")));
                }
            }

            Assert.Multiple(() =>
            {
                Assert.That(expected, Is.Not.Empty);
                Assert.That(actual, Is.EquivalentTo(expected));
            });
        }
        finally
        {
            File.Delete(database);
            File.Delete(evaluator);
        }
    }

    [Test]
    public void ScanPrositeDatabase_InvalidOptionValues_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeDatabase("RGD", _database, evaluatorPath: _database + ".missing"));
            Assert.Throws<ArgumentException>(() => AnalysisTools.ScanPrositeDatabase("RGD", _database, postProcessingAccessions: ["PS99999"]));
        });
    }
}
