using System.IO.Compression;
using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// META-CHECKM-001: CheckM marker-set files. Behaviour of checkm-genome 1.4.0 <c>markerSets.py</c>; the differential
/// check against its <c>MarkerSetParser</c> is <c>tools/review/oracles/B17/checkm_markerfile_oracle.py</c>.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_CheckMMarkerFile_Tests
{
    private const string Lineage = "# [Lineage Marker File]\n"
        + "bin.1\t3\tUID3\tg__A\t5\t[{'PF2', 'PF1'}, set(['TIGR00399'])]\t"
        + "UID2\tf__B\t40\t[set(['PF1']), {'PF3', 'TIGR00398'}]\tUID1\troot\t900\t[{'PF4'}, set()]\n"
        + "bin.2\t1\tUID1\troot\t900\t[{'PF4'}]\r\n";

    private static MetagenomicsAnalyzer.CheckMMarkerFile Parse(
        string text, IReadOnlyDictionary<string, string>? selected = null, string[]? exclude = null)
        => MetagenomicsAnalyzer.ParseCheckMMarkerSets(new StringReader(text), selected, exclude);

    private static string[] Sets(MetagenomicsAnalyzer.CheckMMarkerSet set)
        => set.Sets.Select(s => string.Join(",", s.MarkerIds)).ToArray();

    [Test]
    public void LineageFile_ExcludesMarkersAndDropsEmptySets()
    {
        var file = Parse(Lineage, exclude: ["PF2"]);

        var bin = file.Bins[0];
        Assert.Multiple(() =>
        {
            Assert.That(file.Type, Is.EqualTo(MetagenomicsAnalyzer.CheckMMarkerFileType.Lineage));
            Assert.That(file.Bins.Select(b => b.BinId), Is.EqualTo(new[] { "bin.1", "bin.2" }));
            Assert.That(bin.MarkerSets.Select(m => (m.Uid, m.Lineage, m.NumGenomes)),
                Is.EqualTo(new[] { ("UID3", "g__A", 5), ("UID2", "f__B", 40), ("UID1", "root", 900) }));
            Assert.That(Sets(bin.MarkerSets[0]), Is.EqualTo(new[] { "PF1" }));
            Assert.That(Sets(bin.MarkerSets[1]), Is.EqualTo(new[] { "PF1", "PF3" }));
            Assert.That(Sets(bin.MarkerSets[2]), Is.EqualTo(new[] { "PF4" }));
            // No selected_marker_sets table: CheckM cannot choose either.
            Assert.That(bin.Selected, Is.Null);
        });
    }

    [Test]
    public void LineageFile_SelectedSetFollowsTheChain()
    {
        // UID3 selects UID9 (not in the bin), which selects UID2.
        var selected = MetagenomicsAnalyzer.ParseCheckMSelectedMarkerSets(
            new StringReader("UID3\tUID9\nUID9\tUID2\nUID1\tUID1\n"));

        var file = Parse(Lineage, selected);

        Assert.Multiple(() =>
        {
            Assert.That(file.Bins[0].Selected!.Uid, Is.EqualTo("UID2"));
            Assert.That(file.Bins[1].Selected!.Uid, Is.EqualTo("UID1"));
            Assert.Throws<FormatException>(() => Parse(Lineage, new Dictionary<string, string> { ["UID3"] = "UID3x" }));
        });
    }

    [Test]
    public void TaxonomicFile_Gzipped_AssessesABin()
    {
        string path = Path.Combine(TestContext.CurrentContext.WorkDirectory, $"{Guid.NewGuid():N}.ms.gz");
        using (var writer = new StreamWriter(new GZipStream(File.Create(path), CompressionMode.Compress)))
            writer.Write("# [Taxon Marker File]\ng__X\t1\tUID7\tg__X\t12\t[{'PF1', 'PF2'}, {'PF3'}]\n");
        try
        {
            var file = MetagenomicsAnalyzer.LoadCheckMMarkerFile(path);
            var bin = file.Bins.Single();

            // genomeCheck: sets {PF1,PF2} (PF1 twice) and {PF3} (absent) -> (1/2 + 0)/2, (1/2 + 0)/2.
            var quality = MetagenomicsAnalyzer.EstimateBinQualityFromMarkerCounts(
                bin.Selected!.Sets, new Dictionary<string, int> { ["PF1"] = 2 });

            Assert.Multiple(() =>
            {
                Assert.That(file.Type, Is.EqualTo(MetagenomicsAnalyzer.CheckMMarkerFileType.Taxonomic));
                Assert.That(bin.BinId, Is.EqualTo("g__X"));
                Assert.That(quality.Completeness, Is.EqualTo(25.0));
                Assert.That(quality.Contamination, Is.EqualTo(25.0));
            });
        }
        finally
        {
            File.Delete(path);
        }
    }

    [Test]
    public void HmmFile_AllAccessionsFormOneSet()
    {
        const string Profile = "HMMER3/f [3.3]\nNAME  {0}\n{1}LENG  1\nHMM          A\n  1  0.1\n//\n";
        string text = string.Format(Profile, "m1", "ACC   PF9.1\n") + string.Format(Profile, "m2", "")
            + string.Format(Profile, "m3", "ACC   TIGR00398\n");

        var file = Parse(text);

        Assert.Multiple(() =>
        {
            Assert.That(file.Type, Is.EqualTo(MetagenomicsAnalyzer.CheckMMarkerFileType.HmmModels));
            Assert.That(Sets(file.Bins.Single().Selected!), Is.EqualTo(new[] { "PF9.1,m2" }));
        });
    }

    [TestCase("", TestName = "empty file")]
    [TestCase("# something\n", TestName = "unknown header")]
    [TestCase("# [Taxon Marker File]\n", TestName = "no marker line")]
    [TestCase("# [Lineage Marker File]\nb\t2\tUID1\troot\t1\t[{'a'}]\n", TestName = "missing fields")]
    [TestCase("# [Lineage Marker File]\nb\t1\tUID1\troot\t1\t[{'a'}, {b}]\n", TestName = "unquoted marker")]
    [TestCase("# [Lineage Marker File]\nb\t1\tUID1\troot\t1\t__import__('os')\n", TestName = "not a list")]
    public void MalformedFile_Throws(string text)
        => Assert.Throws<FormatException>(() => Parse(text));
}
