using System.Globalization;
using System.Text;
using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// MobiDB-lite flavor and IUPred2 / ANCHOR2 tools. Expected values are those of the unmodified reference code
/// (MobiDB-lite v3; IUPred2A iupred2a_lib.py on the same synthetic parameter tables) locked by the library tests.
/// </summary>
[TestFixture]
public class DisorderModelToolsTests
{
    private const string AlphaSynuclein =
        "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA";

    private const string AA = "ACDEFGHIKLMNPQRSTVWY";

    private string _directory = string.Empty;

    [OneTimeSetUp]
    public void WriteSyntheticTables()
    {
        _directory = Path.Combine(Path.GetTempPath(), "seqeron-mcp-iupred2a-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_directory);
        static string R(double v) => v.ToString("R", CultureInfo.InvariantCulture);
        static string Matrix(Func<int, int, double> f)
        {
            var sb = new StringBuilder();
            for (int i = 0; i < AA.Length; i++)
                for (int j = 0; j < AA.Length; j++)
                    sb.Append(AA[i]).Append(' ').Append(AA[j]).Append(' ').Append(R(f(i, j))).Append('\n');
            return sb.ToString();
        }

        var composition = string.Concat(Enumerable.Range(0, AA.Length).Select(k => $"{k + 1}\t{AA[k]}\t{R((k + 3) / 250.0)}\n"));
        var histogram = "#  synthetic\n" + string.Concat(Enumerable.Range(0, 120)
            .Select(r => $"{r} {R(-0.6 + r * 0.01)} 0.0 0.0 {R((119 - r) / 119.0)}\n"));
        File.WriteAllText(Path.Combine(_directory, "iupred2_long_energy_matrix"), Matrix((i, j) => ((i * 7 + j * 13) % 41 - 20) / 9.0));
        File.WriteAllText(Path.Combine(_directory, "anchor2_energy_matrix"), Matrix((i, j) => ((i * 11 + j * 5) % 37 - 18) / 1.0));
        File.WriteAllText(Path.Combine(_directory, "anchor2_interface_comp"), composition);
        File.WriteAllText(Path.Combine(_directory, "long_histogram"), histogram);
    }

    [OneTimeTearDown]
    public void DeleteSyntheticTables() => Directory.Delete(_directory, recursive: true);

    [Test]
    public void PredictIupred2Long_MatchesReference()
    {
        var scores = AnalysisTools.PredictIupred2Long(AlphaSynuclein, _directory).Scores;
        Assert.That(scores, Has.Length.EqualTo(140));
        Assert.That(scores[0], Is.EqualTo(0.3865546218487395).Within(1e-12));
        Assert.That(scores[129], Is.EqualTo(0.5966386554621849).Within(1e-12));
    }

    [Test]
    public void PredictAnchor2_AndBindingRegions_MatchReference()
    {
        var scores = AnalysisTools.PredictAnchor2(AlphaSynuclein, _directory).Scores;
        Assert.That(scores[0], Is.EqualTo(0.30492717386546797).Within(1e-12));
        Assert.That(scores[120], Is.EqualTo(0.6185677109012617).Within(1e-12));

        var regions = AnalysisTools.PredictMorfsAnchor2(AlphaSynuclein, _directory).Items;
        Assert.That(regions.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (107, 128) }));
        Assert.That(regions[0].Score, Is.EqualTo(0.5739526073539074).Within(1e-12));
        Assert.That(AnalysisTools.PredictMorfsAnchor2(AlphaSynuclein, _directory, minLength: 23).Items, Is.Empty);
    }

    [Test]
    public void Iupred2aTools_ResolveDirectoryFromEnvironment_AndReportMissingTables()
    {
        const string variable = "SEQERON_IUPRED2A_DATA";
        string? previous = Environment.GetEnvironmentVariable(variable);
        try
        {
            Environment.SetEnvironmentVariable(variable, null);
            var none = Assert.Throws<ArgumentException>(() => AnalysisTools.PredictAnchor2("MKV"));
            Assert.That(none!.Message, Does.Contain(variable));
            Assert.Throws<ArgumentException>(() => AnalysisTools.PredictIupred2Long("MKV", Path.Combine(_directory, "absent")));

            Environment.SetEnvironmentVariable(variable, _directory);
            Assert.That(AnalysisTools.PredictAnchor2("W").Scores[0], Is.EqualTo(0.011046308614966216).Within(1e-12));
        }
        finally
        {
            Environment.SetEnvironmentVariable(variable, previous);
        }

        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictAnchor2("", _directory));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictIupred2Long("", _directory));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictMorfsAnchor2("", _directory));
    }

    // MobiDB-lite v3 on alpha-synuclein with its TOP-IDP regions and an empty low-complexity mask.
    [Test]
    public void DisorderFlavorSubregions_DefaultsToTopIdpRegions()
    {
        var r = AnalysisTools.DisorderFlavorSubregions(AlphaSynuclein, lowComplexityMask: new bool[AlphaSynuclein.Length]);

        Assert.That(r.DisorderedRegions.Select(x => (x.Start, x.End)), Is.EqualTo(new[] { (10, 43), (47, 66), (94, 139) }));
        Assert.That(r.Subregions.Select(x => (x.Start, x.End, x.Flavor)), Is.EqualTo(new[]
        {
            (94, 104, "Polyampholyte"), (111, 139, "NegativePolyelectrolyte")
        }));
    }

    // MobiDB-lite v3: a 3-residue gap inside an acidic stretch is closed by morphology (one run 0-26).
    [Test]
    public void DisorderFlavorSubregions_ExplicitRegionsAndWholeSequence()
    {
        string seq = new string('E', 12) + "AAA" + new string('E', 12);
        var whole = AnalysisTools.DisorderFlavorSubregions(seq, wholeSequence: true, lowComplexityMask: new bool[seq.Length]);
        var given = AnalysisTools.DisorderFlavorSubregions(seq, [new(0, 26)], new bool[seq.Length]);

        Assert.That(whole.Subregions.Select(x => (x.Start, x.End, x.Flavor)),
            Is.EqualTo(new[] { (0, 26, "NegativePolyelectrolyte") }));
        Assert.That(given.Subregions, Is.EqualTo(whole.Subregions));
        Assert.Throws<ArgumentException>(() => AnalysisTools.DisorderFlavorSubregions(seq, [new(0, 26)], wholeSequence: true));
        Assert.Throws<ArgumentException>(() => AnalysisTools.DisorderFlavorSubregions(""));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.DisorderFlavorSubregions(seq, [new(0, 27)]));
    }

    [TestCase("RKRKRKRK", "PositivePolyelectrolyte")]
    [TestCase("DEDEDEDE", "NegativePolyelectrolyte")]
    [TestCase("EKEKEKEK", "Polyampholyte")]
    [TestCase("PPPPAAAA", "ProlineRich")]
    [TestCase("AAAAAAAA", "WeaklyCharged")]
    public void ClassifyDisorderFlavor_MobiDbLiteClasses(string region, string flavor) =>
        Assert.That(AnalysisTools.ClassifyDisorderFlavor(region).Flavor, Is.EqualTo(flavor));

    [Test]
    public void ClassifyDisorderFlavor_EmptyInput_Throws() =>
        Assert.Throws<ArgumentException>(() => AnalysisTools.ClassifyDisorderFlavor(""));
}
