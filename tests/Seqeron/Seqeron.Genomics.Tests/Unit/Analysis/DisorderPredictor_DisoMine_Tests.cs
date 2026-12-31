// DISORDER-PRED-001 — EFoldMine early folding and DisoMine disorder predictors of the b2bTools 3.0.9 wheel (audit R6-A7, A7.2, F241-F242).
// Evidence: docs/Evidence/DISORDER-PRED-001-Evidence.md (PSIPRED / EFoldMine / DisoMine); TestSpec: tests/TestSpecs/DISORDER-PRED-001.md
// Source: Raimondi et al. 2017 Sci Rep 7:8940 (EFoldMine); Orlando et al. 2022 J Mol Biol 434:167579 (DisoMine).
// Oracle: TestData/Disorder/disomine_oracle.tsv = the unmodified wheel code (tools/review/oracles/B15/disomine/gen_disomine.py oracle):
//   * efoldmine rows : EFoldMine.predictSeqs (scikit-learn SVC, DynaMine) on 6 sequences (7-300 residues, lower case, B/Z/X/U/O/J letters);
//   * disomine rows  : DisoMine standalone on 5 sequences (20-250 residues) with the wheel's PSIPRED programs replaced by the PSIPRED programs compiled
//                      from the public source: "synthetic" = random PSIPRED weights of the real topology (always tested), "real" = the trained PSIPRED
//                      weights (third-party, not stored; tested when SEQERON_PSIPRED_DATA points at the PSIPRED data/ directory).

using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_DisoMine_Tests
{
    private const string Resource = "Seqeron.Genomics.Tests.TestData.Disorder.disomine_oracle.tsv";
    private const double EFoldMineTol = 1e-9;
    private const double DisoMineTol = 5e-6;     // the reference runs the network in float32
    private static string _dir = null!;
    private static DisorderPredictor.PsipredNetworks _synthetic = null!;

    [OneTimeSetUp]
    public void WriteWeights()
    {
        _dir = Path.Combine(Path.GetTempPath(), "seqeron-disomine-" + Guid.NewGuid().ToString("N"));
        PsipredSyntheticWeights.Write(_dir);
        _synthetic = DisorderPredictor.PsipredNetworks.LoadFromDirectory(_dir);
    }

    [OneTimeTearDown]
    public void Cleanup() => Directory.Delete(_dir, true);

    private static List<string[]> Rows(string kind)
    {
        using var stream = typeof(DisorderPredictor_DisoMine_Tests).Assembly.GetManifestResourceStream(Resource)!;
        using var reader = new StreamReader(stream);
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            if (line.Length > 0 && line[0] != '#' && line.StartsWith(kind + "\t", StringComparison.Ordinal)) rows.Add(line.Split('\t'));
        return rows;
    }

    private static double[] Values(string csv) => csv.Split(',').Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();

    private static IEnumerable<string> EFoldMineIds() => Rows("efoldmine").Select(r => r[2]);

    [TestCaseSource(nameof(EFoldMineIds))]
    public void EFoldMine_EqualsTheB2bToolsSvc(string id)
    {
        var row = Rows("efoldmine").Single(r => r[2] == id);
        var expected = Values(row[4]);
        var actual = DisorderPredictor.PredictEFoldMine(row[3]);
        Assert.That(actual, Has.Length.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i], Is.EqualTo(expected[i]).Within(EFoldMineTol), $"{id}[{i}]");
    }

    private static void AssertDisoMine(string set, DisorderPredictor.PsipredNetworks networks)
    {
        var rows = Rows("disomine").Where(r => r[1] == set).ToList();
        Assert.That(rows.Select(r => r[2]), Is.EqualTo(new[] { "d20", "d33", "d61x", "d120", "d250" }));
        foreach (var r in rows)
        {
            var expected = Values(r[4]);
            var actual = DisorderPredictor.PredictDisoMine(r[3], networks);
            Assert.That(actual, Has.Length.EqualTo(expected.Length));
            for (int i = 0; i < expected.Length; i++)
                Assert.That(actual[i], Is.EqualTo(expected[i]).Within(DisoMineTol), $"{set} {r[2]}[{i}]");
        }
    }

    [Test]
    public void DisoMine_SyntheticPsipred_EqualsTheB2bToolsPipeline() => AssertDisoMine("synthetic", _synthetic);

    [Test]
    public void DisoMine_RealPsipred_EqualsTheB2bToolsPipeline()
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_PSIPRED_DATA");
        if (string.IsNullOrEmpty(dir) || !Directory.Exists(dir))
            Assert.Ignore("SEQERON_PSIPRED_DATA (PSIPRED data/ directory) not set; the trained PSIPRED weights are third-party and not stored.");
        AssertDisoMine("real", DisorderPredictor.PsipredNetworks.LoadFromDirectory(dir));
    }

    [Test]
    public void DisoMine_WithTheCallersPsipredResult_EqualsTheNetworksOverload()
    {
        const string seq = "GSHMLEDPAKRQLLKAVGDGSWTEELQKHYE";
        var viaNetworks = DisorderPredictor.PredictDisoMine(seq, _synthetic);
        var viaResult = DisorderPredictor.PredictDisoMine(seq, DisorderPredictor.PredictPsipred(seq, _synthetic));
        Assert.That(viaResult, Is.EqualTo(viaNetworks));
    }

    [Test]
    public void DisoMine_ScoresAreProbabilities_AndCaseAndWhitespaceDoNotMatter()
    {
        var a = DisorderPredictor.PredictDisoMine("MKTAYIAKQRQISFVKSHFSRQLEERLG", _synthetic);
        var b = DisorderPredictor.PredictDisoMine(" mktayiakqrqisfvkshfs\nrqleerlg ", _synthetic);
        Assert.That(a, Has.Length.EqualTo(28));
        Assert.That(a, Has.All.InRange(0.0, 1.0));
        Assert.That(b, Is.EqualTo(a));
    }

    [Test]
    public void DisoMine_UsesThePsipredInput()
    {
        // Another PSIPRED result (all-helix) changes the score: the three probabilities are inputs of the network.
        const string seq = "MKTAYIAKQRQISFVKSHFSRQLEERLG";
        var psipred = DisorderPredictor.PredictPsipred(seq, _synthetic);
        var allHelix = new DisorderPredictor.PsipredResult(seq, new string('H', seq.Length), new double[seq.Length],
            Enumerable.Repeat(1.0, seq.Length).ToArray(), new double[seq.Length]);
        var a = DisorderPredictor.PredictDisoMine(seq, psipred);
        var b = DisorderPredictor.PredictDisoMine(seq, allHelix);
        Assert.That(a.Zip(b, (x, y) => Math.Abs(x - y)).Max(), Is.GreaterThan(1e-3));
    }

    [Test]
    public void EFoldMine_ThresholdIsTheWheelCutoff() => Assert.That(DisorderPredictor.EFoldMineThreshold, Is.EqualTo(0.169));

    [Test]
    public void EFoldMine_LowerCaseAndWhitespaceAreTheSameSequence()
    {
        var a = DisorderPredictor.PredictEFoldMine("MKTAYIAKQRQISFVKSHFS");
        Assert.That(DisorderPredictor.PredictEFoldMine(" mktayiakqr\nqisfvkshfs "), Is.EqualTo(a));
        Assert.That(a, Has.All.InRange(0.0, 1.0));
    }

    [Test]
    public void EFoldMine_TooShort_Throws()
    {
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictEFoldMine("MKTAYI"));
        Assert.DoesNotThrow(() => DisorderPredictor.PredictEFoldMine("MKTAYIA"));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictEFoldMine(null!));
    }

    [TestCase("MKTAYIAKQRQISFVKSHF")]
    [TestCase("MKTAYIAKQRQISFVKSHFS1")]
    [TestCase("MKTAYIAKQRQISFVKS-HFS")]
    [TestCase("")]
    public void DisoMine_InvalidSequence_Throws(string sequence) =>
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictDisoMine(sequence, _synthetic));

    [Test]
    public void DisoMine_NullAndMismatchedArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictDisoMine(null!, _synthetic));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictDisoMine("MKTAYIAKQRQISFVKSHFS", (DisorderPredictor.PsipredNetworks)null!));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictDisoMine("MKTAYIAKQRQISFVKSHFS", (DisorderPredictor.PsipredResult)null!));
        var wrong = DisorderPredictor.PredictPsipred("MKTAYIAKQRQISFVKS", _synthetic);
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictDisoMine("MKTAYIAKQRQISFVKSHFS", wrong));
    }
}
