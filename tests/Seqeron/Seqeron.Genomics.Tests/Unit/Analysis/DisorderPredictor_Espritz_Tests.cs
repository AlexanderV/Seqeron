// DISORDER-REGION-001 — ESpritz-D/-N/-X forward pass (B15 R2-A2 / R3-H1, F118).
// Evidence: docs/Evidence/DISORDER-REGION-001-Evidence.md (ESpritz); TestSpec: tests/TestSpecs/DISORDER-REGION-001.md
// Oracle: Pollastri's BRNN 3.01 library compiled from the public Porter5 source (scripts/Predict_BRNN) and driven by
//   tools/review/oracles/B15/espritz/espritz_oracle.cxx; data produced by tools/review/oracles/B15/espritz/gen_oracle.py.
//   * espritz_driver_oracle.tsv : synthetic random-weight networks of the real topology (context 1 / shortcut 2 and Atchley input),
//                                 committed with their model files; always tested.
//   * espritz_real_oracle.tsv   : the real ESpritz-D/-N/-X model files of MobiDB-lite bin/ESpritz (third-party, not stored);
//                                 tested when SEQERON_ESPRITZ_DATA points at that directory.

using System.Globalization;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_Espritz_Tests
{
    private const string Prefix = "Seqeron.Genomics.Tests.TestData.Disorder.espritz.";
    private const double Tol = 1e-9;
    private string _dir = null!;

    [OneTimeSetUp]
    public void Extract()
    {
        _dir = Path.Combine(Path.GetTempPath(), "seqeron-espritz-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(_dir);
        foreach (var f in new[] { "synA.model", "synB.model", "atchley.txt" })
        {
            using var s = typeof(DisorderPredictor_Espritz_Tests).Assembly.GetManifestResourceStream(Prefix + f)!;
            using var o = File.Create(Path.Combine(_dir, f));
            s.CopyTo(o);
        }
    }

    [OneTimeTearDown]
    public void Cleanup() => Directory.Delete(_dir, true);

    private static List<string[]> Rows(string resource)
    {
        using var stream = typeof(DisorderPredictor_Espritz_Tests).Assembly.GetManifestResourceStream(Prefix + resource)!;
        using var reader = new StreamReader(stream);
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            if (line.Length > 0 && line[0] != '#') rows.Add(line.Split('\t'));
        return rows;
    }

    private static Dictionary<string, string> Sequences(IEnumerable<string[]> rows) =>
        rows.GroupBy(r => r[1]).ToDictionary(g => g.Key,
            g => new string(g.OrderBy(r => int.Parse(r[2], CultureInfo.InvariantCulture)).Select(r => r[3][0]).ToArray()));

    private DisorderPredictor.EspritzEnsemble Synthetic() =>
        DisorderPredictor.EspritzEnsemble.Load(
            new[] { Path.Combine(_dir, "synA.model"), Path.Combine(_dir, "synB.model") }, Path.Combine(_dir, "atchley.txt"));

    private static void AssertMatches(IEnumerable<string[]> rows, string flavour, DisorderPredictor.EspritzEnsemble ensemble)
    {
        var mine = rows.Where(r => r[0] == flavour).ToList();
        Assert.That(mine, Is.Not.Empty);
        foreach (var group in mine.GroupBy(r => r[1]))
        {
            string seq = new(group.OrderBy(r => int.Parse(r[2], CultureInfo.InvariantCulture)).Select(r => r[3][0]).ToArray());
            var scores = DisorderPredictor.PredictEspritz(seq, ensemble);
            Assert.That(scores, Has.Length.EqualTo(seq.Length));
            var expected = group.OrderBy(r => int.Parse(r[2], CultureInfo.InvariantCulture))
                .Select(r => double.Parse(r[4], CultureInfo.InvariantCulture)).ToArray();
            for (int i = 0; i < expected.Length; i++)
                Assert.That(scores[i], Is.EqualTo(expected[i]).Within(Tol), $"{flavour} {group.Key}[{i}]");
        }
    }

    [Test]
    public void SyntheticEnsemble_EqualsBrnnLibraryDriver_AllRows()
    {
        var rows = Rows("espritz_driver_oracle.tsv");
        Assert.That(rows, Has.Count.EqualTo(546));
        AssertMatches(rows, "synthetic", Synthetic());
    }

    [TestCase("D")]
    [TestCase("N")]
    [TestCase("X")]
    public void RealModelFiles_EqualBrnnLibraryDriver(string flavour)
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_ESPRITZ_DATA");
        if (string.IsNullOrEmpty(dir) || !Directory.Exists(dir))
            Assert.Ignore("SEQERON_ESPRITZ_DATA (MobiDB-lite bin/ESpritz) not set; the ESpritz model files are third-party and not stored.");
        var ensemble = DisorderPredictor.EspritzEnsemble.LoadFromDirectory(dir, Enum.Parse<DisorderPredictor.EspritzFlavor>(flavour));
        Assert.That(ensemble.NetworkCount, Is.EqualTo(flavour == "D" ? 10 : 5));
        AssertMatches(Rows("espritz_real_oracle.tsv"), flavour, ensemble);
    }

    [Test]
    public void Scores_AreProbabilities_AndLowerCaseEqualsUpperCase()
    {
        var e = Synthetic();
        var up = DisorderPredictor.PredictEspritz("MKTAYIAKQRQISFVKSHFSRQ", e);
        var low = DisorderPredictor.PredictEspritz("mktayiakqrqisfvkshfsrq", e);
        Assert.That(up, Has.All.InRange(0.0, 1.0));
        Assert.That(low, Is.EqualTo(up));
    }

    [Test]
    public void NonStandardLetters_AreZeroVectors_SameAsEachOther()
    {
        var e = Synthetic();
        var x = DisorderPredictor.PredictEspritz("MKTXYIAK", e);
        var u = DisorderPredictor.PredictEspritz("MKTUYIAK", e);
        Assert.That(u, Is.EqualTo(x));
    }

    [Test]
    public void LongS_U017F_IsNotReadAsSerine_ButAsNonStandardLetter()   // R6-A8: ToUpperInvariant('\u017f') == 'S'
    {
        var e = Synthetic();
        var x = DisorderPredictor.PredictEspritz("MKTXYIAK", e);
        var longS = DisorderPredictor.PredictEspritz("MKT\u017fYIAK", e);
        Assert.That(longS, Is.EqualTo(x));
        Assert.That(longS, Is.Not.EqualTo(DisorderPredictor.PredictEspritz("MKTSYIAK", e)));
    }

    [Test]
    public void Thresholds_AreTheMobiDbLiteStateThresholds()
    {
        foreach (var f in new[] { DisorderPredictor.EspritzFlavor.D, DisorderPredictor.EspritzFlavor.N, DisorderPredictor.EspritzFlavor.X })
        {
            var p = f switch
            {
                DisorderPredictor.EspritzFlavor.D => DisorderPredictor.MobiDbLitePredictor.EspritzD,
                DisorderPredictor.EspritzFlavor.N => DisorderPredictor.MobiDbLitePredictor.EspritzN,
                _ => DisorderPredictor.MobiDbLitePredictor.EspritzX,
            };
            Assert.That(DisorderPredictor.EspritzThreshold(f), Is.EqualTo(DisorderPredictor.MobiDbLiteStateThresholds[p]));
        }
    }

    [Test]
    public void States_AreScoresAboveTheFlavourThreshold()
    {
        var e = Synthetic();
        const string seq = "GSGSPPQQEEKKSSGGPPSSQQEEGSGSKK";
        var scores = DisorderPredictor.PredictEspritz(seq, e);
        var states = DisorderPredictor.PredictEspritzStates(seq, DisorderPredictor.EspritzFlavor.N, e);
        Assert.That(states, Is.EqualTo(scores.Select(s => s > 0.3089).ToArray()));
    }

    [Test]
    public void MemberScores_IncludeEspritzTracks_WhenEnsemblesAreGiven()
    {
        var e = Synthetic();
        const string seq = "MKTAYIAKQRQISFVKSHFSRQDEPSGSGSPPQQ";
        var r = DisorderPredictor.ComputeMobiDbLiteMemberScores(seq, espritzD: e, espritzX: e);
        Assert.That(r[DisorderPredictor.MobiDbLitePredictor.EspritzD], Is.EqualTo(DisorderPredictor.PredictEspritz(seq, e)));
        Assert.That(r.ContainsKey(DisorderPredictor.MobiDbLitePredictor.EspritzN), Is.False);
        Assert.That(r.ContainsKey(DisorderPredictor.MobiDbLitePredictor.EspritzX), Is.True);
    }

    [Test]
    public void ConsensusWithLibraryScores_UsesEspritzTracks()
    {
        var e = Synthetic();
        const string seq = "MKTAYIAKQRQISFVKSHFSRQDEPSGSGSPPQQ";
        var scores = DisorderPredictor.ComputeMobiDbLiteMemberScores(seq, espritzD: e, espritzN: e, espritzX: e);
        var result = DisorderPredictor.PredictMobiDbLiteConsensus(seq, scores, force: true);
        Assert.That(result.PredictorsUsed, Is.EqualTo(4)); // GlobPlot + ESpritz-D/-N/-X
    }

    [Test]
    public void InvalidInputs_Throw()
    {
        var e = Synthetic();
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictEspritz("", e));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictEspritz("MK", null!));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.EspritzEnsemble.Load(Array.Empty<string>()));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.EspritzEnsemble.Load(new[] { Path.Combine(_dir, "synB.model") }));
        string bad = Path.Combine(_dir, "bad.model");
        File.WriteAllText(bad, "20 2 4 0 3 3 4 1 1 2 1 1 0 1 1 0.5");
        Assert.Throws<FormatException>(() => DisorderPredictor.EspritzEnsemble.Load(new[] { bad }));
        File.WriteAllText(bad, "20 2");
        Assert.Throws<FormatException>(() => DisorderPredictor.EspritzEnsemble.Load(new[] { bad }));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.EspritzThreshold((DisorderPredictor.EspritzFlavor)9));
    }

    [Test]
    public void LoadFromDirectory_ReadsEnsembleDefinitionRelativeToDirectory()
    {
        string root = Path.Combine(_dir, "esp");
        Directory.CreateDirectory(Path.Combine(root, "model_definition"));
        Directory.CreateDirectory(Path.Combine(root, "m"));
        File.Copy(Path.Combine(_dir, "synA.model"), Path.Combine(root, "m", "a.model"));
        File.Copy(Path.Combine(_dir, "synB.model"), Path.Combine(root, "m", "b.model"));
        File.Copy(Path.Combine(_dir, "atchley.txt"), Path.Combine(root, "atchley"));
        File.WriteAllText(Path.Combine(root, "model_definition", "ensembleD"), "2\n./m/a.model\n./m/b.model\n");
        var e = DisorderPredictor.EspritzEnsemble.LoadFromDirectory(root, DisorderPredictor.EspritzFlavor.D);
        Assert.That(e.NetworkCount, Is.EqualTo(2));
        Assert.That(DisorderPredictor.PredictEspritz("MKTAYIAKQRQ", e), Is.EqualTo(DisorderPredictor.PredictEspritz("MKTAYIAKQRQ", Synthetic())));
        File.WriteAllText(Path.Combine(root, "model_definition", "ensembleN"), "3\n./m/a.model\n");
        Assert.Throws<FormatException>(() => DisorderPredictor.EspritzEnsemble.LoadFromDirectory(root, DisorderPredictor.EspritzFlavor.N));
    }
}
