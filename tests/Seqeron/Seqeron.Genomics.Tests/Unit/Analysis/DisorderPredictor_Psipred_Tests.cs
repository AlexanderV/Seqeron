// DISORDER-PRED-001 — PSIPRED 4.1 single-sequence prediction, the secondary-structure input of DisoMine (audit R6-A7, A7.2, F240).
// Evidence: docs/Evidence/DISORDER-PRED-001-Evidence.md (PSIPRED / EFoldMine / DisoMine); TestSpec: tests/TestSpecs/DISORDER-PRED-001.md
// Source: Jones 1999 J Mol Biol 292:195-202; Buchan & Jones 2019 NAR 47:W402; program source github.com/psipred/psipred (4.1, GPL-3).
// Oracle: seq2mtx, psipred and psipass2 compiled from that source (tools/review/oracles/B15/disomine/build_psipred.sh, gen_psipred_oracle.py),
//   run as runpsipred_single runs them (psipred x3 weight files, then psipass2 weights_p2.dat 1 1.0 1.0); TestData/Disorder/psipred_oracle.tsv.
//   * "synthetic" rows: random weights of the real topology (always tested; see PsipredSyntheticWeights), 3 parameter variants of psipass2 for two sequences.
//   * "real" rows: the trained PSIPRED weight files (third-party, not stored); tested when SEQERON_PSIPRED_DATA points at the PSIPRED data/ directory.

using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_Psipred_Tests
{
    private const string Resource = "Seqeron.Genomics.Tests.TestData.Disorder.psipred_oracle.tsv";
    private static string _dir = null!;
    private static DisorderPredictor.PsipredNetworks _synthetic = null!;

    [OneTimeSetUp]
    public void WriteWeights()
    {
        _dir = Path.Combine(Path.GetTempPath(), "seqeron-psipred-" + Guid.NewGuid().ToString("N"));
        PsipredSyntheticWeights.Write(_dir);
        _synthetic = DisorderPredictor.PsipredNetworks.LoadFromDirectory(_dir);
    }

    [OneTimeTearDown]
    public void Cleanup() => Directory.Delete(_dir, true);

    private static List<string[]> Rows()
    {
        using var stream = typeof(DisorderPredictor_Psipred_Tests).Assembly.GetManifestResourceStream(Resource)!;
        using var reader = new StreamReader(stream);
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            if (line.Length > 0 && line[0] != '#') rows.Add(line.Split('\t'));
        return rows;
    }

    private static double[] Column(string csv) => csv.Split(',').Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();

    private static void AssertMatches(string set, DisorderPredictor.PsipredNetworks networks)
    {
        var rows = Rows().Where(r => r[0] == set).ToList();
        Assert.That(rows, Is.Not.Empty);
        foreach (var r in rows)
        {
            string key = $"{set} {r[1]} iters={r[3]} dca={r[4]} dcb={r[5]}";
            var pass2 = DisorderPredictor.PredictPsipred(r[2], networks, int.Parse(r[3], CultureInfo.InvariantCulture),
                double.Parse(r[4], CultureInfo.InvariantCulture), double.Parse(r[5], CultureInfo.InvariantCulture));
            Assert.That(pass2.States, Is.EqualTo(r[6]), key);
            Assert.That(pass2.Coil, Is.EqualTo(Column(r[7])), key + " C");
            Assert.That(pass2.Helix, Is.EqualTo(Column(r[8])), key + " H");
            Assert.That(pass2.Strand, Is.EqualTo(Column(r[9])), key + " E");
            if (r[3] == "1" && r[4] == "1.0" && r[5] == "1.0")
            {
                var pass1 = DisorderPredictor.PredictPsipredFirstPass(r[2], networks);
                Assert.That(pass1.Coil, Is.EqualTo(Column(r[10])), key + " pass1 C");
                Assert.That(pass1.Helix, Is.EqualTo(Column(r[11])), key + " pass1 H");
                Assert.That(pass1.Strand, Is.EqualTo(Column(r[12])), key + " pass1 E");
            }
        }
    }

    [Test]
    public void SyntheticNetworks_EqualPsipredProgramsCompiledFromSource() => AssertMatches("synthetic", _synthetic);

    [Test]
    public void RealNetworks_EqualPsipredProgramsCompiledFromSource()
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_PSIPRED_DATA");
        if (string.IsNullOrEmpty(dir) || !Directory.Exists(dir))
            Assert.Ignore("SEQERON_PSIPRED_DATA (PSIPRED data/ directory) not set; the trained PSIPRED weights are third-party and not stored.");
        AssertMatches("real", DisorderPredictor.PsipredNetworks.LoadFromDirectory(dir));
    }

    [Test]
    public void Oracle_CoversPass2VariantsNonStandardLettersAndShortSequences()
    {
        var syn = Rows().Where(r => r[0] == "synthetic").ToList();
        Assert.That(syn.Select(r => r[1]).Distinct().Count(), Is.EqualTo(8));
        Assert.That(syn.Select(r => (r[3], r[4], r[5])).Distinct().Count(), Is.EqualTo(3));
        Assert.That(syn.Any(r => r[2].Contains('B') && r[2].Contains('Z') && r[2].Contains('U') && r[2].Contains('J')));
        Assert.That(syn.Min(r => r[2].Length), Is.EqualTo(5));
        // The synthetic networks must discriminate: the predicted states of the long sequences contain all three classes between them.
        string all = string.Concat(syn.Select(r => r[6]));
        Assert.That(all, Does.Contain("H").And.Contain("E").And.Contain("C"));
    }

    [Test]
    public void LowerCaseAndWhitespace_AreTheSameSequence()
    {
        var a = DisorderPredictor.PredictPsipred("MKTAYIAKQRQISFVKSHFS", _synthetic);
        var b = DisorderPredictor.PredictPsipred(" mktayiakqr\nqisfvkshfs ", _synthetic);
        Assert.That(b.Sequence, Is.EqualTo("MKTAYIAKQRQISFVKSHFS"));
        Assert.That(b.States, Is.EqualTo(a.States));
        Assert.That(b.Helix, Is.EqualTo(a.Helix));
    }

    [Test]
    public void ProbabilitiesAreThreeDecimalValues_AndStatesMatchLength()
    {
        var r = DisorderPredictor.PredictPsipred("GSHMLEDPAKRQLLKAVGDGSWTEELQKHYE", _synthetic);
        Assert.That(r.States, Has.Length.EqualTo(31));
        Assert.That(r.States, Does.Match("^[CHE]+$"));
        foreach (var track in new[] { r.Coil, r.Helix, r.Strand })
        {
            Assert.That(track, Has.Length.EqualTo(31));
            Assert.That(track, Has.All.InRange(0.0, 1.0));
            Assert.That(track.Select(v => Math.Round(v, 3)), Is.EqualTo(track));
        }
    }

    [TestCase("MKTA")]
    [TestCase("")]
    [TestCase("MKTAY1")]
    [TestCase("MKTA-Y")]
    [TestCase("MKTAY*")]
    public void InvalidSequence_Throws(string sequence) =>
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictPsipred(sequence, _synthetic));

    [Test]
    public void TenThousandResidues_Throw() =>
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictPsipred(new string('A', 10000), _synthetic));

    [Test]
    public void NullArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictPsipred(null!, _synthetic));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictPsipred("MKTAYIAK", null!));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictPsipredFirstPass("MKTAYIAK", null!));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PsipredNetworks.LoadFromDirectory(""));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PsipredNetworks.Load(Array.Empty<string>(), "x"));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictPsipred("MKTAYIAK", _synthetic, 1, double.NaN));
    }

    [Test]
    public void MissingTruncatedAndOversizedWeightFiles_Throw()
    {
        string missing = Path.Combine(_dir, "empty-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(missing);
        Assert.Throws<FileNotFoundException>(() => DisorderPredictor.PsipredNetworks.LoadFromDirectory(missing));

        string bad = Path.Combine(_dir, "bad-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(bad);
        foreach (var f in new[] { "weights.dat", "weights.dat2", "weights.dat3", "weights_p2.dat" })
            File.Copy(Path.Combine(_dir, f), Path.Combine(bad, f));
        File.WriteAllText(Path.Combine(bad, "weights_p2.dat"), "0.1\n0.2\n");
        var ex = Assert.Throws<FormatException>(() => DisorderPredictor.PsipredNetworks.LoadFromDirectory(bad));
        Assert.That(ex!.Message, Does.Contain("truncated"));

        File.Copy(Path.Combine(_dir, "weights_p2.dat"), Path.Combine(bad, "weights_p2.dat"), overwrite: true);
        File.AppendAllText(Path.Combine(bad, "weights_p2.dat"), "0.5\n");
        ex = Assert.Throws<FormatException>(() => DisorderPredictor.PsipredNetworks.LoadFromDirectory(bad));
        Assert.That(ex!.Message, Does.Contain("more numbers"));

        File.Copy(Path.Combine(_dir, "weights_p2.dat"), Path.Combine(bad, "weights_p2.dat"), overwrite: true);
        File.WriteAllText(Path.Combine(bad, "weights.dat"), "abc\n");
        Assert.Throws<FormatException>(() => DisorderPredictor.PsipredNetworks.LoadFromDirectory(bad));
    }
}
