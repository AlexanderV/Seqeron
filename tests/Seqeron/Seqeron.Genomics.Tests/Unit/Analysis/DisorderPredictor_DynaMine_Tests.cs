// DISORDER-PRED-001 — DynaMine additive window models (audit R5-A6b)
// Evidence: docs/Evidence/DISORDER-PRED-001-Evidence.md (section DynaMine); TestSpec: tests/TestSpecs/DISORDER-PRED-001.md
// Source: Cilia et al. 2013 Nat Commun 4:2741; Cilia et al. 2014 NAR 42:W264; model tables of the b2bTools 3.0.9 wheel (DynaMine/Predictor.py).
// Locked values: TestData/Disorder/dynamine_oracle.tsv = DynaMine.predictSeqs of the unmodified b2bTools 3.0.9 Predictor.py (Python repr doubles;
// tools/review/oracles/B15/dynamine/gen_dynamine.py oracle): 16 sequences (lengths 4-300, lower case, B/Z/U/O/J/*/- characters) x 6 prediction types.

using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_DynaMine_Tests
{
    private static List<string[]> Rows()
    {
        var asm = typeof(DisorderPredictor_DynaMine_Tests).Assembly;
        string resource = asm.GetManifestResourceNames().Single(n => n.EndsWith("dynamine_oracle.tsv", StringComparison.Ordinal));
        using var s = new StreamReader(asm.GetManifestResourceStream(resource)!);
        var rows = new List<string[]>();
        for (string? line = s.ReadLine(); line != null; line = s.ReadLine())
            if (line.Length > 0 && line[0] != '#') rows.Add(line.Split('\t'));
        return rows;
    }

    private static IEnumerable<string> PredictedCases() => Rows().Where(r => r[4].Length > 0).Select(r => $"{r[0]}:{r[2]}");

    [TestCaseSource(nameof(PredictedCases))]
    public void MatchesTheBio2ByteReference(string key)
    {
        var row = Rows().First(r => $"{r[0]}:{r[2]}" == key);
        var expected = row[4].Split(',').Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();
        var type = Enum.Parse<DisorderPredictor.DynaMineType>(row[2], ignoreCase: true);
        var result = DisorderPredictor.PredictDynaMine(row[1], type);
        Assert.That(result.Type, Is.EqualTo(type));
        Assert.That(result.Window, Is.EqualTo(int.Parse(row[3], CultureInfo.InvariantCulture)));
        Assert.That(result.Values, Has.Length.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
            Assert.That(result.Values[i], Is.EqualTo(expected[i]).Within(1e-12), $"{key}[{i}]");
    }

    [Test]
    public void Oracle_CoversEveryAutomaticWindowAndShortSequences()
    {
        var windows = Rows().Where(r => r[4].Length > 0).Select(r => int.Parse(r[3], CultureInfo.InvariantCulture)).Distinct().Order().ToArray();
        Assert.That(windows, Is.EqualTo(new[] { 5, 7, 11, 17, 19, 25, 51 }));
        Assert.That(Rows().Where(r => r[4].Length == 0).Select(r => r[0]).Distinct(), Is.EqualTo(new[] { "s04" }));
    }

    [TestCase(4, -1)]
    [TestCase(5, 5)]
    [TestCase(6, 5)]
    [TestCase(7, 7)]
    [TestCase(8, 7)]
    [TestCase(17, 17)]
    [TestCase(18, 17)]
    [TestCase(19, 19)]
    [TestCase(24, 19)]
    [TestCase(25, 25)]
    [TestCase(51, 25)]
    [TestCase(52, 51)]
    [TestCase(1000, 51)]
    public void AutomaticWindow_FollowsPredictSeqs(int length, int expected)
    {
        if (expected < 0) Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.DynaMineAutomaticWindow(length));
        else Assert.That(DisorderPredictor.DynaMineAutomaticWindow(length), Is.EqualTo(expected));
    }

    [Test]
    public void ModelTable_HasEveryWindowOfTheWheel()
    {
        Assert.That(DisorderPredictor.DynaMineWindows(DisorderPredictor.DynaMineType.Backbone), Is.EqualTo(new[] { 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 51 }));
        Assert.That(DisorderPredictor.DynaMineWindows(DisorderPredictor.DynaMineType.Helix), Is.EqualTo(new[] { 3, 5, 7, 9, 11, 13, 15, 17, 19, 25, 38, 51 }));
    }

    [Test]
    public void ForcedWindow_ChangesTheModelAndIsValidated()
    {
        const string seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV";
        var automatic = DisorderPredictor.PredictDynaMine(seq);
        var forced = DisorderPredictor.PredictDynaMine(seq, DisorderPredictor.DynaMineType.Backbone, 11);
        Assert.That(automatic.Window, Is.EqualTo(25));
        Assert.That(forced.Window, Is.EqualTo(11));
        Assert.That(forced.Values, Is.Not.EqualTo(automatic.Values));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictDynaMine(seq, DisorderPredictor.DynaMineType.Backbone, 4));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictDynaMine(seq, DisorderPredictor.DynaMineType.Backbone, 38));
        Assert.That(DisorderPredictor.PredictDynaMine(seq, DisorderPredictor.DynaMineType.Coil, 38).Window, Is.EqualTo(38));
    }

    [Test]
    public void Input_IsUpperCasedAndWhitespaceSkipped_UnknownLettersAreX()
    {
        var a = DisorderPredictor.PredictDynaMine("MKTAYIAKQRQ").Values;
        Assert.That(DisorderPredictor.PredictDynaMine("mktay iakqrq\n").Values, Is.EqualTo(a));
        Assert.That(DisorderPredictor.PredictDynaMine("MKTAYIAKQRZ").Values, Is.EqualTo(DisorderPredictor.PredictDynaMine("MKTAYIAKQRX").Values));
        Assert.That(DisorderPredictor.PredictDynaMine("MKTAYIAKQR*").Values, Is.EqualTo(DisorderPredictor.PredictDynaMine("MKTAYIAKQRX").Values));
    }

    [Test]
    public void PredictAll_ReturnsTheSixTypes()
    {
        var all = DisorderPredictor.PredictDynaMineAll("MKTAYIAKQRQISFVKSHF");
        Assert.That(all.Keys, Is.EquivalentTo(Enum.GetValues<DisorderPredictor.DynaMineType>()));
        foreach (var (type, r) in all)
        {
            Assert.That(r.Type, Is.EqualTo(type));
            Assert.That(r.Window, Is.EqualTo(19));
            Assert.That(r.Values, Has.Length.EqualTo(19));
            Assert.That(r.Values, Is.EqualTo(DisorderPredictor.PredictDynaMine("MKTAYIAKQRQISFVKSHF", type).Values));
        }
    }

    [Test]
    public void Guards()
    {
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictDynaMine(null!));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictDynaMine("MKTA"));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictDynaMine("MK TA  "));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictDynaMine("MKTAYIA", (DisorderPredictor.DynaMineType)99));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.DynaMineWindows((DisorderPredictor.DynaMineType)99));
    }
}
