// DISORDER-PRED-001 — IsUnstruct 2.02 Ising-model disorder predictor (audit R5-A6.3)
// Evidence: docs/Evidence/DISORDER-PRED-001-Evidence.md (section IsUnstruct); TestSpec: tests/TestSpecs/DISORDER-PRED-001.md
// Source: Lobanov & Galzitskaya 2011 Phys Biol 8:035004; http://bioinfo.protres.ru/IsUnstruct/IsUnstruct_2.02.tar.gz (pred_del.cpp, is_unstruct.cpp).
// Locked values: TestData/Disorder/isunstruct_oracle.tsv = the unmodified pred_del.cpp compiled from source with g++ (the shipped binary is not used), driver
// printing plp with %.17g (tools/review/oracles/B15/isunstruct/gen_isunstruct.py): 11 sequences x 3 pattern options.

using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_IsUnstruct_Tests
{
    private static IEnumerable<string[]> Rows()
    {
        var asm = typeof(DisorderPredictor_IsUnstruct_Tests).Assembly;
        string resource = asm.GetManifestResourceNames().Single(n => n.EndsWith("isunstruct_oracle.tsv", StringComparison.Ordinal));
        using var s = new StreamReader(asm.GetManifestResourceStream(resource)!);
        for (string? line = s.ReadLine(); line != null; line = s.ReadLine())
            if (line.Length > 0 && line[0] != '#') yield return line.Split('\t');
    }

    private static IEnumerable<string> Cases() => Rows().Select(r => $"{r[0]}:{r[1]}");

    [TestCaseSource(nameof(Cases))]
    public void MatchesTheCompiledReference(string key)
    {
        var row = Rows().First(r => $"{r[0]}:{r[1]}" == key);
        var expected = row[3].Split(',').Select(p => p.Split(':')).ToArray();
        var result = DisorderPredictor.PredictIsUnstruct(row[2], (DisorderPredictor.IsUnstructPatterns)int.Parse(row[1]));
        Assert.That(result.Probabilities, Has.Length.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
        {
            Assert.That(result.Probabilities[i], Is.EqualTo(double.Parse(expected[i][0], CultureInfo.InvariantCulture)).Within(1e-12), $"{key}[{i}] plp");
            Assert.That(result.InPattern[i], Is.EqualTo(expected[i][1] == "1"), $"{key}[{i}] pattern");
        }
    }

    [Test]
    public void Oracle_ExercisesPatternsAndBothStates()
    {
        var all = Rows().Where(r => r[1] == "2").SelectMany(r => r[3].Split(',')).Select(p => p.Split(':')).ToArray();
        Assert.That(all.Count(p => p[1] == "1"), Is.GreaterThan(60));
        Assert.That(all.Count(p => double.Parse(p[0], CultureInfo.InvariantCulture) > 0.5), Is.GreaterThan(100));
        Assert.That(all.Count(p => double.Parse(p[0], CultureInfo.InvariantCulture) < 0.5), Is.GreaterThan(100));
        Assert.That(Rows().Where(r => r[1] == "0").SelectMany(r => r[3].Split(',')).Any(p => p.EndsWith(":1")), Is.False);
    }

    [Test]
    public void Guards_AndNormalisation()
    {
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictIsUnstruct(null!));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictIsUnstruct("  \n"));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictIsUnstruct("MKV", (DisorderPredictor.IsUnstructPatterns)9));
        Assert.That(DisorderPredictor.PredictIsUnstruct("mkv ldE\nK").Probabilities, Is.EqualTo(DisorderPredictor.PredictIsUnstruct("MKVLDEK").Probabilities));
    }
}
