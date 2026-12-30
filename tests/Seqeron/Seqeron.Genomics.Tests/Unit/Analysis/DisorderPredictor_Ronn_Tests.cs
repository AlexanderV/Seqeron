// DISORDER-PRED-001 — RONN bio-basis-function neural networks (audit R5-A6b)
// Evidence: docs/Evidence/DISORDER-PRED-001-Evidence.md (section RONN); TestSpec: tests/TestSpecs/DISORDER-PRED-001.md
// Source: Yang, Thomson, McNeil & Esnouf 2005 Bioinformatics 21:3369; BioJava biojava-protein-disorder (JRONN 3.1: ModelLoader, ORonnModel, RonnConstraint, model0..9.rec).
// Locked values: TestData/Disorder/ronn_oracle.tsv = BioJava ORonnModel compiled from source with javac and run exactly as ORonn.call() (Java float output,
// tools/review/oracles/B15/ronn/gen_ronn.py oracle): 10 sequences x 3 disorder priors, plus the Java thresholds, BLOSUM62 matrix and INDEX table.

using System.Globalization;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_Ronn_Tests
{
    private static List<string[]> Rows(bool dump)
    {
        var asm = typeof(DisorderPredictor_Ronn_Tests).Assembly;
        string resource = asm.GetManifestResourceNames().Single(n => n.EndsWith("ronn_oracle.tsv", StringComparison.Ordinal));
        using var s = new StreamReader(asm.GetManifestResourceStream(resource)!);
        var rows = new List<string[]>();
        for (string? line = s.ReadLine(); line != null; line = s.ReadLine())
            if (line.Length > 0 && line[0] != '#' && (line[0] == '@') == dump) rows.Add(line.TrimStart('@').Split('\t'));
        return rows;
    }

    private static IEnumerable<string> Cases() => Rows(false).Where(r => r[0] != "r19").Select(r => $"{r[0]}:{r[2]}");

    [TestCaseSource(nameof(Cases))]
    public void MatchesTheBioJavaReference(string key)
    {
        var row = Rows(false).First(r => $"{r[0]}:{r[2]}" == key);
        var expected = row[3].Split(',').Select(v => float.Parse(v, CultureInfo.InvariantCulture)).ToArray();
        var result = DisorderPredictor.PredictRonn(row[1], float.Parse(row[2], CultureInfo.InvariantCulture));
        Assert.That(result.Scores, Has.Length.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
            Assert.That(result.Scores[i], Is.EqualTo(expected[i]).Within(2e-6), $"{key}[{i}]");
        for (int i = 0; i < expected.Length; i++)
            Assert.That(result.Disordered[i], Is.EqualTo((float)(Math.Floor(expected[i] * 100.0 + 0.5) / 100.0) > 0.5f), $"{key}[{i}] call");
    }

    [Test]
    public void Oracle_ExercisesBothStatesAndAllPriors()
    {
        var rows = Rows(false);
        Assert.That(rows.Select(r => r[2]).Distinct().Order(), Is.EqualTo(new[] { "0.5", "0.53", "0.7" }));
        var values = rows.SelectMany(r => r[3].Split(',')).Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();
        Assert.That(values.Count(v => v > 0.8), Is.GreaterThan(100));
        Assert.That(values.Count(v => v < 0.4), Is.GreaterThan(100));
    }

    [Test]
    public void BuiltInTables_EqualTheJavaConstants()
    {
        var dump = Rows(true);
        var index = dump.Single(r => r[0] == "I").Skip(1).Select(short.Parse).ToArray();
        Assert.That(DisorderPredictor.RonnIndex, Is.EqualTo(index));
        const string order = "ACDEFGHIKLMNPQRSTVWY";
        var blosum = dump.Where(r => r[0] == "B").ToArray();
        Assert.That(blosum, Has.Length.EqualTo(20));
        for (int i = 0; i < 20; i++)
            for (int j = 0; j < 20; j++)
                Assert.That(DisorderPredictor.RonnBlosum[i * 20 + j], Is.EqualTo(int.Parse(blosum[i][j + 1], CultureInfo.InvariantCulture)), $"RonnBlosum[{order[i]}{order[j]}]");
        var thresholds = dump.Where(r => r[0] == "T").ToArray();
        Assert.That(thresholds, Has.Length.EqualTo(10));
        for (int m = 0; m < 10; m++)
            Assert.That(DisorderPredictor.RonnThresholds[m], Is.EqualTo(thresholds[m].Skip(2).Select(v => float.Parse(v, CultureInfo.InvariantCulture)).ToArray()), $"threshold {m}");
    }

    [Test]
    public void RonnMatrix_IsNotTheCanonicalBlosum62()
    {
        // Documented in the Evidence: 38 cells differ from BLOSUM62 and 26 are asymmetric, so ProteinAligner.Score cannot stand in for it.
        const string order = "ACDEFGHIKLMNPQRSTVWY";
        int different = 0, asymmetric = 0;
        for (int i = 0; i < 20; i++)
            for (int j = 0; j < 20; j++)
            {
                if (DisorderPredictor.RonnBlosum[i * 20 + j] != ProteinAligner.Score(order[i], order[j])) different++;
                if (DisorderPredictor.RonnBlosum[i * 20 + j] != DisorderPredictor.RonnBlosum[j * 20 + i]) asymmetric++;
            }
        Assert.That(different, Is.EqualTo(38));
        Assert.That(asymmetric, Is.EqualTo(26));
    }

    [Test]
    public void SingleModelPaddedWindow_ShortestSequenceIsRejectedLikeJronn()
    {
        Assert.That(DisorderPredictor.RonnMinimumLength, Is.EqualTo(20));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictRonn("MKTAYIAKQRQISFVKSHF"));
        Assert.That(DisorderPredictor.PredictRonn("MKTAYIAKQRQISFVKSHFS").Scores, Has.Length.EqualTo(20));
    }

    [Test]
    public void Regions_AreMaximalRunsOfRoundedScoreAboveHalf()
    {
        var r = DisorderPredictor.PredictRonn("MSEEEEDDDKKKPPSSGGSSEEDDKKKEEPPGGSSNNQQEEDDPPSSKKRRGGEEDD");
        Assert.That(r.Regions, Is.Not.Empty);
        var fromCalls = new List<DisorderPredictor.DomainInterval>();
        int start = -1;
        for (int i = 0; i <= r.Disordered.Length; i++)
        {
            bool on = i < r.Disordered.Length && r.Disordered[i];
            if (on && start < 0) start = i;
            else if (!on && start >= 0) { fromCalls.Add(new DisorderPredictor.DomainInterval(start, i)); start = -1; }
        }
        Assert.That(r.Regions, Is.EqualTo(fromCalls));
        var ordered = DisorderPredictor.PredictRonn("MKVLAAGIVGLVAAVTLPQAHAEEIRVFLGSLQPGLIQVYDNGKPVTRDL");
        Assert.That(ordered.Disordered.Count(d => d), Is.LessThan(ordered.Disordered.Length / 2));
    }

    [Test]
    public void Input_IsUpperCasedAndWhitespaceSkipped_AmbiguityCodesReadAsAlanine()
    {
        const string seq = "MKTAYIAKQRQISFVKSHFSRQLEE";
        var a = DisorderPredictor.PredictRonn(seq).Scores;
        Assert.That(DisorderPredictor.PredictRonn(seq.ToLowerInvariant().Insert(5, " \n")).Scores, Is.EqualTo(a));
        Assert.That(DisorderPredictor.PredictRonn(seq.Replace('A', 'X')).Scores, Is.EqualTo(DisorderPredictor.PredictRonn(seq).Scores));
        Assert.That(DisorderPredictor.PredictRonn("MKTAYIAKQRQISFVKSHFSRQLEB").Scores, Is.EqualTo(DisorderPredictor.PredictRonn("MKTAYIAKQRQISFVKSHFSRQLEA").Scores));
    }

    [Test]
    public void Guards()
    {
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictRonn(null!));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictRonn(new string('A', 19)));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictRonn("MKTAYIAKQRQISFVKSHFSZ"));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictRonn("MKTAYIAKQRQISFVKSHFS*"));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictRonn("MKTAYIAKQRQISFVKSHFS", 0f));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictRonn("MKTAYIAKQRQISFVKSHFS", 1f));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictRonn("MKTAYIAKQRQISFVKSHFS", float.NaN));
    }
}
