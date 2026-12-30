// DISORDER-PRED-001 — FoldIndex / Uversky charge-hydropathy disorder predictor (audit R5-A6)
// Evidence: docs/Evidence/DISORDER-PRED-001-Evidence.md (section FoldIndex); TestSpec: tests/TestSpecs/DISORDER-PRED-001.md
// Source: Uversky, Gillespie & Fink 2000 Proteins 41:415; Prilusky et al. 2005 Bioinformatics 21:3435; Sherlocc 1.0 sherlocc.pl (commit b3b4d15) FoldIndex block.
// Locked values: TestData/Disorder/foldindex_sherlocc_oracle.tsv = the unmodified FoldIndex block (sherlocc.pl l. 687-744) run with perl 5.38 on
// 9 gap-free sequences x windows 51 / 21 / 20 / 5 / 1 (tools/review/oracles/B15/foldindex/gen_foldindex_oracle.py).

using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_FoldIndex_Tests
{
    private static IEnumerable<string[]> Rows()
    {
        var asm = typeof(DisorderPredictor_FoldIndex_Tests).Assembly;
        string resource = asm.GetManifestResourceNames().Single(n => n.EndsWith("foldindex_sherlocc_oracle.tsv", StringComparison.Ordinal));
        using var s = new StreamReader(asm.GetManifestResourceStream(resource)!);
        for (string? line = s.ReadLine(); line != null; line = s.ReadLine())
            if (line.Length > 0 && line[0] != '#') yield return line.Split('\t');
    }

    private static IEnumerable<string> Cases() => Rows().Select(r => $"{r[0]}:{r[1]}");

    private static string[] Row(string key) => Rows().First(r => $"{r[0]}:{r[1]}" == key);

    [TestCaseSource(nameof(Cases))]
    public void SherloccRounding_ReproducesTheFoldIndexBlockOfSherloccPl(string key)
    {
        var row = Row(key);
        var expected = row[3].Split(',');
        var result = DisorderPredictor.PredictFoldIndex(row[2], int.Parse(row[1]), sherloccRounding: true);
        Assert.That(result.Scores, Has.Length.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
        {
            if (expected[i] == "na") Assert.That(double.IsNaN(result.Scores[i]), Is.True, $"{key}[{i}] na");
            else Assert.That(result.Scores[i], Is.EqualTo(double.Parse(expected[i], CultureInfo.InvariantCulture)).Within(1e-12), $"{key}[{i}]");
        }
    }

    [TestCaseSource(nameof(Cases))]
    public void Unrounded_StaysWithinTheSherloccRoundingOfTheOracle(string key)
    {
        // Sherlocc rounds the hydropathy table, both window means and the value to 3 decimals: the bound is 2.785 x 0.0005 + 0.0005 + 0.0005 + rounding of the sums
        var row = Row(key);
        var expected = row[3].Split(',');
        var result = DisorderPredictor.PredictFoldIndex(row[2], int.Parse(row[1]));
        for (int i = 0; i < expected.Length; i++)
        {
            if (expected[i] == "na") { Assert.That(double.IsNaN(result.Scores[i]), Is.True); continue; }
            Assert.That(result.Scores[i], Is.EqualTo(double.Parse(expected[i], CultureInfo.InvariantCulture)).Within(0.0035), $"{key}[{i}]");
        }
    }

    [Test]
    public void Oracle_CoversUnfoldedAndFoldedWindows()
    {
        var all = Rows().Where(r => r[1] == "51").SelectMany(r => r[3].Split(',')).Where(v => v != "na").Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();
        Assert.That(all.Count(v => v < 0), Is.GreaterThan(50));
        Assert.That(all.Count(v => v > 0), Is.GreaterThan(50));
    }

    [Test]
    public void ClosedForm_PolyGlutamate_IsUnfolded()
    {
        // 60 x E: <H> = 0.1111, |<R>| = 1  ->  2.785 x 0.1111 - 1 - 1.151 = -1.8422 (Uversky plot: far below the boundary)
        var r = DisorderPredictor.PredictFoldIndex(new string('E', 60), 51);
        Assert.That(r.Scores[25], Is.EqualTo(2.785 * (1.0 / 9.0) - 1.0 - 1.151).Within(1e-12));
        Assert.That(r.Unfolded, Is.EqualTo(new[] { new DisorderPredictor.DomainInterval(25, 35) }));
    }

    [Test]
    public void ClosedForm_PolyIsoleucine_IsFolded()
    {
        var r = DisorderPredictor.PredictFoldIndex(new string('I', 60), 51);
        Assert.That(r.Scores[30], Is.EqualTo(2.785 - 1.151).Within(1e-12));
        Assert.That(r.Unfolded, Is.Empty);
    }

    [Test]
    public void Window_PlacementAndEdges()
    {
        var odd = DisorderPredictor.PredictFoldIndex("MKVLDEKRAAGGPSWQ", 5);
        Assert.That(odd.Scores.Take(2).All(double.IsNaN) && odd.Scores.Skip(14).All(double.IsNaN), Is.True);
        Assert.That(odd.Scores.Skip(2).Take(12).All(double.IsFinite), Is.True);
        var even = DisorderPredictor.PredictFoldIndex("MKVLDEKRAAGGPSWQ", 4);   // right = 1, left = 2 (Sherlocc: left larger)
        Assert.That(even.Scores.Take(2).All(double.IsNaN) && double.IsFinite(even.Scores[2]) && double.IsFinite(even.Scores[14]) && double.IsNaN(even.Scores[15]), Is.True);
        Assert.That(DisorderPredictor.PredictFoldIndex("MKV", 51).Scores.All(double.IsNaN), Is.True);
    }

    [Test]
    public void MinimumUnfoldedLength_FiltersShortRuns()
    {
        string seq = new string('E', 30) + new string('I', 40) + new string('K', 30);
        var all = DisorderPredictor.PredictFoldIndex(seq, 11);
        var conservative = DisorderPredictor.PredictFoldIndex(seq, 11, minimumUnfoldedLength: 26);
        Assert.That(all.Unfolded, Has.Count.EqualTo(2));
        Assert.That(conservative.Unfolded.All(d => d.End - d.Start >= 26), Is.True);
        Assert.That(conservative.Unfolded.Count, Is.LessThanOrEqualTo(all.Unfolded.Count));
    }

    [Test]
    public void CaseInsensitive_AndGuards()
    {
        Assert.That(DisorderPredictor.PredictFoldIndex("mkvldekraaggpswq", 5).Scores, Is.EqualTo(DisorderPredictor.PredictFoldIndex("MKVLDEKRAAGGPSWQ", 5).Scores));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictFoldIndex("MKVLXD", 3));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictFoldIndex("", 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictFoldIndex("MKV", 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictFoldIndex("MKV", 3, minimumUnfoldedLength: 0));
    }
}
