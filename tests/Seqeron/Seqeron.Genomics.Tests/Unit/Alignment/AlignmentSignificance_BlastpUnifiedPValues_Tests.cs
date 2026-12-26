using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP114i (F505 ff., R15-14h): <c>blastp -comp_based_stats &lt;n&gt;u</c> (unified p-values, <c>SetUnifiedP</c>) proven against NCBI BLAST+ 2.12.0 (<c>blastp -outfmt 5 -num_threads 1</c>,
/// <c>scripts/alignment/generate_blastp_unified_oracle.py</c>, every case run twice). The program adjusts the E-values of query k with the context of query k + 1; behind the last query of a run that is memory
/// outside the context array (valgrind: invalid read), so every case has 2 - 5 queries and the engine answers the queries before the last (<see cref="BlastpRun.RunDefined"/>) and marks the last one undefined.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class AlignmentSignificance_BlastpUnifiedPValues_Tests
{
    private const int Stride = 8;

    private const string Resource = "Seqeron.Genomics.Tests.TestData.Alignment.blastp_unified_oracle";

    private static readonly Lazy<BlastpOracleHarness> Data = new(() => BlastpOracleHarness.Load(Resource));

    private static readonly string[] Groups = ["unified_1u", "unified_2u", "unified_3u", "unified_options", "unified_filters", "unified_sw", "unified_subject", "unified_refusals"];

    private const int CorpusCases = 2560;

    [Test]
    public void Corpus_Has8Groups_320CasesEach_AndNoCaseWhereTheDefinedQueriesDiffer()
    {
        var corpus = Data.Value;
        Assert.That(corpus.Cases, Has.Count.EqualTo(CorpusCases));
        var groups = corpus.Cases.GroupBy(c => c.Group).ToDictionary(g => g.Key, g => g.Count());
        Assert.That(groups.Keys, Is.EquivalentTo(Groups));
        Assert.That(groups.Values, Is.All.EqualTo(320));
        Assert.That(corpus.Cases.Count(c => c.Determinism == "0"), Is.Zero, "the queries before the last are equal in the two runs of every case");
        Assert.That(corpus.Cases.Count(c => c.Queries.Length < 2 && c.Status == "ok"), Is.Zero, "every answered case has a last query that is not the oracle");
    }

    [TestCaseSource(nameof(Groups))]
    public void Group_StridedCases_AreEqualToBlastp(string group)
    {
        var (failures, _) = Data.Value.CompareAll(Data.Value.Sample(group, Stride));
        Assert.That(failures, Is.Empty, $"{group}: every {Stride}th case of the group and every refused case, all HSP rows of the defined queries at the printed precision");
    }

    [Test]
    [Explicit("All cases of the corpus: dotnet test --filter FullyQualifiedName~EveryCase_IsEqualToBlastp")]
    public void EveryCase_IsEqualToBlastp()
    {
        var (failures, counts) = Data.Value.CompareAll(Data.Value.Cases);
        Assert.That(failures, Is.Empty);
        TestContext.Out.WriteLine(string.Join(", ", counts.Select(x => $"{x.Key} {x.Value}")));
    }

    [Test]
    public void RefusedCases_AreRefusedByTheEngine()
    {
        var refused = Data.Value.Cases.Where(c => c.Status == "refused").ToList();
        Assert.That(refused, Is.Not.Empty);
        Assert.That(Data.Value.CompareAll(refused).Failures, Is.Empty);
    }

    // ---------------------------------------------------------------- the pieces

    [Test]
    public void CompositionPValue_FollowsTheMeasuredTable()
    {
        // below bin 35 every lambda has the p-value of the table entry 35, above the last bin it is 1, in between linear interpolation
        Assert.That(BlastUnifiedPValues.CompositionPValue(0.0), Is.EqualTo(BlastUnifiedPValues.CompositionPValue(BlastUnifiedPValues.MinLambda + (34 * 0.001))));
        Assert.That(BlastUnifiedPValues.CompositionPValue(1.0), Is.EqualTo(1.0));
        double a = BlastUnifiedPValues.CompositionPValue(0.2), b = BlastUnifiedPValues.CompositionPValue(0.2001), c = BlastUnifiedPValues.CompositionPValue(0.2002);
        Assert.That(a, Is.LessThan(b));
        Assert.That(b - a, Is.EqualTo(c - b).Within(1e-6), "linear inside a bin");
        Assert.That(BlastUnifiedPValues.CompositionPValue(0.267), Is.InRange(0.0, 1.0));
    }

    [Test]
    public void OverallPValue_IsTheProductTimesOneMinusItsLogarithm()
    {
        Assert.That(BlastUnifiedPValues.OverallPValue(0.5, 0.2), Is.EqualTo(0.1 * (1 - Math.Log(0.1))).Within(1e-15));
        Assert.That(BlastUnifiedPValues.OverallPValue(0.5, 0.0), Is.Zero);
        Assert.That(BlastUnifiedPValues.OverallPValue(1.0, 1.0), Is.EqualTo(1.0));
    }

    [TestCase("1u", 1, true)]
    [TestCase("1U", 1, true)]
    [TestCase("2u", 2, true)]
    [TestCase("Du", 2, true)]
    [TestCase("du", 2, true)]
    [TestCase("Tu", 2, true)]
    [TestCase("3U", 3, true)]
    [TestCase("2", 2, false)]
    [TestCase("1x", 1, false)]
    [TestCase("0u", 0, false)]
    [TestCase("Fu", 0, false)]
    [TestCase("4u", 0, false)]
    [TestCase("u", 0, false)]
    [TestCase("2 u", 2, false)]
    [TestCase("3uX", 3, true)]
    public void CompBasedStatsText_IsReadByItsFirstTwoCharacters(string text, int mode, bool unified) =>
        Assert.That(BlastpArguments.ParseCompBasedStats(text), Is.EqualTo((mode, unified)));

    [Test]
    public void Arguments_UnifiedPValues_NeedCompositionStatistics()
    {
        Assert.That(new BlastpArguments { CompBasedStatsText = "2u" }.ToOptions().UnifiedPValues, Is.True);
        Assert.That(new BlastpArguments { CompBasedStatsText = "0u" }.ToOptions().UnifiedPValues, Is.False);
        Assert.That(new BlastpArguments { CompBasedStats = 3, UnifiedPValues = true }.ToOptions().UnifiedPValues, Is.True);
        Assert.That(new BlastpArguments { CompBasedStats = 0, UnifiedPValues = true }.ToOptions().UnifiedPValues, Is.False);
        // composition-based statistics need gapped alignments: the program refuses the pair, so does the engine
        var queries = new[] { ("q1", Query), ("q2", Query[10..140]) };
        var subjects = new[] { ("s1", Query[20..150]) };
        Assert.Throws<ArgumentException>(() => BlastpRun.RunDefined(queries, subjects, false, new BlastpArguments { CompBasedStatsText = "2u", Ungapped = true }));
    }

    private const string Query = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAV";

    [Test]
    public void LastQueryOfARun_IsUndefined_AndTheOthersAreAnswered()
    {
        var queries = new[] { ("q1", Query), ("q2", Query[10..140]) };
        var subjects = new[] { ("s1", Query[20..150]) };
        var arguments = new BlastpArguments { CompBasedStatsText = "2u" };
        var run = BlastpRun.RunDefined(queries, subjects, false, arguments);
        Assert.That(run.Select(r => r.Undefined), Is.EqualTo(new[] { false, true }));
        Assert.That(run[0].Rows, Is.Not.Empty);
        Assert.That(run[1].Rows, Is.Empty);
        var e = Assert.Throws<NotSupportedException>(() => BlastpRun.Run(queries, subjects, false, arguments));
        Assert.That(e!.Message, Does.Contain("undefined behaviour"));
        // without unified p-values the same run is defined
        Assert.That(BlastpRun.Run(queries, subjects, false, new BlastpArguments { CompBasedStats = 2 }), Has.Count.EqualTo(2));
    }

    [Test]
    public void SingleQueryRun_WithoutAnyRedoneSubject_IsDefined()
    {
        // no subject reaches the composition adjustment, so the program never reads the context behind the array
        var run = BlastpRun.RunDefined([("q1", Query)], [("s1", "WWWWWWWWWWWWWWWWWWWW")], false, new BlastpArguments { CompBasedStatsText = "2u" });
        Assert.That(run.Single().Undefined, Is.False);
        Assert.That(run.Single().Rows, Is.Empty);
    }
}
