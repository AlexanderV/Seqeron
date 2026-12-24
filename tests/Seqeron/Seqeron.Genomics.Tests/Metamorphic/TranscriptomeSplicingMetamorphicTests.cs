using Seqeron.Genomics.Tests.TestData.Transcriptome;
using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic tests for splicing events, the four differential tests and isoform switches. Unit: TRANS-SPLICE-001.
///
/// Relations, from the definitions:
///   • MIRROR: a gene seen on the other strand (coordinates turned around, strand changed) has the same events. Only the form of
///             two alternative exons whose PSI is reported follows the coordinates.
///   • STRAND: the same exons on the other strand exchange 5' with 3' sites and first with last exons.
///   • SWAP:   exchanging the conditions negates ΔPSI and keeps the p-value.
///   • FORMS:  exchanging inclusion and skipping gives 1 − PSI and keeps the p-value.
///   • SCALE:  expression has no unit; the lengths of the two forms matter by their ratio.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class TranscriptomeSplicingMetamorphicTests
{
    private const int Length = 10_000;

    #region Events — MIRROR, STRAND

    private static char Other(char strand) => strand == '+' ? '-' : '+';

    private static readonly SplicingEventType[] TwoExonTypes =
        [SplicingEventType.MutuallyExclusiveExons, SplicingEventType.AlternativeFirstExon, SplicingEventType.AlternativeLastExon];

    [Test]
    public void Events_GeneTurnedAround_AreTheSame([Range(1, 30)] int seed, [Values('+', '-')] char strand)
    {
        var isoforms = SyntheticIsoforms.Gene(new Random(seed), strand);
        var turned = isoforms.Select(i => i with
        {
            Strand = Other(strand), Exons = i.Exons.Select(e => (Length - e.End, Length - e.Start)).ToList()
        });

        foreach (var boundary in Enum.GetValues<SplicingBoundary>())
        {
            var expected = FindAlternativeSplicingEvents(isoforms, boundary, 70).Select(e => TwoExonTypes.Contains(e.Type)
                ? $"{e.Type} {Pair(e)}"
                : $"{e.Type} {e.Start}-{e.End} {Names(e.InclusionTranscripts)}|{Names(e.ExclusionTranscripts)}");
            var actual = FindAlternativeSplicingEvents(turned, boundary, 70).Select(e => TwoExonTypes.Contains(e.Type)
                ? $"{e.Type} {Pair(e)}"
                : $"{e.Type} {Length - e.End}-{Length - e.Start} {Names(e.InclusionTranscripts)}|{Names(e.ExclusionTranscripts)}");

            Assert.That(actual, Is.EquivalentTo(expected), $"{boundary}");
        }

        // A transcript in both forms counts as inclusion at variable boundaries, so then only their union is comparable.
        static string Pair(AlternativeSplicingEvent e) => Names(e.InclusionTranscripts.Concat(e.ExclusionTranscripts));
        static string Names(IEnumerable<string> transcripts) => string.Join(',', transcripts.Order());
    }

    [Test]
    public void Events_SameExonsOnTheOtherStrand_ExchangeTheEnds([Range(1, 30)] int seed)
    {
        var isoforms = SyntheticIsoforms.Gene(new Random(seed), '+');

        var forward = FindAlternativeSplicingEvents(isoforms).Select(e => (e.Type switch
        {
            SplicingEventType.AlternativeFivePrimeSS => SplicingEventType.AlternativeThreePrimeSS,
            SplicingEventType.AlternativeThreePrimeSS => SplicingEventType.AlternativeFivePrimeSS,
            SplicingEventType.AlternativeFirstExon => SplicingEventType.AlternativeLastExon,
            SplicingEventType.AlternativeLastExon => SplicingEventType.AlternativeFirstExon,
            var type => type
        }, e.Start, e.End, e.InclusionLevel));
        var reverse = FindAlternativeSplicingEvents(isoforms.Select(i => i with { Strand = '-' })).Select(e => (e.Type, e.Start, e.End, e.InclusionLevel));

        Assert.That(reverse, Is.EquivalentTo(forward));
    }

    /// <summary>Genes do not interact, and the expression only sets the PSI.</summary>
    [Test]
    public void Events_AnotherGeneOrUnitOfExpression_ChangesNothing([Range(1, 10)] int seed)
    {
        var first = SyntheticIsoforms.Gene(new Random(seed), '+');
        var second = SyntheticIsoforms.Gene(new Random(100 + seed), '-').Select(i => i with { GeneId = "H", TranscriptId = "h" + i.TranscriptId }).ToList();

        var together = Describe(FindAlternativeSplicingEvents(first.Concat(second).Select(i => i with { Expression = 8 * i.Expression })));

        Assert.That(together, Is.EqualTo(Describe(FindAlternativeSplicingEvents(first)).Concat(Describe(FindAlternativeSplicingEvents(second)))));

        static List<string> Describe(IEnumerable<AlternativeSplicingEvent> events) => events.Select(e => $"{e.EventId} {e.InclusionLevel:F10}").ToList();
    }

    #endregion

    #region Empirical and rank tests — SWAP, FORMS, SCALE

    [Test]
    public void EmpiricalTest_SwappedConditionsFormsAndUnits_KeepThePValues([Range(1, 8)] int seed, [Values(1000, 21)] int window)
    {
        var events = SyntheticIsoforms.Events(new Random(seed), 100, 3, 3);
        var expected = TestDifferentialSplicing(events, 0.05, window);

        AssertSame(TestDifferentialSplicing(events.Select(e => (e.EventId, e.Psi2, e.Expression2, e.Psi1, e.Expression1)), 0.05, window), -1);
        AssertSame(TestDifferentialSplicing(events.Select(e => (e.EventId, Complement(e.Psi1), e.Expression1, Complement(e.Psi2), e.Expression2)), 0.05, window), -1);
        AssertSame(TestDifferentialSplicing(events.Select(e => (e.EventId, e.Psi1, Scaled(e.Expression1), e.Psi2, Scaled(e.Expression2))), 0.05, window), 1);

        void AssertSame(IReadOnlyList<DifferentialSplicingResult> actual, int sign)
        {
            Assert.That(actual.Select(r => sign * r.DeltaPSI), Is.EqualTo(expected.Select(r => r.DeltaPSI)).Within(1e-12));
            Assert.That(actual.Select(r => r.PValue), Is.EqualTo(expected.Select(r => r.PValue)).Within(1e-12));
            Assert.That(actual.Select(r => r.AdjustedPValue), Is.EqualTo(expected.Select(r => r.AdjustedPValue)).Within(1e-12));
        }

        // A power of two, so that log10 differences of the replicates keep their order.
        static IReadOnlyList<double> Scaled(IReadOnlyList<double> expression) => expression.Select(e => 1024 * e).ToArray();
    }

    private static IReadOnlyList<double> Complement(IReadOnlyList<double> psi) => psi.Select(p => 1 - p).ToArray();

    [Test]
    public void RankTest_SwappedConditionsAndForms_KeepThePValues([Range(1, 5)] int seed, [Values] bool paired, [Values(4, 12)] int replicates)
    {
        var events = SyntheticIsoforms.Events(new Random(seed), 30, replicates, replicates).ConvertAll(e => (e.EventId, e.Psi1, e.Psi2));
        var expected = TestDifferentialSplicingByRank(events, paired);

        foreach (var changed in new[]
        {
            events.Select(e => (e.EventId, e.Psi2, e.Psi1)),
            events.Select(e => (e.EventId, Complement(e.Psi1), Complement(e.Psi2)))
        })
        {
            var actual = TestDifferentialSplicingByRank(changed, paired);
            Assert.That(actual.Select(r => -r.DeltaPSI), Is.EqualTo(expected.Select(r => r.DeltaPSI)).Within(1e-12));
            Assert.That(actual.Select(r => r.PValue), Is.EqualTo(expected.Select(r => r.PValue)).Within(1e-9));
        }
    }

    /// <summary>The Mann-Whitney test uses the ranks only, so any increasing function of PSI gives the same p-values.</summary>
    [Test]
    public void RankTest_IncreasingFunctionOfPsi_KeepsThePValues([Range(1, 5)] int seed)
    {
        var events = SyntheticIsoforms.Events(new Random(seed), 30, 5, 6).ConvertAll(e => (e.EventId, e.Psi1, e.Psi2));

        var actual = TestDifferentialSplicingByRank(events.Select(e => (e.EventId, Square(e.Psi1), Square(e.Psi2))));

        Assert.That(actual.Select(r => r.PValue), Is.EqualTo(TestDifferentialSplicingByRank(events).Select(r => r.PValue)).Within(1e-12));

        static IReadOnlyList<double> Square(IReadOnlyList<double> psi) => psi.Select(p => p * p).ToArray();
    }

    #endregion

    #region Likelihood-ratio test — SWAP, FORMS, SCALE, ORDER

    [Test]
    public void LikelihoodRatioTest_SwappedConditionsFormsLengthsAndReplicates_KeepTheStatistic([Range(1, 6)] int seed, [Values] bool paired)
    {
        var random = new Random(seed);
        double psi1 = 0.1 + 0.8 * random.NextDouble(), psi2 = 0.1 + 0.8 * random.NextDouble();
        int[] Counts(double share) => Enumerable.Range(0, 3).Select(_ => 1 + (int)(share * random.Next(20, 200))).ToArray();
        var e = new SplicingReadCounts("e", Counts(psi1), Counts(1 - psi1), Counts(psi2), Counts(1 - psi2), 150, 50);
        var expected = Test(e);

        AssertSame(Test(e with { Inclusion1 = e.Inclusion2, Skipping1 = e.Skipping2, Inclusion2 = e.Inclusion1, Skipping2 = e.Skipping1 }), expected.PSI2, expected.PSI1);
        AssertSame(Test(new SplicingReadCounts("e", e.Skipping1, e.Inclusion1, e.Skipping2, e.Inclusion2, 50, 150)), 1 - expected.PSI1, 1 - expected.PSI2);
        AssertSame(Test(e with { InclusionLength = 3, SkippingLength = 1 }), expected.PSI1, expected.PSI2);
        AssertSame(Test(new SplicingReadCounts("e", Turned(e.Inclusion1), Turned(e.Skipping1), Turned(e.Inclusion2), Turned(e.Skipping2), 150, 50)), expected.PSI1, expected.PSI2);

        SplicingLikelihoodRatioResult Test(SplicingReadCounts counts) => TestDifferentialSplicingByLikelihoodRatio([counts], paired: paired).Single();

        void AssertSame(SplicingLikelihoodRatioResult actual, double p1, double p2)
        {
            const double tolerance = 2e-3; // two numerical maxima
            Assert.That(actual.LikelihoodRatio, Is.EqualTo(expected.LikelihoodRatio).Within(tolerance));
            Assert.That(actual.PValue, Is.EqualTo(expected.PValue).Within(tolerance));
            Assert.That(actual.PSI1, Is.EqualTo(p1).Within(tolerance));
            Assert.That(actual.PSI2, Is.EqualTo(p2).Within(tolerance));
        }

        static IReadOnlyList<int> Turned(IReadOnlyList<int> counts) => counts.Reverse().ToArray();
    }

    #endregion

    #region Isoform switches — SWAP, SCALE

    [Test]
    public void IsoformSwitches_SwappedConditions_ExchangeTheIsoforms([Range(1, 8)] int seed)
    {
        var random = new Random(seed);
        var isoforms = Enumerable.Range(0, 60).Select(i => (
            Isoform: SyntheticIsoforms.Isoform("t" + i, 0, '+', [(1, 10)], "g" + i / 3),
            Expression1: Expression(), Expression2: Expression())).ToList();
        IReadOnlyList<double> Expression() => Enumerable.Range(0, 3).Select(_ => 1 + 100 * random.NextDouble()).ToArray();

        var expected = TestIsoformSwitching(isoforms, 0.1);
        var swapped = TestIsoformSwitching(isoforms.Select(i => (i.Isoform, i.Expression2, i.Expression1)), 0.1);

        Assert.That(expected, Is.Not.Empty);
        Assert.That(swapped.Select(s => (s.IncreasedTranscript, s.DecreasedTranscript)), Is.EqualTo(expected.Select(s => (s.DecreasedTranscript, s.IncreasedTranscript))));
        Assert.That(swapped.Select(s => s.IncreasedPValue), Is.EqualTo(expected.Select(s => s.DecreasedPValue)).Within(1e-12));

        // DetectIsoformSwitching sees fractions, so the depth of a condition does not matter.
        var means = isoforms.ConvertAll(i => (i.Isoform, i.Expression1.Average(), i.Expression2.Average()));
        var deeper = means.ConvertAll(i => (i.Isoform, i.Item2, 5 * i.Item3));
        Assert.That(DetectIsoformSwitching(deeper, 0.1).Select(s => (s.GeneId, s.TranscriptId1, s.TranscriptId2)),
            Is.EqualTo(DetectIsoformSwitching(means, 0.1).Select(s => (s.GeneId, s.TranscriptId1, s.TranscriptId2))));
    }

    #endregion
}
