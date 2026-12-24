using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for splicing events from arbitrary exon structures and for the tests of differential splicing and isoform usage.
/// Unit: TRANS-SPLICE-001.
///
/// Strategies (docs/checklists/03_FUZZING.md): RB — overlapping, unsorted, repeated and single-base exons, random counts;
/// BE — null, no exon, one replicate, no reads, PSI of 0 and 1; MC — values outside their range. Every input has to give
/// well-formed results, or the documented exception.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class TranscriptomeSplicingTestFuzzTests
{
    private static void AssertPValue(double p, double adjusted)
    {
        Assert.That(p, Is.NaN.Or.InRange(0.0, 1.0));
        Assert.That(adjusted, double.IsNaN(p) ? Is.NaN : Is.InRange(p * (1 - 1e-12), 1));
    }

    [Test]
    public void Events_AnyExonStructure_AreWellFormed([Range(1, 60)] int seed)
    {
        var random = new Random(seed);
        int range = random.Next(10, 500);
        var isoforms = Enumerable.Range(0, random.Next(12)).Select(t =>
        {
            var exons = Enumerable.Range(0, random.Next(8)).Select(_ => (Start: random.Next(-20, range), Length: random.Next(range / 5)))
                .Select(e => (e.Start, e.Start + e.Length)).ToList();
            return new TranscriptIsoform("t" + t, "g" + random.Next(3), 0, exons.Count, random.Next(3) == 0 ? 0 : 1e6 * random.NextDouble(), true,
                random.Next(10) == 0 ? null! : exons) { Strand = "+-."[random.Next(3)], SequenceName = random.Next(8) == 0 ? "other" : "chr" };
        }).ToList();
        var expression = isoforms.ToDictionary(i => i.TranscriptId, i => i.Expression);

        foreach (var boundary in Enum.GetValues<SplicingBoundary>())
        {
            var events = FindAlternativeSplicingEvents(isoforms, boundary, random.Next(30)).ToList();
            Assert.That(events.Select(e => e.EventId), Is.Unique);
            foreach (var e in events)
            {
                Assert.That(e.Start, Is.LessThanOrEqualTo(e.End));
                Assert.That(e.Strand, Is.AnyOf('+', '-'));
                Assert.That((e.InclusionTranscripts.Count > 0, e.ExclusionTranscripts.Count > 0), Is.EqualTo((true, true)));
                Assert.That(e.InclusionTranscripts.Intersect(e.ExclusionTranscripts), Is.Empty);
                Assert.That(isoforms.Where(i => e.InclusionTranscripts.Contains(i.TranscriptId) || e.ExclusionTranscripts.Contains(i.TranscriptId)).Select(i => i.GeneId),
                    Is.All.EqualTo(e.GeneId));
                Assert.That(e.InclusionLevel, Is.NaN.Or.InRange(0.0, 1.0));
                Assert.That(CalculateEventPSI(e, expression).PSI, Is.EqualTo(e.InclusionLevel).Within(1e-12));
            }
        }
    }

    private static readonly double[] Special = [0, 1, 0.5, double.NaN];

    [Test]
    public void EmpiricalAndRankTests_AnyReplicates_GiveWellFormedResults([Range(1, 40)] int seed)
    {
        var random = new Random(seed);
        double Psi() => random.Next(4) == 0 ? Special[random.Next(4)] : random.NextDouble();
        double[] Values(int n, Func<double> value) => Enumerable.Range(0, n).Select(_ => value()).ToArray();
        var events = Enumerable.Range(0, random.Next(50)).Select(i =>
        {
            int n1 = random.Next(1, 12), n2 = random.Next(1, 12);
            return ("e" + i, (IReadOnlyList<double>)Values(n1, Psi), (IReadOnlyList<double>)Values(n1, Expression),
                (IReadOnlyList<double>)Values(n2, Psi), (IReadOnlyList<double>)Values(n2, Expression));
            double Expression() => random.Next(30) switch { 0 => 0, 1 => double.NaN, _ => 1000 * random.NextDouble() };
        }).ToList();
        double minimum = random.NextDouble() * 0.3;

        foreach (var (r, e) in TestDifferentialSplicing(events, minimum, random.Next(1, 200)).Zip(events))
        {
            AssertPValue(r.PValue, r.AdjustedPValue);
            Assert.That(r.PValue, Is.NaN.Or.EqualTo(1).Or.LessThanOrEqualTo(0.5));
            Assert.That(double.IsNaN(r.DeltaPSI), Is.EqualTo(e.Item2.Concat(e.Item4).Any(double.IsNaN)));
            if (Math.Abs(r.DeltaPSI) < minimum)
                Assert.That(r.PValue, Is.NaN.Or.EqualTo(1));
        }

        double missing = random.NextDouble();
        foreach (var (r, e) in TestDifferentialSplicingByRank(events.Select(e => (e.Item1, e.Item2, e.Item4)), false, random.Next(2) == 0, missing).Zip(events))
        {
            AssertPValue(r.PValue, r.AdjustedPValue);
            bool isTestable = new[] { e.Item2, e.Item4 }.All(psi => psi.Any(p => !double.IsNaN(p)) && psi.Count(double.IsNaN) / (double)psi.Count <= missing);
            Assert.That(double.IsNaN(r.PValue), Is.Not.EqualTo(isTestable));
            Assert.That(r.DeltaPSI, Is.NaN.Or.InRange(-1.0, 1.0));
        }

        foreach (var r in TestDifferentialSplicingByRank(events.Select(e => (e.Item1, e.Item2, (IReadOnlyList<double>)Values(e.Item2.Count, Psi))), paired: true, maximumMissingFraction: 1))
            AssertPValue(r.PValue, r.AdjustedPValue);
    }

    [Test]
    public void LikelihoodRatioTest_AnyCounts_GivesWellFormedResults([Range(1, 10)] int seed, [Values] bool paired)
    {
        var random = new Random(seed);
        var events = Enumerable.Range(0, 3).Select(i =>
        {
            int n1 = random.Next(1, 5), n2 = paired ? n1 : random.Next(1, 5), scale = (int)Math.Pow(10, random.Next(1, 7));
            int[] Counts(int n) => Enumerable.Range(0, n).Select(_ => random.Next(3) == 0 ? 0 : random.Next(scale)).ToArray();
            return new SplicingReadCounts("e" + i, Counts(n1), Counts(n1), Counts(n2), Counts(n2), 0.01 + 300 * random.NextDouble(), 0.01 + 300 * random.NextDouble());
        }).ToList();

        var results = TestDifferentialSplicingByLikelihoodRatio(events, random.Next(2) * random.NextDouble() * 0.9, paired);

        foreach (var (r, e) in results.Zip(events))
        {
            bool hasReads = e.Inclusion1.Concat(e.Skipping1).Any(c => c > 0) && e.Inclusion2.Concat(e.Skipping2).Any(c => c > 0);
            Assert.That(double.IsNaN(r.PValue), Is.Not.EqualTo(hasReads));
            AssertPValue(r.PValue, r.AdjustedPValue);
            if (!hasReads)
                continue;
            Assert.That(r.LikelihoodRatio, Is.GreaterThanOrEqualTo(0));
            Assert.That((r.PSI1, r.PSI2), Is.EqualTo((Math.Clamp(r.PSI1, 0, 1), Math.Clamp(r.PSI2, 0, 1))));
            Assert.That(r.StandardDeviation1, Is.InRange(0, 25));
            Assert.That(r.StandardDeviation2, Is.InRange(0, 25));
            Assert.That(r.Correlation, Is.NaN.Or.InRange(-1.0, 1.0));
        }
    }

    [Test]
    public void IsoformUsage_AnyExpression_GivesWellFormedResults([Range(1, 30)] int seed)
    {
        var random = new Random(seed);
        int n1 = random.Next(1, 5), n2 = random.Next(1, 5);
        double[] Expression(int n) => Enumerable.Range(0, n).Select(_ => random.Next(8) == 0 ? 0 : 100 * random.NextDouble()).ToArray();
        var isoforms = Enumerable.Range(0, random.Next(60)).Select(i => (
            Isoform: new TranscriptIsoform("t" + i, "g" + random.Next(15), 1, 1, 100 * random.NextDouble(), true, [(1, 2)]),
            Expression1: (IReadOnlyList<double>)Expression(n1), Expression2: (IReadOnlyList<double>)Expression(n2))).ToList();
        double threshold = random.NextDouble() * 0.5;

        foreach (var s in TestIsoformSwitching(isoforms, threshold, random.Next(1, 100)))
        {
            Assert.That(s.DecreasedTranscript, Is.Not.EqualTo(s.IncreasedTranscript));
            Assert.That(s.DecreasedUsageChange, Is.InRange(-1, -threshold));
            Assert.That(s.IncreasedUsageChange, Is.InRange(threshold, 1));
            AssertPValue(s.DecreasedPValue, s.DecreasedAdjustedPValue);
            AssertPValue(s.IncreasedPValue, s.IncreasedAdjustedPValue);
        }

        foreach (var (gene, dominant, share) in FindDominantIsoforms(isoforms.Select(i => i.Isoform)))
        {
            double[] all = isoforms.Where(i => i.Isoform.GeneId == gene).Select(i => i.Isoform.Expression).ToArray();
            Assert.That(dominant.Expression, Is.EqualTo(all.Max()));
            Assert.That(share, Is.EqualTo(all.Max() / all.Sum()).Within(1e-12));
        }
    }

    [Test]
    public void SplicingTests_InvalidInput_Throws()
    {
        double[] psi = [0.5], one = [1.0];
        Assert.That(FindAlternativeSplicingEvents(null!), Is.Empty);
        Assert.That(TestDifferentialSplicing([]), Is.Empty);
        Assert.That(TestDifferentialSplicingByRank([]), Is.Empty);
        Assert.That(TestDifferentialSplicingByLikelihoodRatio([]), Is.Empty);
        Assert.That(TestIsoformSwitching([]), Is.Empty);
        Assert.That(() => FindAlternativeSplicingEvents([], boundaryTolerance: -1).ToList(), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => TestDifferentialSplicing([("e", psi, one, psi, [])]), Throws.ArgumentException);
        Assert.That(() => TestDifferentialSplicing([], window: 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => TestDifferentialSplicing([], double.NaN), Throws.TypeOf<ArgumentOutOfRangeException>());
        foreach (double bad in new[] { -0.1, 1.1, double.PositiveInfinity })
        {
            Assert.That(() => TestDifferentialSplicing([("e", [bad], one, psi, one)]), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => TestDifferentialSplicingByRank([("e", [bad], psi)]), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => TestDifferentialSplicingByRank([], maximumMissingFraction: bad), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => TestDifferentialSplicingByLikelihoodRatio([], bad), Throws.TypeOf<ArgumentOutOfRangeException>());
        }

        Assert.That(() => TestDifferentialSplicingByRank([("e", [0.1, 0.2], psi)], paired: true), Throws.ArgumentException);
        Assert.That(() => TestDifferentialSplicingByLikelihoodRatio([new("e", [1], [1], [], [])]), Throws.ArgumentException);
        Assert.That(() => TestDifferentialSplicingByLikelihoodRatio([new("e", [-1], [1], [1], [1])]), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => TestDifferentialSplicingByLikelihoodRatio([new("e", [1], [1], [1], [1], 0)]), Throws.TypeOf<ArgumentOutOfRangeException>());
        var isoform = new TranscriptIsoform("t", "g", 1, 1, 1, true, [(1, 2)]);
        Assert.That(() => TestIsoformSwitching([(isoform, [], one)]), Throws.ArgumentException);
        Assert.That(() => TestIsoformSwitching([(isoform, [-1.0], one)]), Throws.TypeOf<ArgumentOutOfRangeException>());
    }
}
