// TRANS-SPLICE-001 — likelihood-ratio test on read counts (hierarchical model of Shen et al. 2014, PNAS 111:E5593).
// Reference values: an independent scipy implementation of the published model (tools/review/oracles/B19/splice_lrt_oracle.py)
// and, for means and standard deviations, lme4::glmer with an offset (splice_lrt_oracle.R). The rMATS program was not used.

using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class TranscriptomeAnalyzer_SplicingLikelihoodRatio_Tests
{
    private static readonly SplicingReadCounts Clear = new("clear",
        [15, 17, 28, 17, 17, 25], [20, 21, 26, 17, 18, 20], [8, 10, 6, 5, 7, 6], [34, 28, 33, 29, 36, 30], 207, 296);

    private static readonly SplicingReadCounts Variable = new("variable",
        [29, 18, 17, 26, 13, 30], [22, 10, 15, 27, 22, 11], [4, 7, 5, 17, 12, 6], [34, 36, 37, 29, 35, 36], 220, 177);

    private static readonly SplicingReadCounts Unchanged = new("unchanged",
        [24, 22, 30, 25], [7, 22, 6, 12], [19, 16, 34, 32], [17, 28, 13, 12], 199, 221);

    private static readonly SplicingReadCounts Unequal = new("unequal",
        [122, 124, 123], [25, 27, 32], [77, 44, 93], [64, 97, 67], 297, 80);

    private static SplicingLikelihoodRatioResult Test(SplicingReadCounts counts, double threshold, bool paired = false) =>
        TestDifferentialSplicingByLikelihoodRatio([counts], threshold, paired).Single();

    private static IEnumerable<TestCaseData> UnpairedCases()
    {
        // threshold, PSI1, SD1, PSI2, SD2 (lme4), likelihood ratio, p (scipy)
        yield return new TestCaseData(Clear, 0.05, 0.582426666, 0.0, 0.240176194, 0.0, 17.500843704, 2.87180214e-05);
        yield return new TestCaseData(Variable, 0.0, 0.502478085, 0.328922516, 0.154841361, 0.447610700, 13.443370861, 2.45873442e-04);
        yield return new TestCaseData(Unchanged, 0.0, 0.723010766, 0.506570801, 0.617711997, 0.572786296, 1.057602033, 0.303762743);
        yield return new TestCaseData(Unequal, 0.1, 0.541969597, 0.0, 0.197882949, 0.466662349, 5.553598267, 0.018442735);
    }

    [TestCaseSource(nameof(UnpairedCases))]
    public void Unpaired_EqualsIndependentImplementations(
        SplicingReadCounts counts, double threshold, double psi1, double sd1, double psi2, double sd2, double ratio, double p)
    {
        var result = Test(counts, threshold);
        Assert.Multiple(() =>
        {
            Assert.That(result.PSI1, Is.EqualTo(psi1).Within(1e-6));
            Assert.That(result.PSI2, Is.EqualTo(psi2).Within(1e-6));
            Assert.That(result.DeltaPSI, Is.EqualTo(psi2 - psi1).Within(1e-6));
            Assert.That(result.StandardDeviation1, Is.EqualTo(sd1).Within(1e-5));
            Assert.That(result.StandardDeviation2, Is.EqualTo(sd2).Within(1e-5));
            Assert.That(result.LikelihoodRatio, Is.EqualTo(ratio).Within(1e-5));
            Assert.That(result.PValue, Is.EqualTo(p).Within(1e-5 * p));
            Assert.That(result.Correlation, Is.NaN);
        });
    }

    private static IEnumerable<TestCaseData> PairedCases()
    {
        yield return new TestCaseData(Clear, 0.05, 0.582426633, 0.240176225, 14.183983626, 1.65775596e-04);
        yield return new TestCaseData(Variable, 0.0, 0.505439953, 0.154576633, 9.386003308, 2.18648357e-03);
        yield return new TestCaseData(Unchanged, 0.0, 0.721026014, 0.618646134, 2.786675706, 0.0950512232);
        yield return new TestCaseData(Unequal, 0.1, 0.542131355, 0.197855529, 4.917956685, 0.0265789342);
    }

    [TestCaseSource(nameof(PairedCases))]
    public void Paired_EqualsIndependentImplementation(
        SplicingReadCounts counts, double threshold, double psi1, double psi2, double ratio, double p)
    {
        var result = Test(counts, threshold, paired: true);
        Assert.Multiple(() =>
        {
            Assert.That(result.PSI1, Is.EqualTo(psi1).Within(1e-6));
            Assert.That(result.PSI2, Is.EqualTo(psi2).Within(1e-6));
            Assert.That(result.LikelihoodRatio, Is.EqualTo(ratio).Within(1e-5));
            Assert.That(result.PValue, Is.EqualTo(p).Within(1e-5 * p));
        });
    }

    [Test]
    public void Paired_ParallelShift_GainsPower()
    {
        // Every pair shifts by about 0.5 logits while the pairs differ by up to 3 logits.
        var counts = new SplicingReadCounts("e", [20, 80, 140, 180, 50], [180, 120, 60, 20, 150], [32, 104, 160, 187, 71], [168, 96, 40, 13, 129]);
        var paired = Test(counts, 0, paired: true);
        Assert.That(paired.Correlation, Is.GreaterThan(0.99));
        Assert.That(paired.PValue, Is.LessThan(0.01));
        Assert.That(Test(counts, 0).PValue, Is.GreaterThan(0.3));
    }

    [Test]
    public void OneReplicate_IsTheBinomialLikelihoodRatio()
    {
        // 5 of 20 against 14 of 20 inclusion reads, lengths 2 and 1: PSI = f/(2 - f) of the read fractions 0.25 and 0.7.
        var result = Test(new SplicingReadCounts("e", [5], [15], [14], [6], 2, 1), 0);
        static double L(int i, int s, double p) => i * Math.Log(p) + s * Math.Log(1 - p);
        double expected = 2 * (L(5, 15, 0.25) + L(14, 6, 0.7) - L(19, 21, 19 / 40.0));
        Assert.Multiple(() =>
        {
            Assert.That(result.PSI1, Is.EqualTo(0.25 / 1.75).Within(1e-7));
            Assert.That(result.PSI2, Is.EqualTo(0.7 / 1.3).Within(1e-7));
            Assert.That(result.LikelihoodRatio, Is.EqualTo(expected).Within(1e-9));
            Assert.That((result.StandardDeviation1, result.StandardDeviation2), Is.EqualTo((0.0, 0.0)));
        });
    }

    [Test]
    public void Threshold_DifferenceWithinIt_HasPValueOne()
    {
        double[] p = new[] { 0, 0.05, 0.1, 0.2, 0.3, 0.35 }.Select(c => Test(Clear, c).PValue).ToArray();
        Assert.That(p, Is.Ordered.Ascending); // observed difference 0.342
        Assert.That(p[^2], Is.LessThan(1));
        Assert.That(p[^1], Is.EqualTo(1));
        Assert.That(Test(Clear, 0.35).LikelihoodRatio, Is.Zero);
    }

    [TestCase(false)]
    [TestCase(true)]
    public void SwappedConditionsAndForms_GiveTheSamePValue(bool paired)
    {
        var e = Unequal;
        double p = Test(e, 0.05, paired).PValue;
        var conditions = Test(new("e", e.Inclusion2, e.Skipping2, e.Inclusion1, e.Skipping1, e.InclusionLength, e.SkippingLength), 0.05, paired);
        var forms = Test(new("e", e.Skipping1, e.Inclusion1, e.Skipping2, e.Inclusion2, e.SkippingLength, e.InclusionLength), 0.05, paired);
        Assert.That(conditions.PValue, Is.EqualTo(p).Within(1e-5 * p));
        Assert.That(forms.PValue, Is.EqualTo(p).Within(1e-5 * p));
    }

    [Test]
    public void ReplicatesWithoutReads_CarryNoInformation()
    {
        var padded = Unequal with
        {
            Inclusion1 = [.. Unequal.Inclusion1, 0],
            Skipping1 = [.. Unequal.Skipping1, 0],
        };
        Assert.That(Test(padded, 0.1).PValue, Is.EqualTo(Test(Unequal, 0.1).PValue).Within(1e-12));

        var results = TestDifferentialSplicingByLikelihoodRatio([new("none", [0, 0], [0, 0], [5, 6], [4, 3]), Unequal], 0.1);
        Assert.That(results[0].PValue, Is.NaN);
        Assert.That(results[0].AdjustedPValue, Is.NaN);
        Assert.That(results[1].AdjustedPValue, Is.EqualTo(results[1].PValue));
    }

    [Test]
    public void ExtremeCounts_StayFinite()
    {
        SplicingReadCounts[] events =
        [
            new("all or nothing", [0, 0, 0], [20, 30, 25], [30, 40, 10], [0, 0, 0]),
            new("opposite replicates", [100, 0], [0, 100], [50, 50], [50, 50]),
            new("deep", [900000, 910000], [100000, 99000], [500000, 510000], [500000, 490000]),
        ];
        foreach (bool paired in new[] { false, true })
        {
            var results = TestDifferentialSplicingByLikelihoodRatio(events, 0, paired);
            Assert.That(results.Select(r => r.PValue), Is.All.InRange(0, 1));
            Assert.That(results.SelectMany(r => new[] { r.PSI1, r.PSI2 }), Is.All.InRange(0, 1));
        }
    }

    [Test]
    public void Unpaired_VeryDifferentReplicates_EqualsIndependentImplementation()
    {
        var result = Test(new("e", [20, 2, 12], [1, 18, 7], [0, 14, 3], [15, 0, 9], 100, 200), 0.1); // splice_lrt_oracle.py unpaired
        Assert.Multiple(() =>
        {
            Assert.That(result.PSI1, Is.EqualTo(0.755062975).Within(1e-6));
            Assert.That(result.PSI2, Is.EqualTo(0.542261952).Within(1e-6));
            Assert.That(result.LikelihoodRatio, Is.EqualTo(0.010440183).Within(1e-6));
            Assert.That(result.PValue, Is.EqualTo(0.918616013).Within(1e-5));
        });
    }

    [Test]
    public void Paired_OppositeReplicates_HaveAResultWithinTheLimits()
    {
        // One form only in some replicates: the best standard deviation of condition 2 is the largest one allowed.
        var results = TestDifferentialSplicingByLikelihoodRatio(
        [
            new("a", [388, 513], [605, 54], [490, 0], [0, 629], 289.4, 11.85),
            new("b", [4, 9], [6, 1], [8, 0], [0, 11], 207, 296),
        ], 0, paired: true);
        Assert.That(results.Select(r => r.PValue), Is.All.InRange(0, 1));
        Assert.That(results.SelectMany(r => new[] { r.StandardDeviation1, r.StandardDeviation2 }), Is.All.InRange(0, 25));
        Assert.That(results[1].LikelihoodRatio, Is.EqualTo(0.01197835).Within(1e-5));
    }

    [Test]
    public void Paired_OneFormOnlyInOneCondition_FindsTheMaximumOfTheNullHypothesis()
    {
        // The null hypothesis is best met by the largest variance and a perfect correlation, a maximum away from the others: the
        // value is that of this model with 20 starting points and 600 iterations each.
        var result = Test(new("e", [193, 80, 159, 101], [6, 29, 60, 38], [110, 114, 178, 80], [0, 0, 0, 0], 150, 100), 0, paired: true);
        Assert.That(result.LikelihoodRatio, Is.EqualTo(3.8021).Within(0.001));
    }

    [Test]
    public void InvalidInput_Throws()
    {
        void Throws<T>(SplicingReadCounts counts, double threshold = 0, bool paired = false) where T : Exception =>
            Assert.Throws<T>(() => Test(counts, threshold, paired));

        Assert.Multiple(() =>
        {
            Throws<ArgumentException>(new("e", [], [], [1], [1]));
            Throws<ArgumentException>(new("e", [1], [1, 2], [1], [1]));
            Throws<ArgumentException>(new("e", [1, 2], [1, 2], [1], [1]), paired: true);
            Throws<ArgumentOutOfRangeException>(new("e", [-1], [1], [1], [1]));
            Throws<ArgumentOutOfRangeException>(new("e", [1], [1], [1], [1], 0, 1));
            Throws<ArgumentOutOfRangeException>(new("e", [1], [1], [1], [1]), threshold: 1);
            Throws<ArgumentOutOfRangeException>(new("e", [1], [1], [1], [1]), threshold: double.NaN);
        });
    }
}
