// EPIGEN-CHROM-001 — AnnotateHistoneModifications: single-mark labels vs the Roadmap 18-state model, NaN/null/ASCII-fold contract.
// Model values: numpy evaluation of emissions_18_core_K27ac.txt (stationary prior): K4me3 alone -> TssFlnk, K4me1 -> EnhWk, K27ac ->
// EnhA2, K36me3 -> Tx, K27me3 -> ReprPC, K9me3 -> ZNF/Rpts (0.4412) vs Het (0.4156).

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using ChromatinState = EpigeneticsAnalyzer.ChromatinState;

[TestFixture]
public class EpigeneticsAnalyzer_HistoneAnnotation_Tests
{
    private static ChromatinState One(string? mark, double signal) =>
        EpigeneticsAnalyzer.AnnotateHistoneModifications([(0, 10, mark!, signal)]).Single().PredictedState;

    // The single-mark table equals the collapsed Roadmap 18-state call for five of the six Roadmap marks.
    [TestCase("H3K4me3", 0, 0, 0, 0, 0)]
    [TestCase("H3K4me1", 0, 0, 0, 0, 0)]
    [TestCase("H3K27ac", 0, 0, 0, 0, 0)]
    [TestCase("H3K36me3", 0, 0, 0, 0, 0)]
    [TestCase("H3K27me3", 0, 0, 0, 0, 0)]
    public void SingleMarkLabel_EqualsRoadmap18ModelCall(string mark, int a, int b, int c, int d, int e)
    {
        double k4me3 = mark == "H3K4me3" ? 0.9 : 0, k4me1 = mark == "H3K4me1" ? 0.9 : 0, k27ac = mark == "H3K27ac" ? 0.9 : 0;
        double k36 = mark == "H3K36me3" ? 0.9 : 0, k27me3 = mark == "H3K27me3" ? 0.9 : 0;
        var model = EpigeneticsAnalyzer.PredictRoadmapChromatinState(k4me3, k4me1, k27ac, k36, k27me3, 0).State;
        Assert.That(One(mark, 0.9), Is.EqualTo(model));
        Assert.That(a + b + c + d + e, Is.Zero);
    }

    [Test]
    public void SingleMarkLabel_K9me3_IsHeterochromatin_WhereModelIsNearTieZnfRpts()
    {
        Assert.That(EpigeneticsAnalyzer.AnnotateHistoneModifications(new[] { (0, 1, "H3K9me3", 0.9) },
            method: EpigeneticsAnalyzer.ChromatinStateMethod.SignatureTable).Single().PredictedState, Is.EqualTo(ChromatinState.Heterochromatin));
        Assert.That(One("H3K9me3", 0.9), Is.EqualTo(ChromatinState.ZnfRepeats), "default = Roadmap18 argmax");
        Assert.That(EpigeneticsAnalyzer.PredictRoadmapChromatinState(0, 0, 0, 0, 0, 0.9).State, Is.EqualTo(ChromatinState.ZnfRepeats));
    }

    // A NaN signal is not a present mark (previously `signal < threshold` was false for NaN, so NaN counted as present).
    [TestCase("H3K4me3")]
    [TestCase("H3K27me3")]
    public void NaNSignal_IsAbsent(string mark)
    {
        Assert.That(One(mark, double.NaN), Is.EqualTo(ChromatinState.LowSignal));
        Assert.That(One(mark, double.NegativeInfinity), Is.EqualTo(ChromatinState.LowSignal));
        Assert.That(One(mark, double.PositiveInfinity), Is.Not.EqualTo(ChromatinState.LowSignal));
    }

    // Legacy single-mark table (H3K9ac → active promoter, Wang 2008): NaN is absent there too. (Under the Roadmap models H3K9ac is not a model mark.)
    [Test]
    public void NaNSignal_IsAbsent_InLegacyTable_ForH3K9ac()
    {
        ChromatinState Legacy(double signal) => EpigeneticsAnalyzer.AnnotateHistoneModifications(new[] { (0, 1, "H3K9ac", signal) },
            method: EpigeneticsAnalyzer.ChromatinStateMethod.SignatureTable).Single().PredictedState;
        Assert.That(Legacy(double.NaN), Is.EqualTo(ChromatinState.LowSignal));
        Assert.That(Legacy(double.PositiveInfinity), Is.EqualTo(ChromatinState.ActivePromoter));
    }

    [Test]
    public void NullMark_IsUnrecognised_AndNullInputThrowsEagerly()
    {
        Assert.That(One(null, 0.9), Is.EqualTo(ChromatinState.LowSignal));
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.AnnotateHistoneModifications(null!));
    }

    [Test]
    public void MarkNames_AreMatchedWithAsciiCaseFold()
    {
        Assert.That(One("h3k4me3", 0.9), Is.EqualTo(ChromatinState.ActivePromoter));
        Assert.That(One("H3K4ME3", 0.9), Is.EqualTo(ChromatinState.ActivePromoter));
        Assert.That(One("H3K4me3\u212A", 0.9), Is.EqualTo(ChromatinState.LowSignal));   // Kelvin sign is not 'K'
        Assert.That(One("h3\u212A4me3", 0.9), Is.EqualTo(ChromatinState.LowSignal));
    }
}
