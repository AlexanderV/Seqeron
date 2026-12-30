// DISORDER-PRED-001 / DISORDER-REGION-001 / DISORDER-LC-001 — audit R4-A4.1: NaN / infinite thresholds.
// Rule (B14 request "To B15"): a threshold that is NaN or infinite must raise ArgumentOutOfRangeException at the call;
// before the guard, NaN made every comparison false and returned an empty / all-region result without any error.
// Oracle: the exception contract itself (a NaN / infinite cut-off has no meaning for a score comparison; the sourced
// cut-offs are finite: TOP-IDP 0.542, MobiDB-lite 0.625, SEG K1/K2 = 2.2 / 2.5 bits).
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_NonFiniteThreshold_Tests
{
    private static readonly double[] NonFinite = [double.NaN, double.PositiveInfinity, double.NegativeInfinity];

    private static readonly string Protein = new string('P', 30) + new string('W', 30);

    [TestCaseSource(nameof(NonFinite))]
    public void PredictDisorder_NonFiniteThreshold_Throws(double value)
    {
        var ex = Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictDisorder(Protein, 21, value));
        Assert.That(ex!.ParamName, Is.EqualTo("disorderThreshold"));
    }

    [TestCaseSource(nameof(NonFinite))]
    public void PredictDisorderRegions_NonFiniteThreshold_Throws(double value) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictDisorderRegions(Protein, 21, value));

    [TestCaseSource(nameof(NonFinite))]
    public void PredictDisorder_NonFiniteThreshold_ThrowsAlsoForEmptySequence(double value) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictDisorder("", 21, value));

    [Test]
    public void PredictDisorder_FiniteThreshold_StillWorks()
    {
        // The sourced cut-off 0.542 and extreme finite values stay valid: -1e300 = every residue disordered, 1e300 = none.
        Assert.That(DisorderPredictor.PredictDisorder(Protein, 21, 0.542).DisorderedRegions, Is.Not.Empty);
        Assert.That(DisorderPredictor.PredictDisorder(Protein, 21, -1e300).OverallDisorderContent, Is.EqualTo(1.0));
        Assert.That(DisorderPredictor.PredictDisorder(Protein, 21, 1e300).OverallDisorderContent, Is.EqualTo(0.0));
    }

    [TestCaseSource(nameof(NonFinite))]
    public void PredictLowComplexityRegions_NonFiniteTrigger_Throws(double value)
    {
        var ex = Assert.Throws<ArgumentOutOfRangeException>(() =>
            DisorderPredictor.PredictLowComplexityRegions(Protein, 12, value, 2.5, 1));
        Assert.That(ex!.ParamName, Is.EqualTo("triggerThreshold"));
    }

    [TestCaseSource(nameof(NonFinite))]
    public void PredictLowComplexityRegions_NonFiniteExtension_Throws(double value)
    {
        var ex = Assert.Throws<ArgumentOutOfRangeException>(() =>
            DisorderPredictor.PredictLowComplexityRegions(Protein, 12, 2.2, value, 1));
        Assert.That(ex!.ParamName, Is.EqualTo("extensionThreshold"));
    }

    [TestCaseSource(nameof(NonFinite))]
    public void PredictLowComplexityRegions_OptionsOverload_NonFiniteKs_Throw(double value)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            DisorderPredictor.PredictLowComplexityRegions(Protein, SegOptions.NcbiSeg with { Locut = value }));
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            DisorderPredictor.PredictLowComplexityRegions(Protein, SegOptions.NcbiSeg with { Hicut = value }));
    }

    [Test]
    public void PredictLowComplexityRegions_FiniteThresholds_StillWork() =>
        Assert.That(DisorderPredictor.PredictLowComplexityRegions(new string('A', 40), 12, 2.2, 2.5, 1).ToList(), Is.Not.Empty);

    [TestCaseSource(nameof(NonFinite))]
    public void PredictMobiDbLiteConsensus_NonFiniteThreshold_Throws(double value)
    {
        var scores = new Dictionary<DisorderPredictor.MobiDbLitePredictor, IReadOnlyList<double>?>
        {
            [DisorderPredictor.MobiDbLitePredictor.GlobPlot] = new double[Protein.Length],
        };
        var ex = Assert.Throws<ArgumentOutOfRangeException>(() =>
            DisorderPredictor.PredictMobiDbLiteConsensus(Protein, scores, force: true, threshold: value));
        Assert.That(ex!.ParamName, Is.EqualTo("threshold"));
    }

    [TestCaseSource(nameof(NonFinite))]
    public void PredictEspritz_NonFiniteAtchleyScale_Throws(double value)
    {
        var ex = Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictEspritz("ACDE", null!, value));
        Assert.That(ex!.ParamName, Is.EqualTo("atchleyScale"));
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            DisorderPredictor.PredictEspritzStates("ACDE", DisorderPredictor.EspritzFlavor.D, null!, value));
    }
}
