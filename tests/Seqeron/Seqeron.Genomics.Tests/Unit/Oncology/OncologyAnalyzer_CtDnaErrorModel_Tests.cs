// ONCO-CTDNA-001 — ctDNA panel test with sequencing errors (audit A1)
// Evidence: docs/Evidence/ONCO-CTDNA-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-CTDNA-001.md (M18-M27, S16-S18)
// Reference: unmodified reiterlab/ctdna 0.1.2 (a23aa0ca; Avanzini et al. 2020), numpy 2.0.2 / scipy 1.18.1,
//            tools/review/oracles/B25/ctdna_detection_oracle.py. "Published" marks values from the package's own tests.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_CtDnaErrorModel_Tests
{
    private const double RelativeTolerance = 1e-10;

    private static void AssertRelative(double actual, double expected, string because = "") =>
        Assert.That(actual, Is.EqualTo(expected).Within(RelativeTolerance * expected), because);

    // M18 — calculate_bm_pvalues.
    [TestCase(0, 7000, 1e-5, 1.0)]
    [TestCase(1, 7262, 1e-5, 0.070046192201655283)]
    [TestCase(2, 13008, 1e-5, 0.0077608009070286518)]
    [TestCase(5, 21262, 1e-5, 3.0331932046416943e-06)]
    [TestCase(3, 1000, 1e-3, 0.080209342840200995)]
    public void MutationPValue_MatchesReference(long fragments, long coverage, double error, double expected) =>
        AssertRelative(CalculateCtDnaMutationPValue(fragments, coverage, error), expected);

    // M19 — calculate_detection_probability, p-value branch: probability and required fragments.
    [TestCase(1, 2000, 1, 300, 2500000, 1e-05, 0.0015, 0.05, 2, 0.9957475388611019)]
    [TestCase(1, 2000, 1, 300, 2500000, 1e-05, 0.0015, 0.0001, 3, 0.13879408967811394)]
    [TestCase(1, 2000, 1, 300, 2500000, 1e-05, 0.0015, 2.1e-05, 4, 0.0045627195326394168)]
    [TestCase(1, 2000, 10, 3000, 2500000, 1e-05, 0.0015, 0.05, 2, 0.99999999999999811)]
    [TestCase(1, 2000, 10, 3000, 2500000, 1e-05, 0.0015, 0.0001, 3, 0.99999998664949463)]
    [TestCase(1, 2000, 10, 3000, 2500000, 1e-05, 0.0015, 2.1e-05, 4, 0.99998481426500352)]
    [TestCase(2, 2000, 10, 3000, 2500000, 1e-05, 0.0015, 0.05, 2, 0.99999999999968092)]
    [TestCase(2, 2000, 10, 3000, 2500000, 1e-05, 0.0015, 0.0001, 3, 0.99999931080787985)]
    [TestCase(2, 2000, 10, 3000, 2500000, 1e-05, 0.0015, 2.1e-05, 4, 0.99967618185938178)]
    [TestCase(3, 300000, 20, 20000, 2167000, 1.5e-05, 0.0015, 0.05, 2, 1)]
    [TestCase(3, 300000, 20, 20000, 2167000, 1.5e-05, 0.0015, 0.0001, 4, 1)]
    [TestCase(3, 300000, 20, 20000, 2167000, 1.5e-05, 0.0015, 2.1e-05, 4, 1)]
    [TestCase(1, 2000, 0, 0, 2500000, 1e-05, 0.0015, 0.05, 2, 0.99529286517152049)]
    [TestCase(1, 2000, 0, 0, 2500000, 1e-05, 0.0015, 0.0001, 3, 0.1244925576491764)]
    [TestCase(1, 2000, 0, 0, 2500000, 1e-05, 0.0015, 2.1e-05, 4, 0.002480272955472252)]
    [TestCase(2, 5, 5, 3000, 2500000, 1e-05, 0.0015, 0.05, 2, 0.99994800974098774)]
    [TestCase(2, 5, 5, 3000, 2500000, 1e-05, 0.0015, 0.0001, 3, 0.99675940975855526)]
    [TestCase(2, 5, 5, 3000, 2500000, 1e-05, 0.0015, 2.1e-05, 4, 0.95645407131271709)]
    public void PanelDetection_PValueRule_MatchesReference(
        int required, int panel, int mutations, long tumor, long normal, double error, double fraction,
        double threshold, long expectedFragments, double expected)
    {
        CtDnaPanelDetection result = CalculateCtDnaPanelDetection(
            panel, mutations, tumor, normal, fraction, error, CtDnaMutationCallRule.FromPValue(threshold), required);

        Assert.Multiple(() =>
        {
            Assert.That(result.RequiredMutantFragments, Is.EqualTo(expectedFragments));
            AssertRelative(result.Probability, expected);
        });
    }

    // M20 — calculate_detection_probability, fixed fragment branch.
    [TestCase(1, 2000, 1, 300, 2500000, 1e-05, 0.0015, 1, 1)]
    [TestCase(1, 2000, 1, 300, 2500000, 1e-05, 0.0015, 3, 0.13879408967811394)]
    [TestCase(1, 2000, 10, 3000, 2500000, 1e-05, 0.0015, 1, 1)]
    [TestCase(1, 2000, 10, 3000, 2500000, 1e-05, 0.0015, 3, 0.99999998664949463)]
    [TestCase(2, 2000, 10, 3000, 2500000, 1e-05, 0.0015, 1, 1)]
    [TestCase(2, 2000, 10, 3000, 2500000, 1e-05, 0.0015, 3, 0.99999931080787985)]
    [TestCase(3, 300000, 20, 20000, 2167000, 1.5e-05, 0.0015, 1, 1)]
    [TestCase(3, 300000, 20, 20000, 2167000, 1.5e-05, 0.0015, 3, 1)]
    [TestCase(1, 2000, 0, 0, 2500000, 1e-05, 0.0015, 1, 1)]
    [TestCase(1, 2000, 0, 0, 2500000, 1e-05, 0.0015, 3, 0.1244925576491764)]
    [TestCase(2, 5, 5, 3000, 2500000, 1e-05, 0.0015, 1, 0.9999999440523637)]
    [TestCase(2, 5, 5, 3000, 2500000, 1e-05, 0.0015, 3, 0.99675940975855526)]
    public void PanelDetection_FragmentRule_MatchesReference(
        int required, int panel, int mutations, long tumor, long normal, double error, double fraction,
        long fragments, double expected)
    {
        CtDnaPanelDetection result = CalculateCtDnaPanelDetection(
            panel, mutations, tumor, normal, fraction, error, CtDnaMutationCallRule.FromMutantFragments(fragments), required);

        Assert.Multiple(() =>
        {
            Assert.That(result.RequiredMutantFragments, Is.EqualTo(fragments));
            AssertRelative(result.Probability, expected);
        });
    }

    // M21 — very small thresholds: smallest k with scipy binom.sf(k - 1, 5000600, 1.5e-8) <= threshold. The reference agrees
    // to 1e-13; at 1e-20 its argmin over an all-True column returns 1 fragment and probability 1.
    [TestCase(1e-11, 7)]
    [TestCase(1e-12, 8)]
    [TestCase(1e-13, 8)]
    [TestCase(1e-20, 11)]
    public void PanelDetection_TinyThreshold_UsesTrueCriticalValue(double threshold, long expectedFragments)
    {
        CtDnaPanelDetection result = CalculateCtDnaPanelDetection(
            2000, 1, 300, 2_500_000, 0.0015, 1e-5, CtDnaMutationCallRule.FromPValue(threshold));

        Assert.Multiple(() =>
        {
            Assert.That(result.RequiredMutantFragments, Is.EqualTo(expectedFragments));
            Assert.That(result.Probability, Is.LessThan(2e-6));
        });
    }

    // M22 — calculate_specificity.
    [TestCase(1, 2000, 1e-5, 0.5, 100, 2.1e-5, 0.99007665711759185)]
    [TestCase(2, 2000, 1e-5, 0.5, 100, 1e-3, 0.88123236208271438)]
    [TestCase(1, 300000, 1.5e-5, 1.0, 50, 1e-8, 0.99915072236584201)]
    [TestCase(1, 1, 1e-5, 0.5, 100, 0.03744832, 0.99007208354792786)]
    public void Specificity_PValueRule_MatchesReference(
        int required, int panel, double error, double efficiency, int resolution, double threshold, double expected)
    {
        var assay = new CtDnaAssayModel { SequencingErrorRate = error, SequencingEfficiency = efficiency };

        AssertRelative(
            CalculateCtDnaSpecificity(panel, CtDnaMutationCallRule.FromPValue(threshold), required, assay, resolution), expected);
    }

    // M23 — fragment rule (the reference's own call stops at a log line; its loop is evaluated by the oracle script).
    [TestCase(1, 3, 0.79159951492095881)]
    [TestCase(2, 2, 0.30376132582513071)]
    public void Specificity_FragmentRule_MatchesReference(int required, long fragments, double expected) =>
        AssertRelative(
            CalculateCtDnaSpecificity(2000, CtDnaMutationCallRule.FromMutantFragments(fragments), required), expected);

    // M24 — calculate_sensitivity for tumour diameters 1, 1.5 and 2 cm. Published: 0.17622353, 0.55962951, 0.90654751.
    [TestCase(523598775.59829879, 0.17622353037528493)]
    [TestCase(1767145867.6442587, 0.55962951480779921)]
    [TestCase(4188790204.7863903, 0.90654750593395594)]
    public void Sensitivity_SingleActionableMutation_MatchesPublishedValues(double cells, double expected) =>
        AssertRelative(CalculateCtDnaSensitivity(cells, 1, 1, CtDnaMutationCallRule.FromPValue(0.03744832)), expected);

    [TestCase(523598775.59829879, 0.3161240012410248)]
    [TestCase(1767145867.6442587, 0.95326532159948585)]
    [TestCase(4188790204.7863903, 0.99999955031502907)]
    public void Sensitivity_TwoRequiredMutations_MatchesReference(double cells, double expected) =>
        AssertRelative(
            CalculateCtDnaSensitivity(cells, 2000, 20, CtDnaMutationCallRule.FromPValue(1e-3), 2, resolution: 20), expected);

    // M25 — calculate_sensitivity(hge_tumors=...).
    [TestCase(100, 0.014723305154444307)]
    [TestCase(1000, 0.6568225252818588)]
    [TestCase(5000, 0.99999999994417987)]
    public void SensitivityForGenomeEquivalents_MatchesReference(long genomes, double expected) =>
        AssertRelative(
            CalculateCtDnaSensitivityForGenomeEquivalents(genomes, 2000, 10, CtDnaMutationCallRule.FromPValue(2.1e-5)), expected);

    // M26 — get_bms_at_size with epsilon = ln 2 / (30 min in days).
    [TestCase(523598775.59829879, 299.60334524354084)]
    [TestCase(4188790204.7863903, 2396.8267619483267)]
    public void ExpectedCirculatingTumorGenomes_MatchesReference(double cells, double expected) =>
        AssertRelative(ExpectedCirculatingTumorGenomes(cells), expected);

    // M27 — calculate_ppv / calculate_npv.
    [Test]
    public void PredictiveValues_MatchReference()
    {
        Assert.Multiple(() =>
        {
            AssertRelative(CalculatePositivePredictiveValue(0.01, 0.6, 0.005), 0.23166023166023167);
            AssertRelative(CalculateNegativePredictiveValue(0.99, 0.6, 0.005), 0.997973760194519);
            Assert.That(CalculatePositivePredictiveValue(0.0, 0.0, 0.1), Is.NaN, "no positive test can occur");
            Assert.That(CalculateNegativePredictiveValue(0.0, 1.0, 0.1), Is.NaN, "no negative test can occur");
        });
    }

    // S16 — a fixed normal cfDNA amount replaces the gamma distribution: 2.5e6 genome equivalents in 2750 mL.
    [Test]
    public void Specificity_FixedNormalAmount_IsComplementOfDetection()
    {
        var assay = new CtDnaAssayModel { NormalGenomeEquivalentsPerMilliliter = 2_500_000 / 2750.0 };

        double specificity = CalculateCtDnaSpecificity(2000, CtDnaMutationCallRule.FromPValue(2.1e-5), assay: assay);

        AssertRelative(1.0 - specificity, 0.002480272955472252, "calculate_detection_probability without a tumour");
    }

    // S17 — degenerate amounts: no molecules or no errors.
    [Test]
    public void PanelDetection_NoMoleculesOrNoErrors_IsNeverPositive()
    {
        CtDnaMutationCallRule rule = CtDnaMutationCallRule.FromMutantFragments(1);
        Assert.Multiple(() =>
        {
            Assert.That(CalculateCtDnaPanelDetection(10, 1, 0, 0, 0.0015, 1e-5, rule).Probability, Is.Zero, "no genomes");
            Assert.That(CalculateCtDnaPanelDetection(10, 0, 0, 1000, 0.0015, 0.0, rule).Probability, Is.Zero, "no errors");
            Assert.That(CalculateCtDnaPanelDetection(1, 0, 0, 1000, 0.0015, 1e-5, rule, 2).Probability, Is.Zero,
                "more calls required than positions");
        });
    }

    // S18 — argument checks.
    [Test]
    public void InvalidArguments_Throw()
    {
        CtDnaMutationCallRule rule = CtDnaMutationCallRule.FromMutantFragments(1);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => CtDnaMutationCallRule.FromPValue(0.0));
            Assert.Throws<ArgumentOutOfRangeException>(() => CtDnaMutationCallRule.FromPValue(double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(() => CtDnaMutationCallRule.FromMutantFragments(0));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaMutationPValue(-1, 10, 0.1));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaMutationPValue(11, 10, 0.1));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaMutationPValue(1, 10, 1.1));
            Assert.Throws<ArgumentNullException>(() => CalculateCtDnaPanelDetection(10, 1, 1, 1, 0.1, 0.1, null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPanelDetection(0, 0, 1, 1, 0.1, 0.1, rule));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPanelDetection(10, 11, 1, 1, 0.1, 0.1, rule));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPanelDetection(10, 1, -1, 1, 0.1, 0.1, rule));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPanelDetection(10, 1, 1, long.MaxValue, 0.1, 0.1, rule));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPanelDetection(10, 1, 1, 1, 1.1, 0.1, rule));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPanelDetection(10, 1, 1, 1, 0.1, -0.1, rule));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPanelDetection(10, 1, 1, 1, 0.1, 0.1, rule, 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaSpecificity(10, rule, resolution: 1));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => CalculateCtDnaSpecificity(10, rule, assay: new CtDnaAssayModel { PlasmaDnaGammaShape = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => CalculateCtDnaSpecificity(10, rule, assay: new CtDnaAssayModel { SampleLiters = 20 }),
                "more blood sampled than circulating");
            Assert.Throws<ArgumentOutOfRangeException>(() => ExpectedCirculatingTumorGenomes(-1));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => ExpectedCirculatingTumorGenomes(1, new CtDnaSheddingModel { DeathRate = 50 }), "negative net rate");
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculatePositivePredictiveValue(-0.1, 0.5, 0.5));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateNegativePredictiveValue(0.5, 0.5, double.NaN));
        });
    }
}
