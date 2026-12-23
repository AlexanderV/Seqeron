// ONCO-CTDNA-001 — ctDNA panel test with sequencing errors (audit A1)
// Evidence: docs/Evidence/ONCO-CTDNA-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-CTDNA-001.md (M18-M31, S16-S20)
// Reference: unmodified reiterlab/ctdna 0.1.2 (a23aa0ca; Avanzini et al. 2020), numpy 2.0.2 / scipy 1.18.1,
//            tools/review/oracles/B25/ctdna_detection_oracle.py, ctdna_pval_threshold_oracle.py. "Published" marks values from the package's own tests.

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

    // M37 — values printed in Avanzini et al. 2020 (PMC7732186): Results and Fig. 2 legend.
    [TestCase(1e9, 0.14, 0.136, 572)]
    [TestCase(5e8, 0.14, 0.136, 286)]
    [TestCase(1e9, 0.14, 0.139, 584.9)]
    [TestCase(1e9, 0.1595, 0.1195, 502)]
    [TestCase(1e9, 0.179, 0.139, 584.2)] // growth rate 4 % by more divisions, equal death rate
    [TestCase(1e9, 0.25, 0.246, 1035)]
    [TestCase(1e9, 0.1, 0.096, 404)]
    public void ExpectedCirculatingTumorGenomes_MatchesThePaper(double cells, double birthRate, double deathRate, double printed)
    {
        double mean = ExpectedCirculatingTumorGenomes(cells, new CtDnaSheddingModel { BirthRate = birthRate, DeathRate = deathRate });

        int decimals = printed == Math.Floor(printed) ? 0 : 1;
        Assert.That(Math.Round(mean, decimals), Is.EqualTo(printed));
    }

    // M38 — C = M·λ/(ε + r) with λ = d·q_d + q_n + b·q_b (Avanzini et al. 2020, Results): each process alone at λ = 1.904e-5
    // gives the 572.2 genomes of the default model, and the three together three times as many.
    [TestCase(1.4e-4, 0, 0, 1)]
    [TestCase(0, 1.904e-5, 0, 1)]
    [TestCase(0, 0, 1.36e-4, 1)]
    [TestCase(1.4e-4, 1.904e-5, 1.36e-4, 3)]
    public void ExpectedCirculatingTumorGenomes_AddsTheSheddingProcesses(double perDeath, double necrosis, double perDivision, int factor) =>
        AssertRelative(
            ExpectedCirculatingTumorGenomes(1e9, new CtDnaSheddingModel
            {
                SheddingProbabilityPerDeath = perDeath, NecrosisSheddingRate = necrosis, SheddingProbabilityPerDivision = perDivision
            }),
            factor * 572.2002403485267);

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

    // M28 — compute_pval_th. Published values: 1.8e-5 and 2.1e-5 (first two rows, by simulation), 0.03744832 (third row).
    [TestCase(0.01, 2000, 1, 1e-5, 1.0, 1000, 1.842515120692233e-05)]
    [TestCase(0.01, 2000, 1, 1e-5, 0.5, 1000, 2.0964202180924727e-05)]
    [TestCase(0.01, 1, 1, 1e-5, 0.5, 1000, 0.037448321636971565)]
    [TestCase(0.01, 2000, 2, 1e-5, 0.5, 1000, 0.00021771764432909814)]
    [TestCase(0.05, 300000, 3, 1.5e-5, 0.5, 100, 6.9243940374643092e-06)]
    [TestCase(0.5, 1, 1, 1e-5, 0.5, 1000, 0.31441269454293441)]   // limit never exceeded: largest p-value
    public void PValueThreshold_MatchesReference(
        double rate, int panel, int required, double error, double efficiency, int resolution, double expected)
    {
        var assay = new CtDnaAssayModel { SequencingErrorRate = error, SequencingEfficiency = efficiency };

        AssertRelative(CalculateCtDnaPValueThreshold(rate, panel, required, assay, resolution: resolution), expected);
    }

    // M29 — compute_pval_th(smp_frq=91.25) and compute_pval_th(wt_hge_per_ml=1000).
    [Test]
    public void PValueThreshold_RepeatedTestsOrFixedAmount_MatchesReference()
    {
        Assert.Multiple(() =>
        {
            AssertRelative(CalculateCtDnaPValueThreshold(0.01, 2000, samplingIntervalDays: 91.25), 5.3118018260088822e-06);
            AssertRelative(
                CalculateCtDnaPValueThreshold(
                    0.01, 2000, assay: new CtDnaAssayModel { NormalGenomeEquivalentsPerMilliliter = 1000 }),
                1.8070919944683364e-06);
        });
    }

    // M30 — compute_pval_th with benign lesions.
    [TestCase(1, 2, 1e8, 3, 0.00010698246297129054)]
    [TestCase(2, 1, 1e9, 1, 0.00054879258142541062)]
    public void PValueThreshold_BenignLesions_MatchesReference(
        int required, int lesions, double cells, int mutations, double expected) =>
        AssertRelative(
            CalculateCtDnaPValueThreshold(
                0.05, 2000, required, benignLesions: new CtDnaBenignLesions(lesions, cells, mutations, 0.1, 1.4e-5)),
            expected);

    // M31 — strongly shedding benign lesion: 9 fragments are needed for a false-positive rate <= 1% (scipy: 9 gives
    // 0.00615, 8 gives 0.0179). The reference returns 0.0792 (1 fragment), whose false-positive rate is 1.
    [Test]
    public void PValueThreshold_StronglySheddingBenignLesion_KeepsFalsePositiveRate()
    {
        double threshold = CalculateCtDnaPValueThreshold(
            0.01, 2000,
            assay: new CtDnaAssayModel { NormalGenomeEquivalentsPerMilliliter = 1000 },
            benignLesions: new CtDnaBenignLesions(1, 5e9, 1, 0.1, 1.4e-4));

        AssertRelative(threshold, 4.5608959473825334e-16);
    }

    // S19 — the returned threshold respects the limit in the companion specificity call.
    [Test]
    public void PValueThreshold_UsedForSpecificity_MeetsRequestedRate()
    {
        double threshold = CalculateCtDnaPValueThreshold(0.01, 2000);

        // 0.99007665711759185 for the rounded threshold 2.1e-5 (M22).
        Assert.That(CalculateCtDnaSpecificity(2000, CtDnaMutationCallRule.FromPValue(threshold)), Is.GreaterThanOrEqualTo(0.99));
    }

    // S20 — no errors at all, unreachable limits, argument checks.
    [Test]
    public void PValueThreshold_DegenerateOrInvalidInput()
    {
        var noErrors = new CtDnaAssayModel { SequencingErrorRate = 0 };
        var benign = new CtDnaBenignLesions(1, 1e12, 1, 0.1, 1.4e-4);
        Assert.Multiple(() =>
        {
            Assert.That(CalculateCtDnaPValueThreshold(0.01, 2000, assay: noErrors), Is.EqualTo(1.0), "false positives impossible");
            Assert.Throws<InvalidOperationException>(
                () => CalculateCtDnaPValueThreshold(0.01, 2000, assay: noErrors, benignLesions: benign),
                "every benign fragment is called");
            Assert.Throws<InvalidOperationException>(
                () => CalculateCtDnaPValueThreshold(0.01, 2000, benignLesions: benign, resolution: 10),
                "p-values underflow before the benign fragments become rare");
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPValueThreshold(0.0, 2000));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPValueThreshold(1.0, 2000));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPValueThreshold(0.01, 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPValueThreshold(0.01, 2000, 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateCtDnaPValueThreshold(0.01, 2000, samplingIntervalDays: 0));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => CalculateCtDnaPValueThreshold(0.01, 2000, benignLesions: benign with { LesionCount = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => CalculateCtDnaPValueThreshold(0.01, 2000, benignLesions: benign with { MutationsPerLesion = 2001 }));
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
            Assert.Throws<ArgumentOutOfRangeException>(
                () => ExpectedCirculatingTumorGenomes(1, new CtDnaSheddingModel { NecrosisSheddingRate = -1 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => ExpectedCirculatingTumorGenomes(1, new CtDnaSheddingModel { SheddingProbabilityPerDivision = 1.1 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculatePositivePredictiveValue(-0.1, 0.5, 0.5));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateNegativePredictiveValue(0.5, 0.5, double.NaN));
        });
    }
}
