using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// ONCO-SIG-003: bootstrap p-values, bootstrap refits and signature-set selection. Expected values come from the
/// reference code itself: sigminer 2.4.1 <c>report_bootstrap_p_value</c> and <c>sig_fit_bootstrap</c> under R 4.3.3
/// (nnls 1.6, quadprog 1.5-8), and MSA <c>bin/run_NNLS.py</c> under Python 3.13 / SciPy 1.18.1.
/// </summary>
[TestFixture]
public class OncologyAnalyzer_SignatureBootstrapStatistics_Tests
{
    // Four signatures, six replicates; the replicate totals are all 100.
    private static readonly double[][] FixedTotals =
    [
        [40, 45, 38, 52, 41, 47],
        [3, 0, 5, 2, 0, 4],
        [0, 0, 0, 0, 0, 0],
        [57, 55, 57, 46, 59, 49],
    ];

    // The same relative exposures with replicate totals 100, 200, 100, 300, 100, 100.
    private static readonly double[][] FreeTotals =
        FixedTotals.Select(row => row.Zip(new double[] { 1, 2, 1, 3, 1, 1 }, (x, total) => x * total).ToArray()).ToArray();

    private static readonly double[][] FixedTotalsPValues =
    [
        [2.7461406583784977e-06, 4.4583239349859522e-06, 8.7930914858724567e-06],
        [0.087343907132059681, 0.98748449209077349, 0.99986529763818011],
        [1, 1, 1],
        [9.3507297550146072e-07, 1.3821507509883402e-06, 2.3607613468809571e-06],
    ];

    private static readonly double[] ObservedCatalog = [30, 95, 60, 38, 71, 42, 160, 37];

    private static readonly double[][] Signatures =
    [
        [.05, .4, .1, .05, .2, .05, .1, .05],
        [.02, .03, .1, .05, .1, .1, .5, .1],
        [.3, .05, .05, .3, .05, .1, .05, .1],
        [.1, .1, .3, .1, .1, .1, .1, .1],
        [.125, .125, .125, .125, .125, .125, .125, .125],
    ];

    private static void AssertPValues(IReadOnlyList<IReadOnlyList<double>> actual, double[][] expected)
    {
        Assert.That(actual, Has.Count.EqualTo(expected.Length));
        Assert.Multiple(() =>
        {
            for (int j = 0; j < expected.Length; j++)
            {
                Assert.That(actual[j], Is.EqualTo(expected[j]).Within(1e-9).Percent, $"signature {j}");
            }
        });
    }

    #region report_bootstrap_p_value

    // Threshold defaults 0.01, 0.05, 0.1. A signature that is always 0 has t = -Inf and p = 1.
    [Test]
    public void BootstrapExposurePValues_Defaults_EqualSigminer()
        => AssertPValues(BootstrapExposurePValues(FixedTotals), FixedTotalsPValues);

    [Test]
    public void BootstrapExposurePValues_DoNotDependOnReplicateTotals()
        => AssertPValues(BootstrapExposurePValues(FreeTotals), FixedTotalsPValues);

    // sigminer 2.4.1 divides by colSums(x) without transposing, so the totals are recycled down the rows.
    [Test]
    public void BootstrapExposurePValues_SigminerRecycled_EqualsSigminerOnUnequalTotals()
        => AssertPValues(
            BootstrapExposurePValues(FreeTotals, denominator: RelativeExposureDenominator.SigminerRecycled),
            [
                [0.0084496245233554503, 0.01058572717967946, 0.01416718313219442],
                [0.30619191470454971, 0.99976745803097389, 0.99999617957431819],
                [1, 1, 1],
                [0.00054560406612086702, 0.00086289362586320305, 0.0016216698850410318],
            ]);

    // t.test stops on constant data or a single value; sigminer then reports the proportion below the threshold.
    [Test]
    public void BootstrapExposurePValues_WithoutTTest_IsProportionBelowThreshold()
    {
        Assert.Multiple(() =>
        {
            Assert.That(BootstrapExposurePValues([[30, 30, 30, 30], [70, 70, 70, 70]], [0, 0.3, 0.5, 0.7]),
                Is.EqualTo(new double[][] { [0, 0, 1, 1], [0, 0, 0, 0] }));
            Assert.That(BootstrapExposurePValues([[30], [70]], [0.1, 0.5]),
                Is.EqualTo(new double[][] { [0, 1], [0, 0] }));
        });
    }

    [Test]
    public void BootstrapExposurePValues_ZeroExposureAndZeroThreshold_EqualSigminer()
        => AssertPValues(
            BootstrapExposurePValues([[0, 0, 0], [1, 2, 3], [2, 2, 3]], [0]),
            [[0], [0.0076340360826690715], [0.0049262285116628444]]);

    [Test]
    public void BootstrapExposurePValues_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => BootstrapExposurePValues(null!));
            Assert.Throws<ArgumentException>(() => BootstrapExposurePValues([]));
            Assert.Throws<ArgumentException>(() => BootstrapExposurePValues([[], []]));
            Assert.Throws<ArgumentException>(() => BootstrapExposurePValues([[1, 2], [1]]));
            Assert.Throws<ArgumentException>(() => BootstrapExposurePValues([[1, double.NaN]]));
            Assert.Throws<ArgumentException>(() => BootstrapExposurePValues([[1, 2]], [double.NaN]));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => BootstrapExposurePValues([[1, 2]], denominator: (RelativeExposureDenominator)5));
        });
    }

    #endregion

    #region sig_fit_bootstrap

    // The resamples R drew (set.seed(1), n = 3) are refitted; sigminer rounds expo and cosine to 6 decimals, errors to 3.
    [TestCaseSource(nameof(SigminerFits))]
    public void RefitResamples_EqualsSigminerSigFitBootstrap(
        BootstrapRefit refit, double[][] exposures, double[] errors, double[] cosines)
    {
        double[][] resamples =
        [
            [32, 113, 59, 32, 67, 39, 153, 38],
            [34, 100, 56, 37, 66, 41, 160, 39],
            [24, 108, 57, 46, 51, 41, 167, 39],
        ];

        SignatureExposureBootstrap replicates = RefitResamples(ObservedCatalog, resamples, Signatures[..3], null, refit);

        Assert.Multiple(() =>
        {
            for (int j = 0; j < exposures.Length; j++)
            {
                Assert.That(replicates.Exposures[j], Is.EqualTo(exposures[j]).Within(5.1e-7), $"signature {j}");
            }

            Assert.That(replicates.Errors, Is.EqualTo(errors).Within(5.1e-4));
            Assert.That(replicates.Cosines, Is.EqualTo(cosines).Within(5.1e-7));
        });
    }

    private static readonly TestCaseData[] SigminerFits =
    [
        new TestCaseData(BootstrapRefit.SumConstrainedLeastSquares, // method = "QP", the default
            new double[][]
            {
                [250.992256, 217.2437, 216.828845], [249.127648, 268.428886, 276.75901], [32.880096, 47.327414, 39.412146],
            },
            new[] { 20.523, 11.107, 11.085 }, new[] { 0.997924, 0.998889, 0.992393 }),
        new TestCaseData(BootstrapRefit.ScaledNonNegativeLeastSquares, // method = "NNLS"
            new double[][]
            {
                [250.785996, 217.097335, 216.274379], [248.761963, 267.866884, 274.484751], [33.45204, 48.035781, 42.240871],
            },
            new[] { 20.511, 11.185, 10.834 }, new[] { 0.997925, 0.99889, 0.992411 }),
    ];

    [Test]
    public void BootstrapExposureReplicates_AgreesWithBootstrapExposures()
    {
        int[] catalog = ObservedCatalog.Select(x => (int)x).ToArray();
        SignatureExposureBootstrap replicates = BootstrapExposureReplicates(catalog, Signatures, 25, 3);
        IReadOnlyList<ExposureConfidenceInterval> intervals = BootstrapExposures(catalog, Signatures, 25, seed: 3);

        Assert.Multiple(() =>
        {
            Assert.That(replicates.PointEstimate, Is.EqualTo(FitSignatures(ObservedCatalog, Signatures).Exposures));
            Assert.That(replicates.Exposures.Select(row => row.Average()), Is.EqualTo(intervals.Select(i => i.Mean)));
            Assert.That(replicates.Exposures.Select(row => row.Count), Is.All.EqualTo(25));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => BootstrapExposureReplicates(catalog, Signatures, refit: (BootstrapRefit)8));
        });
    }

    [Test]
    public void BootstrapExposureReplicates_EmptyCatalog_HasZeroExposures()
        => Assert.That(
            BootstrapExposureReplicates(new int[8], Signatures, 2, refit: BootstrapRefit.SumConstrainedLeastSquares)
                .Exposures.SelectMany(row => row),
            Is.All.Zero);

    // --optimise_signatures: the weak signatures 3 and 4 are left out of every refit.
    [Test]
    public void BootstrapExposureReplicates_WithSelection_FitsOnlyKeptSignatures()
    {
        SignatureExposureBootstrap replicates = RefitResamples(
            ObservedCatalog, [ObservedCatalog], Signatures, new SignatureSelection(WeakThreshold: 0.03),
            BootstrapRefit.NonNegativeLeastSquares);

        Assert.That(replicates.Exposures.Select(row => row[0]),
            Is.EqualTo(new[] { 213.66930506493674, 273.56666360257907, 44.30971031240561, 0, 0 }).Within(1e-9));
    }

    #endregion

    #region MSA signature-set selection

    [TestCase(SignatureSelectionStrategy.Removal, 0.01, 0.01, new[] { 0, 1, 2, 3 }, 0.9670659193862299)]
    [TestCase(SignatureSelectionStrategy.Removal, 0.03, 0.03, new[] { 0, 1, 2 }, 0.9513615437901938)]
    [TestCase(SignatureSelectionStrategy.Removal, 0.05, 0.005, new[] { 0, 1 }, 0.9028901797167619)]
    [TestCase(SignatureSelectionStrategy.Addition, 0.05, 0.005, new[] { 0, 1, 2, 3 }, 0.9670659193862299)]
    [TestCase(SignatureSelectionStrategy.Addition, 0.1, 0.1, new[] { 0, 1 }, 0.9028901797167619)]
    [TestCase(SignatureSelectionStrategy.AddRemove, 0.05, 0.005, new[] { 0, 1 }, 0.9028901797167619)]
    [TestCase(SignatureSelectionStrategy.AddRemove, 0.03, 0.03, new[] { 0, 1, 2 }, 0.9513615437901938)]
    public void OptimiseSignatureSet_EqualsMsa(
        SignatureSelectionStrategy strategy, double weak, double strong, int[] kept, double similarity)
    {
        SelectedSignatureFit fit = OptimiseSignatureSet(
            ObservedCatalog, Signatures, new SignatureSelection(strategy, weak, strong));

        Assert.Multiple(() =>
        {
            Assert.That(fit.ActiveSignatures, Is.EqualTo(kept));
            Assert.That(fit.Similarity, Is.EqualTo(similarity).Within(1e-12));
        });
    }

    [Test]
    public void OptimiseSignatureSet_Defaults_AreMsaRemovalAtOnePercent()
        => Assert.That(OptimiseSignatureSet(ObservedCatalog, Signatures).Exposures,
            Is.EqualTo(new[] { 203.7378354202574, 266.8614436843639, 33.8597343774695, 31.896973287023744, 0 }).Within(1e-9));

    [Test]
    public void SignatureRemovalTrajectory_EqualsMsa_AndReplaysEveryThreshold()
    {
        IReadOnlyList<SignatureRemoval> trajectory = SignatureRemovalTrajectory(ObservedCatalog, Signatures);

        Assert.Multiple(() =>
        {
            Assert.That(trajectory.Select(step => step.Signature), Is.EqualTo(new[] { 4, 3, 2, 0 }));
            Assert.That(trajectory.Select(step => step.Contribution),
                Is.EqualTo(new[] { 0.0, 0.015704375596036102, 0.04847136407343189, 0.36137818693133505 }).Within(1e-12));
            foreach (double weak in new[] { 0.001, 0.01, 0.03, 0.05, 0.4 })
            {
                Assert.That(SelectFromTrajectory(5, trajectory, weak),
                    Is.EqualTo(OptimiseSignatureSet(ObservedCatalog, Signatures, new(WeakThreshold: weak)).ActiveSignatures));
            }
        });
    }

    // auto_weak_thresholds over three samples.
    [Test]
    public void AutomaticWeakThresholds_EqualMsa()
    {
        double[][] samples =
        [
            [36, 174, 59, 37, 98, 51, 134, 34],
            [51, 32, 95, 71, 96, 120, 440, 100],
            [126, 49, 34, 124, 48, 57, 71, 59],
        ];
        IReadOnlyList<SignatureRemoval>[] trajectories =
            samples.Select(sample => SignatureRemovalTrajectory(sample, Signatures)).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(AutomaticWeakThresholds(trajectories),
                Is.EqualTo(new[] { 0.0, 0.0073, 0.01, 0.014, 0.019, 0.026, 0.036, 0.05, 0.069, 0.095, 0.13, 0.18, 0.25 }));
            Assert.That(AutomaticWeakThresholds(trajectories, 3), Is.EqualTo(new[] { 0.0, 0.0073, 0.043, 0.25 }));
            Assert.That(AutomaticWeakThresholds(trajectories, 1), Is.EqualTo(new[] { 0.0, 0.0073 }));
            Assert.That(AutomaticWeakThresholds([]), Is.EqualTo(new[] { 0.0 }));
        });
    }

    // Python float(f'{v:.2g}') rounds the tie 0.125 to even.
    [Test]
    public void AutomaticWeakThresholds_Tie_RoundsToEven()
        => Assert.That(AutomaticWeakThresholds([[new SignatureRemoval(0, 0.125)]]), Is.EqualTo(new[] { 0.0, 0.12 }));

    [Test]
    public void OptimiseSignatureSet_EmptyCatalog_KeepsNothing()
    {
        SelectedSignatureFit fit = OptimiseSignatureSet(new double[8], Signatures);

        Assert.Multiple(() =>
        {
            Assert.That(fit.ActiveSignatures, Is.Empty);
            Assert.That(fit.Exposures, Is.All.Zero);
            Assert.That(SignatureRemovalTrajectory(new double[8], Signatures), Is.Empty);
        });
    }

    [Test]
    public void OptimiseSignatureSet_InvalidSelection_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OptimiseSignatureSet(ObservedCatalog, Signatures, new(StartSignatures: [])));
            Assert.Throws<ArgumentException>(() => OptimiseSignatureSet(ObservedCatalog, Signatures, new(StartSignatures: [5])));
            Assert.Throws<ArgumentException>(() => OptimiseSignatureSet(ObservedCatalog, Signatures, new(StartSignatures: [1, 1])));
            Assert.Throws<ArgumentException>(() => OptimiseSignatureSet(ObservedCatalog, Signatures, new(WeakThreshold: double.NaN)));
            Assert.Throws<ArgumentException>(
                () => OptimiseSignatureSet(ObservedCatalog, Signatures, new((SignatureSelectionStrategy)7)));
        });
    }

    #endregion
}
