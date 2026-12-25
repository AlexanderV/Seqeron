using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// Tettelin 2005 exponential decay fits, micropan chao() and binomixEstimate().
/// Reference values: the fits from a brute-force enumeration of the paper's sampling (every n-th
/// genome × every set of n−1 others) fitted with scipy.optimize.curve_fit; Chao and binomial mixture
/// values from micropan 2.1 run in R 4.3.3 on the same matrix.
/// </summary>
[TestFixture]
public class PanGenomeAnalyzer_SizeEstimators_Tests
{
    // 8 genomes (rows) × 60 gene clusters.
    private static readonly string[] Matrix =
    {
        "010001100110011100111100111011011111101101111000110010100011",
        "010000010110011100111101101010011011101101100000010010100111",
        "101001100110111010101101101010011011101111100010100010100011",
        "000001100110111001111000101110011011101101100110100011110011",
        "000100100110111000111100101010011111101101100000100010100011",
        "100101100110110000111000101110111011101100101010100011100011",
        "001001110110110100111000101111011011111111100000010110101011",
        "100011011111111000111110101011011011101101100001101010100011",
    };

    private static List<PanGenomeAnalyzer.GenePresenceRow> Rows(params string[] matrix) =>
        matrix.Select((row, g) =>
        {
            var presence = row.Select((c, i) => (i, c)).ToDictionary(t => $"c{t.i}", t => t.c == '1');
            int present = presence.Values.Count(v => v);
            return new PanGenomeAnalyzer.GenePresenceRow($"g{g}", presence, presence.Count, present);
        }).ToList();

    [Test]
    public void FitExponentialDecay_MatchesBruteForceSamplingAndScipy()
    {
        var model = PanGenomeAnalyzer.FitExponentialDecay(Rows(Matrix));
        var core = model.CoreGenes;
        var added = model.NewGenes;

        Assert.Multiple(() =>
        {
            Assert.That(core.MeanCurve, Is.EqualTo(new[]
            {
                32.875, 25.571428571428573, 23.339285714285715, 22.142857142857142,
                21.303571428571427, 20.678571428571427, 20.25, 20.0,
            }).Within(1e-12));
            Assert.That(added.MeanCurve, Is.EqualTo(new[]
            {
                7.303571428571429, 5.071428571428571, 4.035714285714286, 3.357142857142857,
                2.8214285714285716, 2.4107142857142856, 2.125,
            }).Within(1e-12));
            Assert.That(core.FirstGenomeCount, Is.EqualTo(1));
            Assert.That(added.FirstGenomeCount, Is.EqualTo(2));
            Assert.That(core.Converged && added.Converged, Is.True);

            Assert.That(core.Amplitude, Is.EqualTo(26.055866180847385).Within(1e-5));
            Assert.That(core.DecayConstant, Is.EqualTo(1.3395421425770184).Within(1e-6));
            Assert.That(core.Asymptote, Is.EqualTo(20.342434618960194).Within(1e-6));
            Assert.That(core.AmplitudeStandardError, Is.EqualTo(2.1849702642371365).Within(1e-5));
            Assert.That(core.DecayConstantStandardError, Is.EqualTo(0.13544405203213525).Within(1e-6));
            Assert.That(core.AsymptoteStandardError, Is.EqualTo(0.28338333811266125).Within(1e-6));
            Assert.That(core.RSquared, Is.EqualTo(0.9919095374958301).Within(1e-9));

            Assert.That(added.Amplitude, Is.EqualTo(13.4122461325869).Within(1e-5));
            Assert.That(added.DecayConstant, Is.EqualTo(2.171585274699664).Within(1e-6));
            Assert.That(added.Asymptote, Is.EqualTo(1.8901883196269267).Within(1e-6));
            Assert.That(added.AmplitudeStandardError, Is.EqualTo(1.0390431865140473).Within(1e-5));
            Assert.That(added.DecayConstantStandardError, Is.EqualTo(0.21287922147154922).Within(1e-6));
            Assert.That(added.AsymptoteStandardError, Is.EqualTo(0.18362586866959388).Within(1e-6));
            Assert.That(added.RSquared, Is.EqualTo(0.996224822311547).Within(1e-9));
        });
    }

    [Test]
    public void FitExponentialDecay_DegenerateCurves()
    {
        // All genomes identical: core constant (κ = 0), no new genes.
        var same = PanGenomeAnalyzer.FitExponentialDecay(Rows("11", "11", "11", "11"));
        Assert.Multiple(() =>
        {
            Assert.That(same.CoreGenes.Converged, Is.True);
            Assert.That(same.CoreGenes.Amplitude, Is.EqualTo(0));
            Assert.That(same.CoreGenes.Asymptote, Is.EqualTo(2));
            Assert.That(same.CoreGenes.DecayConstant, Is.NaN);
            Assert.That(same.NewGenes.Predict(10), Is.EqualTo(0));
        });

        // One unique gene per genome: core(n) = 1 + 0 for n > 1 is a step, new genes are constant.
        var step = PanGenomeAnalyzer.FitExponentialDecay(Rows("1100", "1010", "1001"));
        Assert.That(step.NewGenes.Converged, Is.False, "three genomes give only two new-gene points");

        var two = PanGenomeAnalyzer.FitExponentialDecay(Rows("10", "11"));
        Assert.That(two.CoreGenes.Converged, Is.False);
        Assert.That(two.CoreGenes.Asymptote, Is.NaN);

        var empty = PanGenomeAnalyzer.FitExponentialDecay(Rows());
        Assert.That(empty.CoreGenes.Converged || empty.NewGenes.Converged, Is.False);
    }

    [Test]
    public void EstimatePanGenomeSizeChao_MatchesMicropan()
    {
        // micropan chao(): S = 60, y1 = 17, y2 = 8 -> 78.
        Assert.That(PanGenomeAnalyzer.EstimatePanGenomeSizeChao(Rows(Matrix)), Is.EqualTo(78));
        Assert.Throws<InvalidOperationException>(
            () => PanGenomeAnalyzer.EstimatePanGenomeSizeChao(Rows("110", "101", "100")));
    }

    [Test]
    public void EstimateBinomialMixture_MatchesMicropan()
    {
        var result = PanGenomeAnalyzer.EstimateBinomialMixture(Rows(Matrix));

        Assert.That(result.Models.Select(m => m.ComponentCount), Is.EqualTo(new[] { 3, 4, 5 }));
        Assert.That(result.Models.Select(m => m.CoreSize), Is.EqualTo(new[] { 18, 18, 18 }));
        Assert.That(result.Models.Select(m => m.PanSize), Is.EqualTo(new[] { 71, 71, 71 }));
        Assert.That(result.Models.Select(m => m.Bic),
            Is.EqualTo(new[] { 223.592915663089, 231.781550561724, 239.970902291475 }).Within(1e-9));
        Assert.That(result.Best, Is.EqualTo(result.Models[0]));
        Assert.That(result.Best.Components.Select(c => c.DetectionProbability),
            Is.EqualTo(new[] { 0.158449238169817, 0.798733060680215, 1.0 }).Within(1e-12));
        Assert.That(result.Best.Components.Select(c => c.MixingProportion),
            Is.EqualTo(new[] { 0.60357774366979555, 0.13654178223942195, 0.25988047409078252 }).Within(1e-12));
    }

    [Test]
    public void EstimateBinomialMixture_CoreDetectionProbability_MatchesMicropan()
    {
        var result = PanGenomeAnalyzer.EstimateBinomialMixture(Rows(Matrix), coreDetectionProbability: 0.9);

        Assert.That(result.Models.Select(m => m.CoreSize), Is.EqualTo(new[] { 28, 28, 18 }));
        Assert.That(result.Models.Select(m => m.PanSize), Is.EqualTo(new[] { 70, 72, 71 }));
        Assert.That(result.Models.Select(m => m.Bic),
            Is.EqualTo(new[] { 226.684647796563, 234.821108376430, 239.994011962424 }).Within(1e-9));
    }

    [Test]
    public void EstimateBinomialMixture_RejectsInvalidArguments()
    {
        Assert.Throws<ArgumentException>(() => PanGenomeAnalyzer.EstimateBinomialMixture(Rows()));
        Assert.Throws<ArgumentException>(
            () => PanGenomeAnalyzer.EstimateBinomialMixture(Rows(Matrix), Array.Empty<int>()));
        Assert.Throws<ArgumentOutOfRangeException>(
            () => PanGenomeAnalyzer.EstimateBinomialMixture(Rows(Matrix), new[] { 1 }));
        Assert.Throws<ArgumentOutOfRangeException>(
            () => PanGenomeAnalyzer.EstimateBinomialMixture(Rows(Matrix), coreDetectionProbability: 0));
    }

    // Kislyuk et al. 2011, Eqs. 1-3, by hand: A={c1,c2,c3}, B={c1,c2,c4}, C={c1,c5,c6}. Pairs AB 2/6, AC 4/6, BC 4/6,
    // φ = 5/9; without A: BC = 2/3, without B: AC = 2/3, without C: AB = 1/3; σ² = 2/3·(1/81 + 1/81 + 4/81) = 4/81.
    [Test]
    public void EstimateGenomeFluidity_JackknifeVariance_MatchesKislyukEquations()
    {
        var estimate = PanGenomeAnalyzer.EstimateGenomeFluidity(Rows("111000", "110100", "100011"));

        Assert.Multiple(() =>
        {
            Assert.That(estimate.Fluidity, Is.EqualTo(5.0 / 9).Within(1e-15));
            Assert.That(estimate.Variance, Is.EqualTo(4.0 / 81).Within(1e-15));
            Assert.That(estimate.StandardError, Is.EqualTo(2.0 / 9).Within(1e-15));
            Assert.That(estimate.GenomeCount, Is.EqualTo(3));
        });
    }

    [Test]
    public void EstimateGenomeFluidity_UndefinedCases()
    {
        var two = PanGenomeAnalyzer.EstimateGenomeFluidity(Rows("10", "11"));
        var one = PanGenomeAnalyzer.EstimateGenomeFluidity(Rows("11"));
        // Without the third genome no pair has a gene, so that leave-one-out fluidity is undefined.
        var empties = PanGenomeAnalyzer.EstimateGenomeFluidity(Rows("00", "00", "11"));
        var none = PanGenomeAnalyzer.EstimateGenomeFluidity(
            (IEnumerable<PanGenomeAnalyzer.GenePresenceRow>)null!);

        Assert.Multiple(() =>
        {
            Assert.That(two.Fluidity, Is.EqualTo(1.0 / 3).Within(1e-15));
            Assert.That(two.Variance, Is.NaN);
            Assert.That(one.Fluidity, Is.EqualTo(0.0));
            Assert.That(one.Variance, Is.NaN);
            Assert.That(empties.Fluidity, Is.EqualTo(1.0));
            Assert.That(empties.Variance, Is.NaN);
            Assert.That(none.GenomeCount, Is.EqualTo(0));
        });
    }

    // Medians over all combinations 6, 8, 9, 10, 10; scipy.optimize.curve_fit of κ·N^γ on them.
    private static readonly string[] PowerLawMatrix =
        { "1111110000", "1111001100", "1110100011", "1101010101", "1011001010" };

    [Test]
    public void FitPanGenomePowerLaw_MatchesBruteForceMediansAndScipy()
    {
        var rows = Rows(PowerLawMatrix);
        var fit = PanGenomeAnalyzer.FitPanGenomePowerLaw(rows);
        var reversed = PanGenomeAnalyzer.FitPanGenomePowerLaw(Enumerable.Reverse(rows));

        Assert.Multiple(() =>
        {
            Assert.That(fit.MedianCurve, Is.EqualTo(new[] { 6.0, 8, 9, 10, 10 }));
            Assert.That(fit.Kappa, Is.EqualTo(6.273407893057768).Within(1e-6));
            Assert.That(fit.Gamma, Is.EqualTo(0.31382649020668524).Within(1e-7));
            Assert.That(fit.KappaStandardError, Is.EqualTo(0.28977989358824047).Within(1e-6));
            Assert.That(fit.GammaStandardError, Is.EqualTo(0.037278939839349504).Within(1e-7));
            Assert.That(fit.RSquared, Is.EqualTo(0.9654061516867188).Within(1e-9));
            Assert.That(fit.IsOpen, Is.True);
            Assert.That(fit.Converged, Is.True);
            Assert.That(fit.Predict(1), Is.EqualTo(fit.Kappa));
            Assert.That(reversed.Gamma, Is.EqualTo(fit.Gamma));
        });
    }

    // Above the limit the combinations are drawn at random: with a fixed seed and genomes ordered by id the
    // fit does not depend on the row order, and N = G still has its single combination.
    [Test]
    public void FitPanGenomePowerLaw_SampledCombinations_AreReproducible()
    {
        var rows = Rows(Matrix);
        var first = PanGenomeAnalyzer.FitPanGenomePowerLaw(rows, maxCombinations: 10);
        var second = PanGenomeAnalyzer.FitPanGenomePowerLaw(Enumerable.Reverse(rows), maxCombinations: 10);
        var exact = PanGenomeAnalyzer.FitPanGenomePowerLaw(rows);

        Assert.Multiple(() =>
        {
            Assert.That(second.MedianCurve, Is.EqualTo(first.MedianCurve));
            Assert.That(second.Gamma, Is.EqualTo(first.Gamma));
            Assert.That(first.MedianCurve[^1], Is.EqualTo(exact.MedianCurve[^1]));
            Assert.That(exact.MedianCurve, Is.Ordered);
        });
    }

    [Test]
    public void FitPanGenomePowerLaw_ConstantAndDegenerateData()
    {
        var closed = PanGenomeAnalyzer.FitPanGenomePowerLaw(Rows("111", "111", "111"));
        var single = PanGenomeAnalyzer.FitPanGenomePowerLaw(Rows("111"));
        var empty = PanGenomeAnalyzer.FitPanGenomePowerLaw(Rows("", ""));

        Assert.Multiple(() =>
        {
            Assert.That(closed.Kappa, Is.EqualTo(3.0));
            Assert.That(closed.Gamma, Is.EqualTo(0.0));
            Assert.That(closed.IsOpen, Is.False);
            Assert.That(closed.Converged, Is.True);
            Assert.That(single.Converged, Is.False);
            Assert.That(single.Gamma, Is.NaN);
            Assert.That(empty.Converged, Is.False);
            Assert.Throws<ArgumentOutOfRangeException>(
                () => PanGenomeAnalyzer.FitPanGenomePowerLaw(Rows("1", "1"), maxCombinations: 0));
        });
    }
}
