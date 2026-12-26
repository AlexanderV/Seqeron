using Row = Seqeron.Genomics.Metagenomics.PanGenomeAnalyzer.GenePresenceRow;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Property tests (seeded random presence/absence matrices) for the pan-genome estimators of
/// <see cref="PanGenomeAnalyzer"/>: Tettelin 2005 exponential fits, Kislyuk 2011 fluidity and jackknife variance,
/// Tettelin 2008 power law, micropan Chao and binomial mixture. All are functions of the matrix only up to the
/// order of genomes and the naming of gene clusters.
/// </summary>
[TestFixture]
[Category("Property")]
public class PanGenomeEstimatorProperties
{
    private static bool[][] RandomMatrix(Random random, int genomes, int clusters)
    {
        var frequency = Enumerable.Range(0, clusters).Select(_ => random.NextDouble()).ToArray();
        return Enumerable.Range(0, genomes)
            .Select(_ => Enumerable.Range(0, clusters).Select(c => random.NextDouble() < frequency[c]).ToArray())
            .ToArray();
    }

    private static List<Row> Rows(bool[][] matrix, string prefix = "c", int[]? columns = null) => matrix
        .Select((row, g) =>
        {
            var presence = (columns ?? Enumerable.Range(0, row.Length).ToArray())
                .ToDictionary(c => prefix + c, c => row[c]);
            int present = row.Count(x => x);
            return new Row($"g{g:D3}", presence, present, present);
        })
        .ToList();

    private static void Same(double actual, double expected, double tolerance = 1e-9)
    {
        if (double.IsNaN(expected))
            double.IsNaN(actual).Should().BeTrue();
        else
            actual.Should().BeApproximately(expected, tolerance * Math.Max(1, Math.Abs(expected)));
    }

    [Test]
    public void Estimators_InvariantUnderGenomeOrderAndClusterNames()
    {
        var random = new Random(1820);
        for (int trial = 0; trial < 60; trial++)
        {
            var matrix = RandomMatrix(random, 2 + random.Next(7), 1 + random.Next(30));
            var rows = Rows(matrix);
            var columns = Enumerable.Range(0, matrix[0].Length).OrderBy(_ => random.Next()).ToArray();
            var other = Rows(matrix, "other_", columns).OrderBy(_ => random.Next()).ToList();

            var f = PanGenomeAnalyzer.EstimateGenomeFluidity(rows);
            var f2 = PanGenomeAnalyzer.EstimateGenomeFluidity(other);
            Same(f2.Fluidity, f.Fluidity);
            Same(f2.Variance, f.Variance);

            var d = PanGenomeAnalyzer.FitExponentialDecay(rows);
            var d2 = PanGenomeAnalyzer.FitExponentialDecay(other);
            d2.CoreGenes.MeanCurve.Zip(d.CoreGenes.MeanCurve).Should().OnlyContain(p => Math.Abs(p.First - p.Second) < 1e-9);
            d2.NewGenes.MeanCurve.Zip(d.NewGenes.MeanCurve).Should().OnlyContain(p => Math.Abs(p.First - p.Second) < 1e-9);

            var p = PanGenomeAnalyzer.FitPanGenomePowerLaw(rows);
            var p2 = PanGenomeAnalyzer.FitPanGenomePowerLaw(other);
            p2.MedianCurve.Should().Equal(p.MedianCurve);
            Same(p2.Gamma, p.Gamma);
            Same(p2.Kappa, p.Kappa);

            if (Enumerable.Range(0, matrix[0].Length).Any(c => matrix.Count(row => row[c]) == 2))
                PanGenomeAnalyzer.EstimatePanGenomeSizeChao(other).Should().Be(PanGenomeAnalyzer.EstimatePanGenomeSizeChao(rows));
        }
    }

    [Test]
    public void Fluidity_Range_AndExtremes()
    {
        var random = new Random(1821);
        for (int trial = 0; trial < 100; trial++)
        {
            var matrix = RandomMatrix(random, random.Next(1, 8), 1 + random.Next(20));
            var f = PanGenomeAnalyzer.EstimateGenomeFluidity(Rows(matrix));
            f.Fluidity.Should().BeInRange(0, 1);
            (double.IsNaN(f.Variance) || f.Variance >= 0).Should().BeTrue();
            Same(f.StandardError, Math.Sqrt(f.Variance));

            var same = PanGenomeAnalyzer.EstimateGenomeFluidity(Rows(Enumerable.Repeat(matrix[0], 4).ToArray()));
            same.Fluidity.Should().Be(0, "identical genomes share every cluster");
        }

        var disjoint = Enumerable.Range(0, 5).Select(g => Enumerable.Range(0, 5).Select(c => c == g).ToArray()).ToArray();
        var apart = PanGenomeAnalyzer.EstimateGenomeFluidity(Rows(disjoint));
        apart.Fluidity.Should().Be(1);
        apart.Variance.Should().BeApproximately(0, 1e-24);
    }

    [Test]
    public void DecayAndPowerLaw_CurvesHaveTheirDefiningValues()
    {
        var random = new Random(1822);
        for (int trial = 0; trial < 60; trial++)
        {
            var matrix = RandomMatrix(random, 1 + random.Next(8), 1 + random.Next(40));
            int clusters = matrix[0].Length;
            var rows = Rows(matrix);

            var core = PanGenomeAnalyzer.FitExponentialDecay(rows).CoreGenes.MeanCurve;
            core.Should().HaveCount(matrix.Length);
            core[0].Should().BeApproximately(matrix.Average(r => r.Count(x => x)), 1e-9);
            core[^1].Should().BeApproximately(Enumerable.Range(0, clusters).Count(c => matrix.All(r => r[c])), 1e-9);
            core.Zip(core.Skip(1)).Should().OnlyContain(p => p.Second <= p.First + 1e-9, "the core cannot grow");

            var law = PanGenomeAnalyzer.FitPanGenomePowerLaw(rows);
            law.MedianCurve.Zip(law.MedianCurve.Skip(1)).Should().OnlyContain(p => p.Second >= p.First);
            law.MedianCurve[^1].Should().Be(Enumerable.Range(0, clusters).Count(c => matrix.Any(r => r[c])));
            if (law.Converged)
            {
                law.Gamma.Should().BeGreaterThanOrEqualTo(0);
                law.IsOpen.Should().Be(law.Gamma > 0);
                double.IsFinite(law.Kappa).Should().BeTrue();
            }
        }
    }

    [Test]
    public void ChaoAndMixture_AreAtLeastTheObservedPanGenome()
    {
        var random = new Random(1823);
        for (int trial = 0; trial < 12; trial++)
        {
            var matrix = RandomMatrix(random, 3 + random.Next(5), 20 + random.Next(60));
            var rows = Rows(matrix);
            int observed = Enumerable.Range(0, matrix[0].Length).Count(c => matrix.Any(r => r[c]));

            if (Enumerable.Range(0, matrix[0].Length).Any(c => matrix.Count(r => r[c]) == 2))
                PanGenomeAnalyzer.EstimatePanGenomeSizeChao(rows).Should().BeGreaterThanOrEqualTo(observed);

            var mixture = PanGenomeAnalyzer.EstimateBinomialMixture(rows, [2, 3]);
            mixture.Models.Select(m => m.ComponentCount).Should().Equal(2, 3);
            mixture.Best.Bic.Should().Be(mixture.Models.Min(m => m.Bic));
            foreach (var model in mixture.Models)
            {
                model.PanSize.Should().BeGreaterThanOrEqualTo(observed);
                model.CoreSize.Should().BeInRange(0, model.PanSize);
                model.Components.Should().HaveCount(model.ComponentCount);
                model.Components.Sum(c => c.MixingProportion).Should().BeApproximately(1, 1e-9);
                model.Components.Should().OnlyContain(c => c.DetectionProbability >= 0 && c.DetectionProbability <= 1
                    && c.MixingProportion >= -1e-9);
                model.Components.Select(c => c.DetectionProbability).Should().BeInAscendingOrder();
            }
        }
    }

    [Test]
    public void Estimators_DegenerateMatrices()
    {
        List<Row> empty = [];
        var noCluster = Rows([[], [], []]);
        var absent = Rows([[false, false], [false, false], [false, false]]);
        foreach (var rows in new[] { empty, noCluster, absent })
        {
            PanGenomeAnalyzer.EstimateGenomeFluidity(rows).Fluidity.Should().Be(0);
            PanGenomeAnalyzer.FitExponentialDecay(rows);
            var law = PanGenomeAnalyzer.FitPanGenomePowerLaw(rows);
            law.IsOpen.Should().BeFalse();
            Action chao = () => PanGenomeAnalyzer.EstimatePanGenomeSizeChao(rows);
            chao.Should().Throw<InvalidOperationException>();
            Action mixture = () => PanGenomeAnalyzer.EstimateBinomialMixture(rows);
            mixture.Should().Throw<ArgumentException>();
        }

        var one = Rows([[true, false, true]]);
        PanGenomeAnalyzer.EstimateGenomeFluidity(one).Fluidity.Should().Be(0);
        PanGenomeAnalyzer.FitPanGenomePowerLaw(one).Converged.Should().BeFalse("fewer than two genomes");
        PanGenomeAnalyzer.FitExponentialDecay(one).CoreGenes.Converged.Should().BeFalse();

        Action combinations = () => PanGenomeAnalyzer.FitPanGenomePowerLaw(one, maxCombinations: 0);
        combinations.Should().Throw<ArgumentOutOfRangeException>();
        foreach (var bad in new Action[]
                 {
                     () => PanGenomeAnalyzer.EstimateBinomialMixture(one, [1]),
                     () => PanGenomeAnalyzer.EstimateBinomialMixture(one, coreDetectionProbability: 0),
                     () => PanGenomeAnalyzer.EstimateBinomialMixture(one, coreDetectionProbability: double.NaN),
                 })
        {
            bad.Should().Throw<ArgumentOutOfRangeException>();
        }
    }
}
