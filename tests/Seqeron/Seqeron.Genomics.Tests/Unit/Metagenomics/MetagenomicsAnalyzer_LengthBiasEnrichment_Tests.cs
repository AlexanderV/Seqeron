// GOseq length-bias correction (Young et al. 2010). Reference values: Bioconductor goseq 1.54.0 (mgcv 1.9-1,
// BiasedUrn 2.0.11) on the universe built by Universe(); full differential check: tools/review/oracles/B17/goseq_oracle.R.

using NUnit.Framework;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

[TestFixture]
public class MetagenomicsAnalyzer_LengthBiasEnrichment_Tests
{
    private static (Dictionary<string, double> Lengths, List<string> Selected,
        Dictionary<string, IReadOnlyCollection<string>> Sets) Universe()
    {
        var lengths = new Dictionary<string, double>();
        var selected = new List<string>();
        var sets = new Dictionary<string, List<string>> { ["long"] = new(), ["short"] = new(), ["mixed"] = new() };
        for (int i = 0; i < 200; i++)
        {
            string gene = $"g{i:000}";
            double length = 200 + 25 * (i * 73 % 200);
            lengths.Add(gene, length);
            if (i * 29 % 101 < 5 + length / 80) selected.Add(gene);
            if (length >= 4000 && i % 3 == 0) sets["long"].Add(gene);
            if (length < 1500 && i % 2 == 0) sets["short"].Add(gene);
            if (i % 11 == 0) sets["mixed"].Add(gene);
        }
        return (lengths, selected, sets.ToDictionary(s => s.Key, s => (IReadOnlyCollection<string>)s.Value));
    }

    [Test]
    public void FitProbabilityWeightingFunction_MatchesGoseqNullp()
    {
        var (lengths, selected, _) = Universe();

        var pwf = MetagenomicsAnalyzer.FitProbabilityWeightingFunction(selected, lengths);

        Assert.That(selected, Has.Count.EqualTo(78));
        var expected = new Dictionary<string, double>
        {
            ["g000"] = 0.071856235289, ["g001"] = 0.30510291718, ["g002"] = 0.538338753968,
            ["g100"] = 0.39137051669, ["g199"] = 0.477635230161
        };
        foreach (var (gene, weight) in expected)
            Assert.That(pwf.Single(w => w.Gene == gene).Weight, Is.EqualTo(weight).Within(1e-7), gene);
        var byLength = pwf.OrderBy(w => w.Bias).Select(w => w.Weight).ToList();
        Assert.That(byLength.Zip(byLength.Skip(1), (a, b) => b - a), Is.All.GreaterThanOrEqualTo(-1e-12), "monotone");
    }

    // goseq(pwf, gene2cat = sets, method = m, use_genes_without_cat = all) and p.adjust(over, "BH").
    [TestCase(MetagenomicsAnalyzer.LengthBiasMethod.Wallenius, true,
        0.387042644488, 0.793163907632, 0.711169020132, 0.528659817816, 0.874699743911, 0.288385213369,
        0.874699743911, 0.874699743911, 0.874699743911)]
    [TestCase(MetagenomicsAnalyzer.LengthBiasMethod.Hypergeometric, true,
        0.0422893985147, 0.98777965386367, 0.9949747445318, 0.02259365407108, 0.9998156352820, 0.00120747140942,
        0.126868195544, 0.999815635282, 0.999815635282)]
    [TestCase(MetagenomicsAnalyzer.LengthBiasMethod.Wallenius, false,
        0.314630556964, 0.878127386115, 0.659857459831, 0.619447287079, 0.872757466966, 0.329472653755,
        0.872757466966, 0.872757466966, 0.872757466966)]
    public void FindPathwayEnrichmentLengthBiased_MatchesGoseq(
        MetagenomicsAnalyzer.LengthBiasMethod method, bool allGenes,
        double longOver, double longUnder, double mixedOver, double mixedUnder, double shortOver, double shortUnder,
        double adjustedLong, double adjustedMixed, double adjustedShort)
    {
        var (lengths, selected, sets) = Universe();

        var results = MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased(selected, sets, lengths,
            new MetagenomicsAnalyzer.LengthBiasOptions { Method = method, UseGenesWithoutCategory = allGenes });

        Assert.That(results.Select(r => r.Pathway), Is.EqualTo(new[] { "long", "mixed", "short" }));
        Assert.That(results.Select(r => (r.Overlap, r.PathwaySize)), Is.EqualTo(new[] { (10, 16), (3, 19), (3, 26) }));
        Assert.That(results[0].BackgroundSize, Is.EqualTo(allGenes ? 200 : 52));
        var expected = new[]
        {
            (longOver, longUnder, adjustedLong), (mixedOver, mixedUnder, adjustedMixed),
            (shortOver, shortUnder, adjustedShort)
        };
        for (int i = 0; i < 3; i++)
        {
            Assert.That(results[i].PValue, Is.EqualTo(expected[i].Item1).Within(1e-7));
            Assert.That(results[i].UnderRepresentedPValue, Is.EqualTo(expected[i].Item2).Within(1e-7));
            Assert.That(results[i].AdjustedPValue, Is.EqualTo(expected[i].Item3).Within(1e-7));
            Assert.That(results[i].QValue, Is.NaN);
        }
    }

    // Decreasing trend: goseq reflects the lengths about 1e10, and mgcv::pcls started there loses precision (P 0.621126710555,
    // Q 0.987718665981). The values are goseq with that solve replaced by the exact quadprog::solve.QP.
    [Test]
    public void FindPathwayEnrichmentLengthBiased_DecreasingTrend_MatchesGoseqWithExactSolve()
    {
        var lengths = Enumerable.Range(1, 12).ToDictionary(i => $"g{i}", i => 100.0 * i);
        var selected = new[] { "g1", "g3", "g5", "g7", "g9", "g11" };
        var sets = new Dictionary<string, IReadOnlyCollection<string>>
        {
            ["P"] = new[] { "g1", "g2", "g3", "g4", "g5" },
            ["Q"] = new[] { "g6", "g7", "g8", "g10", "g12" }
        };

        var pwf = MetagenomicsAnalyzer.FitProbabilityWeightingFunction(selected, lengths);
        var results = MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased(selected, sets, lengths,
            new MetagenomicsAnalyzer.LengthBiasOptions { UseGenesWithoutCategory = true });

        Assert.That(pwf[0].Weight, Is.EqualTo(0.615384972214).Within(1e-7));
        Assert.That(pwf[11].Weight, Is.EqualTo(0.384615027786).Within(1e-7));
        Assert.That(results.Select(r => r.PValue), Is.EqualTo(new[] { 0.621292154275, 0.987710477296 }).Within(1e-7));
        Assert.That(results.Select(r => r.UnderRepresentedPValue),
            Is.EqualTo(new[] { 0.805931119204, 0.163192074525 }).Within(1e-7));
    }

    [Test]
    public void FindPathwayEnrichmentLengthBiased_UnknownLengths_GetTheMedianGeneWeight()
    {
        var (lengths, selected, sets) = Universe();
        foreach (int i in new[] { 2, 9, 49, 119 })
            lengths[$"g{i:000}"] = double.NaN;

        var pwf = MetagenomicsAnalyzer.FitProbabilityWeightingFunction(selected, lengths);
        var results = MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased(selected, sets, lengths,
            new MetagenomicsAnalyzer.LengthBiasOptions { UseGenesWithoutCategory = true });

        Assert.That(pwf[0].Weight, Is.EqualTo(0.071614083302).Within(1e-7));
        Assert.That(pwf[2].Weight, Is.NaN);
        Assert.That(results.Select(r => r.PValue),
            Is.EqualTo(new[] { 0.390665749847, 0.712922275241, 0.875876099237 }).Within(1e-7));
    }

    // goseq method = "Sampling" with 200000 replicates (R generator): 0.4474, 0.7394, 0.8928 (over) and
    // 0.7496, 0.4957, 0.2600 (under). Tolerance: 5 binomial standard errors of 20000 replicates.
    [Test]
    public void FindPathwayEnrichmentLengthBiased_Sampling_AgreesWithGoseqAndIsReproducible()
    {
        var (lengths, selected, sets) = Universe();
        var options = new MetagenomicsAnalyzer.LengthBiasOptions
        {
            Method = MetagenomicsAnalyzer.LengthBiasMethod.Sampling, Replicates = 20000, Seed = 7,
            UseGenesWithoutCategory = true
        };

        var results = MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased(selected, sets, lengths, options);
        var again = MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased(selected, sets, lengths, options);

        Assert.That(results.Select(r => r.PValue), Is.EqualTo(new[] { 0.4474, 0.7394, 0.8928 }).Within(0.018));
        Assert.That(results.Select(r => r.UnderRepresentedPValue),
            Is.EqualTo(new[] { 0.7496, 0.4957, 0.2600 }).Within(0.018));
        Assert.That(again, Is.EqualTo(results));
    }

    [Test]
    public void FindPathwayEnrichmentLengthBiased_NoSelectedGene_IsNotSignificant()
    {
        var (lengths, _, sets) = Universe();

        var results = MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased(Array.Empty<string>(), sets, lengths);

        Assert.That(results.Select(r => (r.Overlap, r.PValue, r.UnderRepresentedPValue)),
            Is.All.EqualTo((0, 1.0, 1.0)));
    }

    [Test]
    public void FitProbabilityWeightingFunction_InvalidInput_Throws()
    {
        var few = Enumerable.Range(0, 40).ToDictionary(i => $"g{i}", i => (double)(100 * (1 + i % 3)));
        var negative = new Dictionary<string, double> { ["a"] = -1 };

        Assert.Throws<ArgumentException>(() =>
            MetagenomicsAnalyzer.FitProbabilityWeightingFunction(new[] { "g1", "g2" }, few));
        Assert.Throws<ArgumentException>(() =>
            MetagenomicsAnalyzer.FitProbabilityWeightingFunction(new[] { "a" }, negative));
        Assert.Throws<ArgumentNullException>(() =>
            MetagenomicsAnalyzer.FitProbabilityWeightingFunction(null!, few));
        Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased(
            Array.Empty<string>(), new Dictionary<string, IReadOnlyCollection<string>>(), few,
            new MetagenomicsAnalyzer.LengthBiasOptions
            {
                Method = MetagenomicsAnalyzer.LengthBiasMethod.Sampling, Replicates = 0
            }));
    }

    // BiasedUrn 2.0.11 dWNCHypergeo / pWNCHypergeo(precision = 1e-14).
    [Test]
    public void WalleniusHypergeometricProbabilities_MatchBiasedUrn()
    {
        var p = StatisticsHelper.WalleniusHypergeometricProbabilities(5, 7, 6, 2.5);
        var tail = StatisticsHelper.WalleniusHypergeometricProbabilities(50, 950, 100, 0.3);

        Assert.That(p, Has.Length.EqualTo(6));
        Assert.That(p.Sum(), Is.EqualTo(1.0).Within(1e-12));
        Assert.That(p, Is.EqualTo(new[]
        {
            0.000215279414389537, 0.010509943360169098, 0.115587998278057408,
            0.387123464544312901, 0.395323490257834198, 0.091239824145236764
        }).Within(1e-12));
        Assert.That(tail.Skip(6).Sum(), Is.EqualTo(0.0048425519823698).Within(1e-12));
        Assert.That(StatisticsHelper.WalleniusHypergeometricProbabilities(4, 3, 5, 0.2)[1], Is.EqualTo(0.111537069741404).Within(1e-12));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.WalleniusHypergeometricProbabilities(1, 1, 3, 1));
    }
}
