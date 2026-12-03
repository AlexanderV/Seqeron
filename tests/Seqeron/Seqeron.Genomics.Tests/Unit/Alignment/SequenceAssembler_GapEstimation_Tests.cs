// ASSEMBLY-SCAFFOLD-001 R1-WP11 (A5-5) — scaffold gap-size estimation
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R1-WP11 addendum)
// TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Sources: Huson, Reinert & Myers 2002 J. ACM 49:603 §2.1-2.2 (mate-edge length, edge bundling);
//          Sahlin, Street, Lundeberg & Arvestad 2012 Bioinformatics 28:2215 (GapEst ML estimator; authors'
//          implementation param_est.py of BESST/mathstats). Oracle: tools/review/oracles/B10/gap_estimator_oracle.py.

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_GapEstimation_Tests
{
    // mu, sigma, read length, contig 1, contig 2, mean observed distance, BESST bisection (0.1 bp), exact root (NaN = outside
    // GapEst's search bracket) — gap_estimator_oracle.py seed 1 (scipy quad + brentq; literal BESST transcription).
    private static readonly object[][] MlOracle =
    {
        new object[] { 3000.0, 150.0, 50, 2390, 1266, 1762.7349312354506, 1237.321136, 1237.291827 },
        new object[] { 1000.0, 150.0, 100, 3410, 2020, 322.7613259471482, 996.674423, 996.6792 },
        new object[] { 1000.0, 100.0, 36, 5177, 218, 928.3077631910379, 71.660439, 71.692237 },
        new object[] { 3000.0, 150.0, 36, 3423, 5924, 808.3731671244283, 2223.525837, 2223.519968 },
        new object[] { 200.0, 30.0, 100, 1917, 3688, 284.89002959168124, -72.797432, -72.789086 },
        new object[] { 300.0, 30.0, 150, 2042, 5695, 324.37760713636584, 37.607151, 37.609172 },
        new object[] { 500.0, 25.0, 100, 3510, 4659, 546.2875795513885, -44.455853, -44.478494 },
        new object[] { 300.0, 45.0, 76, 928, 2691, 166.47342530029434, 237.972176, double.NaN },
        new object[] { 3000.0, 300.0, 36, 866, 1178, 241.63831492246322, 3527.951599, double.NaN },
    };

    [TestCaseSource(nameof(MlOracle))]
    public void EstimateGapSize_MatchesGapEstOracle(
        double mu, double sd, int r, int c1, int c2, double meanObserved, double besst, double exact)
    {
        // The estimate depends on the observations only through their mean.
        var got = SequenceAssembler.EstimateGapSize(mu, sd, r, c1, c2, new[] { meanObserved - 7, meanObserved + 7 });

        Assert.Multiple(() =>
        {
            Assert.That(got.UsedMaximumLikelihood, Is.True);
            Assert.That(got.NaiveGap, Is.EqualTo(mu - meanObserved).Within(1e-9));
            Assert.That(got.Observations, Is.EqualTo(2));
            Assert.That(got.Gap, Is.EqualTo(besst).Within(0.11), "BESST stops its bisection at 0.1 bp");
            if (!double.IsNaN(exact))
                Assert.That(got.Gap, Is.EqualTo(exact).Within(1e-3), "scipy quad + brentq root of the score equation");
        });
    }

    [Test]
    public void EstimateGapSize_LongContigs_RecoversTheTruncationCorrectedGap_HandComputed()
    {
        // mu 1000, sigma 100, r 100, contigs 1e5: G(d) is the integral of the rising weight, G'(d) = -1, G(d) = mu - d - (2r - 1)
        // (the normal mass lies inside the ascending part). Score equation: mu - mean(o) = d - sigma^2 / (mu - d - 199).
        // d = 300: 300 - 10000/501 = 280.03992 => mean(o) = 719.96008. The naive gap is 280.04, the ML gap 300.
        double meanObserved = 1000 - (300 - 10000.0 / 501);
        var got = SequenceAssembler.EstimateGapSize(1000, 100, 100, 100_000, 100_000, new[] { meanObserved });

        Assert.That(got.NaiveGap, Is.EqualTo(280.03992).Within(1e-4));
        Assert.That(got.Gap, Is.EqualTo(300.0).Within(0.01));
    }

    [Test]
    public void EstimateGapSize_ShortContig_FallsBackToTheNaiveGap()
    {
        // BESST uses the ML model only if 2 sigma < both contig lengths (CreateGraph.GiveScoreOnEdges).
        var got = SequenceAssembler.EstimateGapSize(300, 100, 50, 150, 5000, new[] { 250.0, 270.0 });

        Assert.That(got.UsedMaximumLikelihood, Is.False);
        Assert.That(got.Gap, Is.EqualTo(40.0).Within(1e-9));
        Assert.That(got.NaiveGap, Is.EqualTo(40.0).Within(1e-9));
    }

    [Test]
    public void EstimateGapSize_InvalidArguments_Throw()
    {
        double[] o = { 300.0 };
        Assert.Throws<ArgumentNullException>(() => SequenceAssembler.EstimateGapSize(500, 50, 100, 1000, 1000, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.EstimateGapSize(500, 50, 100, 1000, 1000, Array.Empty<double>()));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.EstimateGapSize(0, 50, 100, 1000, 1000, o));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.EstimateGapSize(500, 0, 100, 1000, 1000, o));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.EstimateGapSize(500, 50, 0, 1000, 1000, o));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.EstimateGapSize(500, 50, 100, 99, 1000, o));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.EstimateGapSize(500, 50, 100, 1000, 1000, new[] { double.NaN }));
    }

    [Test]
    public void MateEdgeLength_IsInsertMinusTheContigExtensions_HandComputed()
    {
        // Huson et al. 2002 §2.1: l(e) = m - (l(B_i) - p1(f)) - p1(g). m 300, l(B_i) 1000, p1(f) 900, p1(g) 50: 300 - 100 - 50.
        Assert.That(SequenceAssembler.MateEdgeLength(300, 1000, 900, 50), Is.EqualTo(150.0));
        // Overlap: m 300, f at 100 of 1000 (900 bases extend into the pair), g at 60 => -660.
        Assert.That(SequenceAssembler.MateEdgeLength(300, 1000, 100, 60), Is.EqualTo(-660.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.MateEdgeLength(300, 1000, 1001, 50));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.MateEdgeLength(300, 1000, 0, 50));
    }

    [Test]
    public void BundleMateEdges_CombinesEdgesWithin3Sigma_ByInverseVarianceMean_HandComputed()
    {
        // Lengths 98 (sigma 20, w 2), 100, 105, 200 (sigma 10 each, w 1). Lower median of the sorted lengths = 100 (sigma 10):
        // 98, 100, 105 lie within 30 and are bundled: q = 1/400 + 1/100 + 1/100 = 0.0225, p = 98/400 + 100/100 + 105/100 = 2.295,
        // l = p/q = 102, sigma = 1/sqrt(q) = 6.6667, w = 2 + 1 + 1 = 4. The edge 200 is the second bundle.
        var bundles = SequenceAssembler.BundleMateEdges(new[]
        {
            new SequenceAssembler.MateEdge(100, 10), new SequenceAssembler.MateEdge(105, 10),
            new SequenceAssembler.MateEdge(200, 10), new SequenceAssembler.MateEdge(98, 20, 2),
        });

        Assert.That(bundles, Has.Count.EqualTo(2));
        Assert.That(bundles[0].Length, Is.EqualTo(102.0).Within(1e-9));
        Assert.That(bundles[0].StdDev, Is.EqualTo(1 / Math.Sqrt(0.0225)).Within(1e-9));
        Assert.That(bundles[0].Weight, Is.EqualTo(4));
        Assert.That(bundles[1], Is.EqualTo(new SequenceAssembler.MateEdge(200, 10, 1)));
    }

    [Test]
    public void BundleMateEdges_RandomEdges_MatchTheOracle()
    {
        // gap_estimator_oracle.huson_bundle on the same input (hand-checkable, values below).
        var edges = new[]
        {
            new SequenceAssembler.MateEdge(1000, 100), new SequenceAssembler.MateEdge(1100, 100), new SequenceAssembler.MateEdge(1450, 100),
            new SequenceAssembler.MateEdge(900, 50, 3), new SequenceAssembler.MateEdge(-50, 40),
        };
        var b = SequenceAssembler.BundleMateEdges(edges);
        // sorted: -50, 900, 1000, 1100, 1450 -> median 1000 (sigma 100): within 300: 900, 1000, 1100 (1450 is 450 away) ->
        // q = 1/2500 + 1/10000 + 1/10000 = 0.0006, p = 900/2500 + 1000/10000 + 1100/10000 = 0.36 + 0.1 + 0.11 = 0.57 -> 950, w 5.
        // rest {1450, -50}: median (lower) = -50 (sigma 40, window 120): 1450 is outside -> bundles (-50, 40, 1), then (1450, 100, 1).
        Assert.That(b.Select(x => (Math.Round(x.Length, 6), Math.Round(x.StdDev, 6), x.Weight)),
            Is.EqualTo(new[] { (950.0, Math.Round(1 / Math.Sqrt(0.0006), 6), 5), (-50.0, 40.0, 1), (1450.0, 100.0, 1) }));
    }

    [Test]
    public void BundleMateEdges_InvalidEdges_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => SequenceAssembler.BundleMateEdges(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.BundleMateEdges(new[] { new SequenceAssembler.MateEdge(1, 0) }));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.BundleMateEdges(new[] { new SequenceAssembler.MateEdge(1, 1, 0) }));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.BundleMateEdges(new[] { new SequenceAssembler.MateEdge(double.NaN, 1) }));
        Assert.That(SequenceAssembler.BundleMateEdges(Array.Empty<SequenceAssembler.MateEdge>()), Is.Empty);
    }

    [Test]
    public void MateEdge_ToScaffoldLink_FeedsScaffold()
    {
        var edge = new SequenceAssembler.MateEdge(3.5, 1.0, 4);
        var link = edge.ToScaffoldLink(0, 1, contig2Reversed: true);
        Assert.That(link, Is.EqualTo(new SequenceAssembler.ScaffoldLink(0, 1, 4, false, true, 4)));

        var scaffold = SequenceAssembler.Scaffold(new[] { "AAAA", "CCCG" }, new[] { link });
        Assert.That(scaffold, Is.EqualTo(new[] { "AAAANNNNCGGG" }));
    }
}
