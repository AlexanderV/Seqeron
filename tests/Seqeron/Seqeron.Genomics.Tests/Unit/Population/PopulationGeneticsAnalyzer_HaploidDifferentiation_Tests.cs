using P = Seqeron.Genomics.Population.PopulationGeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Population;

/// <summary>
/// Weir &amp; Cockerham θ and Nei G<sub>ST</sub> of haploid data.
/// Test Unit: POP-FST-001
/// Evidence: docs/Evidence/POP-FST-001-Evidence.md
/// Reference values: R hierfstat 0.5.11 <c>wc(diploid=FALSE)</c> and <c>basic.stats(diploid=FALSE, digits=12)</c>.
/// </summary>
[TestFixture]
public class PopulationGeneticsAnalyzer_HaploidDifferentiation_Tests
{
    // Three populations (6, 5, 4 haploid individuals), three loci, -1 = missing.
    private static readonly int[][][][] Loci =
    [
        [[[1], [1], [1], [2], [1], [1]], [[2], [2], [1], [2], [2]], [[3], [3], [2], [1]]],
        [[[1], [2], [3], [1], [2], [-1]], [[1], [1], [1], [2], [1]], [[3], [3], [3], [-1]]],
        [[[2], [2], [2], [2], [2], [2]], [[2], [2], [1], [2], [2]], [[1], [1], [2], [1]]],
    ];

    private static IReadOnlyList<IReadOnlyList<IReadOnlyList<int>>> Data() => Loci
        .Select(locus => (IReadOnlyList<IReadOnlyList<int>>)locus
            .Select(pop => (IReadOnlyList<int>)pop.Select(g => g[0]).ToList()).ToList())
        .ToList();

    [Test]
    public void CalculateWeirCockerhamHaploid_MatchesHierfstatWc()
    {
        var result = P.CalculateWeirCockerhamHaploid(Data());

        Assert.Multiple(() =>
        {
            Assert.That(result.Fst, Is.EqualTo(0.385971800684).Within(1e-11));
            Assert.That(result.Fit, Is.NaN);
            Assert.That(result.Fis, Is.NaN);
            Assert.That(result.C, Is.NaN);
            double[] fst = [0.330334257467, 0.385474860335, 0.468858532068];
            double[] a = [0.237049549550, 0.301090909091, 0.228040540541];
            double[] b = [0.480555555556, 0.48, 0.258333333333];
            for (int l = 0; l < 3; l++)
            {
                Assert.That(result.Loci[l].Fst, Is.EqualTo(fst[l]).Within(1e-11));
                Assert.That(result.Loci[l].A, Is.EqualTo(a[l]).Within(1e-11));
                Assert.That(result.Loci[l].B, Is.EqualTo(b[l]).Within(1e-11));
            }
            Assert.That(result.Loci[1].Alleles[1].A, Is.EqualTo(-0.0109090909091).Within(1e-12));
            Assert.That(result.Loci[1].Alleles[1].B, Is.EqualTo(0.2).Within(1e-12));
        });
    }

    [Test]
    public void CalculateNeiGstHaploid_MatchesHierfstatBasicStats()
    {
        var result = P.CalculateNeiGstHaploid(Data());

        Assert.Multiple(() =>
        {
            var o = result.Overall;
            Assert.That(o.Ho, Is.NaN);
            Assert.That(o.Fis, Is.NaN);
            Assert.That(o.Hs, Is.EqualTo(0.409397138809).Within(1e-11));
            Assert.That(o.Ht, Is.EqualTo(0.595724972196).Within(1e-11));
            Assert.That(o.Dst, Is.EqualTo(0.186327833387).Within(1e-11));
            Assert.That(o.Htp, Is.EqualTo(0.688888888889).Within(1e-11));
            Assert.That(o.Dstp, Is.EqualTo(0.279491750080).Within(1e-11));
            Assert.That(o.Gst, Is.EqualTo(0.312774924811).Within(1e-11));
            Assert.That(o.GstPrime, Is.EqualTo(0.405713830761).Within(1e-11));
            Assert.That(o.DJost, Is.EqualTo(0.473231283567).Within(1e-11));
            Assert.That(result.Loci[0].Hs, Is.EqualTo(0.513053613054).Within(1e-11));
            Assert.That(result.Loci[2].Gst, Is.EqualTo(0.355929294663).Within(1e-11));
            Assert.That(result.Loci[1].DJost, Is.EqualTo(0.653061224490).Within(1e-11));
        });
    }

    [Test]
    public void HaploidStatistics_NullInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => P.CalculateWeirCockerhamHaploid(null!), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => P.CalculateNeiGstHaploid(null!), NUnit.Framework.Throws.ArgumentNullException);
        });
    }
}
