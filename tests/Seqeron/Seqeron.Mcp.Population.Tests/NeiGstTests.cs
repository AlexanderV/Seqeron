using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

/// <summary>
/// nei_gst: hierfstat 0.5-11 <c>basic.stats</c> (Nei &amp; Chesser 1983) and R mmod <c>Gst_Nei</c>/<c>Gst_Hedrick</c>/<c>D_Jost</c>
/// reference values on a 2-locus, 3-population, multi-allelic sample with missing genotypes.
/// </summary>
[TestFixture]
public class NeiGstTests
{
    private const string Data = "11 11 12 -- 21 31 12 22 21 11 32 21 21 22 11 11 21|-- 11 12 11 22 31 32 12 11 22 12 12 11 31 12 31 11 12 12 23 -- 33 12 21 32 11 12 12 21|23 -- 21 23 21 23 12 21 23/11 21 22 33|13 12 13 12 31 22 13 11 13 23 33 --|-- 22 11 33 22 12 31 23 11 -- 12 22 32 11 21 21 12 32 31 -- 32";

    private static GenotypeLocusItem[] Parse(string data) =>
        data.Split('/').Select((locus, i) => new GenotypeLocusItem($"L{i}", locus.Split('|').Select((pop, p) =>
            new PopulationGenotypesItem($"P{p}", pop.Split(' ', StringSplitOptions.RemoveEmptyEntries)
                .Select(g => g == "--" ? new[] { -1, -1 } : new[] { g[0] - '0', g[1] - '0' }).ToArray())).ToList())).ToArray();

    [Test]
    public void NeiGst_NeiChesser_MatchesHierfstat()
    {
        var r = PopulationTools.NeiGst(Parse(Data));
        var o = r.Overall;
        Assert.Multiple(() =>
        {
            Assert.That(r.Estimator, Is.EqualTo("neichesser"));
            Assert.That(r.Populations, Is.EqualTo(3));
            Assert.That(o.Ho, Is.EqualTo(0.636258417508418).Within(1e-12));
            Assert.That(o.Hs, Is.EqualTo(0.65817820136618).Within(1e-12));
            Assert.That(o.Ht, Is.EqualTo(0.652263104159097).Within(1e-12));
            Assert.That(o.Dst, Is.EqualTo(-0.005915097207083).Within(1e-12));
            Assert.That(o.Gst, Is.EqualTo(-0.009068575501766).Within(1e-12));
            Assert.That(o.GstPrime, Is.EqualTo(-0.013664823494438).Within(1e-12));
            Assert.That(o.DJost, Is.EqualTo(-0.025956933835368).Within(1e-12));
            Assert.That(o.Fis, Is.EqualTo(0.033303722019757).Within(1e-12));
            Assert.That(r.Loci[1].Statistics.Hs, Is.EqualTo(0.709288977717688).Within(1e-12));
            Assert.That(r.Loci[0].LocusId, Is.EqualTo("L0"));
        });
    }

    [Test]
    public void NeiGst_AlleleSampling_MatchesMmod()
    {
        var r = PopulationTools.NeiGst(Parse(Data), "AlleleSampling");
        Assert.Multiple(() =>
        {
            Assert.That(r.Estimator, Is.EqualTo("allelesampling"));
            Assert.That(r.Overall.Gst, Is.EqualTo(-0.00527831737210581).Within(1e-12));
            Assert.That(r.Overall.GstHedrick, Is.EqualTo(-0.0229739749095862).Within(1e-12));
            Assert.That(r.Overall.DJost, Is.EqualTo(-0.0149171295419883).Within(1e-12));
            Assert.That(r.Loci[0].Statistics.Gst, Is.EqualTo(0.0208822671328047).Within(1e-12));
            Assert.That(r.Overall.Ho, Is.Null);
            Assert.That(r.Overall.Fis, Is.Null);
        });
    }

    [Test]
    public void NeiGst_UndefinedLocus_IsNull()
    {
        var r = PopulationTools.NeiGst(Parse("11 12 22"));
        Assert.Multiple(() =>
        {
            Assert.That(r.Overall.Gst, Is.Null);
            Assert.That(r.Loci[0].Statistics.Hs, Is.Null);
            Assert.That(r.LociAnalysed, Is.EqualTo(0));
        });
    }

    [Test]
    public void NeiGst_UnknownEstimator_Throws() =>
        Assert.Throws<ArgumentException>(() => PopulationTools.NeiGst(Parse(Data), "nei73"));
}
