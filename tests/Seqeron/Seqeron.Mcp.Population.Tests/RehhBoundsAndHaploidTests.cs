using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

/// <summary>
/// rehh lower y bounds / min_nhaplo of rehh_scan and rehh_cross_population, and haploid input of
/// weir_cockerham_fst / nei_gst. Reference values: R rehh (scan_hh(lower_ehh_y_bound=0, lower_ehhs_y_bound=0,
/// discard_integration_at_border=FALSE), ihh2ihs(freqbin=0.1, min_nhaplo=5), ines2rsb) and hierfstat 0.5.11.
/// </summary>
[TestFixture]
public class RehhBoundsAndHaploidTests
{
    private static readonly int[] Positions = [10000, 11862, 13967, 15352, 17632, 18202, 21103, 51103, 53410, 54529, 56570, 58034, 59554, 61754, 62852, 65299, 66855, 68128];
    private static readonly string[] Pop1 = ["111111000001100111", "111110000001110111", "110110100000101010", "111110100000101010", "111111000001110111", "100011000000011010", "111100000001110101", "111100110000111010", "100011000000011010", "111110100000001010", "111111000001110111", "100011100000011010"];
    private static readonly string[] Pop2 = ["111111100011110111", "100011000000011010", "111110100000101010", "111111000011111101", "111111000101110111", "110111000001110111", "111010100010101010", "111100100000100110", "111111000001110111", "111111000000010111"];

    [Test]
    public void RehhScan_LowerBoundsAndMinNhaplo_MatchRehh()
    {
        var r = PopulationTools.RehhScan(Pop1, Positions, discardIntegrationAtBorder: false, freqBin: 0.1,
            lowerEhhYBound: 0, lowerEhhsYBound: 0, minNhaplo: 5);

        Assert.Multiple(() =>
        {
            Assert.That(r.Markers[1].IhhFirst, Is.EqualTo(25811.0).Within(1e-6));
            Assert.That(r.Markers[1].IhhSecond, Is.EqualTo(11171.84722222).Within(1e-6));
            Assert.That(r.Markers[6].Ies, Is.EqualTo(19237.5).Within(1e-6));
            Assert.That(r.Markers[6].Ines, Is.EqualTo(40957.25806452).Within(1e-6));
            Assert.That(r.Markers[1].Ihs, Is.Null, "3 ancestral chromosomes < min_nhaplo");
            Assert.That(r.Markers[6].Ihs, Is.EqualTo(1.302672051555).Within(1e-9));
            Assert.That(r.Markers[11].Ihs, Is.EqualTo(-0.422795917792).Within(1e-9));
            Assert.That(r.Markers[15].Ihs, Is.EqualTo(-1.047061667400).Within(1e-9));
            Assert.That(r.Markers[17].Ihs, Is.EqualTo(0.167185533637).Within(1e-9));
        });
    }

    [Test]
    public void RehhCrossPopulation_LowerEhhsBound_MatchesRehh()
    {
        var r = PopulationTools.RehhCrossPopulation(Pop1, Positions, Pop2, Positions, "rsb",
            discardIntegrationAtBorder: false, lowerEhhsYBound: 0);

        Assert.Multiple(() =>
        {
            Assert.That(r.Markers[0].Score, Is.EqualTo(-0.7211385563959).Within(1e-9));
            Assert.That(r.Markers[15].Score, Is.EqualTo(2.1532877827295).Within(1e-9));
        });
    }

    private static GenotypeLocusItem[] HaploidLoci()
    {
        int[][][] loci =
        [
            [[1, 1, 1, 2, 1, 1], [2, 2, 1, 2, 2], [3, 3, 2, 1]],
            [[1, 2, 3, 1, 2, -1], [1, 1, 1, 2, 1], [3, 3, 3, -1]],
            [[2, 2, 2, 2, 2, 2], [2, 2, 1, 2, 2], [1, 1, 2, 1]],
        ];
        return loci.Select((locus, l) => new GenotypeLocusItem($"L{l + 1}", locus
            .Select((pop, p) => new PopulationGenotypesItem($"P{p + 1}", pop.Select(a => new[] { a }).ToArray()))
            .ToList())).ToArray();
    }

    [Test]
    public void HaploidDifferentiation_MatchesHierfstat()
    {
        var wc = PopulationTools.WeirCockerhamFst(HaploidLoci(), haploid: true);
        var gst = PopulationTools.NeiGst(HaploidLoci(), haploid: true);

        Assert.Multiple(() =>
        {
            Assert.That(wc.Fst, Is.EqualTo(0.385971800684).Within(1e-11));
            Assert.That(wc.Fis, Is.Null);
            Assert.That(wc.C, Is.Null);
            Assert.That(gst.Overall.Gst, Is.EqualTo(0.312774924811).Within(1e-11));
            Assert.That(gst.Overall.Ho, Is.Null);
            Assert.Throws<ArgumentException>(() => PopulationTools.WeirCockerhamFst(HaploidLoci()));
            Assert.Throws<ArgumentException>(() => PopulationTools.NeiGst(HaploidLoci(), "allelesampling", haploid: true));
        });
    }
}
