using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class CoverageFilterNormalizeTests
{
    private static MethylationSiteDto Cpg(int pos, int c, int t) => new(pos, "CpG", "CGT", (double)c / (c + t), c + t);

    [Test]
    public void FilterMethylationByCoverage_BindsToMethylKit_LoInclusiveHiExclusive()
    {
        // coverage 2,3,4,5; R quantile(c(2,3,4,5), 0.5) = 3.5
        var sites = new List<MethylationSiteDto> { Cpg(1, 1, 1), Cpg(2, 2, 1), Cpg(3, 3, 1), Cpg(4, 4, 1) };
        Assert.That(AnnotationTools.FilterMethylationByCoverage(sites, loCount: 3, hiCount: 5).Sites.Select(s => s.Coverage), Is.EqualTo(new[] { 3, 4 }));
        Assert.That(AnnotationTools.FilterMethylationByCoverage(sites, loPerc: 50).Sites.Select(s => s.Coverage), Is.EqualTo(new[] { 4, 5 }));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.FilterMethylationByCoverage(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.FilterMethylationByCoverage(sites, hiPerc: 101));
    }

    [Test]
    public void NormalizeMethylationCoverage_BindsToMethylKit_RoundHalfToEven()
    {
        // R: sc.fac = 3/2 for the first sample; coverage 2 -> 3, C = round(3 * 0.5) = 2, T = 2 (coverage' = C' + T' = 4).
        var samples = new List<IReadOnlyList<MethylationSiteDto>>
        {
            new List<MethylationSiteDto> { Cpg(0, 1, 1), Cpg(1, 1, 1) },
            new List<MethylationSiteDto> { Cpg(0, 2, 1), Cpg(1, 1, 2) },
        };
        var result = AnnotationTools.NormalizeMethylationCoverage(samples);
        Assert.That(result.Samples, Has.Count.EqualTo(2));
        Assert.That(result.Samples[0].Select(s => (s.Coverage, s.MethylationLevel)), Is.EqualTo(new[] { (4, 0.5), (4, 0.5) }));
        Assert.That(result.Samples[1].Select(s => s.Coverage), Is.EqualTo(new[] { 3, 3 }));
        Assert.That(AnnotationTools.NormalizeMethylationCoverage(samples, "mean").Samples[0][0].Coverage, Is.EqualTo(4));
        Assert.Throws<ArgumentException>(() => AnnotationTools.NormalizeMethylationCoverage(samples, "none"));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.NormalizeMethylationCoverage(null!));
    }

    [Test]
    public void FindDmrs_CoverageOptions_ArePassedToTheLibrary()
    {
        var control = new List<MethylationSiteDto> { Cpg(10, 0, 10), Cpg(20, 0, 10), Cpg(30, 0, 10), Cpg(40, 5, 100) };
        var treatment = new List<MethylationSiteDto> { Cpg(10, 10, 0), Cpg(20, 10, 0), Cpg(30, 10, 0), Cpg(40, 50, 50) };
        var plain = AnnotationTools.FindDmrs(control, treatment, minCpGCount: 0, qValueMethod: "BH", maxQValue: 1, minDifference: 0);
        var filtered = AnnotationTools.FindDmrs(control, treatment, minCpGCount: 0, qValueMethod: "BH", maxQValue: 1, minDifference: 0, maxCoverage: 50);
        Assert.That(plain.Regions[0].CpGCount, Is.EqualTo(4));
        Assert.That(filtered.Regions[0].CpGCount, Is.EqualTo(3), "coverage 100 is >= maxCoverage and dropped");
        Assert.That(AnnotationTools.FindDmrs(control, treatment, normalizeCoverage: "median").Regions, Is.Not.Null);
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindDmrs(control, treatment, normalizeCoverage: "x"));
    }
}
