using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class MethylationProfileTests
{
    private static List<MethylationSiteDto> Sites() =>
        new()
        {
            new MethylationSiteDto(10, "CpG", "CGT", 1.0, 10),
            new MethylationSiteDto(20, "CpG", "CGA", 0.0, 10),
            new MethylationSiteDto(30, "CHG", "CAG", 0.5, 4),
        };

    [Test]
    public void MethylationProfile_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.MethylationProfile(Sites(), levelCutoff: 0.5));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.MethylationProfile(null!));
        // Unknown methylation type is rejected by the DTO -> domain mapping.
        var bad = new List<MethylationSiteDto> { new MethylationSiteDto(1, "XYZ", "C", 0.5, 1) };
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationProfile(bad));
    }

    [Test]
    public void MethylationProfile_Binding_InvokesSuccessfully()
    {
        // EpigeneticsAnalyzer.GenerateMethylationProfile: per-context weighted level (Schultz 2012)
        //   = Σ(level·coverage) / Σ(coverage).
        // Global: (1.0*10 + 0.0*10 + 0.5*4)/24 = 12/24 = 0.5.
        // CpG: (1.0*10 + 0.0*10)/20 = 0.5.  CHG: (0.5*4)/4 = 0.5.  CHH: no sites -> 0.
        // TotalCpG = 2; MethylatedCpG (level >= 0.5) = 1 (the fully methylated site).
        var result = AnnotationTools.MethylationProfile(Sites(), levelCutoff: 0.5);

        Assert.Multiple(() =>
        {
            Assert.That(result.GlobalMethylation, Is.EqualTo(0.5).Within(1e-9));
            Assert.That(result.CpGMethylation, Is.EqualTo(0.5).Within(1e-9));
            Assert.That(result.CHGMethylation, Is.EqualTo(0.5).Within(1e-9));
            Assert.That(result.CHHMethylation, Is.EqualTo(0.0).Within(1e-9));
            Assert.That(result.TotalCpGSites, Is.EqualTo(2));
            Assert.That(result.MethylatedCpGSites, Is.EqualTo(1));
            Assert.That(result.MethylationByPosition, Has.Count.EqualTo(3));
            Assert.That(result.MethylationByPosition[0].Position, Is.EqualTo(10));
            Assert.That(result.MethylationByPosition[0].Level, Is.EqualTo(1.0).Within(1e-9));
        });
    }

    [Test]
    public void MethylationProfile_EmptyInput_ReturnsZeroProfile()
    {
        var result = AnnotationTools.MethylationProfile(new List<MethylationSiteDto>(), levelCutoff: 0.5);
        Assert.Multiple(() =>
        {
            Assert.That(result.GlobalMethylation, Is.EqualTo(0));
            Assert.That(result.TotalCpGSites, Is.EqualTo(0));
            Assert.That(result.MethylationByPosition, Is.Empty);
        });
    }

    [Test]
    public void MethylationProfile_NonConversionRate_AppliesBinomialGate()
    {
        // Schultz 2012 Box 1: a site failing the binomial test (1/100 reads at background 0.01,
        // P(X>=1) = 0.634) adds no methylated reads but stays in the denominator; 50/100 passes.
        var sites = new List<MethylationSiteDto>
        {
            new(0, "CpG", "CGA", 0.01, 100),
            new(1, "CpG", "CGA", 0.50, 100),
        };

        var gated = AnnotationTools.MethylationProfile(sites, nonConversionRate: 0.01);
        var plain = AnnotationTools.MethylationProfile(sites, levelCutoff: 0.5);

        Assert.Multiple(() =>
        {
            Assert.That(gated.CpGMethylation, Is.EqualTo(0.25).Within(1e-12));
            Assert.That(gated.MethylatedCpGSites, Is.EqualTo(1));
            Assert.That(plain.CpGMethylation, Is.EqualTo(0.255).Within(1e-12));
            Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.MethylationProfile(sites, 1.5));
            Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.MethylationProfile(sites, 0.01, 0.0));
        });
    }

    // R5-A4: the descriptive CpG count has no sourced default cut-off; the ungated profile needs levelCutoff, the weighted levels do not depend on it.
    [Test]
    public void MethylationProfile_Ungated_RequiresLevelCutoff_AndCountsAtOrAboveIt()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationProfile(Sites()));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.MethylationProfile(Sites(), levelCutoff: 1.5));
        var at50 = AnnotationTools.MethylationProfile(Sites(), levelCutoff: 0.5);
        var at100 = AnnotationTools.MethylationProfile(Sites(), levelCutoff: 1.0);
        var at0 = AnnotationTools.MethylationProfile(Sites(), levelCutoff: 0.0);
        Assert.Multiple(() =>
        {
            Assert.That(at50.MethylatedCpGSites, Is.EqualTo(1));
            Assert.That(at100.MethylatedCpGSites, Is.EqualTo(1));
            Assert.That(at0.MethylatedCpGSites, Is.EqualTo(2));
            Assert.That(at0.CpGMethylation, Is.EqualTo(at50.CpGMethylation));
        });
    }

    [Test]
    public void MethylationProfile_LevelOutsideUnitInterval_Throws()
    {
        var bad = new List<MethylationSiteDto> { new(1, "CpG", "CGA", 1.5, 10) };
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.MethylationProfile(bad, levelCutoff: 0.5));
    }

    [Test]
    public void MethylationProfile_ControlSites_EstimateTheNonConversionRate()
    {
        // methylpy: rate = sum(methylated) / sum(coverage) of the unmethylated control = (1+0+0)/(100+100+100) = 1/300.
        var control = new List<MethylationSiteDto>
        {
            new(0, "CHH", "CAA", 0.01, 100),
            new(1, "CHH", "CAA", 0.0, 100),
            new(2, "CHH", "CAA", 0.0, 100),
        };
        var sites = new List<MethylationSiteDto>
        {
            new(0, "CpG", "CGA", 0.01, 100),
            new(1, "CpG", "CGA", 0.50, 100),
        };

        var viaControl = AnnotationTools.MethylationProfile(sites, controlSites: control);
        var viaRate = AnnotationTools.MethylationProfile(sites, nonConversionRate: 1.0 / 300.0);
        Assert.That(viaControl.CpGMethylation, Is.EqualTo(viaRate.CpGMethylation));
        Assert.That(viaControl.MethylatedCpGSites, Is.EqualTo(viaRate.MethylatedCpGSites));

        var subtracted = AnnotationTools.MethylationProfile(sites, controlSites: control, subtractNonConversionRate: true);
        Assert.That(subtracted.CpGMethylation, Is.EqualTo(viaRate.CpGMethylation - 1.0 / 300.0).Within(1e-12));

        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationProfile(sites, 0.01, controlSites: control));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationProfile(sites, subtractNonConversionRate: true));
    }
}
