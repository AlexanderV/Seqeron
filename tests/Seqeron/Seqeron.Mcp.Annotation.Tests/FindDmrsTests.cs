using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class FindDmrsTests
{
    private static MethylationSiteDto Cpg(int pos, double level, int cov) =>
        new(pos, "CpG", "CGT", level, cov);

    // Sample 1 unmethylated, sample 2 fully methylated at positions 10/20/30 (one 1000-bp window).
    private static List<MethylationSiteDto> Control() =>
        new() { Cpg(10, 0.0, 10), Cpg(20, 0.0, 10), Cpg(30, 0.0, 10) };

    private static List<MethylationSiteDto> Treatment() =>
        new() { Cpg(10, 1.0, 10), Cpg(20, 1.0, 10), Cpg(30, 1.0, 10) };

    [Test]
    public void FindDmrs_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.FindDmrs(Control(), Treatment()));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.FindDmrs(null!, Treatment()));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.FindDmrs(Control(), null!));
        Assert.Throws<ArgumentException>(
            () => AnnotationTools.FindDmrs(new List<MethylationSiteDto>(), new List<MethylationSiteDto>()));
    }

    [Test]
    public void FindDmrs_Binding_InvokesSuccessfully()
    {
        // EpigeneticsAnalyzer.FindDMRs (methylKit tiling): positions 10/20/30 fall in one 1000-bp
        // window (>= minCpGCount=3 in each sample). meth.diff = pooled 30/30 - 0/30 = 1.0 > 0.25 -> Hypermethylated.
        // Region spans start=10 (first position) to end=30 (last position), CpGCount=3.
        var result = AnnotationTools.FindDmrs(Control(), Treatment());

        Assert.That(result.Regions, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(result.Regions[0].Start, Is.EqualTo(10));
            Assert.That(result.Regions[0].End, Is.EqualTo(30));
            Assert.That(result.Regions[0].MeanDifference, Is.EqualTo(1.0).Within(1e-9));
            Assert.That(result.Regions[0].CpGCount, Is.EqualTo(3));
            Assert.That(result.Regions[0].Annotation, Is.EqualTo("Hypermethylated"));
            // Pooled 2x2 table [[0,30],[30,0]]: two-sided Fisher p = 2/C(60,30) = 1.69e-17 (R fisher.test).
            Assert.That(result.Regions[0].PValue, Is.EqualTo(1.6911233892144735e-17).Within(1e-24));
            // One tested window: SLIM pi0 = 0 (methylKit behaviour for a handful of tests) -> q = 0.
            Assert.That(result.Regions[0].QValue, Is.InRange(0.0, 1e-12));
        });
    }

    [Test]
    public void FindDmrs_BelowThreshold_NotReported()
    {
        // Identical samples -> meanDiff = 0 <= minDifference -> no DMR.
        var result = AnnotationTools.FindDmrs(Control(), Control());
        Assert.That(result.Regions, Is.Empty);
    }

    [Test]
    public void FindDmrs_HypomethylatedDirection()
    {
        // Control methylated, treatment unmethylated -> meanDiff = -1.0 -> Hypomethylated.
        var result = AnnotationTools.FindDmrs(Treatment(), Control());
        Assert.That(result.Regions, Has.Count.EqualTo(1));
        Assert.That(result.Regions[0].MeanDifference, Is.EqualTo(-1.0).Within(1e-9));
        Assert.That(result.Regions[0].Annotation, Is.EqualTo("Hypomethylated"));
    }

    [Test]
    public void FindDmrs_BenjaminiHochbergOption_ReportsQEqualToPForSingleWindow()
    {
        var result = AnnotationTools.FindDmrs(Control(), Treatment(), qValueMethod: "BH");
        Assert.That(result.Regions, Has.Count.EqualTo(1));
        Assert.That(result.Regions[0].QValue, Is.EqualTo(result.Regions[0].PValue).Within(1e-30), "BH over one window: q = p");
    }

    [Test]
    public void FindDmrs_QValueCutoff_FiltersWindows()
    {
        // BH q = p = 1.69e-17 is not below a cutoff of 1e-18.
        var result = AnnotationTools.FindDmrs(Control(), Treatment(), maxQValue: 1e-18, qValueMethod: "BH");
        Assert.That(result.Regions, Is.Empty);
    }

    [Test]
    public void FindDmrs_UnknownQValueMethod_Throws()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindDmrs(Control(), Treatment(), qValueMethod: "sidak"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindDmrs(Control(), Treatment(), qValueMethod: null!));
    }

    [Test]
    public void FindDmrs_InvalidParameters_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.FindDmrs(Control(), Treatment(), windowSize: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.FindDmrs(Control(), Treatment(), minCpGCount: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.FindDmrs(Control(), Treatment(), minDifference: 1.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.FindDmrs(Control(), Treatment(), maxQValue: 0.0));
    }

    [TestCase("holm")]
    [TestCase("hochberg")]
    [TestCase("hommel")]
    [TestCase("bonferroni")]
    [TestCase("BY")]
    [TestCase("fdr")]
    [TestCase("none")]
    public void FindDmrs_EveryPAdjustMethod_SingleWindowKeepsP(string method)
    {
        // R p.adjust on one p-value returns it unchanged.
        var region = AnnotationTools.FindDmrs(Control(), Treatment(), qValueMethod: method).Regions.Single();
        Assert.That(region.QValue, Is.EqualTo(region.PValue).Within(1e-30));
    }

    [Test]
    public void FindDmrs_Replicates_DelegateToLibrary()
    {
        var controls = new IReadOnlyList<MethylationSiteDto>[] { Control(), Control() };
        var treatments = new IReadOnlyList<MethylationSiteDto>[] { Treatment() };

        var result = AnnotationTools.FindDmrs(Control(), Treatment(), additionalControlSamples: controls,
            additionalTreatmentSamples: treatments, overdispersion: "MN", test: "Chisq", effect: "mean",
            minSamplesPerGroup: 2, maxQValue: 1, qValueMethod: "none");

        // 3 vs 2 replicates, complete separation: R 4.3.3 pchisq(null.deviance - deviance, 1, lower.tail = FALSE) = 8.0251869260739617e-46.
        var region = result.Regions.Single();
        Assert.Multiple(() =>
        {
            Assert.That(region.MeanDifference, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(region.PValue, Is.EqualTo(8.0251869260739617e-46).Within(1e-9).Percent);
            Assert.That(region.QValue, Is.EqualTo(region.PValue));
        });
    }

    [Test]
    public void FindDmrs_StepDirectionAndDestrand_AreApplied()
    {
        // win 20, step 10, max position 31 (1-based): numTiles = floor((31 - 10)/10) + 1 = 3: [0,19], [10,29], [20,39].
        var overlapping = AnnotationTools.FindDmrs(Control(), Treatment(), windowSize: 20, stepSize: 10, minCpGCount: 2);
        Assert.That(overlapping.Regions.Select(r => (r.Start, r.End)).ToList(), Is.EqualTo(new[] { (10, 20), (20, 30) }));
        Assert.That(AnnotationTools.FindDmrs(Control(), Treatment(), direction: "hypo").Regions, Is.Empty);
        Assert.That(AnnotationTools.FindDmrs(Control(), Treatment(), direction: "hyper", destrand: true, pairTest: "midp").Regions,
            Has.Count.EqualTo(1));
    }

    [Test]
    public void FindDmrs_UnknownChoiceOrBadCovariates_Throw()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindDmrs(Control(), Treatment(), direction: "up"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindDmrs(Control(), Treatment(), overdispersion: "x"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindDmrs(Control(), Treatment(),
            covariates: new IReadOnlyList<double>[] { new[] { 1.0 }, new[] { 2.0 } }));
    }

    [TestCase("CpG", 1)]
    [TestCase("chg", 0)]
    [TestCase("none", 1)]
    public void FindDmrs_Context_KeepsOnlyThatContext(string context, int expectedRegions)
    {
        // The CpG window of Control/Treatment plus CHH decoys that would not make a DMR on their own.
        var decoys = new[] { new MethylationSiteDto(40, "CHH", "CTT", 0.5, 10), new MethylationSiteDto(50, "CHH", "CAA", 0.5, 10) };

        var result = AnnotationTools.FindDmrs(Control().Concat(decoys).ToList(), Treatment().Concat(decoys).ToList(), context: context);

        Assert.That(result.Regions, Has.Count.EqualTo(expectedRegions));
        if (expectedRegions == 1)
            Assert.That(result.Regions[0].CpGCount, Is.EqualTo(context == "none" ? 5 : 3));
    }

    [Test]
    public void FindDmrs_Context_Unknown_Throws() =>
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindDmrs(Control(), Treatment(), context: "N6A"));

    [Test]
    public void FindDmrs_DefaultMinCpGCount_IsMethylKitCovBases0()
    {
        // One covered cytosine per sample: methylKit cov.bases = 0 keeps the window (audit R3-A7.4); an explicit 3 drops it.
        var control = new List<MethylationSiteDto> { Cpg(100, 0.0, 40) };
        var treatment = new List<MethylationSiteDto> { Cpg(100, 1.0, 40) };

        Assert.That(AnnotationTools.FindDmrs(control, treatment).Regions, Has.Count.EqualTo(1));
        Assert.That(AnnotationTools.FindDmrs(control, treatment, minCpGCount: 3).Regions, Is.Empty);
    }
}
