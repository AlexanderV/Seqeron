using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// MCP tools of the further published clocks (R6-A5): <c>published_clock</c>, <c>epitoc2</c>, <c>miage</c>, <c>zhang_blup_age</c>,
/// <c>dunedin_poam38</c>, <c>altumage</c>, <c>gp_age</c>. Expected values are the biolearn 0.10.1 / authors' R code / GPy-formula oracle rows
/// (<c>published_clocks_r6_oracle.tsv</c>, <c>altumage_gpage_oracle.tsv</c>) on the shared deterministic profiles, not wrapper output.
/// </summary>
[TestFixture]
public class PublishedClocksR6ToolsTests
{
    private static uint Fnv1a(string s)
    {
        uint h = 2166136261;
        foreach (char c in s)
        {
            h ^= c;
            h *= 16777619;
        }

        return h;
    }

    private static double Beta(string cpg, int s) => (uint)((ulong)Fnv1a($"{cpg}|{s}") * 2654435761UL & 0xFFFFFFFFUL) / 4294967296.0;

    private static Dictionary<string, double> Full(IEnumerable<string> cpgs, int s) => cpgs.ToDictionary(c => c, c => Beta(c, s));

    private static double Oracle(string resource, string clock, string label, string reference = "")
    {
        using var stream = typeof(PublishedClocksR6ToolsTests).Assembly.GetManifestResourceStream(resource)!;
        using var reader = new StreamReader(stream);
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            var f = line.Split('\t');
            if (f.Length > 3 && f[0] == clock && f[1] == label && f[3].StartsWith(reference, StringComparison.Ordinal))
                return double.Parse(f[2], CultureInfo.InvariantCulture);
        }

        throw new KeyNotFoundException($"{clock}/{label}");
    }

    [TestCase("bohlin")]
    [TestCase("knight")]
    [TestCase("lee_control")]
    [TestCase("lee_robust")]
    [TestCase("lee_refined_robust")]
    [TestCase("mayne")]
    [TestCase("zhang_mortality")]
    [TestCase("hrsinch_phenoage")]
    [TestCase("ying_adaptage")]
    [TestCase("ying_causage")]
    [TestCase("ying_damage")]
    [TestCase("epitoc1")]
    [TestCase("stoch")]
    [TestCase("stocp")]
    [TestCase("stocz")]
    [TestCase("dunedinpoam38")]
    [TestCase("dnamclockcortical")]
    public void PublishedClock_EqualsBiolearn(string clock)
    {
        var choice = clock switch
        {
            "bohlin" => EpigeneticsAnalyzer.FurtherPublishedClock.Bohlin,
            "knight" => EpigeneticsAnalyzer.FurtherPublishedClock.Knight,
            "lee_control" => EpigeneticsAnalyzer.FurtherPublishedClock.LeeControl,
            "lee_robust" => EpigeneticsAnalyzer.FurtherPublishedClock.LeeRobust,
            "lee_refined_robust" => EpigeneticsAnalyzer.FurtherPublishedClock.LeeRefinedRobust,
            "mayne" => EpigeneticsAnalyzer.FurtherPublishedClock.Mayne,
            "zhang_mortality" => EpigeneticsAnalyzer.FurtherPublishedClock.ZhangMortality,
            "hrsinch_phenoage" => EpigeneticsAnalyzer.FurtherPublishedClock.HrsInChPhenoAge,
            "ying_adaptage" => EpigeneticsAnalyzer.FurtherPublishedClock.YingAdaptAge,
            "ying_causage" => EpigeneticsAnalyzer.FurtherPublishedClock.YingCausAge,
            "ying_damage" => EpigeneticsAnalyzer.FurtherPublishedClock.YingDamAge,
            "epitoc1" => EpigeneticsAnalyzer.FurtherPublishedClock.EpiToc1,
            "stoch" => EpigeneticsAnalyzer.FurtherPublishedClock.StocH,
            "stocp" => EpigeneticsAnalyzer.FurtherPublishedClock.StocP,
            "stocz" => EpigeneticsAnalyzer.FurtherPublishedClock.StocZ,
            "dunedinpoam38" => EpigeneticsAnalyzer.FurtherPublishedClock.DunedinPoAm38,
            _ => EpigeneticsAnalyzer.FurtherPublishedClock.DnamClockCortical,
        };
        var cpgs = EpigeneticsAnalyzer.GetFurtherClockCoefficients(choice).Keys;
        var result = AnnotationTools.PublishedClock(clock, Full(cpgs, 1), "Throw");
        Assert.That(result.Value, Is.EqualTo(Oracle("published_clocks_r6_oracle.tsv", clock, "full1", "biolearn")).Within(1e-9 * 1000));
        Assert.That(result.ClockCpGs, Is.EqualTo(cpgs.Count()));
        Assert.That(result.Clock, Is.EqualTo(clock));
    }

    [Test]
    public void PublishedClock_RejectsUnknownClockAndEmptyInput()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.PublishedClock("nope", new Dictionary<string, double> { ["cg1"] = 0.5 }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PublishedClock("bohlin", new Dictionary<string, double>()));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PublishedClock("bohlin", new Dictionary<string, double> { ["cg00000029"] = 0.5 }, "Throw"));
    }

    [Test]
    public void EpiToc2_AndMiAge_EqualBiolearn()
    {
        var e = EpigeneticsAnalyzer.EpiToc2Parameters.Select(p => p.Cpg).ToList();
        Assert.That(AnnotationTools.Epitoc2(Full(e, 1)).Value, Is.EqualTo(Oracle("published_clocks_r6_oracle.tsv", "epitoc2", "full1", "biolearn")).Within(1e-9 * 21000));
        var m = EpigeneticsAnalyzer.MiAgeParameters.Select(p => p.Cpg).ToList();
        Assert.That(AnnotationTools.MiAge(Full(m, 1)).Value, Is.EqualTo(Oracle("published_clocks_r6_oracle.tsv", "miage", "full1", "biolearn")).Within(1e-5).Percent, "the optimiser tolerance of the library test is 1e-7 relative");
        Assert.Throws<ArgumentException>(() => AnnotationTools.Epitoc2(new Dictionary<string, double>()));
    }

    [Test]
    public void ZhangBlupAge_EqualsPredR()
    {
        var all = EpigeneticsAnalyzer.ZhangBlupCoefficients.Keys.ToList();
        var pick = all.Where((_, i) => i % 53 == 0).Take(6000).Concat(Enumerable.Range(0, 300).Select(i => $"cgF{i:00000}")).Where(p => Fnv1a(p) % 40 != 0).ToList();
        var samples = Enumerable.Range(0, 3).Select(s => pick.ToDictionary(p => p, p => (s == 1 && Fnv1a(p) % 7 == 0) || (s == 2 && Fnv1a(p) % 13 == 0) ? double.NaN : Beta(p, s))).ToList();
        var result = AnnotationTools.ZhangBlupAge(samples);
        for (int s = 0; s < 3; s++)
            Assert.That(result.Values[s]!.Value, Is.EqualTo(Oracle("published_clocks_r6_oracle.tsv", "zhang_blup", $"cohort_S{s}")).Within(1e-9 * 100));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ZhangBlupAge([]));
    }

    [Test]
    public void DunedinPoAm38_TooFewProbesIsNull()
    {
        var result = AnnotationTools.DunedinPoAm38([new Dictionary<string, double> { ["cg02582848"] = 0.5 }]);
        Assert.That(result.Values, Is.EqualTo(new double?[] { null }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.DunedinPoAm38([]));
    }

    [Test]
    public void AltumAge_EqualsBiolearn()
    {
        var result = AnnotationTools.AltumAge(Full(EpigeneticsAnalyzer.AltumAgeCpGs, 1), "Throw");
        Assert.That(result.Value, Is.EqualTo(Oracle("altumage_gpage_oracle.tsv", "altumage", "full1")).Within(2e-3));
        Assert.That(result.ClockCpGs, Is.EqualTo(20318));
    }

    [TestCase("10")]
    [TestCase("71")]
    [TestCase("a")]
    public void GpAge_EqualsTheGpyFormula(string model)
    {
        var choice = model switch { "10" => EpigeneticsAnalyzer.GpAgeModel.Cpgs10, "71" => EpigeneticsAnalyzer.GpAgeModel.Cpgs71, _ => EpigeneticsAnalyzer.GpAgeModel.ModelA };
        var result = AnnotationTools.GpAge(model, Full(EpigeneticsAnalyzer.GetGpAgeCpGs(choice), 1), "Throw");
        Assert.That(result.Value, Is.EqualTo(Oracle("altumage_gpage_oracle.tsv", $"gpage_{model}", "full1")).Within(1e-7));
        Assert.Throws<ArgumentException>(() => AnnotationTools.GpAge("x", new Dictionary<string, double> { ["cg1"] = 0.5 }));
    }
}
