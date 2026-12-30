using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// MCP tools of the further published clocks (R5-A7). Expected values are the biolearn 0.10.1 / PedBE.Md / pred.R / PACEProjector
/// oracle rows of <c>published_clocks_oracle.tsv</c> on the shared deterministic profiles, not wrapper output.
/// </summary>
[TestFixture]
public class PublishedClocksToolsTests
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

    private static double Oracle(string clock, string label)
    {
        using var stream = typeof(PublishedClocksToolsTests).Assembly.GetManifestResourceStream("published_clocks_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            var f = line.Split('\t');
            if (!line.StartsWith('#') && f[0] == clock && f[1] == label) return double.Parse(f[2], CultureInfo.InvariantCulture);
        }

        throw new KeyNotFoundException($"{clock}/{label}");
    }

    [TestCase("hannum", "hannum")]
    [TestCase("weidner", "weidner")]
    [TestCase("vidal_bralo", "vidal_bralo")]
    [TestCase("lin", "lin")]
    [TestCase("pedbe", "pedbe")]
    public void EpigeneticAge_PublishedClockModels_EqualTheOracle(string model, string clock)
    {
        var table = model switch
        {
            "hannum" => EpigeneticsAnalyzer.HannumCoefficients,
            "weidner" => EpigeneticsAnalyzer.WeidnerCoefficients,
            "vidal_bralo" => EpigeneticsAnalyzer.VidalBraloCoefficients,
            "lin" => EpigeneticsAnalyzer.LinCoefficients,
            _ => EpigeneticsAnalyzer.PedBeCoefficients,
        };
        var result = AnnotationTools.EpigeneticAge(Full(table.Keys, 1), model: model, missingCpGHandling: "Throw");
        Assert.That(result.Age, Is.EqualTo(Oracle(clock, "full1")).Within(1e-9 * 100));
        Assert.Throws<ArgumentException>(() => AnnotationTools.EpigeneticAge(new Dictionary<string, double> { ["cg1"] = 0.5 }, model: model, missingCpGHandling: "Throw"));
    }

    [Test]
    public void DnamTelomereLength_EqualsTheOracle_AndImputesMissingCpGs()
    {
        var keys = EpigeneticsAnalyzer.DnamTelomereLengthCoefficients.Keys;
        Assert.That(AnnotationTools.DnamTelomereLength(Full(keys, 0), "Throw").TelomereLengthKb,
            Is.EqualTo(Oracle("dnamtl", "full0")).Within(1e-9));
        Assert.Throws<ArgumentException>(() => AnnotationTools.DnamTelomereLength(new Dictionary<string, double>()));
        Assert.Throws<ArgumentException>(() => AnnotationTools.DnamTelomereLength(Full(keys, 0), "Bogus"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.DnamTelomereLength(Full(keys, 0), referenceSet: "x"));
        // partial profile + Sesame medians: the first CpG only, the rest imputed
        var one = new Dictionary<string, double> { [keys.First()] = Beta(keys.First(), 0) };
        Assert.That(AnnotationTools.DnamTelomereLength(one).TelomereLengthKb, Is.Not.EqualTo(AnnotationTools.DnamTelomereLength(one, "Skip").TelomereLengthKb));
    }

    [TestCase("v1", "grimage_v1")]
    [TestCase("v2", "grimage_v2")]
    public void GrimAge_EqualsBiolearn_AndAccelerationIsTheOlsResidual(string version, string clock)
    {
        var v = version == "v1" ? EpigeneticsAnalyzer.GrimAgeVersion.V1 : EpigeneticsAnalyzer.GrimAgeVersion.V2;
        var cpgs = EpigeneticsAnalyzer.GetGrimAgeSurrogateModels(v).Values.SelectMany(t => t).Select(t => t.Term)
            .Where(t => t.StartsWith("cg", StringComparison.Ordinal)).Distinct().ToList();
        double[] ages = [35.5, 62.0, 80.25];
        bool[] female = [true, false, true];
        var grim = new double[3];
        for (int s = 0; s < 3; s++)
        {
            var r = AnnotationTools.GrimAge(Full(cpgs, s), ages[s], female[s], version, "Throw");
            grim[s] = r.GrimAge;
            Assert.That(r.GrimAge, Is.EqualTo(Oracle(clock, $"s{s}_DNAmGrimAge")).Within(1e-8), $"s{s}");
            Assert.That(r.Surrogates.Count, Is.EqualTo(version == "v1" ? 8 : 10));
        }

        var accel = AnnotationTools.GrimAgeAcceleration(ages, grim).AgeAcceleration;
        for (int s = 0; s < 3; s++)
            Assert.That(accel[s], Is.EqualTo(Oracle(clock, $"s{s}_AgeAccelGrim")).Within(1e-8), $"accel s{s}");
        Assert.Throws<ArgumentException>(() => AnnotationTools.GrimAge(Full(cpgs, 0), 40, true, "v3"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.GrimAge(new Dictionary<string, double>(), 40, true));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.GrimAgeAcceleration(null!, grim));
    }

    [Test]
    public void DunedinPace_EqualsPaceProjector_AndNullIsNa()
    {
        var names = EpigeneticsAnalyzer.DunedinPaceGoldStandardMeans.Keys.Concat(Enumerable.Range(0, 300).Select(i => $"cgF{i:00000}")).ToList();
        var samples = Enumerable.Range(0, 5).Select(s => names.ToDictionary(n => n, n => Beta(n, s))).ToList();
        var result = AnnotationTools.DunedinPace(samples);
        for (int s = 0; s < 5; s++)
            Assert.That(result.Pace[s]!.Value, Is.EqualTo(Oracle("dunedin_pace", $"A_S{s}")).Within(1e-10), $"S{s}");
        var tooFew = AnnotationTools.DunedinPace([Full(names.Take(500), 0)]);
        Assert.That(tooFew.Pace[0], Is.Null);
        Assert.Throws<ArgumentException>(() => AnnotationTools.DunedinPace([]));
    }

    [Test]
    public void ZhangEpigeneticAge_EqualsPredR()
    {
        var probes = EpigeneticsAnalyzer.ZhangElasticNetCoefficients.Keys.Concat(Enumerable.Range(0, 300).Select(i => $"cgF{i:00000}"))
            .Where(p => Fnv1a(p) % 40 != 0).ToList();
        var samples = Enumerable.Range(0, 3).Select(s => probes.ToDictionary(p => p, p =>
            (s == 1 && Fnv1a(p) % 7 == 0) || (s == 2 && Fnv1a(p) % 13 == 0) ? double.NaN : Beta(p, s))).ToList();
        samples.Add(samples[0]); // the oracle cohort of pred.R holds sample 0 twice
        var ages = AnnotationTools.ZhangEpigeneticAge(samples).Ages;
        for (int s = 0; s < 3; s++)
            Assert.That(ages[s]!.Value, Is.EqualTo(Oracle("zhang_en", $"cohort_S{s}")).Within(1e-9), $"S{s}");
        Assert.Throws<ArgumentException>(() => AnnotationTools.ZhangEpigeneticAge(samples, "Impute"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ZhangEpigeneticAge([]));
    }

    [Test]
    public void DocumentedExamples_Hold()
    {
        // docs/mcp/tools/annotation/*.md examples, each derivable by hand: 7.924780053 + (-0.034901855)(0.5); OLS of [43,52,66] on [40,50,60];
        // 38.0 - 26.4(0.5) - 23.7(0.25) + 164.7(0.1); the intercept of the Zhang model when no clock CpG is present.
        Assert.That(AnnotationTools.DnamTelomereLength(new Dictionary<string, double> { ["cg05528516"] = 0.5 }, "Skip").TelomereLengthKb, Is.EqualTo(7.9073291255).Within(1e-12));
        Assert.That(AnnotationTools.GrimAgeAcceleration([40.0, 50.0, 60.0], [43.0, 52.0, 66.0]).AgeAcceleration,
            Is.EqualTo(new[] { 5.0 / 6, -5.0 / 3, 5.0 / 6 }).Within(1e-12));
        Assert.That(AnnotationTools.EpigeneticAge(new Dictionary<string, double> { ["cg02228185"] = 0.5, ["cg25809905"] = 0.25, ["cg17861230"] = 0.1 }, model: "weidner").Age,
            Is.EqualTo(35.345).Within(1e-12));
        Assert.That(AnnotationTools.ZhangEpigeneticAge([new() { ["cg1"] = 0.1, ["cg2"] = 0.9 }, new() { ["cg1"] = 0.2, ["cg2"] = 0.7 }]).Ages,
            Is.EqualTo(new double?[] { 65.79295, 65.79295 }));
        Assert.That(AnnotationTools.DunedinPace([new() { ["cg1"] = 0.1 }]).Pace, Is.EqualTo(new double?[] { null }));
    }
}
