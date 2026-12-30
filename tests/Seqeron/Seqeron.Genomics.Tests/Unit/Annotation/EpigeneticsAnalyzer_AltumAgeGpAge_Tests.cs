// EPIGEN-AGE-001 — AltumAge and GP-age (audit R6-A5.4).
// Oracle (TestData/Epigenetics/altumage_gpage_oracle.tsv; tools/review/oracles/B15/otherclocks_r6/gen_altumage_gpage_oracle.py): AltumAge = the
// unmodified biolearn 0.10.1 ModelGallery (torch 2.16, float32) on the deterministic profiles of the other clock tests; GP-age = the GPy
// prediction formula (numpy / scipy float64; GPy 1.13 does not import under numpy 2.5).

using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.EpigeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
[Category("EPIGEN-AGE-001")]
public class EpigeneticsAnalyzer_AltumAgeGpAge_Tests
{
    private static uint Fnv1a(string s)
    {
        uint h = 2166136261;
        foreach (char c in s) { h ^= c; h *= 16777619; }
        return h;
    }

    private static double Beta(string cpg, int s) => (uint)((ulong)Fnv1a($"{cpg}|{s}") * 2654435761UL & 0xFFFFFFFFUL) / 4294967296.0;

    private static Dictionary<string, double> Full(IEnumerable<string> cpgs, int s) => cpgs.ToDictionary(c => c, c => Beta(c, s), StringComparer.Ordinal);

    private static Dictionary<string, double> Missing(IEnumerable<string> cpgs, int s, bool absentOnly = false)
    {
        var map = new Dictionary<string, double>(StringComparer.Ordinal);
        foreach (var c in cpgs)
        {
            uint m = Fnv1a(c) % 4;
            if (m == 0) continue;
            map[c] = m == 1 && !absentOnly ? double.NaN : Beta(c, s);
        }

        return map;
    }

    private static readonly Lazy<Dictionary<(string Clock, string Case), double>> Oracle = new(() =>
    {
        using var reader = new StreamReader(typeof(EpigeneticsAnalyzer_AltumAgeGpAge_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.altumage_gpage_oracle.tsv")!);
        var table = new Dictionary<(string, string), double>();
        reader.ReadLine();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            var f = line.Split('\t');
            table[(f[0], f[1])] = double.Parse(f[2], CultureInfo.InvariantCulture);
        }

        return table;
    });

    private static double Expected(string clock, string label) => Oracle.Value[(clock, label)];

    [Test]
    public void AltumAge_Cpgs_AreThe20318OfTheModel()
    {
        Assert.That(AltumAgeCpGs, Has.Count.EqualTo(20318));
        Assert.That(AltumAgeCpGs[0], Is.EqualTo("cg00000292"));
        var centers = GetAltumAgeCenters();
        Assert.That(centers["cg00000292"], Is.EqualTo(0.7598633952352156).Within(1e-7), "float32 centre of biolearn AltumAge.csv");
    }

    [Test]
    public void AltumAge_CompleteProfiles_EqualBiolearn()
    {
        // torch computes in float32 (BLAS order of summation); the same network in float32 here agrees to ~1e-4 years
        for (int s = 0; s < 3; s++)
            Assert.That(CalculateAltumAge(Full(AltumAgeCpGs, s)), Is.EqualTo(Expected("altumage", $"full{s}")).Within(2e-3), $"full{s}");
    }

    [Test]
    public void AltumAge_MissingCpGs_AreHandledAsBiolearn()
    {
        var profile = Missing(AltumAgeCpGs, 3);
        Assert.That(CalculateAltumAge(profile), Is.EqualTo(Expected("altumage", "miss450")).Within(2e-3), "sesame_450k hybrid imputation");
        Assert.That(CalculateAltumAge(profile, referencePlatform: ClockReferencePlatform.Epic), Is.EqualTo(Expected("altumage", "missepic")).Within(2e-3), "EPIC medians");
        Assert.That(CalculateAltumAge(profile, ClockMissingCpGHandling.Skip), Is.EqualTo(Expected("altumage", "miss_none")).Within(2e-3), "imputation none: NaN -> 0");
        var absent = Missing(AltumAgeCpGs, 3, absentOnly: true);
        Assert.That(CalculateAltumAge(absent, ClockMissingCpGHandling.Skip), Is.EqualTo(Expected("altumage", "abs_none")).Within(2e-3), "imputation none: absent -> 0");
        Assert.That(CalculateAltumAge(absent, referenceMeans: GetAltumAgeCenters()), Is.EqualTo(Expected("altumage", "abs_center")).Within(2e-3), "altumage_center");
        Assert.Throws<ArgumentException>(() => CalculateAltumAge(profile, ClockMissingCpGHandling.Throw));
    }

    public static IEnumerable<TestCaseData> GpModels() => new (GpAgeModel Model, string Key, int Count)[]
    {
        (GpAgeModel.Cpgs10, "10", 10), (GpAgeModel.Cpgs30, "30", 30), (GpAgeModel.Cpgs71, "71", 71),
        (GpAgeModel.ModelA, "a", 18), (GpAgeModel.ModelB, "b", 32), (GpAgeModel.ModelC, "c", 21),
    }.Select(m => new TestCaseData(m.Model, m.Key, m.Count).SetName($"GP-age {m.Key}"));

    [TestCaseSource(nameof(GpModels))]
    public void GpAge_EqualsTheGpyPosteriorMean(GpAgeModel model, string key, int count)
    {
        var cpgs = GetGpAgeCpGs(model);
        Assert.That(cpgs, Has.Count.EqualTo(count));
        for (int s = 0; s < 3; s++)
            Assert.That(CalculateGpAge(model, Full(cpgs, s)), Is.EqualTo(Expected($"gpage_{key}", $"full{s}")).Within(1e-8), $"full{s}");
        var profile = Missing(cpgs, 3);
        Assert.That(CalculateGpAge(model, profile), Is.EqualTo(Expected($"gpage_{key}", "miss450")).Within(1e-8), "Sesame 450K medians");
        Assert.That(CalculateGpAge(model, profile, referencePlatform: ClockReferencePlatform.Epic), Is.EqualTo(Expected($"gpage_{key}", "missepic")).Within(1e-8), "EPIC medians");
        Assert.That(CalculateGpAge(model, profile, ClockMissingCpGHandling.Skip), Is.EqualTo(Expected($"gpage_{key}", "skip")).Within(1e-8), "training mean");
    }

    [Test]
    public void GpAge_Preconditions()
    {
        Assert.Throws<ArgumentException>(() => CalculateGpAge(GpAgeModel.Cpgs10, new Dictionary<string, double> { ["cg00000029"] = 0.5 }, ClockMissingCpGHandling.Skip), "none of the CpGs");
        Assert.Throws<ArgumentException>(() => CalculateGpAge(GpAgeModel.Cpgs10, new Dictionary<string, double>(), ClockMissingCpGHandling.Throw));
        Assert.Throws<ArgumentOutOfRangeException>(() => GetGpAgeCpGs((GpAgeModel)99));
    }
}
