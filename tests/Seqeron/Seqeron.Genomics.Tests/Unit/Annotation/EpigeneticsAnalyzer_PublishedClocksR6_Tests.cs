// EPIGEN-AGE-001 — further published clocks of the biolearn / pyaging catalogues (audit R6-A5): Bohlin, Knight, Lee x3, Mayne, Zhang 2017
// mortality score, DunedinPoAm38, HRSInCHPhenoAge, Ying x3, EpiTOC1, EpiTOC2, MiAge, StocH / StocP / StocZ, DNAmClockCortical, Zhang 2019 BLUP.
// Evidence: docs/Evidence/EPIGEN-AGE-001-Evidence.md   TestSpec: tests/TestSpecs/EPIGEN-AGE-001.md
//
// Locked values: TestData/Epigenetics/published_clocks_r6_oracle.tsv (tools/review/oracles/B15/otherclocks_r6/gen_published_clocks_r6_oracle.py): the
// unmodified biolearn 0.10.1 ModelGallery (linear clocks, EpiTOC2, MiAge), the authors' R code (pred.R BLUP, PoAmProjector, EpiMitClocks
// epiTOC1, meffonym miage) on the deterministic profiles beta(cpg, s) = ((FNV-1a32("cpg|s") * 2654435761) mod 2^32) / 2^32.
// biolearn's Knight intercept is the rounded 41.7; the oracle patches it to the 41.72579759 of the paper's Additional file 3.

using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.EpigeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
[Category("EPIGEN-AGE-001")]
public class EpigeneticsAnalyzer_PublishedClocksR6_Tests
{
    private static uint Fnv1a(string s)
    {
        uint h = 2166136261;
        foreach (char c in s) { h ^= c; h *= 16777619; }
        return h;
    }

    private static double Beta(string cpg, int s) => (uint)((ulong)Fnv1a($"{cpg}|{s}") * 2654435761UL & 0xFFFFFFFFUL) / 4294967296.0;

    private static Dictionary<string, double> Full(IEnumerable<string> cpgs, int s) => cpgs.ToDictionary(c => c, c => Beta(c, s), StringComparer.Ordinal);

    private static Dictionary<string, double> Missing(IEnumerable<string> cpgs, int s)
    {
        var map = new Dictionary<string, double>(StringComparer.Ordinal);
        foreach (var c in cpgs)
        {
            uint m = Fnv1a(c) % 4;
            if (m == 0) continue;
            map[c] = m == 1 ? double.NaN : Beta(c, s);
        }

        return map;
    }

    private static readonly Lazy<List<(string Clock, string Case, double Value, string Reference)>> Oracle = new(() =>
    {
        var asm = typeof(EpigeneticsAnalyzer_PublishedClocksR6_Tests).Assembly;
        using var reader = new StreamReader(asm.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.published_clocks_r6_oracle.tsv")!);
        var rows = new List<(string, string, double, string)>();
        reader.ReadLine();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            var f = line.Split('\t');
            rows.Add((f[0], f[1], double.Parse(f[2], CultureInfo.InvariantCulture), f[3]));
        }

        return rows;
    });

    private static double Expected(string clock, string label, string reference = "biolearn") =>
        Oracle.Value.Single(r => r.Clock == clock && r.Case == label && r.Reference.StartsWith(reference, StringComparison.Ordinal)).Value;

    private static void AssertClose(double actual, double expected, string message, double relative = 1e-9) =>
        Assert.That(actual, Is.EqualTo(expected).Within(relative * Math.Max(1, Math.Abs(expected))), message);

    public static readonly (FurtherPublishedClock Clock, string Key, int Count)[] LinearClocks =
    [
        (FurtherPublishedClock.Bohlin, "bohlin", 251), (FurtherPublishedClock.Knight, "knight", 148),
        (FurtherPublishedClock.LeeControl, "lee_control", 546), (FurtherPublishedClock.LeeRobust, "lee_robust", 558),
        (FurtherPublishedClock.LeeRefinedRobust, "lee_refined_robust", 395), (FurtherPublishedClock.Mayne, "mayne", 62),
        (FurtherPublishedClock.ZhangMortality, "zhang_mortality", 10), (FurtherPublishedClock.DunedinPoAm38, "dunedinpoam38", 46),
        (FurtherPublishedClock.HrsInChPhenoAge, "hrsinch_phenoage", 959), (FurtherPublishedClock.YingAdaptAge, "ying_adaptage", 999),
        (FurtherPublishedClock.YingCausAge, "ying_causage", 585), (FurtherPublishedClock.YingDamAge, "ying_damage", 1089),
        (FurtherPublishedClock.EpiToc1, "epitoc1", 385), (FurtherPublishedClock.StocH, "stoch", 353),
        (FurtherPublishedClock.StocP, "stocp", 513), (FurtherPublishedClock.StocZ, "stocz", 514),
        (FurtherPublishedClock.DnamClockCortical, "dnamclockcortical", 347),
    ];

    public static IEnumerable<TestCaseData> LinearCases() => LinearClocks.Select(c => new TestCaseData(c.Clock, c.Key, c.Count).SetName($"{c.Key}"));

    [TestCaseSource(nameof(LinearCases))]
    public void Table_HasThePublishedSize(FurtherPublishedClock clock, string key, int count) =>
        Assert.That(GetFurtherClockCoefficients(clock), Has.Count.EqualTo(count), key);

    [TestCaseSource(nameof(LinearCases))]
    public void CompleteProfiles_EqualBiolearn(FurtherPublishedClock clock, string key, int count)
    {
        var cpgs = GetFurtherClockCoefficients(clock).Keys;
        for (int s = 0; s < 3; s++)
            AssertClose(CalculateFurtherClock(clock, Full(cpgs, s)), Expected(key, $"full{s}"), $"{key} full{s}");
    }

    [TestCaseSource(nameof(LinearCases))]
    public void MissingCpGs_AreImputedWithTheSesameMedians_AsBiolearn(FurtherPublishedClock clock, string key, int count)
    {
        var cpgs = GetFurtherClockCoefficients(clock).Keys;
        var profile = Missing(cpgs, 3);
        // biolearn's default reference is Sesame for every clock; DunedinPoAm38 and DNAmClockCortical default to the authors' references,
        // so the Sesame vector is passed explicitly for them
        var h450 = GetExtendedClockReferenceMedians(ClockReferencePlatform.Hm450);
        var epic = GetExtendedClockReferenceMedians(ClockReferencePlatform.Epic);
        AssertClose(CalculateFurtherClock(clock, profile, referenceMeans: h450), Expected(key, "miss450"), $"{key} miss450");
        AssertClose(CalculateFurtherClock(clock, profile, referenceMeans: epic, referencePlatform: ClockReferencePlatform.Epic),
            Expected(key, "missepic"), $"{key} missepic");
        if (key is not ("dunedinpoam38" or "dnamclockcortical"))
        {
            AssertClose(CalculateFurtherClock(clock, profile), Expected(key, "miss450"), $"{key} default reference");
            AssertClose(CalculateFurtherClock(clock, profile, referencePlatform: ClockReferencePlatform.Epic), Expected(key, "missepic"), $"{key} epic platform");
        }
    }

    [TestCaseSource(nameof(LinearCases))]
    public void ThrowHandling_NamesTheMissingCpGs(FurtherPublishedClock clock, string key, int count)
    {
        var cpgs = GetFurtherClockCoefficients(clock).Keys;
        var profile = Missing(cpgs, 3);
        bool anyMissing = cpgs.Any(c => !profile.TryGetValue(c, out double v) || double.IsNaN(v));
        if (anyMissing)
            Assert.Throws<ArgumentException>(() => CalculateFurtherClock(clock, profile, ClockMissingCpGHandling.Throw), key);
        else
            Assert.DoesNotThrow(() => CalculateFurtherClock(clock, profile, ClockMissingCpGHandling.Throw), key);
    }

    [Test]
    public void Intercepts_ArePrimarySourceValues()
    {
        Assert.That(GetFurtherClockIntercept(FurtherPublishedClock.Knight), Is.EqualTo(41.72579759), "Genome Biol 2016 Additional file 3 (biolearn rounds to 41.7)");
        Assert.That(GetFurtherClockIntercept(FurtherPublishedClock.Bohlin), Is.EqualTo(277.2421));
        Assert.That(GetFurtherClockIntercept(FurtherPublishedClock.Mayne), Is.EqualTo(24.99026));
        Assert.That(GetFurtherClockIntercept(FurtherPublishedClock.DunedinPoAm38), Is.EqualTo(-0.0692980470852994), "PoAmProjector sysdata (biolearn -0.06929805)");
        Assert.That(GetFurtherClockIntercept(FurtherPublishedClock.DnamClockCortical), Is.EqualTo(0.577682570446177));
        Assert.That(GetFurtherClockIntercept(FurtherPublishedClock.StocH), Is.EqualTo(59.8015666314217));
        Assert.That(GetFurtherClockIntercept(FurtherPublishedClock.ZhangMortality), Is.Zero);
    }

    [Test]
    public void ZhangMortality_CoefficientsAreTheSupplementaryFormula()
    {
        // Zhang et al. 2017 Nat Commun 8:14617, Supplementary Information: cg01612140*(-0.38253) + cg05575921*(-0.92224) + ...
        var c = GetFurtherClockCoefficients(FurtherPublishedClock.ZhangMortality);
        Assert.That(c["cg01612140"], Is.EqualTo(-0.38253));
        Assert.That(c["cg05575921"], Is.EqualTo(-0.92224));
        Assert.That(c["cg08362785"], Is.EqualTo(2.71749));
        Assert.That(c["cg24704287"], Is.EqualTo(-2.98637));
        Assert.That(c["cg25983901"], Is.EqualTo(-1.80325));
    }

    [Test]
    public void EpiToc1_Skip_IsTheAuthorsMeanOverThePresentCpGs()
    {
        var cpgs = GetFurtherClockCoefficients(FurtherPublishedClock.EpiToc1).Keys;
        var profile = Missing(cpgs, 3);
        double authors = Oracle.Value.Single(r => r.Clock == "epitoc1" && r.Case == "skip").Value;
        AssertClose(CalculateFurtherClock(FurtherPublishedClock.EpiToc1, profile, ClockMissingCpGHandling.Skip), authors, "epiTOC1 colMeans(na.rm=TRUE)");
        for (int s = 0; s < 3; s++)
            AssertClose(CalculateFurtherClock(FurtherPublishedClock.EpiToc1, Full(cpgs, s)), Oracle.Value.Single(r => r.Clock == "epitoc1" && r.Case == $"full{s}" && r.Reference.StartsWith("authors")).Value, "authors full");
    }

    // ---------------- EpiTOC2 / MiAge ----------------

    [Test]
    public void EpiToc2_Parameters_AreThePublishedPairs()
    {
        Assert.That(EpiToc2Parameters, Has.Count.EqualTo(163));
        Assert.That(EpiToc2Parameters[0], Is.EqualTo(("cg00043095", 5e-05, 0.02)));
        Assert.That(EpiToc2Parameters[1], Is.EqualTo(("cg00347369", 5e-05, 0.05)));
    }

    [Test]
    public void EpiToc2_EqualsBiolearnAndTheAuthorsCode()
    {
        var cpgs = EpiToc2Parameters.Select(p => p.Cpg).ToList();
        for (int s = 0; s < 3; s++)
        {
            double actual = CalculateEpiToc2(Full(cpgs, s));
            AssertClose(actual, Expected("epitoc2", $"full{s}"), $"biolearn full{s}", 1e-12);
            AssertClose(actual, Oracle.Value.Single(r => r.Clock == "epitoc2" && r.Case == $"full{s}" && r.Reference.StartsWith("authors")).Value, $"authors full{s}", 1e-12);
        }

        var profile = Missing(cpgs, 3);
        AssertClose(CalculateEpiToc2(profile), Expected("epitoc2", "miss450"), "miss450", 1e-12);
        AssertClose(CalculateEpiToc2(profile, referencePlatform: ClockReferencePlatform.Epic), Expected("epitoc2", "missepic"), "missepic", 1e-12);
    }

    [Test]
    public void EpiToc2_Skip_AveragesThePresentCpGs_AndNothingPresentIsNaN()
    {
        // The authors' epiTOC2 passes NA through "%*%" (their na.rm is ineffective, the oracle returns NA); Skip applies the intended na.rm mean.
        var cpgs = EpiToc2Parameters.Select(p => p.Cpg).ToList();
        var profile = Missing(cpgs, 3).Where(kv => !double.IsNaN(kv.Value)).ToDictionary(kv => kv.Key, kv => kv.Value);
        double hand = 2.0 * EpiToc2Parameters.Where(p => profile.ContainsKey(p.Cpg)).Average(p => (profile[p.Cpg] - p.Beta0) / (p.Delta * (1 - p.Beta0)));
        AssertClose(CalculateEpiToc2(profile, ClockMissingCpGHandling.Skip), hand, "mean over the present CpGs", 1e-12);
        Assert.That(CalculateEpiToc2(new Dictionary<string, double>(), ClockMissingCpGHandling.Skip), Is.NaN);
        Assert.Throws<ArgumentException>(() => CalculateEpiToc2(profile, ClockMissingCpGHandling.Throw));
    }

    [Test]
    public void MiAge_Parameters_ArePublished()
    {
        Assert.That(MiAgeParameters, Has.Count.EqualTo(268));
        Assert.That(MiAgeParameters[0], Is.EqualTo(("cg11823511", 0.997532178573722, 0.521451605677157, -0.354770518960769)));
    }

    [Test]
    public void MiAge_EqualsBiolearnAndTheAuthorsOptimiser()
    {
        var cpgs = MiAgeParameters.Select(p => p.Cpg).ToList();
        for (int s = 0; s < 3; s++)
        {
            double actual = CalculateMiAge(Full(cpgs, s));
            AssertClose(actual, Expected("miage", $"full{s}"), $"biolearn full{s}", 1e-7);
            AssertClose(actual, Oracle.Value.Single(r => r.Clock == "miage" && r.Case == $"full{s}" && r.Reference.StartsWith("authors")).Value, $"L-BFGS-B full{s}", 1e-6);
        }

        var profile = Missing(cpgs, 3);
        AssertClose(CalculateMiAge(profile), Expected("miage", "miss450"), "miss450", 1e-7);
        AssertClose(CalculateMiAge(profile, referencePlatform: ClockReferencePlatform.Epic), Expected("miage", "missepic"), "missepic", 1e-7);
        AssertClose(CalculateMiAge(profile, ClockMissingCpGHandling.Skip), Oracle.Value.Single(r => r.Clock == "miage" && r.Case == "skip").Value, "na.rm objective", 1e-6);
    }

    // ---------------- Zhang 2019 BLUP ----------------

    [Test]
    public void ZhangBlup_Table_IsTheAuthorsBlupCoef()
    {
        Assert.That(ZhangBlupCoefficients, Has.Count.EqualTo(319607));
        Assert.That(ZhangBlupIntercept, Is.EqualTo(91.15396));
        Assert.That(ZhangBlupCoefficients["cg18478105"], Is.EqualTo(-0.0111273609907262));
    }

    [Test]
    public void ZhangBlup_Cohort_EqualsPredR()
    {
        // 6,000 BLUP CpGs + 300 filler probes, 3 samples, probe-wise missing values (gen_published_clocks_r6_oracle.py)
        var all = ZhangBlupCoefficients.Keys.ToList();
        var pick = all.Where((_, i) => i % 53 == 0).Take(6000).Concat(Enumerable.Range(0, 300).Select(i => $"cgF{i:00000}"))
            .Where(p => Fnv1a(p) % 40 != 0).ToList();
        var samples = Enumerable.Range(0, 3).Select(s => (IReadOnlyDictionary<string, double>)pick.ToDictionary(p => p, p =>
            (s == 1 && Fnv1a(p) % 7 == 0) || (s == 2 && Fnv1a(p) % 13 == 0) ? double.NaN : Beta(p, s), StringComparer.Ordinal)).ToList();
        var ages = CalculateZhangBlupAges(samples);
        for (int s = 0; s < 3; s++)
            AssertClose(ages[s], Oracle.Value.Single(r => r.Clock == "zhang_blup" && r.Case == $"cohort_S{s}").Value, $"S{s}", 1e-10);
        Assert.Throws<ArgumentException>(() => CalculateZhangBlupAges(samples, ClockMissingCpGHandling.Throw));
        Assert.Throws<ArgumentException>(() => CalculateZhangBlupAges(samples, ClockMissingCpGHandling.ImputeReferenceMeans));
    }

    // ---------------- DunedinPoAm38 cohort ----------------

    [Test]
    public void DunedinPoAm38_Cohort_EqualsPoAmProjector()
    {
        var gold = GetFurtherClockCoefficients(FurtherPublishedClock.DunedinPoAm38).Keys.ToHashSet();
        var names = gold.Concat(Enumerable.Range(0, 300).Select(i => $"cgF{i:00000}")).ToList();
        Dictionary<string, double> Sample(int s) => names.Select(p =>
        {
            uint h = Fnv1a(p);
            bool g = gold.Contains(p);
            bool na = (g && s == 5 && h % 3 == 0) || (g && s == 2 && h % 17 == 0) || (g && h % 29 == 0 && s is 0 or 1 or 2 or 3);
            return (p, v: na ? double.NaN : Beta(p, s));
        }).ToDictionary(t => t.p, t => t.v, StringComparer.Ordinal);
        var scores = CalculateDunedinPoAm38(Enumerable.Range(0, 6).Select(s => (IReadOnlyDictionary<string, double>)Sample(s)).ToList());
        for (int s = 0; s < 6; s++)
        {
            double expected = Oracle.Value.Single(r => r.Clock == "dunedinpoam38_cohort" && r.Case == $"S{s}").Value;
            if (double.IsNaN(expected)) Assert.That(scores[s], Is.NaN, $"S{s}");
            else AssertClose(scores[s], expected, $"S{s}", 1e-12);
        }
    }

    [Test]
    public void DunedinPoAm38_TooFewProbes_AllNaN_AndArgumentChecks()
    {
        var one = new Dictionary<string, double> { ["cg02582848"] = 0.5 };
        Assert.That(CalculateDunedinPoAm38([one]), Is.All.NaN);
        Assert.Throws<ArgumentException>(() => CalculateDunedinPoAm38([]));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateDunedinPoAm38([one], 0));
    }

    [Test]
    public void ExtendedReference_CoversEveryEmbeddedClock()
    {
        var h450 = GetExtendedClockReferenceMedians(ClockReferencePlatform.Hm450);
        var epic = GetExtendedClockReferenceMedians(ClockReferencePlatform.Epic);
        foreach (var (clock, key, _) in LinearClocks)
            Assert.That(GetFurtherClockCoefficients(clock).Keys.Where(c => !h450.ContainsKey(c)), Is.Empty, key);
        Assert.That(h450.Keys.Intersect(GetPublishedClockReferenceMedians(ClockReferencePlatform.Hm450).Keys).Count(), Is.EqualTo(1400));
        Assert.That(epic.Count, Is.EqualTo(h450.Count), "EPIC vector is completed with 450K medians");
        Assert.Throws<ArgumentOutOfRangeException>(() => GetExtendedClockReferenceMedians((ClockReferencePlatform)9));
    }

    [Test]
    public void Cortical_DefaultReference_IsTheAuthorsCorticalMeans()
    {
        var cpgs = GetFurtherClockCoefficients(FurtherPublishedClock.DnamClockCortical).Keys.ToList();
        var profile = cpgs.Skip(1).ToDictionary(c => c, c => 0.5);
        var withDefault = CalculateFurtherClock(FurtherPublishedClock.DnamClockCortical, profile);
        profile[cpgs[0]] = 0.216116176865395;   // Ref_DNAm_brain_values of cg00059225
        double explicitRef = CalculateFurtherClock(FurtherPublishedClock.DnamClockCortical, profile, ClockMissingCpGHandling.Throw);
        AssertClose(withDefault, explicitRef, "authors' reference for cg00059225", 1e-12);
    }
}
