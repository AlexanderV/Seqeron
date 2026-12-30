// EPIGEN-AGE-001 — further published epigenetic clocks (audit R5-A7): Hannum 2013, Weidner 2014, Vidal-Bralo 2016, Lin 2016,
// PedBE 2019, DNAm telomere length 2019, Zhang 2019 elastic net, GrimAge / GrimAge2 and DunedinPACE.
// Evidence: docs/Evidence/EPIGEN-AGE-001-Evidence.md   TestSpec: tests/TestSpecs/EPIGEN-AGE-001.md
//
// Locked values: TestData/Epigenetics/published_clocks_oracle.tsv (tools/review/oracles/B15/otherclocks/*): the unmodified biolearn 0.10.1
// models (linear clocks, GrimAge V1/V2), the PedBE.Md code of kobor-lab (R), the authors' pred.R of Zhang 2019 and the official
// PACEProjector of the DunedinPACE R package (preprocessCore 1.68.0 built from source), run on the deterministic profiles
// beta(cpg, s) = ((FNV-1a32("cpg|s") * 2654435761) mod 2^32) / 2^32. pyaging 0.6.6 (float32) agrees with every row to <= 4e-6.

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using System.Globalization;
using Seqeron.Genomics.Annotation;

[TestFixture]
public class EpigeneticsAnalyzer_PublishedClocks_Tests
{
    // ---------------- deterministic inputs (same formula as otherclocks_common.py) ----------------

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

    private static double Beta(string cpg, int s) =>
        (uint)((ulong)Fnv1a($"{cpg}|{s}") * 2654435761UL & 0xFFFFFFFFUL) / 4294967296.0;

    private static Dictionary<string, double> Full(IEnumerable<string> cpgs, int s) =>
        cpgs.ToDictionary(c => c, c => Beta(c, s), StringComparer.Ordinal);

    // "miss" case: absent when h % 4 == 0, NaN when h % 4 == 1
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

    private static readonly Lazy<Dictionary<(string Clock, string Case), double>> Oracle = new(() =>
    {
        var asm = typeof(EpigeneticsAnalyzer_PublishedClocks_Tests).Assembly;
        string resource = asm.GetManifestResourceNames().Single(n => n.EndsWith("published_clocks_oracle.tsv", StringComparison.Ordinal));
        using var reader = new StreamReader(asm.GetManifestResourceStream(resource)!);
        var table = new Dictionary<(string, string), double>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t');
            table[(f[0], f[1])] = double.Parse(f[2], CultureInfo.InvariantCulture);
        }

        return table;
    });

    private static double Expected(string clock, string label) => Oracle.Value[(clock, label)];

    private static void AssertClose(double actual, double expected, string message) =>
        Assert.That(actual, Is.EqualTo(expected).Within(1e-9 * Math.Max(1, Math.Abs(expected))), message);

    // ---------------- the published tables ----------------

    [Test]
    public void Tables_HaveThePublishedSizesAndSpotValues()
    {
        Assert.That(EpigeneticsAnalyzer.HannumCoefficients, Has.Count.EqualTo(71));
        Assert.That(EpigeneticsAnalyzer.WeidnerCoefficients, Has.Count.EqualTo(3));
        Assert.That(EpigeneticsAnalyzer.VidalBraloCoefficients, Has.Count.EqualTo(8));
        Assert.That(EpigeneticsAnalyzer.LinCoefficients, Has.Count.EqualTo(99));
        Assert.That(EpigeneticsAnalyzer.PedBeCoefficients, Has.Count.EqualTo(94));
        Assert.That(EpigeneticsAnalyzer.DnamTelomereLengthCoefficients, Has.Count.EqualTo(140));
        Assert.That(EpigeneticsAnalyzer.ZhangElasticNetCoefficients, Has.Count.EqualTo(514));
        Assert.That(EpigeneticsAnalyzer.DunedinPaceCoefficients, Has.Count.EqualTo(173));
        Assert.That(EpigeneticsAnalyzer.DunedinPaceGoldStandardMeans, Has.Count.EqualTo(20000));

        // Hannum Mol Cell 2013 Supplementary Table S3 (sheet Model_PrimaryData), first rows
        Assert.That(EpigeneticsAnalyzer.HannumCoefficients["cg20822990"], Is.EqualTo(-15.7));
        Assert.That(EpigeneticsAnalyzer.HannumCoefficients["cg22512670"], Is.EqualTo(1.05));
        Assert.That(EpigeneticsAnalyzer.HannumCoefficients["cg25410668"], Is.EqualTo(3.87));
        // Weidner Genome Biol 2014: 38.0 - 26.4 a - 23.7 b + 164.7 g
        Assert.That(EpigeneticsAnalyzer.WeidnerCoefficients, Is.EquivalentTo(new Dictionary<string, double>
        {
            ["cg02228185"] = -26.4, ["cg25809905"] = -23.7, ["cg17861230"] = 164.7,
        }));
        // Vidal-Bralo Front Genet 2016, Table 2
        Assert.That(EpigeneticsAnalyzer.VidalBraloCoefficients, Is.EquivalentTo(new Dictionary<string, double>
        {
            ["cg16386080"] = 59.5, ["cg24768561"] = 33.9, ["cg19761273"] = -44.0, ["cg25809905"] = -19.7,
            ["cg09809672"] = -22.8, ["cg02228185"] = -16.8, ["cg17471102"] = -17.7, ["cg10917602"] = -11.4,
        }));
        // PedBE datcoefInteresting94.csv and Zhang en.coef, first rows
        Assert.That(EpigeneticsAnalyzer.PedBeCoefficients["cg00059225"], Is.EqualTo(0.0219600198215774));
        Assert.That(EpigeneticsAnalyzer.PedBeCoefficients["cg00085493"], Is.EqualTo(-0.100396107360814));
        Assert.That(EpigeneticsAnalyzer.ZhangElasticNetCoefficients["cg24611351"], Is.EqualTo(-0.00181074334141296));
        Assert.That(EpigeneticsAnalyzer.ZhangElasticNetCoefficients["cg24173182"], Is.EqualTo(-0.203954554944647));
        // DunedinPACE official sysdata: first weights
        Assert.That(EpigeneticsAnalyzer.DunedinPaceCoefficients["cg00112187"], Is.EqualTo(-0.13975931023825));
        Assert.That(EpigeneticsAnalyzer.DunedinPaceCoefficients["cg00151250"], Is.EqualTo(0.152307668668693));
    }

    [Test]
    public void Intercepts_AreTheValueOfAZeroProfile()
    {
        // With every β = 0 a clock returns its intercept (transformed where the clock has a transform).
        static Dictionary<string, double> Zero(IEnumerable<string> cpgs) => cpgs.ToDictionary(c => c, _ => 0.0);
        Assert.That(EpigeneticsAnalyzer.CalculateHannumAge(Zero(EpigeneticsAnalyzer.HannumCoefficients.Keys)), Is.EqualTo(EpigeneticsAnalyzer.HannumIntercept));
        Assert.That(EpigeneticsAnalyzer.CalculateWeidnerAge(Zero(EpigeneticsAnalyzer.WeidnerCoefficients.Keys)), Is.EqualTo(38.0));
        Assert.That(EpigeneticsAnalyzer.CalculateVidalBraloAge(Zero(EpigeneticsAnalyzer.VidalBraloCoefficients.Keys)), Is.EqualTo(84.7));
        Assert.That(EpigeneticsAnalyzer.CalculateLinAge(Zero(EpigeneticsAnalyzer.LinCoefficients.Keys)), Is.EqualTo(EpigeneticsAnalyzer.LinIntercept));
        Assert.That(EpigeneticsAnalyzer.CalculateDnamTelomereLength(Zero(EpigeneticsAnalyzer.DnamTelomereLengthCoefficients.Keys)),
            Is.EqualTo(EpigeneticsAnalyzer.DnamTelomereLengthIntercept));
        Assert.That(EpigeneticsAnalyzer.CalculatePedBeAge(Zero(EpigeneticsAnalyzer.PedBeCoefficients.Keys)),
            Is.EqualTo(EpigeneticsAnalyzer.HorvathAntiTransform(EpigeneticsAnalyzer.PedBeIntercept)).Within(1e-12));
        Assert.That(EpigeneticsAnalyzer.PedBeIntercept, Is.EqualTo(-2.09734933574694), "authors' datcoefInteresting94.csv, not the rounded -2.1");
        Assert.That(EpigeneticsAnalyzer.LinIntercept, Is.EqualTo(12.2169841));
        Assert.That(EpigeneticsAnalyzer.DnamTelomereLengthIntercept, Is.EqualTo(7.924780053));
        Assert.That(EpigeneticsAnalyzer.ZhangElasticNetIntercept, Is.EqualTo(65.79295));
        Assert.That(EpigeneticsAnalyzer.DunedinPaceIntercept, Is.EqualTo(-1.9498585554021499));
    }

    // ---------------- linear clocks vs biolearn / PedBE.Md ----------------

    private static IEnumerable<TestCaseData> LinearClocks()
    {
        yield return new TestCaseData("hannum", (Func<IReadOnlyDictionary<string, double>, EpigeneticsAnalyzer.ClockMissingCpGHandling, IReadOnlyDictionary<string, double>?, EpigeneticsAnalyzer.ClockReferencePlatform, double>)EpigeneticsAnalyzer.CalculateHannumAge, EpigeneticsAnalyzer.HannumCoefficients.Keys).SetName("Hannum");
        yield return new TestCaseData("weidner", (Func<IReadOnlyDictionary<string, double>, EpigeneticsAnalyzer.ClockMissingCpGHandling, IReadOnlyDictionary<string, double>?, EpigeneticsAnalyzer.ClockReferencePlatform, double>)EpigeneticsAnalyzer.CalculateWeidnerAge, EpigeneticsAnalyzer.WeidnerCoefficients.Keys).SetName("Weidner");
        yield return new TestCaseData("vidal_bralo", (Func<IReadOnlyDictionary<string, double>, EpigeneticsAnalyzer.ClockMissingCpGHandling, IReadOnlyDictionary<string, double>?, EpigeneticsAnalyzer.ClockReferencePlatform, double>)EpigeneticsAnalyzer.CalculateVidalBraloAge, EpigeneticsAnalyzer.VidalBraloCoefficients.Keys).SetName("VidalBralo");
        yield return new TestCaseData("lin", (Func<IReadOnlyDictionary<string, double>, EpigeneticsAnalyzer.ClockMissingCpGHandling, IReadOnlyDictionary<string, double>?, EpigeneticsAnalyzer.ClockReferencePlatform, double>)EpigeneticsAnalyzer.CalculateLinAge, EpigeneticsAnalyzer.LinCoefficients.Keys).SetName("Lin");
        yield return new TestCaseData("pedbe", (Func<IReadOnlyDictionary<string, double>, EpigeneticsAnalyzer.ClockMissingCpGHandling, IReadOnlyDictionary<string, double>?, EpigeneticsAnalyzer.ClockReferencePlatform, double>)EpigeneticsAnalyzer.CalculatePedBeAge, EpigeneticsAnalyzer.PedBeCoefficients.Keys).SetName("PedBE");
        yield return new TestCaseData("dnamtl", (Func<IReadOnlyDictionary<string, double>, EpigeneticsAnalyzer.ClockMissingCpGHandling, IReadOnlyDictionary<string, double>?, EpigeneticsAnalyzer.ClockReferencePlatform, double>)EpigeneticsAnalyzer.CalculateDnamTelomereLength, EpigeneticsAnalyzer.DnamTelomereLengthCoefficients.Keys).SetName("DNAmTL");
    }

    [TestCaseSource(nameof(LinearClocks))]
    public void CompleteProfiles_EqualTheReferenceImplementation(
        string clock,
        Func<IReadOnlyDictionary<string, double>, EpigeneticsAnalyzer.ClockMissingCpGHandling, IReadOnlyDictionary<string, double>?, EpigeneticsAnalyzer.ClockReferencePlatform, double> calculate,
        IEnumerable<string> cpgs)
    {
        var ids = cpgs.ToList();
        for (int s = 0; s < 3; s++)
        {
            double actual = calculate(Full(ids, s), EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw, null, EpigeneticsAnalyzer.ClockReferencePlatform.Hm450);
            AssertClose(actual, Expected(clock, $"full{s}"), $"{clock} full{s}");
        }
    }

    [TestCaseSource(nameof(LinearClocks))]
    public void MissingCpGs_AreImputedWithTheSesameMediansOfThePlatform(
        string clock,
        Func<IReadOnlyDictionary<string, double>, EpigeneticsAnalyzer.ClockMissingCpGHandling, IReadOnlyDictionary<string, double>?, EpigeneticsAnalyzer.ClockReferencePlatform, double> calculate,
        IEnumerable<string> cpgs)
    {
        var ids = cpgs.ToList();
        var sample = Missing(ids, 3);
        if (ids.Count >= 20)
            Assert.That(sample.Count < ids.Count && sample.Values.Any(double.IsNaN), Is.True, "the case must omit and blank CpGs");
        // 450K (biolearn's default) and EPIC (medians of EPIC.imputationDefault, completed by the 450K value for the 450K-only CpGs)
        AssertClose(calculate(sample, EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans, null, EpigeneticsAnalyzer.ClockReferencePlatform.Hm450),
            Expected(clock, "miss450"), $"{clock} miss450");
        AssertClose(calculate(sample, EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans, null, EpigeneticsAnalyzer.ClockReferencePlatform.Epic),
            Expected(clock, "missepic"), $"{clock} missepic");
        if (ids.Count >= 20)
            Assert.That(() => calculate(sample, EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw, null, EpigeneticsAnalyzer.ClockReferencePlatform.Hm450),
                NUnit.Framework.Throws.ArgumentException);
    }

    [Test]
    public void PedBe_UsesTheFullPrecisionInterceptNotTheRoundedMinus2Point1()
    {
        var sample = Full(EpigeneticsAnalyzer.PedBeCoefficients.Keys, 0);
        double exact = EpigeneticsAnalyzer.CalculatePedBeAge(sample);
        AssertClose(exact, Expected("pedbe", "full0"), "PedBE.Md");
        // biolearn's anti_trafo(sum - 2.1): a measurable difference of about 0.009 years on this profile
        double sum = EpigeneticsAnalyzer.PedBeCoefficients.Sum(kv => kv.Value * sample[kv.Key]);
        double rounded = EpigeneticsAnalyzer.HorvathAntiTransform(sum - 2.1);
        Assert.That(Math.Abs(exact - rounded), Is.GreaterThan(5e-3));
    }

    [Test]
    public void Skip_IsThePartialSumOverThePresentCpGs()
    {
        // Weidner with the pyrosequenced-site CpG absent: 38.0 - 26.4 a - 23.7 b
        var sample = new Dictionary<string, double> { ["cg02228185"] = 0.5, ["cg25809905"] = 0.25 };
        Assert.That(EpigeneticsAnalyzer.CalculateWeidnerAge(sample, EpigeneticsAnalyzer.ClockMissingCpGHandling.Skip),
            Is.EqualTo(38.0 - 26.4 * 0.5 - 23.7 * 0.25).Within(1e-12));
        Assert.That(() => EpigeneticsAnalyzer.CalculateWeidnerAge(sample, EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => EpigeneticsAnalyzer.CalculateHannumAge(null!), NUnit.Framework.Throws.ArgumentNullException);
        Assert.That(() => EpigeneticsAnalyzer.CalculateLinAge(sample, (EpigeneticsAnalyzer.ClockMissingCpGHandling)9), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
    }

    [Test]
    public void ReferenceMeansCoverEveryClockCpGOfTheNewClocks()
    {
        var m450 = EpigeneticsAnalyzer.GetPublishedClockReferenceMedians(EpigeneticsAnalyzer.ClockReferencePlatform.Hm450);
        var epic = EpigeneticsAnalyzer.GetPublishedClockReferenceMedians(EpigeneticsAnalyzer.ClockReferencePlatform.Epic);
        Assert.That(m450, Has.Count.EqualTo(1400));
        Assert.That(epic, Has.Count.EqualTo(1400), "completed with the 450K median for the 9 450K-only CpGs");
        foreach (var table in new[]
        {
            EpigeneticsAnalyzer.HannumCoefficients, EpigeneticsAnalyzer.WeidnerCoefficients, EpigeneticsAnalyzer.VidalBraloCoefficients,
            EpigeneticsAnalyzer.LinCoefficients, EpigeneticsAnalyzer.PedBeCoefficients, EpigeneticsAnalyzer.DnamTelomereLengthCoefficients,
        })
        {
            Assert.That(table.Keys.Where(k => !m450.ContainsKey(k)), Is.Empty);
        }

        foreach (var version in new[] { EpigeneticsAnalyzer.GrimAgeVersion.V1, EpigeneticsAnalyzer.GrimAgeVersion.V2 })
        {
            var cpgs = EpigeneticsAnalyzer.GetGrimAgeSurrogateModels(version).Values.SelectMany(t => t).Select(t => t.Term).Where(t => t.StartsWith("cg"));
            Assert.That(cpgs.Where(k => !m450.ContainsKey(k)), Is.Empty);
        }

        Assert.That(() => EpigeneticsAnalyzer.GetPublishedClockReferenceMedians((EpigeneticsAnalyzer.ClockReferencePlatform)5), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
    }

    // ---------------- Zhang 2019 ----------------

    private static IReadOnlyList<IReadOnlyDictionary<string, double>> ZhangCohort()
    {
        // pred.R oracle input: the 514 elastic-net CpGs and 300 filler probes; probes with fnv % 40 == 0 are absent from every sample;
        // sample 1 is NaN where fnv % 7 == 0, sample 2 where fnv % 13 == 0.
        var probes = EpigeneticsAnalyzer.ZhangElasticNetCoefficients.Keys.Concat(Enumerable.Range(0, 300).Select(i => $"cgF{i:00000}"))
            .Where(p => Fnv1a(p) % 40 != 0).ToList();
        var cohort = new List<IReadOnlyDictionary<string, double>>();
        for (int s = 0; s < 3; s++)
        {
            cohort.Add(probes.ToDictionary(p => p, p =>
                (s == 1 && Fnv1a(p) % 7 == 0) || (s == 2 && Fnv1a(p) % 13 == 0) ? double.NaN : Beta(p, s), StringComparer.Ordinal));
        }

        cohort.Add(cohort[0]); // pred.R's matrix holds sample 0 twice (its duplicate is the single-sample case); the per-probe means include it
        return cohort;
    }

    [Test]
    public void Zhang_Cohort_EqualsTheAuthorsPredR()
    {
        var cohort = ZhangCohort();
        var ages = EpigeneticsAnalyzer.CalculateZhangElasticNetAges(cohort);
        for (int s = 0; s < 3; s++)
            Assert.That(ages[s], Is.EqualTo(Expected("zhang_en", $"cohort_S{s}")).Within(1e-9), $"S{s}");
        // 514 probes minus the ones that fnv % 40 removed: a partial sum, as pred.R's intersect()
        Assert.That(EpigeneticsAnalyzer.ZhangElasticNetCoefficients.Keys.Count(k => Fnv1a(k) % 40 == 0), Is.GreaterThan(0));
    }

    [Test]
    public void Zhang_SingleSample_EqualsAPredRCohortOfTwoIdenticalSamples()
    {
        // NaN of the single sample: the probe is NA in every sample, so pred.R drops it (the sample-1 pattern of the cohort is not used here)
        var sample = ZhangCohort()[0];
        Assert.That(EpigeneticsAnalyzer.CalculateZhangElasticNetAge(sample), Is.EqualTo(Expected("zhang_en", "single_S0")).Within(1e-9));
        Assert.That(EpigeneticsAnalyzer.CalculateZhangElasticNetAge(sample), Is.EqualTo(EpigeneticsAnalyzer.CalculateZhangElasticNetAges([sample, sample])[1]));
    }

    [Test]
    public void Zhang_StandardisesOverTheWholeProfile_AndGuardsItsArguments()
    {
        var whole = ZhangCohort()[0];
        var onlyClock = whole.Where(kv => EpigeneticsAnalyzer.ZhangElasticNetCoefficients.ContainsKey(kv.Key)).ToDictionary(kv => kv.Key, kv => kv.Value);
        Assert.That(EpigeneticsAnalyzer.CalculateZhangElasticNetAge(onlyClock), Is.Not.EqualTo(EpigeneticsAnalyzer.CalculateZhangElasticNetAge(whole)).Within(1e-3),
            "the z-score uses every probe of the profile");
        Assert.That(() => EpigeneticsAnalyzer.CalculateZhangElasticNetAge(whole, EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => EpigeneticsAnalyzer.CalculateZhangElasticNetAge(whole, EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => EpigeneticsAnalyzer.CalculateZhangElasticNetAges([]), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => EpigeneticsAnalyzer.CalculateZhangElasticNetAge(new Dictionary<string, double> { ["cg1"] = 0.5 }), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => EpigeneticsAnalyzer.CalculateZhangElasticNetAge(new Dictionary<string, double> { ["cg1"] = 0.5, ["cg2"] = double.PositiveInfinity }), NUnit.Framework.Throws.ArgumentException);

        // all CpGs present: Throw passes and equals Skip
        var complete = EpigeneticsAnalyzer.ZhangElasticNetCoefficients.Keys.Concat(Enumerable.Range(0, 100).Select(i => $"cgF{i:00000}"))
            .ToDictionary(p => p, p => Beta(p, 0), StringComparer.Ordinal);
        Assert.That(EpigeneticsAnalyzer.CalculateZhangElasticNetAge(complete, EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw),
            Is.EqualTo(EpigeneticsAnalyzer.CalculateZhangElasticNetAge(complete)));
    }

    // ---------------- GrimAge / GrimAge2 ----------------

    private static readonly double[] GrimAges = [35.5, 62.0, 80.25, 47.0];
    private static readonly bool[] GrimFemale = [true, false, true, false];

    private static IEnumerable<TestCaseData> GrimVersions()
    {
        yield return new TestCaseData(EpigeneticsAnalyzer.GrimAgeVersion.V1, "grimage_v1").SetName("GrimAge V1");
        yield return new TestCaseData(EpigeneticsAnalyzer.GrimAgeVersion.V2, "grimage_v2").SetName("GrimAge2 V2");
    }

    [TestCaseSource(nameof(GrimVersions))]
    public void GrimAge_EqualsBiolearn_ForCompleteSamples_AndImputedSample(EpigeneticsAnalyzer.GrimAgeVersion version, string clock)
    {
        var cpgs = EpigeneticsAnalyzer.GetGrimAgeSurrogateModels(version).Values.SelectMany(t => t).Select(t => t.Term)
            .Where(t => t.StartsWith("cg", StringComparison.Ordinal)).Distinct().ToList();
        var results = new List<EpigeneticsAnalyzer.GrimAgeResult>();
        for (int s = 0; s < 3; s++)
        {
            var result = EpigeneticsAnalyzer.CalculateGrimAge(Full(cpgs, s), GrimAges[s], GrimFemale[s], version, EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw);
            results.Add(result);
            AssertClose(result.DnamGrimAge, Expected(clock, $"s{s}_DNAmGrimAge"), $"s{s} DNAmGrimAge");
            foreach (var (name, value) in result.Surrogates)
                AssertClose(value, Expected(clock, $"s{s}_{name}"), $"s{s} {name}");
        }

        // AgeAccelGrim of the 3-sample cohort (regression of DNAmGrimAge on age)
        var accel = EpigeneticsAnalyzer.CalculateGrimAgeAcceleration(GrimAges[..3], results.Select(r => r.DnamGrimAge).ToArray());
        for (int s = 0; s < 3; s++)
            AssertClose(accel[s], Expected(clock, $"s{s}_AgeAccelGrim"), $"s{s} AgeAccelGrim");

        // sample 3: absent and NaN CpGs, default imputation = biolearn's Sesame-450K hybrid_impute of one sample
        var imputed = EpigeneticsAnalyzer.CalculateGrimAge(Missing(cpgs, 3), GrimAges[3], GrimFemale[3], version);
        AssertClose(imputed.DnamGrimAge, Expected(clock, "s3_DNAmGrimAge"), "s3 DNAmGrimAge (imputed)");
        foreach (var (name, value) in imputed.Surrogates)
            AssertClose(value, Expected(clock, $"s3_{name}"), $"s3 {name}");
        Assert.That(() => EpigeneticsAnalyzer.CalculateGrimAge(Missing(cpgs, 3), GrimAges[3], GrimFemale[3], version, EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw),
            NUnit.Framework.Throws.ArgumentException);
    }

    [Test]
    public void GrimAge_Tables_AndGuards()
    {
        var v1 = EpigeneticsAnalyzer.GetGrimAgeSurrogateModels(EpigeneticsAnalyzer.GrimAgeVersion.V1);
        var v2 = EpigeneticsAnalyzer.GetGrimAgeSurrogateModels(EpigeneticsAnalyzer.GrimAgeVersion.V2);
        Assert.That(v1.Keys, Is.EquivalentTo(new[] { "DNAmGDF15", "DNAmB2M", "DNAmCystatinC", "DNAmTIMP1", "DNAmADM", "DNAmPAI1", "DNAmLeptin", "DNAmPACKYRS" }));
        Assert.That(v2.Keys, Is.EquivalentTo(v1.Keys.Concat(new[] { "DNAmlogCRP", "DNAmlogA1C" })));
        // published component sizes (CpGs + Intercept + Age)
        Assert.That(v1["DNAmADM"], Has.Count.EqualTo(188));
        Assert.That(v1["DNAmGDF15"], Has.Count.EqualTo(139));
        Assert.That(v1["DNAmPACKYRS"], Has.Count.EqualTo(174));
        Assert.That(v2["DNAmlogCRP"], Has.Count.EqualTo(133));
        Assert.That(v1["DNAmGDF15"].First(t => t.Term == "Intercept").Coefficient, Is.EqualTo(1975.79838));
        Assert.That(v2["DNAmGDF15"].First(t => t.Term == "Intercept").Coefficient, Is.EqualTo(1975.79838006581));

        var empty = new Dictionary<string, double>();
        Assert.That(() => EpigeneticsAnalyzer.CalculateGrimAge(null!, 50, true), NUnit.Framework.Throws.ArgumentNullException);
        Assert.That(() => EpigeneticsAnalyzer.CalculateGrimAge(empty, double.NaN, true), NUnit.Framework.Throws.InstanceOf<ArgumentException>());
        Assert.That(() => EpigeneticsAnalyzer.CalculateGrimAge(empty, 50, true, (EpigeneticsAnalyzer.GrimAgeVersion)7), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(() => EpigeneticsAnalyzer.GetGrimAgeSurrogateModels((EpigeneticsAnalyzer.GrimAgeVersion)0), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(() => EpigeneticsAnalyzer.CalculateGrimAgeAcceleration([50.0, 50.0], [60.0, 61.0]), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => EpigeneticsAnalyzer.CalculateGrimAgeAcceleration([50.0], [60.0]), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => EpigeneticsAnalyzer.CalculateGrimAgeAcceleration([50.0, 60.0], [60.0]), NUnit.Framework.Throws.ArgumentException);
        // exact line: zero residuals
        Assert.That(EpigeneticsAnalyzer.CalculateGrimAgeAcceleration([40.0, 50.0, 60.0], [45.0, 55.0, 65.0]), Is.All.EqualTo(0.0).Within(1e-12));
    }

    // ---------------- DunedinPACE ----------------

    private static List<string> GoldProbes() => EpigeneticsAnalyzer.DunedinPaceGoldStandardMeans.Keys.ToList();

    private static List<IReadOnlyDictionary<string, double>> ToSamples(List<string> names, int sampleCount, Func<string, int, double?> value)
    {
        var samples = new List<IReadOnlyDictionary<string, double>>();
        for (int s = 0; s < sampleCount; s++)
        {
            var map = new Dictionary<string, double>(names.Count, StringComparer.Ordinal);
            foreach (var n in names)
            {
                double? v = value(n, s);
                if (v.HasValue) map[n] = v.Value;
                else map[n] = double.NaN;
            }

            samples.Add(map);
        }

        return samples;
    }

    [Test]
    public void DunedinPace_CompleteCohort_EqualsPaceProjector()
    {
        var names = GoldProbes().Concat(Enumerable.Range(0, 300).Select(i => $"cgF{i:00000}")).ToList();
        var scores = EpigeneticsAnalyzer.CalculateDunedinPace(ToSamples(names, 5, (n, s) => Beta(n, s)));
        for (int s = 0; s < 5; s++)
            Assert.That(scores[s], Is.EqualTo(Expected("dunedin_pace", $"A_S{s}")).Within(1e-10), $"A_S{s}");
    }

    [Test]
    public void DunedinPace_MissingProbes_FollowThePackageIncludingItsNaForNonModelProbes()
    {
        // gold probes with fnv % 101 == 0 are absent (gold-standard mean); fnv % 53 == 0 NaN in sample 2 (cohort mean);
        // sample 4 NaN where fnv % 3 == 0 (> 20 % missing: removed -> NaN); fnv % 211 == 0 NaN in samples 0, 1, 3 (present in 1 of the 4 remaining:
        // the Dunedin model mean, or NA for a non-model probe, which the package passes into normalize.quantiles.use.target)
        var gold = GoldProbes();
        var goldSet = gold.ToHashSet();
        var names = gold.Concat(Enumerable.Range(0, 300).Select(i => $"cgF{i:00000}")).Where(p => !(goldSet.Contains(p) && Fnv1a(p) % 101 == 0)).ToList();
        var samples = ToSamples(names, 5, (p, s) =>
        {
            uint h = Fnv1a(p);
            if (s == 4 && h % 3 == 0) return null;
            if (s == 2 && h % 53 == 0) return null;
            if (s is 0 or 1 or 3 && h % 211 == 0) return null;
            return Beta(p, s);
        });
        var scores = EpigeneticsAnalyzer.CalculateDunedinPace(samples);
        for (int s = 0; s < 4; s++)
            Assert.That(scores[s], Is.EqualTo(Expected("dunedin_pace", $"B_S{s}")).Within(1e-10), $"B_S{s}");
        Assert.That(double.IsNaN(scores[4]), Is.True, "removed sample");
        Assert.That(double.IsNaN(Expected("dunedin_pace", "B_S4")), Is.True);
    }

    [Test]
    public void DunedinPace_EpicV2Replicates_AreAveragedWithTheLowerRequiredProportion()
    {
        var names = new List<string>();
        foreach (var p in GoldProbes())
        {
            uint h = Fnv1a(p);
            names.Add(p + "_TC21");
            if (h % 10 == 0) names.Add(p + "_BC21");
        }

        var samples = ToSamples(names, 3, (n, s) =>
        {
            string probe = n[..n.IndexOf('_')];
            if (n.EndsWith("_TC21", StringComparison.Ordinal) && Fnv1a(probe) % 20 == 0 && s == 1) return null;
            return Beta(n, s);
        });
        var scores = EpigeneticsAnalyzer.CalculateDunedinPace(samples);
        for (int s = 0; s < 3; s++)
            Assert.That(scores[s], Is.EqualTo(Expected("dunedin_pace", $"C_S{s}")).Within(1e-10), $"C_S{s}");
    }

    [Test]
    public void DunedinPace_TooFewProbes_GivesNaN_AndGuardsItsArguments()
    {
        var few = GoldProbes().Take(1000).ToDictionary(p => p, p => Beta(p, 0), StringComparer.Ordinal);
        Assert.That(double.IsNaN(EpigeneticsAnalyzer.CalculateDunedinPace(few)), Is.True);
        Assert.That(() => EpigeneticsAnalyzer.CalculateDunedinPace(new List<IReadOnlyDictionary<string, double>>()), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => EpigeneticsAnalyzer.CalculateDunedinPace(few, 0.0), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(() => EpigeneticsAnalyzer.CalculateDunedinPace(few, 1.5), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(() => EpigeneticsAnalyzer.CalculateDunedinPace((IReadOnlyDictionary<string, double>)null!), NUnit.Framework.Throws.ArgumentNullException);
        // a single complete sample: quantile-normalised to the gold standard, so equals the cohort-of-one value
        var all = GoldProbes().ToDictionary(p => p, p => Beta(p, 0), StringComparer.Ordinal);
        double one = EpigeneticsAnalyzer.CalculateDunedinPace(all);
        Assert.That(one, Is.EqualTo(EpigeneticsAnalyzer.CalculateDunedinPace([all])[0]));
        // a lowered required proportion lets the 1000-probe profile through (the other gold probes take their gold-standard means)
        Assert.That(double.IsNaN(EpigeneticsAnalyzer.CalculateDunedinPace(few, 0.01)), Is.False);
    }
}
