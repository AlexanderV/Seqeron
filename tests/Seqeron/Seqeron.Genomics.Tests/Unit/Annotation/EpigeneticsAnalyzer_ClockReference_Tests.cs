// EPIGEN-AGE-001 — reference-locked tests of the three embedded clocks, missing-CpG handling and the
// clinical (blood-chemistry) Phenotypic Age.
// Evidence: docs/Evidence/EPIGEN-AGE-001-Evidence.md   TestSpec: tests/TestSpecs/EPIGEN-AGE-001.md
//
// Oracles (all executed, not recalled):
//   * Horvath 2013 / 2018 / Levine 2018 ages: R (Rscript) running Horvath's own `anti.trafo`
//     (horvath2013.R) and the StepwiseAnalysis.R prediction `anti.trafo(intercept + sum(beta*coef))`
//     on the supplement CSVs (Springer MOESM3, aging-us SD5 / SD2); independently reproduced to <= 2e-6
//     (float32 weights) with the pyaging 0.6 `horvath2013` / `skinandblood` / `dnamphenoage` model files.
//   * Gold-standard imputation values: `probeAnnotation21kdatMethUsed$goldstandard2`
//     (aldringsvitenskap/epigeneticclock), equal to pyaging's `horvath2013` reference_values.
//   * Clinical Phenotypic Age: BioAge `phenoage_calc.R`, `orig = TRUE` branch, executed in R, and the
//     Levine (2018) Supplement 1 two-step formula (mortality score → years) evaluated in R.
// Deterministic test profiles: probes sorted by ordinal id, i = 1..n,
//   g1(i) = ((i*7919 + 13) mod 1000)/1000,  g2(i) = ((i*31337 + 101) mod 1009)/1008.

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using System;
using System.Collections.Generic;
using System.Linq;
using Seqeron.Genomics.Annotation;

[TestFixture]
public class EpigeneticsAnalyzer_ClockReference_Tests
{
    private const double Tol = 1e-9;

    private static Dictionary<string, double> Profile(IReadOnlyDictionary<string, double> clock, Func<int, double> g)
    {
        var ids = clock.Keys.OrderBy(k => k, StringComparer.Ordinal).ToList();
        var profile = new Dictionary<string, double>();
        for (int i = 1; i <= ids.Count; i++)
            profile[ids[i - 1]] = g(i);
        return profile;
    }

    private static double G1(int i) => ((i * 7919 + 13) % 1000) / 1000.0;
    private static double G2(int i) => ((i * 31337 + 101) % 1009) / 1008.0;

    private static string NthOrdinal(IReadOnlyDictionary<string, double> clock, int oneBased) =>
        clock.Keys.OrderBy(k => k, StringComparer.Ordinal).ElementAt(oneBased - 1);

    #region Horvath 2013 — full-profile reference ages

    [Test]
    public void Horvath2013_GoldStandardTable_MatchesProbeAnnotation21k()
    {
        var gold = EpigeneticsAnalyzer.HorvathMultiTissueGoldStandard;
        Assert.Multiple(() =>
        {
            Assert.That(gold.Count, Is.EqualTo(353));
            Assert.That(gold.Keys.OrderBy(k => k, StringComparer.Ordinal),
                Is.EqualTo(EpigeneticsAnalyzer.HorvathMultiTissueCoefficients.Keys.OrderBy(k => k, StringComparer.Ordinal)),
                "gold standard covers exactly the 353 clock CpGs");
            Assert.That(gold["cg00075967"], Is.EqualTo(0.790221397).Within(1e-12), "first clock probe (goldstandard2)");
            Assert.That(gold["cg00374717"], Is.EqualTo(0.89001929).Within(1e-12));
            Assert.That(gold["cg00864867"], Is.EqualTo(0.059106387).Within(1e-12));
            Assert.That(gold["cg27544190"], Is.EqualTo(0.079760704).Within(1e-12), "last clock probe (goldstandard2)");
        });
    }

    // R: anti.trafo(0.695507258 + sum(goldstandard2 * CoefficientTraining)) = 37.206298507985167
    [Test]
    public void Horvath2013_GoldStandardProfile_MatchesReferenceR()
    {
        double age = EpigeneticsAnalyzer.CalculateEpigeneticAge(
            new Dictionary<string, double>(EpigeneticsAnalyzer.HorvathMultiTissueGoldStandard),
            EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw);

        Assert.That(age, Is.EqualTo(37.206298507985167).Within(Tol));
    }

    // R: g1 profile → Y < 0 (exponential branch) 3.1727621534818597; g2 → linear branch 92.40752651977084
    [Test]
    public void Horvath2013_DeterministicProfiles_MatchReferenceR()
    {
        var clock = EpigeneticsAnalyzer.HorvathMultiTissueCoefficients;
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(Profile(clock, G1)),
                Is.EqualTo(3.1727621534818597).Within(Tol), "g1: Y < 0 → 21·exp(Y) − 1");
            Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(Profile(clock, G2)),
                Is.EqualTo(92.40752651977084).Within(Tol), "g2: Y ≥ 0 → 21·Y + 20");
            Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(Profile(clock, _ => 0.0)),
                Is.EqualTo(34.605652417999998).Within(Tol), "all β = 0 → anti.trafo(intercept)");
        });
    }

    #endregion

    #region Horvath 2013 — missing CpGs (StepwiseAnalysis.R: NA → goldstandard2)

    // R: g1 profile with β at sorted positions 1,2,3,100,353 replaced by goldstandard2 → 5.2674597586843346.
    [Test]
    public void Horvath2013_NaNBetas_AreImputedFromGoldStandard()
    {
        var clock = EpigeneticsAnalyzer.HorvathMultiTissueCoefficients;
        var profile = Profile(clock, G1);
        int[] positions = [1, 2, 3, 100, 353];

        var withNaN = new Dictionary<string, double>(profile);
        var withAbsent = new Dictionary<string, double>(profile);
        foreach (int p in positions)
        {
            string id = NthOrdinal(clock, p);
            withNaN[id] = double.NaN;
            withAbsent.Remove(id);
        }

        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(withNaN),
                Is.EqualTo(5.2674597586843346).Within(Tol), "NaN β → goldstandard2");
            Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(withAbsent),
                Is.EqualTo(5.2674597586843346).Within(Tol), "absent β → goldstandard2 (default)");
        });
    }

    // R: gold-standard profile with only cg00864867 measured (β = 1) → 68.815661823977422.
    [Test]
    public void Horvath2013_SingleMeasuredProbe_RestImputed_MatchesReferenceR()
    {
        double age = EpigeneticsAnalyzer.CalculateEpigeneticAge(
            new Dictionary<string, double> { ["cg00864867"] = 1.0 });

        Assert.That(age, Is.EqualTo(68.815661823977422).Within(Tol));
    }

    [Test]
    public void Horvath2013_EmptyMap_DefaultsToGoldStandardProfileAge()
    {
        Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(new Dictionary<string, double>()),
            Is.EqualTo(37.206298507985167).Within(Tol));
    }

    [Test]
    public void Horvath2013_NonClockCpGs_AreIgnoredByEveryHandlingMode()
    {
        var profile = Profile(EpigeneticsAnalyzer.HorvathMultiTissueCoefficients, G2);
        var extra = new Dictionary<string, double>(profile) { ["cg_not_in_clock"] = 0.99, ["cg00000029"] = 0.5 };

        foreach (var mode in Enum.GetValues<EpigeneticsAnalyzer.ClockMissingCpGHandling>())
        {
            Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(extra, mode),
                Is.EqualTo(EpigeneticsAnalyzer.CalculateEpigeneticAge(profile, mode)).Within(1e-12), mode.ToString());
        }
    }

    [Test]
    public void Horvath2013_ThrowMode_NamesMissingCpGs()
    {
        var ex = Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CalculateEpigeneticAge(
            new Dictionary<string, double> { ["cg00864867"] = 1.0 },
            EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw));

        Assert.That(ex!.Message, Does.Contain("352 of 353").And.Contain("cg00075967"));
    }

    // Skip = partial sum = β 0 for every missing CpG (not the reference procedure; documented).
    [Test]
    public void Horvath2013_SkipMode_IsPartialSum()
    {
        double age = EpigeneticsAnalyzer.CalculateEpigeneticAge(
            new Dictionary<string, double> { ["cg00864867"] = 1.0 },
            EpigeneticsAnalyzer.ClockMissingCpGHandling.Skip);

        Assert.That(age, Is.EqualTo(68.200697468).Within(Tol), "21·(0.695507258 + 1.59976405) + 20");
    }

    [Test]
    public void ClockCalculators_UndefinedHandlingValue_Throws()
    {
        var bad = (EpigeneticsAnalyzer.ClockMissingCpGHandling)99;
        var empty = new Dictionary<string, double>();
        Assert.Multiple(() =>
        {
            Assert.That(() => EpigeneticsAnalyzer.CalculateEpigeneticAge(empty, bad), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => EpigeneticsAnalyzer.CalculateSkinBloodAge(empty, bad), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => EpigeneticsAnalyzer.CalculatePhenoAge(empty, bad), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        });
    }

    #endregion

    #region Horvath 2018 skin & blood and Levine 2018 DNAm PhenoAge — full-profile reference ages

    [Test]
    public void SkinBlood_DeterministicProfiles_MatchReferenceR()
    {
        var clock = EpigeneticsAnalyzer.HorvathSkinBloodCoefficients;
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.CalculateSkinBloodAge(Profile(clock, G1)),
                Is.EqualTo(50.179470931882989).Within(Tol), "R: anti.trafo(-0.447119319 + Σ coef·g1)");
            Assert.That(EpigeneticsAnalyzer.CalculateSkinBloodAge(Profile(clock, G2)),
                Is.EqualTo(28.829808190687494).Within(Tol));
            Assert.That(EpigeneticsAnalyzer.CalculateSkinBloodAge(Profile(clock, _ => 0.0)),
                Is.EqualTo(12.428819664840216).Within(Tol));
        });
    }

    [Test]
    public void PhenoAge_DeterministicProfiles_MatchReferenceR()
    {
        var clock = EpigeneticsAnalyzer.PhenoAgeCoefficients;
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.CalculatePhenoAge(Profile(clock, G1)),
                Is.EqualTo(-13.764360562069996).Within(Tol), "R: 60.664 + Σ weight·g1 (no transform; can be negative)");
            Assert.That(EpigeneticsAnalyzer.CalculatePhenoAge(Profile(clock, G2)),
                Is.EqualTo(97.120510042041658).Within(Tol));
            Assert.That(EpigeneticsAnalyzer.CalculatePhenoAge(Profile(clock, _ => 0.0)),
                Is.EqualTo(60.664000000000001).Within(Tol));
        });
    }

    [Test]
    public void SkinBloodAndPhenoAge_PartialProfile_ThrowMode_NamesMissingCpGs()
    {
        var one = new Dictionary<string, double> { ["cg12140144"] = 1.0, ["cg15611364"] = 1.0 };
        Assert.Multiple(() =>
        {
            var sb = Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CalculateSkinBloodAge(
                one, EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw));
            Assert.That(sb!.Message, Does.Contain("390 of 391"));
            var pa = Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CalculatePhenoAge(
                one, EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw));
            Assert.That(pa!.Message, Does.Contain("512 of 513"));
        });
    }

    [Test]
    public void ImputeWithoutAnyReferenceMeans_CallerTableOverload_ThrowsAskingForThem()
    {
        var empty = new Dictionary<string, double>();
        var coefficients = new Dictionary<string, double> { ["a"] = 2.0 };
        Assert.That(() => EpigeneticsAnalyzer.CalculatePhenoAge(
                empty, coefficients, 10.0, EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans),
            NUnit.Framework.Throws.TypeOf<ArgumentException>().With.Message.Contain("referenceMeans"));
    }

    // Imputing every CpG with a caller reference mean equals supplying that value for every CpG.
    [Test]
    public void SkinBloodAndPhenoAge_ImputeWithCallerReferenceMeans_EqualsMeasuredValues()
    {
        var sbMeans = Profile(EpigeneticsAnalyzer.HorvathSkinBloodCoefficients, G2);
        var paMeans = Profile(EpigeneticsAnalyzer.PhenoAgeCoefficients, G2);
        var none = new Dictionary<string, double>();
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.CalculateSkinBloodAge(
                    none, EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans, sbMeans),
                Is.EqualTo(28.829808190687494).Within(Tol));
            Assert.That(EpigeneticsAnalyzer.CalculatePhenoAge(
                    none, EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans, paMeans),
                Is.EqualTo(97.120510042041658).Within(Tol));
        });
    }

    [Test]
    public void PhenoAge_GenericOverload_ThrowModeAndImputation()
    {
        var coefficients = new Dictionary<string, double> { ["a"] = 2.0, ["b"] = -1.0 };
        var measured = new Dictionary<string, double> { ["a"] = 0.5, ["b"] = double.NaN };
        var means = new Dictionary<string, double> { ["b"] = 0.25 };
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.CalculatePhenoAge(
                    measured, coefficients, 10.0, EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans, means),
                Is.EqualTo(10.0 + 2.0 * 0.5 - 1.0 * 0.25).Within(1e-12), "NaN β → reference mean");
            Assert.That(() => EpigeneticsAnalyzer.CalculatePhenoAge(
                    measured, coefficients, 10.0, EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw),
                NUnit.Framework.Throws.TypeOf<ArgumentException>());
        });
    }

    #endregion

    #region Sesame 450K reference medians (A13) — biolearn 0.9.1 oracle

    // Oracle (executed): biolearn 0.9.1 `imputation.hybrid_impute` (unmodified source from the PyPI sdist; only
    // `biolearn.util`/`torch` stubbed to import it) with `data/sesame_450k_median.csv`, threshold 0.8, then the clock
    // linear predictor: skin & blood anti.trafo(-0.447119319 + Σ), PhenoAge 60.664 + Σ, Horvath 2013
    // anti.trafo(0.695507258 + Σ). Profiles: clock probes sorted ordinally, i = 1..n.
    //   single sample: β = g1(i) for i mod 3 ≠ 0, the rest missing.
    //   matrix (5 samples j = 0..4): β_j(i) = ((i*7919 + 13 + j*4001) mod 1000)/1000; missing when (i + j) mod 4 = 0
    //   or i mod 11 = 0 (row absent from all samples).
    private static Dictionary<string, double> SingleSampleProfile(IReadOnlyDictionary<string, double> clock)
    {
        var ids = clock.Keys.OrderBy(k => k, StringComparer.Ordinal).ToList();
        var profile = new Dictionary<string, double>();
        for (int i = 1; i <= ids.Count; i++)
            if (i % 3 != 0)
                profile[ids[i - 1]] = G1(i);
        return profile;
    }

    private static List<IReadOnlyDictionary<string, double>> MatrixSamples(IReadOnlyDictionary<string, double> clock)
    {
        var ids = clock.Keys.OrderBy(k => k, StringComparer.Ordinal).ToList();
        var samples = new List<IReadOnlyDictionary<string, double>>();
        for (int j = 0; j < 5; j++)
        {
            var sample = new Dictionary<string, double>();
            for (int i = 1; i <= ids.Count; i++)
                if ((i + j) % 4 != 0 && i % 11 != 0)
                    sample[ids[i - 1]] = ((i * 7919 + 13 + j * 4001) % 1000) / 1000.0;
            samples.Add(sample);
        }
        return samples;
    }

    [Test]
    public void Sesame450kClockMedians_CoverAllThreeClocks_WithVerbatimBiolearnValues()
    {
        var medians = EpigeneticsAnalyzer.Sesame450kClockMedians;
        var allClockCpGs = EpigeneticsAnalyzer.HorvathMultiTissueCoefficients.Keys
            .Concat(EpigeneticsAnalyzer.HorvathSkinBloodCoefficients.Keys)
            .Concat(EpigeneticsAnalyzer.PhenoAgeCoefficients.Keys)
            .ToHashSet(StringComparer.Ordinal);
        Assert.Multiple(() =>
        {
            Assert.That(medians.Count, Is.EqualTo(1119));
            Assert.That(allClockCpGs.Count, Is.EqualTo(1119));
            Assert.That(allClockCpGs.All(medians.ContainsKey), Is.True, "every clock CpG has a median");
            // biolearn 0.9.1 data/sesame_450k_median.csv rows
            Assert.That(medians["cg00017842"], Is.EqualTo(0.742).Within(1e-12));
            Assert.That(medians["cg00073460"], Is.EqualTo(0.547).Within(1e-12));
            Assert.That(medians.Values.All(v => v >= 0.0 && v <= 1.0), Is.True);
        });
    }

    /// <summary>
    /// Origin of the embedded values (R3-A12): biolearn's <c>sesame_450k_median.csv</c> equals
    /// <c>round(Blood$median, 3)</c> of sesameData v1.17.1 <c>HM450.imputationDefault</c> (ExperimentHub EH8067) on
    /// 486,425 / 486,425 probes; the 1,119 embedded rows were compared in full (1,119 / 1,119). The unrounded
    /// sesameData values below were read with R 4.3.3 from that .rda.
    /// </summary>
    [TestCase("cg00017842", 0.742317513835338, 0.742)]
    [TestCase("cg02328239", 0.240269270428706, 0.240)]
    [TestCase("cg05365729", 0.349279301163213, 0.349)]
    [TestCase("cg10920957", 0.0659946150448345, 0.066)]
    [TestCase("cg16419235", 0.124689195691072, 0.125)]
    [TestCase("cg24674703", 0.454116291046189, 0.454)]
    public void Sesame450kClockMedians_AreSesameDataBloodMediansRoundedToThreeDecimals(
        string probe, double sesameDataBloodMedian, double expected)
    {
        Assert.Multiple(() =>
        {
            Assert.That(Math.Round(sesameDataBloodMedian, 3, MidpointRounding.AwayFromZero),
                Is.EqualTo(expected).Within(1e-12), "oracle rounding");
            Assert.That(EpigeneticsAnalyzer.Sesame450kClockMedians[probe], Is.EqualTo(expected).Within(1e-12));
        });
    }

    [Test]
    public void SkinBlood_PartialProfile_DefaultImputesSesameMedians_MatchesBiolearn()
    {
        var partial = SingleSampleProfile(EpigeneticsAnalyzer.HorvathSkinBloodCoefficients);
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.CalculateSkinBloodAge(partial),
                Is.EqualTo(2.58145266306523).Within(1e-9), "biolearn hybrid_impute + Horvath2 clock");
            Assert.That(EpigeneticsAnalyzer.CalculateSkinBloodAge(
                    partial, EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans,
                    EpigeneticsAnalyzer.Sesame450kClockMedians),
                Is.EqualTo(2.58145266306523).Within(1e-9), "explicit reference = default");
        });
    }

    [Test]
    public void PhenoAge_PartialProfile_DefaultImputesSesameMedians_MatchesBiolearn()
    {
        var partial = SingleSampleProfile(EpigeneticsAnalyzer.PhenoAgeCoefficients);
        Assert.That(EpigeneticsAnalyzer.CalculatePhenoAge(partial),
            Is.EqualTo(48.206142467632).Within(1e-9), "biolearn hybrid_impute + PhenoAge clock");
    }

    [Test]
    public void Horvath2013_PartialProfile_SesameReferenceOption_MatchesBiolearnImputation_GoldStandardStaysDefault()
    {
        var partial = SingleSampleProfile(EpigeneticsAnalyzer.HorvathMultiTissueCoefficients);
        double sesame = EpigeneticsAnalyzer.CalculateEpigeneticAge(
            partial, EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans,
            EpigeneticsAnalyzer.Sesame450kClockMedians);
        double gold = EpigeneticsAnalyzer.CalculateEpigeneticAge(partial);
        Assert.Multiple(() =>
        {
            Assert.That(sesame, Is.EqualTo(13.9112004726249).Within(1e-9));
            Assert.That(gold, Is.Not.EqualTo(sesame).Within(1e-6), "default stays the clock's own goldstandard2");
        });
    }

    [Test]
    public void SkinBloodAndPhenoAge_ThrowAndCallerMeansStillAvailable_SesameOnlyReplacesTheDefault()
    {
        var partial = SingleSampleProfile(EpigeneticsAnalyzer.PhenoAgeCoefficients);
        var zeros = EpigeneticsAnalyzer.PhenoAgeCoefficients.Keys.ToDictionary(k => k, _ => 0.0);
        Assert.Multiple(() =>
        {
            Assert.That(() => EpigeneticsAnalyzer.CalculatePhenoAge(
                    partial, EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw),
                NUnit.Framework.Throws.TypeOf<ArgumentException>());
            Assert.That(EpigeneticsAnalyzer.CalculatePhenoAge(
                    new Dictionary<string, double>(), EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans, zeros),
                Is.EqualTo(60.664).Within(Tol), "caller reference overrides the Sesame default");
        });
    }

    [TestCase("SkinBlood", 0, 36.473127672911)]
    [TestCase("SkinBlood", 1, 36.4724103481857)]
    [TestCase("SkinBlood", 2, 36.539076309203)]
    [TestCase("SkinBlood", 3, 36.483415645949)]
    [TestCase("SkinBlood", 4, 36.605024945495)]
    [TestCase("PhenoAge", 0, -6.46277705187201)]
    [TestCase("PhenoAge", 1, -2.21745282735829)]
    [TestCase("PhenoAge", 2, -3.555945964212)]
    [TestCase("PhenoAge", 3, -8.25847600321325)]
    [TestCase("PhenoAge", 4, -25.948891100052)]
    [TestCase("Horvath2013", 0, 40.897912872074)]
    [TestCase("Horvath2013", 4, 41.551671534302)]
    public void HybridImputeClockMatrix_MatchesBiolearnHybridImpute(string clockName, int sample, double expected)
    {
        IReadOnlyDictionary<string, double> clock = clockName switch
        {
            "SkinBlood" => EpigeneticsAnalyzer.HorvathSkinBloodCoefficients,
            "PhenoAge" => EpigeneticsAnalyzer.PhenoAgeCoefficients,
            _ => EpigeneticsAnalyzer.HorvathMultiTissueCoefficients,
        };
        var filled = EpigeneticsAnalyzer.HybridImputeClockMatrix(
            MatrixSamples(clock), EpigeneticsAnalyzer.Sesame450kClockMedians, clock.Keys);
        var none = EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw;
        double age = clockName switch
        {
            "SkinBlood" => EpigeneticsAnalyzer.CalculateSkinBloodAge(filled[sample], none),
            "PhenoAge" => EpigeneticsAnalyzer.CalculatePhenoAge(filled[sample], none),
            _ => EpigeneticsAnalyzer.CalculateEpigeneticAge(filled[sample], none),
        };
        Assert.That(age, Is.EqualTo(expected).Within(1e-9));
    }

    [Test]
    public void HybridImputeClockMatrix_SmallExample_ThresholdAndReferenceSemantics()
    {
        // 5 samples. cpgA: 4/5 observed (= 0.8 ≥ threshold) -> cohort mean of the 4; cpgB: 3/5 -> reference in ALL
        // samples (measured values replaced, as biolearn drops the row); cpgC absent -> reference; NaN counts as missing.
        double nan = double.NaN;
        var samples = new List<IReadOnlyDictionary<string, double>>
        {
            new Dictionary<string, double> { ["A"] = 0.2, ["B"] = 0.9 },
            new Dictionary<string, double> { ["A"] = 0.4, ["B"] = 0.8 },
            new Dictionary<string, double> { ["A"] = 0.6, ["B"] = 0.7 },
            new Dictionary<string, double> { ["A"] = 0.8 },
            new Dictionary<string, double> { ["A"] = nan, ["B"] = nan },
        };
        var reference = new Dictionary<string, double> { ["A"] = 0.11, ["B"] = 0.22, ["C"] = 0.33 };
        var filled = EpigeneticsAnalyzer.HybridImputeClockMatrix(samples, reference, ["A", "B", "C"]);
        Assert.Multiple(() =>
        {
            Assert.That(filled, Has.Count.EqualTo(5));
            Assert.That(filled[0]["A"], Is.EqualTo(0.2).Within(1e-12), "measured value kept");
            Assert.That(filled[3]["A"], Is.EqualTo(0.8).Within(1e-12));
            Assert.That(filled[4]["A"], Is.EqualTo(0.5).Within(1e-12), "mean(0.2,0.4,0.6,0.8)");
            Assert.That(filled.Select(s => s["B"]), Is.All.EqualTo(0.22).Within(1e-12), "below threshold -> reference everywhere");
            Assert.That(filled.Select(s => s["C"]), Is.All.EqualTo(0.33).Within(1e-12));
        });
    }

    [Test]
    public void HybridImputeClockMatrix_InvalidInputs_Throw()
    {
        var one = new List<IReadOnlyDictionary<string, double>> { new Dictionary<string, double>() };
        var refs = new Dictionary<string, double> { ["A"] = 0.5 };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.HybridImputeClockMatrix(null!, refs, ["A"]));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.HybridImputeClockMatrix([], refs, ["A"]));
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.HybridImputeClockMatrix(one, refs, ["A"], 0.0));
            Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.HybridImputeClockMatrix(one, refs, ["A"], 1.5));
            var ex = Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.HybridImputeClockMatrix(one, refs, ["A", "Z"]));
            Assert.That(ex!.Message, Does.Contain("Z"));
        });
    }

    #endregion

    #region Sesame EPIC reference medians (R4-A8) — sesameData EPIC.imputationDefault + biolearn hybrid_impute oracle

    // Oracles (executed 2026-12-30): sesameData v1.17.1 EPIC.imputationDefault Blood$median read in R 4.3.3
    // (tools/review/oracles/B15/sesame_epic_median_origin.R: 1100/1100 embedded rows = round(median, 3)); ages and matrix
    // cells by tools/review/oracles/B15/sesame_epic_clock_ages_oracle.py = biolearn 0.9.1 imputation.hybrid_impute with the
    // EPIC vector completed by the 450K median for the 19 450K-only clock CpGs, then the clock linear predictor.
    private static readonly string[] Hm450OnlyClockCpGs =
    [
        "cg02654291", "cg02972551", "cg04431054", "cg05590257", "cg06117855", "cg09785172", "cg09869858", "cg13682722",
        "cg14329157", "cg16494477", "cg17408647", "cg19046959", "cg19167673", "cg19273182", "cg19569684", "cg19945840",
        "cg24471894", "cg27016307", "cg27319898",
    ];

    [Test]
    public void SesameEpicClockMedians_Cover1100OfTheClockCpGs_AndCompletedVectorCoversAll1119()
    {
        var all = EpigeneticsAnalyzer.HorvathMultiTissueCoefficients.Keys
            .Concat(EpigeneticsAnalyzer.HorvathSkinBloodCoefficients.Keys)
            .Concat(EpigeneticsAnalyzer.PhenoAgeCoefficients.Keys)
            .ToHashSet(StringComparer.Ordinal);
        var epic = EpigeneticsAnalyzer.SesameEpicClockMedians;
        var completed = EpigeneticsAnalyzer.GetClockReferenceMedians(EpigeneticsAnalyzer.ClockReferencePlatform.Epic);
        var hm450 = EpigeneticsAnalyzer.GetClockReferenceMedians(EpigeneticsAnalyzer.ClockReferencePlatform.Hm450);
        var shared = epic.Keys.Where(hm450.ContainsKey).ToList();
        double meanAbsDiff = shared.Average(k => Math.Abs(epic[k] - hm450[k]));
        double maxAbsDiff = shared.Max(k => Math.Abs(epic[k] - hm450[k]));
        Assert.Multiple(() =>
        {
            Assert.That(epic.Count, Is.EqualTo(1100));
            Assert.That(all.Except(epic.Keys).OrderBy(k => k, StringComparer.Ordinal), Is.EqualTo(Hm450OnlyClockCpGs));
            Assert.That(epic.Keys.All(all.Contains), Is.True);
            Assert.That(completed.Count, Is.EqualTo(1119));
            Assert.That(all.All(completed.ContainsKey), Is.True);
            Assert.That(ReferenceEquals(hm450, EpigeneticsAnalyzer.Sesame450kClockMedians), Is.True);
            foreach (string cpg in Hm450OnlyClockCpGs)
                Assert.That(completed[cpg], Is.EqualTo(hm450[cpg]), cpg + " 450K-only probe keeps the 450K median");
            Assert.That(completed["cg00017842"], Is.EqualTo(0.708), "EPIC value wins on shared probes");
            Assert.That(epic.Values.All(v => v >= 0.0 && v <= 1.0), Is.True);
            // R: mean |450K - EPIC| over the 1100 shared clock CpGs = 0.01963 (3-decimal values), max 0.357.
            Assert.That(meanAbsDiff, Is.EqualTo(0.01963).Within(5e-5));
            Assert.That(maxAbsDiff, Is.EqualTo(0.357).Within(1e-9));
        });
    }

    /// <summary>
    /// Unrounded sesameData v1.17.1 <c>EPIC.imputationDefault$Blood$median</c> read with R 4.3.3, and the embedded
    /// 3-decimal value.
    /// </summary>
    [TestCase("cg00017842", 0.707675828913131, 0.708)]
    [TestCase("cg02328239", 0.251859266425169, 0.252)]
    [TestCase("cg05365729", 0.357553312009753, 0.358)]
    [TestCase("cg10920957", 0.0818622637345871, 0.082)]
    [TestCase("cg16419235", 0.14760821413226, 0.148)]
    [TestCase("cg24674703", 0.430033276713236, 0.430)]
    public void SesameEpicClockMedians_AreSesameDataEpicBloodMediansRoundedToThreeDecimals(
        string probe, double sesameDataBloodMedian, double expected)
    {
        Assert.Multiple(() =>
        {
            Assert.That(Math.Round(sesameDataBloodMedian, 3, MidpointRounding.AwayFromZero),
                Is.EqualTo(expected).Within(1e-12), "oracle rounding");
            Assert.That(EpigeneticsAnalyzer.SesameEpicClockMedians[probe], Is.EqualTo(expected).Within(1e-12));
        });
    }

    [Test]
    public void ClockAges_EpicPlatform_ImputeWithEpicMedians_MatchBiolearnHybridImpute()
    {
        var epic = EpigeneticsAnalyzer.ClockReferencePlatform.Epic;
        var imputeRef = EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans;
        var skin = SingleSampleProfile(EpigeneticsAnalyzer.HorvathSkinBloodCoefficients);
        var pheno = SingleSampleProfile(EpigeneticsAnalyzer.PhenoAgeCoefficients);
        var horvath = SingleSampleProfile(EpigeneticsAnalyzer.HorvathMultiTissueCoefficients);
        var epicRef = EpigeneticsAnalyzer.GetClockReferenceMedians(epic);
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.CalculateSkinBloodAge(skin, imputeRef, null, epic),
                Is.EqualTo(2.3208155112065416).Within(1e-9));
            Assert.That(EpigeneticsAnalyzer.CalculatePhenoAge(pheno, imputeRef, null, epic),
                Is.EqualTo(48.30350639523503).Within(1e-9));
            Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(horvath, imputeRef, epicRef),
                Is.EqualTo(13.808016052165403).Within(1e-9));
            // default platform stays 450K (biolearn), an explicit referenceMeans overrides the platform
            Assert.That(EpigeneticsAnalyzer.CalculateSkinBloodAge(skin, imputeRef, null, EpigeneticsAnalyzer.ClockReferencePlatform.Hm450),
                Is.EqualTo(2.58145266306523).Within(1e-9));
            Assert.That(EpigeneticsAnalyzer.CalculateSkinBloodAge(skin, imputeRef, EpigeneticsAnalyzer.Sesame450kClockMedians, epic),
                Is.EqualTo(2.58145266306523).Within(1e-9));
            Assert.That(EpigeneticsAnalyzer.CalculatePhenoAge(pheno, imputeRef, null, EpigeneticsAnalyzer.ClockReferencePlatform.Hm450),
                Is.EqualTo(48.206142467632).Within(1e-9));
        });
    }

    [TestCase("SkinBlood", 0, 34.358020144832)]
    [TestCase("SkinBlood", 4, 34.48991741741604)]
    [TestCase("PhenoAge", 0, -13.819333459641044)]
    [TestCase("PhenoAge", 4, -33.305447507820915)]
    [TestCase("Horvath2013", 0, 39.698329045073024)]
    [TestCase("Horvath2013", 4, 40.35208770730105)]
    public void HybridImputeClockMatrix_EpicReference_MatchesBiolearnHybridImpute(string clockName, int sample, double expected)
    {
        IReadOnlyDictionary<string, double> clock = clockName switch
        {
            "SkinBlood" => EpigeneticsAnalyzer.HorvathSkinBloodCoefficients,
            "PhenoAge" => EpigeneticsAnalyzer.PhenoAgeCoefficients,
            _ => EpigeneticsAnalyzer.HorvathMultiTissueCoefficients,
        };
        var filled = EpigeneticsAnalyzer.HybridImputeClockMatrix(
            MatrixSamples(clock),
            EpigeneticsAnalyzer.GetClockReferenceMedians(EpigeneticsAnalyzer.ClockReferencePlatform.Epic), clock.Keys);
        var none = EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw;
        double age = clockName switch
        {
            "SkinBlood" => EpigeneticsAnalyzer.CalculateSkinBloodAge(filled[sample], none),
            "PhenoAge" => EpigeneticsAnalyzer.CalculatePhenoAge(filled[sample], none),
            _ => EpigeneticsAnalyzer.CalculateEpigeneticAge(filled[sample], none),
        };
        Assert.That(age, Is.EqualTo(expected).Within(1e-9));
    }

    [Test]
    public void GetClockReferenceMedians_UndefinedPlatform_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => EpigeneticsAnalyzer.GetClockReferenceMedians((EpigeneticsAnalyzer.ClockReferencePlatform)99));
    }

    #endregion

    #region Clinical (blood-chemistry) Phenotypic Age — Levine 2018

    private static EpigeneticsAnalyzer.PhenotypicAgeBiomarkers Biomarkers(
        double albumin, double creat, double glucose, double crp, double lymph, double mcv, double rdw, double alp, double wbc, double age) =>
        new(age, albumin, creat, glucose, crp, lymph, mcv, rdw, alp, wbc);

    // (albumin g/L, creatinine µmol/L, glucose mmol/L, CRP mg/dL, lymph %, MCV fL, RDW %, ALP U/L, WBC, age) →
    // (BioAge orig phenoage0, mortality score) executed in R.
    private static readonly object[] ClinicalCases =
    [
        new object[] { 42.0, 80.0, 5.0, 0.3, 30.0, 90.0, 13.0, 70.0, 6.5, 45.0, 39.969278367237123, 0.018934196045738205 },
        new object[] { 45.0, 70.0, 4.6, 0.2, 28.0, 88.0, 12.5, 60.0, 5.5, 30.0, 20.151246288788471, 0.0031963804581887079 },
        new object[] { 38.0, 110.0, 7.5, 3.0, 18.0, 98.0, 15.0, 120.0, 9.5, 70.0, 88.938949860236875, 0.79424698801902949 },
        new object[] { 48.0, 60.0, 4.2, 0.1, 35.0, 85.0, 11.9, 55.0, 5.0, 25.0, 7.4904463451329093, 0.0010217810689047147 },
    ];

    [TestCaseSource(nameof(ClinicalCases))]
    public void PhenotypicAge_MatchesBioAgeOriginalFormula(
        double albumin, double creat, double glucose, double crp, double lymph, double mcv, double rdw, double alp, double wbc, double age,
        double expectedAge, double expectedMortality)
    {
        var b = Biomarkers(albumin, creat, glucose, crp, lymph, mcv, rdw, alp, wbc, age);

        Assert.Multiple(() =>
        {
            // BioAge uses the literal 1.51714 for e^{120γ}−1 (exact value 1.5171404622): ≤ 3.4e-6 y difference.
            Assert.That(EpigeneticsAnalyzer.CalculatePhenotypicAge(b), Is.EqualTo(expectedAge).Within(1e-5));
            Assert.That(EpigeneticsAnalyzer.CalculatePhenotypicMortalityScore(b), Is.EqualTo(expectedMortality).Within(1e-12));
        });
    }

    // Levine Supplement 1 two-step formula with the printed (rounded) 0.00553 differs only by that rounding:
    // ln(0.0055305/0.00553)/0.090165 = 0.001003 years (R: two-step 39.968279 vs BioAge 39.969278).
    [Test]
    public void PhenotypicAge_AgreesWithSupplementTwoStepFormula_UpToPrintedRounding()
    {
        var b = Biomarkers(42, 80, 5, 0.3, 30, 90, 13, 70, 6.5, 45);

        double mortality = EpigeneticsAnalyzer.CalculatePhenotypicMortalityScore(b);
        double twoStep = 141.50225 + Math.Log(-0.00553 * Math.Log(1 - mortality)) / 0.090165;

        Assert.That(EpigeneticsAnalyzer.CalculatePhenotypicAge(b) - twoStep, Is.EqualTo(0.001003).Within(5e-6));
        Assert.That(twoStep, Is.EqualTo(39.968279008586222).Within(1e-6), "R two-step value");
    }

    [Test]
    public void PhenotypicAge_IncreasesWithChronologicalAge_AndMortalityStaysInUnitInterval()
    {
        double previous = double.NegativeInfinity;
        for (int age = 20; age <= 90; age += 5)
        {
            var b = Biomarkers(42, 80, 5, 0.3, 30, 90, 13, 70, 6.5, age);
            double pheno = EpigeneticsAnalyzer.CalculatePhenotypicAge(b);
            double m = EpigeneticsAnalyzer.CalculatePhenotypicMortalityScore(b);
            Assert.That(pheno, Is.GreaterThan(previous));
            Assert.That(m, Is.InRange(0.0, 1.0));
            previous = pheno;
        }
    }

    // exp(xb) overflows the naive 1−M path (M rounds to 1 or 0); the closed form stays finite.
    [Test]
    public void PhenotypicAge_ExtremeBiomarkers_RemainFinite()
    {
        var sick = Biomarkers(10, 900, 40, 50, 2, 130, 30, 900, 60, 95);
        var healthy = Biomarkers(60, 30, 2, 0.01, 60, 70, 9, 20, 2, 18);

        Assert.Multiple(() =>
        {
            Assert.That(double.IsFinite(EpigeneticsAnalyzer.CalculatePhenotypicAge(sick)));
            Assert.That(double.IsFinite(EpigeneticsAnalyzer.CalculatePhenotypicAge(healthy)));
            Assert.That(EpigeneticsAnalyzer.CalculatePhenotypicMortalityScore(sick), Is.EqualTo(1.0).Within(1e-12));
            Assert.That(EpigeneticsAnalyzer.CalculatePhenotypicMortalityScore(healthy), Is.InRange(0.0, 1e-3));
        });
    }

    [Test]
    public void PhenotypicAge_InvalidInputs_Throw()
    {
        var ok = Biomarkers(42, 80, 5, 0.3, 30, 90, 13, 70, 6.5, 45);
        Assert.Multiple(() =>
        {
            Assert.That(() => EpigeneticsAnalyzer.CalculatePhenotypicAge(ok with { CReactiveProteinMgPerDl = 0.0 }),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "ln CRP undefined");
            Assert.That(() => EpigeneticsAnalyzer.CalculatePhenotypicAge(ok with { AlbuminGPerL = double.NaN }),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => EpigeneticsAnalyzer.CalculatePhenotypicMortalityScore(ok with { AgeYears = double.PositiveInfinity }),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        });
    }

    #endregion
}
