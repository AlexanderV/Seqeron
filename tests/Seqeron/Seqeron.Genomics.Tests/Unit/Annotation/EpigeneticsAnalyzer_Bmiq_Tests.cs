// EPIGEN-AGE-001 — BMIQ calibration, the normalisation step of Horvath's DNAm-age calculator.
// Evidence: docs/Evidence/EPIGEN-AGE-001-Evidence.md   TestSpec: tests/TestSpecs/EPIGEN-AGE-001.md
//
// Oracle (executed): R 4.3.3 + CRAN RPMM 1.25 running the UNMODIFIED NORMALIZATION.R and StepwiseAnalysis.R of
// aldringsvitenskap/epigeneticclock against probeAnnotation21kdatMethUsed.csv and Horvath's Additional file 3 (only
// printFlush / incProgress were defined as no-ops). Profiles, probe i = 1..21368, g_i = goldstandard2:
//   * GSM4137709: real 450K data (GEO GSE139307; TestData/Epigenetics/bmiq_gse139307_gsm4137709.csv.gz);
//   * synthetic:  clip(0.06 + 0.86·g_i + 0.08·(((i·7919) mod 1009)/1009 − 0.5), 0.005, 0.995);
//   * stretched:  1.3·synthetic − 0.1 (leaves [0, 1], exercising CalibrateUnitInterval);
//   * with NA:    synthetic with every 97th probe missing.
// The C# calibration differs from R by at most 2.8e-11 over all 21,368 probes (1.5e-10 on the 2,137-probe subset).

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.IO.Compression;
using System.Linq;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;

[TestFixture]
[Category("EPIGEN-AGE-001")]
public class EpigeneticsAnalyzer_Bmiq_Tests
{
    private const double Tolerance = 1e-9;

    // 1-based probe numbers at which the R output is locked.
    private static readonly int[] Probes =
        { 1, 2, 3, 4, 5, 10, 100, 500, 1000, 1234, 2500, 5000, 7500, 10000, 12345, 15000, 17500, 20000, 21000, 21368 };

    private static double[] Gold() =>
        EpigeneticsAnalyzer.HorvathBmiqProbes.Select(p => EpigeneticsAnalyzer.HorvathBmiqGoldStandard[p]).ToArray();

    private static double[] Synthetic() => Gold()
        .Select((g, k) => Math.Min(Math.Max(0.06 + 0.86 * g + 0.08 * ((((k + 1) * 7919L) % 1009) / 1009.0 - 0.5), 0.005), 0.995))
        .ToArray();

    private static Dictionary<string, double> ByProbe(IReadOnlyList<double> beta) =>
        EpigeneticsAnalyzer.HorvathBmiqProbes.Select((p, k) => (p, k)).ToDictionary(t => t.p, t => beta[t.k]);

    private static Dictionary<string, double> RealSample()
    {
        using var stream = typeof(EpigeneticsAnalyzer_Bmiq_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Epigenetics.bmiq_gse139307_gsm4137709.csv.gz")!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        var map = new Dictionary<string, double>();
        reader.ReadLine(); // header
        while (reader.ReadLine() is { } line)
        {
            var parts = line.Split(',');
            map.Add(parts[0], double.Parse(parts[1], CultureInfo.InvariantCulture));
        }

        return map;
    }

    private static void AssertProfile(IReadOnlyDictionary<string, double> actual, double sum, double[] expected)
    {
        var values = EpigeneticsAnalyzer.HorvathBmiqProbes.Select(p => actual[p]).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(values, Has.Length.EqualTo(21368));
            Assert.That(values.Sum(), Is.EqualTo(sum).Within(1e-6));
            Assert.That(Probes.Select(i => values[i - 1]).ToArray(), Is.EqualTo(expected).Within(Tolerance));
        });
    }

    #region Gold standard

    [Test]
    public void HorvathBmiqGoldStandard_IsTheReferenceFile()
    {
        var probes = EpigeneticsAnalyzer.HorvathBmiqProbes;
        var gold = EpigeneticsAnalyzer.HorvathBmiqGoldStandard;

        Assert.Multiple(() =>
        {
            Assert.That(probes, Has.Count.EqualTo(21368));
            Assert.That(gold, Has.Count.EqualTo(21368));
            Assert.That(probes[0], Is.EqualTo("cg00000292"));
            Assert.That(gold["cg00000292"], Is.EqualTo(0.807065832));
            Assert.That(gold["cg00005847"], Is.EqualTo(0.1798734));
        });
        // The 353 clock CpGs are a subset, with the same gold-standard values.
        foreach (var (cpg, value) in EpigeneticsAnalyzer.HorvathMultiTissueGoldStandard)
            Assert.That(gold[cpg], Is.EqualTo(value), cpg);
    }

    #endregion

    #region Full pipeline against R

    [Test]
    public void NormalizeBmiq_RealSample_EqualsReference()
    {
        var sample = RealSample();

        var normalised = EpigeneticsAnalyzer.NormalizeBmiq(sample);

        AssertProfile(normalised, 5083.3973896574516, new[]
        {
            0.187325258054541977, 0.274023912075688325, 0.040328675313675011, 0.041229031520823446, 0.022520354677506977,
            0.035467099511569788, 0.927527143710629276, 0.026754528957349213, 0.838263392064207968, 0.040587757008318653,
            0.070046224254008749, 0.047549494776245399, 0.040992712114336534, 0.138701754702745927, 0.046313034981568996,
            0.214508972042760926, 0.038503070610933020, 0.045237808005568127, 0.020553319430045673, 0.052513879917022943,
        });
        Assert.Multiple(() =>
        {
            // StepwiseAnalysis.R, normalizeData TRUE / FALSE.
            Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(sample, normalizeBmiq: true),
                Is.EqualTo(29.179048671270714).Within(1e-7));
            Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(sample, normalizeBmiq: false),
                Is.EqualTo(33.624764407145577).Within(1e-9));
        });
    }

    [Test]
    public void NormalizeBmiq_SyntheticProfile_EqualsReference()
    {
        var sample = ByProbe(Synthetic());

        var normalised = EpigeneticsAnalyzer.NormalizeBmiq(sample);

        AssertProfile(normalised, 5588.8846133627612, new[]
        {
            0.854536301395680709, 0.774839979460184791, 0.059293010831764303, 0.146542415900558720, 0.039817593700360920,
            0.037725835810998899, 0.943842144221324619, 0.024985387182282322, 0.228483369379351958, 0.264392891249256690,
            0.063116893966660315, 0.075211777108170841, 0.050348153043550892, 0.073712971903652891, 0.070312601450812751,
            0.539200203967590386, 0.049997590966521677, 0.019613373747336123, 0.039140944924302284, 0.052296337925059944,
        });
        Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(sample, true), Is.EqualTo(39.811206174652725).Within(1e-7));
        Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(sample, false), Is.EqualTo(43.823176981709437).Within(1e-9));
    }

    [Test]
    public void NormalizeBmiq_ValuesOutsideUnitInterval_AreRescaledAsReference()
    {
        var sample = ByProbe(Synthetic().Select(v => v * 1.3 - 0.1).ToArray());

        var normalised = EpigeneticsAnalyzer.NormalizeBmiq(sample);

        AssertProfile(normalised, 5513.542510731977, new[]
        {
            0.850831814539283693, 0.769247016145001794, 0.059479843606997540, 0.134928565938142286, 0.040938101226782868,
            0.038867518179712540, 0.943274927552837039, 0.025768001245633367, 0.206432141482366965, 0.243423389830978443,
            0.062998259954815228, 0.073933249773003196, 0.051108574140510954, 0.072592454393131112, 0.069536401288087135,
            0.526508906525032683, 0.050775975698150844, 0.019911100758891884, 0.040270360005871988, 0.052950319886052255,
        });
        Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(sample, true), Is.EqualTo(40.976069027687316).Within(1e-7));
    }

    [Test]
    public void NormalizeBmiq_MissingProbes_TakeGoldStandardValuesAsReference()
    {
        var synthetic = ByProbe(Synthetic());
        var probes = EpigeneticsAnalyzer.HorvathBmiqProbes;
        for (int i = 97; i <= probes.Count; i += 97)
        {
            // NaN and absent are both "missing".
            if (i % 2 == 0) synthetic.Remove(probes[i - 1]);
            else synthetic[probes[i - 1]] = double.NaN;
        }

        synthetic["cg_not_on_the_gold_standard"] = 0.5;

        var normalised = EpigeneticsAnalyzer.NormalizeBmiq(synthetic);

        Assert.Multiple(() =>
        {
            Assert.That(normalised, Has.Count.EqualTo(21368));
            Assert.That(normalised.Values.Sum(), Is.EqualTo(5571.3225005340528).Within(1e-6));
            Assert.That(EpigeneticsAnalyzer.CalculateEpigeneticAge(normalised), Is.EqualTo(39.903122119627383).Within(1e-7));
        });
    }

    [Test]
    public void BmiqCalibrate_FewerProbesThanFitLimit_EqualsReference()
    {
        // Every 10th probe (2,137 < nfit = 20,000): sample() is then a permutation.
        var gold = Gold().Where((_, k) => k % 10 == 0).ToArray();
        var sample = Synthetic().Where((_, k) => k % 10 == 0).ToArray();

        var result = EpigeneticsAnalyzer.BmiqCalibrate(sample, gold);

        int[] at = { 1, 2, 3, 4, 5, 50, 500, 1000, 2000, 2137 };
        Assert.Multiple(() =>
        {
            Assert.That(result.Beta, Has.Count.EqualTo(2137));
            Assert.That(result.Beta.Sum(), Is.EqualTo(559.67691322708856).Within(1e-6));
            Assert.That(at.Select(i => result.Beta[i - 1]).ToArray(), Is.EqualTo(new[]
            {
                0.856058690762507624, 0.018649417051877528, 0.072664209575808325, 0.043295404369147049, 0.115187904091865523,
                0.044436889168138267, 0.022792537391121505, 0.085405515599608517, 0.164617163553555712, 0.084597887480135747,
            }).Within(Tolerance));
        });
    }

    [Test]
    public void BmiqCalibrate_MixtureFits_EqualReference()
    {
        var result = EpigeneticsAnalyzer.BmiqCalibrate(Synthetic(), Gold());

        Assert.Multiple(() =>
        {
            Assert.That(result.GoldStandardFit.A, Is.EqualTo(new[] { 2.3133589413249243, 1.9439237718920570, 14.4886417483537251 }).Within(1e-7));
            Assert.That(result.GoldStandardFit.B, Is.EqualTo(new[] { 38.2756599809963163, 2.2198614030330970, 2.7536493092204308 }).Within(1e-6));
            Assert.That(result.GoldStandardFit.Weights, Is.EqualTo(new[] { 0.65191682356442793, 0.17616117246652466, 0.17192200396904744 }).Within(1e-9));
            Assert.That(result.SampleFit.A, Is.EqualTo(new[] { 6.1400534507516502, 3.7189442729726188, 20.8458862792168844 }).Within(1e-7));
            Assert.That(result.SampleFit.B, Is.EqualTo(new[] { 49.2518457164638335, 4.6632119684028419, 6.0810169704508228 }).Within(1e-7));
            Assert.That(result.SampleFit.Weights, Is.EqualTo(new[] { 0.66792984034639280, 0.13453287193509131, 0.19753728771851589 }).Within(1e-9));
        });
    }

    #endregion

    #region Validation

    [Test]
    public void NormalizeBmiq_TooManyMissingProbes_Throws()
    {
        // StepwiseAnalysis.R switches normalisation off from 3000 missing probes on.
        var sample = ByProbe(Synthetic());
        foreach (var probe in EpigeneticsAnalyzer.HorvathBmiqProbes.Take(3000)) sample.Remove(probe);

        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.NormalizeBmiq(sample));
    }

    [Test]
    public void BmiqCalibrate_InvalidInput_Throws()
    {
        double[] two = { 0.1, 0.9 };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.BmiqCalibrate(null!, two));
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.BmiqCalibrate(two, null!));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.BmiqCalibrate(two, new[] { 0.1 }));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.BmiqCalibrate(new[] { 0.1, double.NaN }, two));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.BmiqCalibrate(two, new[] { 0.1, 1.5 }));
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.NormalizeBmiq(null!));
            // A constant profile has no methylated probes to locate a mode.
            Assert.Throws<InvalidOperationException>(
                () => EpigeneticsAnalyzer.BmiqCalibrate(Enumerable.Repeat(0.05, 2137).ToArray(),
                    Gold().Where((_, k) => k % 10 == 0).ToArray()));
        });
    }

    #endregion
}
