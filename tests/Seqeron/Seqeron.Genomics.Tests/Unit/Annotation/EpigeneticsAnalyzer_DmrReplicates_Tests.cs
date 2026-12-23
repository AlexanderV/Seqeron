// Test Unit: EPIGEN-DMR-001 — methylKit replicate regime and one-sample options (audit A7/A8).
// TestSpec: tests/TestSpecs/EPIGEN-DMR-001.md
// Oracle files (TestData/Epigenetics), produced in R 4.3.3 with the unmodified functions of methylKit 1.40.0
// (logReg, estimateShrinkageMN, p.adjusted, fast.fisher, midPval, .CpG.dinuc.unifyOld), limma 4.0.1 (squeezeVar,
// fitFDist, fitFDistUnequalDF1) and qvalue 2.46.0 (pi0est, qvalue); tileMethylCounts/unite transcribed from
// regionalize.R / backbone.R.
//   methylkit_dmr_sites.tsv     five synthetic datasets (3v3, 2v2, 1v1, 2v1, CpG dyads with strands)
//   methylkit_dmr_expected.tsv  every returned window of 30 option sets (p, q, meth.diff)
//   methylkit_padjust_oracle.tsv  R p.adjust / qvalue on 150 p-values

using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Annotation.EpigeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
[Category("EPIGEN-DMR-001")]
public class EpigeneticsAnalyzer_DmrReplicates_Tests
{
    private static List<string[]> LoadRows(string resource)
    {
        using var stream = typeof(EpigeneticsAnalyzer_DmrReplicates_Tests).Assembly
            .GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.Epigenetics.{resource}")!;
        using var reader = new StreamReader(stream);
        var rows = new List<string[]>();
        reader.ReadLine(); // header
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            if (line.Length > 0) rows.Add(line.Split('\t'));
        return rows;
    }

    private static double D(string s) => double.Parse(s, CultureInfo.InvariantCulture);

    private static (List<IEnumerable<MethylationSite>> Control, List<IEnumerable<MethylationSite>> Treatment) Dataset(string name)
    {
        var samples = LoadRows("methylkit_dmr_sites.tsv")
            .Where(r => r[0] == name)
            .GroupBy(r => int.Parse(r[1], CultureInfo.InvariantCulture))
            .OrderBy(g => g.Key)
            .Select(g => (IEnumerable<MethylationSite>)g.Select(r =>
            {
                int c = int.Parse(r[3], CultureInfo.InvariantCulture), t = int.Parse(r[4], CultureInfo.InvariantCulture);
                return new MethylationSite(int.Parse(r[2], CultureInfo.InvariantCulture), MethylationType.CpG, "CG",
                    c + t == 0 ? 0 : (double)c / (c + t), c + t, r[5] == "-");
            }).ToList())
            .ToList();
        int controls = name switch { "d33" => 3, "d22" or "d21" => 2, _ => 1 };
        return (samples.Take(controls).ToList(), samples.Skip(controls).ToList());
    }

    private static readonly IReadOnlyList<double>[] Age =
        new[] { 31.0, 45, 52, 38, 61, 47 }.Select(a => (IReadOnlyList<double>)new[] { a }).ToArray();

    private static readonly IReadOnlyList<double>[] AgeBatch = Age
        .Select((row, i) => (IReadOnlyList<double>)new[] { row[0], i % 2 }).ToArray();

    private static readonly DmrOptions Base = new() { WindowSize = 100, MaxQValue = 1, MinDifference = 0 };

    private static IEnumerable<TestCaseData> OracleCases()
    {
        static TestCaseData Case(string id, string dataset, DmrOptions options) =>
            new TestCaseData(id, dataset, options).SetArgDisplayNames(id);

        var mn = Base with { Overdispersion = DmrOverdispersion.MN };
        var shrink = Base with { Overdispersion = DmrOverdispersion.ShrinkMN };
        yield return Case("r33_default", "d33", Base);
        yield return Case("r33_MN", "d33", mn);
        yield return Case("r33_shrink", "d33", shrink);
        yield return Case("r33_MN_chisq", "d33", mn with { DispersionTest = DmrDispersionTest.ChiSquared });
        yield return Case("r33_age", "d33", Base with { Covariates = Age });
        yield return Case("r33_agebatch_MN", "d33", mn with { Covariates = AgeBatch });
        yield return Case("r33_mpg2_shrink", "d33", shrink with { MinSamplesPerGroup = 2 });
        yield return Case("r33_mpg2_MN_age", "d33", mn with { MinSamplesPerGroup = 2, Covariates = Age });
        yield return Case("r33_mean", "d33", Base with { Effect = DmrEffect.Mean, QValueMethod = DmrQValueMethod.BenjaminiHochberg });
        yield return Case("r33_predicted", "d33", Base with { Effect = DmrEffect.Predicted, QValueMethod = DmrQValueMethod.Holm, Covariates = Age });
        yield return Case("r22_default", "d22", Base);
        yield return Case("r22_shrink", "d22", shrink with { QValueMethod = DmrQValueMethod.Hommel });
        yield return Case("r22_MN_step", "d22", mn with { StepSize = 30 });
        yield return Case("r21_default", "d21", Base);
        yield return Case("r21_MN", "d21", mn);
        yield return Case("r33_hochberg", "d33", Base with { QValueMethod = DmrQValueMethod.Hochberg });
        yield return Case("r33_bonferroni", "d33", Base with { QValueMethod = DmrQValueMethod.Bonferroni });
        yield return Case("r33_BY", "d33", Base with { QValueMethod = DmrQValueMethod.BenjaminiYekutieli });
        yield return Case("r33_none", "d33", Base with { QValueMethod = DmrQValueMethod.None });
        yield return Case("r33_qvalue", "d33", mn with { QValueMethod = DmrQValueMethod.StoreyQValue });
        yield return Case("o_default", "d11", Base);
        yield return Case("o_step40", "d11", Base with { StepSize = 40 });
        yield return Case("o_step150", "d11", Base with { StepSize = 150 });
        yield return Case("o_midp", "d11", Base with { PairTest = DmrPairTest.MidP });
        yield return Case("o_qvalue", "d11", Base with { QValueMethod = DmrQValueMethod.StoreyQValue });
        yield return Case("o_hyper", "d11", Base with { Direction = DmrDirection.Hyper, MaxQValue = 0.01, MinDifference = 0.25 });
        yield return Case("o_hypo", "d11", Base with { Direction = DmrDirection.Hypo, MaxQValue = 0.05, MinDifference = 0.05 });
        yield return Case("o_destrand", "ds", Base with { Destrand = true });
        yield return Case("o_nodestrand", "ds", Base);
        yield return Case("o_destrand_step", "ds", Base with { Destrand = true, StepSize = 25 });
    }

    [TestCaseSource(nameof(OracleCases))]
    public void FindDMRsWithReplicates_EqualsMethylKit(string id, string dataset, DmrOptions options)
    {
        var (control, treatment) = Dataset(dataset);
        var expected = LoadRows("methylkit_dmr_expected.tsv").Where(r => r[0] == id).ToList();

        var actual = FindDMRsWithReplicates(control, treatment, options).ToList();

        Assert.That(actual, Has.Count.EqualTo(expected.Count).And.Not.Empty);
        Assert.Multiple(() =>
        {
            for (int i = 0; i < actual.Count; i++)
            {
                var (a, e) = (actual[i], expected[i]);
                Assert.That((a.Start, a.End, a.CpGCount),
                    Is.EqualTo((int.Parse(e[1], CultureInfo.InvariantCulture), int.Parse(e[2], CultureInfo.InvariantCulture),
                        int.Parse(e[3], CultureInfo.InvariantCulture))), $"window {i}");
                Assert.That(a.PValue, Is.EqualTo(D(e[4])).Within(1e-9).Percent, $"p {i}");
                // SLIM with π0 ≈ 1e-14 (rounding residue of a zero slope) is compared absolutely.
                Assert.That(a.QValue, Is.EqualTo(D(e[5])).Within(1e-11), $"q {i}");
                Assert.That(a.MeanDifference, Is.EqualTo(D(e[6])).Within(1e-12), $"meth.diff {i}");
            }
        });
    }

    [Test]
    public void FindDMRs_OptionsOverload_EqualsReplicateCallWithOneSamplePerGroup()
    {
        var (control, treatment) = Dataset("d11");
        var options = Base with { StepSize = 40 };

        Assert.That(FindDMRs(control[0], treatment[0], options), Is.EqualTo(FindDMRsWithReplicates(control, treatment, options)));
    }

    // A CpG dyad measured on both strands: without destrand the window has 2 covered cytosines (< cov.bases 3),
    // the two extra dyads make 3 units either way only when the strands are counted separately.
    [Test]
    public void FindDMRs_Destrand_CountsDyadsAsOneCoveredBase()
    {
        static MethylationSite[] Sample(double level) => new[]
        {
            new MethylationSite(10, MethylationType.CpG, "CG", level, 20),
            new MethylationSite(11, MethylationType.CpG, "CG", level, 20, ReverseStrand: true),
            new MethylationSite(50, MethylationType.CpG, "CG", level, 20),
        };

        var separate = FindDMRs(Sample(0.1), Sample(0.9), Base).ToList();
        var destranded = FindDMRs(Sample(0.1), Sample(0.9), Base with { Destrand = true }).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(separate.Single().CpGCount, Is.EqualTo(3));
            Assert.That(destranded, Is.Empty);
        });
    }

    [Test]
    public void FindDMRsWithReplicates_InvalidArguments_ThrowEagerly()
    {
        var (control, treatment) = Dataset("d33");
        Assert.Multiple(() =>
        {
            Assert.That(() => FindDMRsWithReplicates(null!, treatment), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => FindDMRsWithReplicates(control, Array.Empty<IEnumerable<MethylationSite>>()), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => FindDMRsWithReplicates(new IEnumerable<MethylationSite>[] { null! }, treatment), NUnit.Framework.Throws.ArgumentException);
            foreach (var bad in new[]
                     {
                         Base with { WindowSize = 0 }, Base with { StepSize = 0 }, Base with { MinCpGCount = 0 },
                         Base with { MinDifference = 2 }, Base with { MaxQValue = 0 }, Base with { MinSamplesPerGroup = 0 },
                         Base with { MinSamplesPerGroup = 4 }, Base with { Direction = (DmrDirection)9 },
                         Base with { Overdispersion = (DmrOverdispersion)9 }
                     })
                Assert.That(() => FindDMRsWithReplicates(control, treatment, bad), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), bad.ToString());
            Assert.That(() => FindDMRsWithReplicates(control, treatment, Base with { Covariates = Age.Take(5).ToArray() }), NUnit.Framework.Throws.ArgumentException);
            // methylKit: ncol(covariates) + 2 >= number of samples → "Too many covariates/too few replicates."
            var four = Age.Select(r => (IReadOnlyList<double>)new[] { r[0], 1, 2, 3 }).ToArray();
            Assert.That(() => FindDMRsWithReplicates(control, treatment, Base with { Covariates = four }),
                NUnit.Framework.Throws.ArgumentException.With.Message.Contains("Too many covariates"));
        });
    }

    // R 4.3.3: glm.fit(cbind(1,g,2+3g,v), y, weights = w, family = binomial()) — third column aliased (NA).
    [Test]
    public void FitBinomialLogitIrls_AliasedColumn_EqualsRGlm()
    {
        double[,] x =
        {
            { 1, 0, 2, 1 }, { 1, 0, 2, 4 }, { 1, 0, 2, 2 }, { 1, 1, 5, 8 }, { 1, 1, 5, 5 }, { 1, 1, 5, 7 }
        };

        var fit = StatisticsHelper.FitBinomialLogitIrls(x, new[] { .2, .3, .25, .7, .6, .9 }, new[] { 10.0, 20, 15, 30, 12, 9 });

        Assert.Multiple(() =>
        {
            Assert.That(fit.Coefficients[0], Is.EqualTo(-1.4512560563943839).Within(1e-10));
            Assert.That(fit.Coefficients[1], Is.EqualTo(1.2877372448032041).Within(1e-10));
            Assert.That(fit.Coefficients[2], Is.NaN);
            Assert.That(fit.Coefficients[3], Is.EqualTo(0.15096787940416617).Within(1e-10));
            Assert.That((fit.Rank, fit.ResidualDegreesOfFreedom), Is.EqualTo((3, 3)));
            Assert.That(fit.Deviance, Is.EqualTo(2.2873580053941422).Within(1e-10));
            Assert.That(fit.NullDeviance, Is.EqualTo(23.115847956738417).Within(1e-10));
            Assert.That(fit.FittedValues[3], Is.EqualTo(0.73966425013855486).Within(1e-12));
        });
    }

    // R 4.3.3: a group with no methylated read and thousands of reads (quasi-separation, 18 iterations).
    [Test]
    public void FitBinomialLogitIrls_AllZeroGroupWithDeepCoverage_EqualsRGlm()
    {
        double[,] x = { { 1, 0 }, { 1, 0 }, { 1, 0 }, { 1, 1 }, { 1, 1 }, { 1, 1 } };

        var fit = StatisticsHelper.FitBinomialLogitIrls(x, new[] { 0, 0, 0, 1, 0.5, 1 }, new[] { 5000.0, 8000, 9000, 7, 9, 4 });

        Assert.Multiple(() =>
        {
            Assert.That((fit.Rank, fit.Iterations), Is.EqualTo((2, 18)));
            Assert.That(fit.Coefficients[0], Is.EqualTo(-27.563138246975043).Within(1e-6));
            Assert.That(fit.Deviance, Is.EqualTo(8.849904426504148).Within(1e-9));
        });
    }

    [Test]
    public void AdjustPValuesAndStoreyQValues_EqualR()
    {
        var rows = LoadRows("methylkit_padjust_oracle.tsv");
        var p = rows.Select(r => D(r[0])).ToArray();
        var columns = new (int Column, double[] Actual)[]
        {
            (1, StatisticsHelper.AdjustPValues(p, PAdjustMethod.Holm)),
            (2, StatisticsHelper.AdjustPValues(p, PAdjustMethod.Hochberg)),
            (3, StatisticsHelper.AdjustPValues(p, PAdjustMethod.Hommel)),
            (4, StatisticsHelper.AdjustPValues(p, PAdjustMethod.Bonferroni)),
            (5, StatisticsHelper.AdjustPValues(p, PAdjustMethod.BenjaminiYekutieli)),
            (6, StatisticsHelper.StoreyQValues(p)),
        };

        Assert.Multiple(() =>
        {
            foreach (var (column, actual) in columns)
                Assert.That(actual, Is.EqualTo(rows.Select(r => D(r[column]))).AsCollection.Within(1e-9).Percent, $"column {column}");
            Assert.That(StatisticsHelper.StoreyPi0(p), Is.EqualTo(0.70967419901789441).Within(1e-9));
            Assert.That(StatisticsHelper.AdjustPValues(p, PAdjustMethod.None), Is.EqualTo(p));
            // R p.adjust: n = 1 unchanged; Hommel with n = 2 equals Hochberg.
            Assert.That(StatisticsHelper.AdjustPValues(new[] { 0.3 }, PAdjustMethod.Bonferroni), Is.EqualTo(new[] { 0.3 }));
            Assert.That(StatisticsHelper.AdjustPValues(new[] { 0.01, 0.04 }, PAdjustMethod.Hommel), Is.EqualTo(new[] { 0.02, 0.04 }));
        });
    }

    // R 4.3.3 trigamma().
    [TestCase(0.001, 1000001.6425331959)]
    [TestCase(0.5, 4.934802200544679)]
    [TestCase(1, 1.6449340668482264)]
    [TestCase(3.7, 0.31003785767003833)]
    [TestCase(20, 0.051270822935203131)]
    [TestCase(1000, 0.0010005001666666335)]
    public void Trigamma_EqualsR(double x, double expected)
        => Assert.That(StatisticsHelper.Trigamma(x), Is.EqualTo(expected).Within(1e-11).Percent);
}
