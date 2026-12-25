// Test Unit: EPIGEN-DMR-001 — methylKit filterByCoverage / normalizeCoverage (audit R3-A6).
// TestSpec: tests/TestSpecs/EPIGEN-DMR-001.md
// Oracle (TestData/Epigenetics): methylkit_coverage_simulate.R runs the function bodies of methylKit 1.40.0 (backbone.R
// filterByCoverage,methylRaw; normalizeCoverage.R) transcribed line for line in R 4.3.3, and the tile -> unite -> Fisher -> BH tail of the
// pipeline, on three synthetic samples (300/260/320 sites, PCR-like coverage tail) plus a two-sample rounding-tie set.

using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.EpigeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
[Category("EPIGEN-DMR-001")]
public class EpigeneticsAnalyzer_CoverageFilter_Tests
{
    private static List<string[]> LoadRows(string resource)
    {
        using var stream = typeof(EpigeneticsAnalyzer_CoverageFilter_Tests).Assembly
            .GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.Epigenetics.{resource}")!;
        using var reader = new StreamReader(stream);
        var rows = new List<string[]>();
        reader.ReadLine();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            if (line.Length > 0) rows.Add(line.Split('\t'));
        return rows;
    }

    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);
    private static double D(string s) => double.Parse(s, CultureInfo.InvariantCulture);

    private static MethylationSite Site(int position, int c, int t) =>
        new(position, MethylationType.CpG, "CG", (double)c / (c + t), c + t);

    private static List<MethylationSite> Sample(int sample) =>
        LoadRows("methylkit_coverage_sites.tsv").Where(r => I(r[0]) == sample).Select(r => Site(I(r[1]), I(r[2]), I(r[3]))).ToList();

    private static (int Position, int C, int T)[] Counts(IEnumerable<MethylationSite> sites) =>
        sites.Select(s => (s.Position, MethylatedReadsOf(s), s.Coverage - MethylatedReadsOf(s))).ToArray();

    private static int MethylatedReadsOf(MethylationSite s) => (int)Math.Round(s.MethylationLevel * s.Coverage);

    private static (int Position, int C, int T)[] Expected(string file, string config, int sample) =>
        LoadRows(file).Where(r => r[0] == config && I(r[1]) == sample).Select(r => (I(r[2]), I(r[3]), I(r[4]))).ToArray();

    private static readonly Dictionary<string, (double? LoCount, double? LoPerc, double? HiCount, double? HiPerc)> FilterConfigs = new()
    {
        ["lo10"] = (10, null, null, null),
        ["lop20"] = (null, 20, null, null),
        ["hi60"] = (null, null, 60, null),
        ["hip99"] = (null, null, null, 99),
        ["perc_over_count"] = (5, 30, 20, 95),
        ["band"] = (null, 10, null, 90),
        ["hip999"] = (null, null, null, 99.9),
        ["none"] = (null, null, null, null),
    };

    [TestCaseSource(nameof(FilterCases))]
    public void FilterByCoverage_EqualsMethylKit(string config, int sample)
    {
        var (lo, loPerc, hi, hiPerc) = FilterConfigs[config];
        var expected = Expected("methylkit_coverage_filter_expected.tsv", config, sample);

        var actual = FilterByCoverage(Sample(sample), lo, loPerc, hi, hiPerc);

        Assert.That(Counts(actual), Is.EqualTo(expected));
        Assert.That(expected.Length, Is.GreaterThan(0));
        if (config != "none")
            Assert.That(actual.Count, Is.LessThan(Sample(sample).Count));
    }

    private static IEnumerable<TestCaseData> FilterCases() =>
        FilterConfigs.Keys.SelectMany(c => Enumerable.Range(0, 3).Select(s => new TestCaseData(c, s).SetName($"FilterByCoverage_{c}_sample{s}")));

    [Test]
    public void FilterByCoverage_UpperBoundIsExclusive_LowerInclusive()
    {
        var sites = new[] { Site(1, 1, 1), Site(2, 2, 1), Site(3, 3, 1), Site(4, 4, 1) }; // coverage 2,3,4,5
        Assert.That(FilterByCoverage(sites, loCount: 3, hiCount: 5).Select(s => s.Coverage), Is.EqualTo(new[] { 3, 4 }));
        // R quantile(c(2,3,4,5), 0.5) = 3.5 -> lo.perc keeps coverage >= 3.5
        Assert.That(FilterByCoverage(sites, loPerc: 50).Select(s => s.Coverage), Is.EqualTo(new[] { 4, 5 }));
        // quantile(c(2,3,4,5), 1) = 5 -> hi.perc = 100 discards the maximum itself
        Assert.That(FilterByCoverage(sites, hiPerc: 100).Select(s => s.Coverage), Is.EqualTo(new[] { 2, 3, 4 }));
    }

    [Test]
    public void FilterByCoverage_NoCutoff_ReturnsInputUnchanged_AndZeroCoverageIsNotAMethylKitBase()
    {
        var withZero = new[] { Site(1, 1, 1), new MethylationSite(2, MethylationType.CpG, "CG", 0.0, 0) };
        Assert.That(FilterByCoverage(withZero), Is.EqualTo(withZero));
        Assert.That(FilterByCoverage(withZero, loCount: 0).Select(s => s.Position), Is.EqualTo(new[] { 1 }));
        Assert.That(FilterByCoverage(Array.Empty<MethylationSite>(), hiPerc: 99), Is.Empty);
    }

    [Test]
    public void FilterByCoverage_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => FilterByCoverage(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => FilterByCoverage(Sample(0), loPerc: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => FilterByCoverage(Sample(0), hiPerc: 100.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => FilterByCoverage(Sample(0), hiPerc: double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => FilterByCoverage(Sample(0), loCount: double.PositiveInfinity));
    }

    [TestCase("main_median", "median", 0)]
    [TestCase("main_median", "median", 1)]
    [TestCase("main_median", "median", 2)]
    [TestCase("main_mean", "mean", 0)]
    [TestCase("main_mean", "mean", 1)]
    [TestCase("main_mean", "mean", 2)]
    public void NormalizeCoverage_EqualsMethylKit(string config, string method, int sample)
    {
        var samples = Enumerable.Range(0, 3).Select(i => (IEnumerable<MethylationSite>)Sample(i)).ToList();
        var normalized = NormalizeCoverage(samples, method == "median" ? CoverageNormalization.Median : CoverageNormalization.Mean);

        var expected = Expected("methylkit_coverage_normalize_expected.tsv", config, sample);
        Assert.That(Counts(normalized[sample]), Is.EqualTo(expected));
        // the sample with the largest median/mean is unchanged (sc.fac = 1)
        Assert.That(Counts(normalized[1]), Is.EqualTo(Counts(Sample(1))));
    }

    [TestCase("tie_median", CoverageNormalization.Median)]
    [TestCase("tie_mean", CoverageNormalization.Mean)]
    public void NormalizeCoverage_RoundHalfToEven_AndCountsOfTheTiling(string config, CoverageNormalization method)
    {
        // Sample 3: coverage 2 everywhere, sample 4: coverage 3 -> sc.fac 1.5; coverage 2 -> 3, C = round(3 * 0.5) = round(1.5) = 2 and T = 2 (R round half to even):
        // methylKit keeps numCs' + numTs' = 4 > coverage' = 3, and the tiling sums the counts, so the returned site carries C' + T'.
        var samples = new[] { Sample(3), Sample(4) }.Select(s => (IEnumerable<MethylationSite>)s).ToList();
        var normalized = NormalizeCoverage(samples, method);
        for (int i = 0; i < 2; i++)
            Assert.That(Counts(normalized[i]), Is.EqualTo(Expected("methylkit_coverage_normalize_expected.tsv", config, 3 + i)), $"sample {i}");
        Assert.That(normalized[0][0].Coverage, Is.EqualTo(4));
        Assert.That(normalized[0][0].MethylationLevel, Is.EqualTo(0.5));
    }

    [Test]
    public void NormalizeCoverage_NoneAndEmptySamples()
    {
        var samples = new[] { Sample(0), new List<MethylationSite>() }.Select(s => (IEnumerable<MethylationSite>)s).ToList();
        Assert.That(NormalizeCoverage(samples, CoverageNormalization.None)[0], Is.EqualTo(Sample(0)));
        var normalized = NormalizeCoverage(samples, CoverageNormalization.Median);
        Assert.That(Counts(normalized[0]), Is.EqualTo(Counts(Sample(0))), "an empty sample does not enter the maximum");
        Assert.That(normalized[1], Is.Empty);
        Assert.Throws<ArgumentNullException>(() => NormalizeCoverage(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => NormalizeCoverage(samples, (CoverageNormalization)9));
    }

    [TestCase("median", CoverageNormalization.Median)]
    [TestCase("mean", CoverageNormalization.Mean)]
    public void FindDMRs_FilterThenNormalize_EqualsMethylKitPipeline(string name, CoverageNormalization method)
    {
        // methylKit: filterByCoverage(lo.count = 8, hi.perc = 99) -> normalizeCoverage(method) -> tileMethylCounts(win 100) -> unite -> Fisher -> BH.
        var options = new DmrOptions
        {
            WindowSize = 100, MaxQValue = 1, MinDifference = 0, QValueMethod = DmrQValueMethod.BenjaminiHochberg,
            MinCoverage = 8, HighCoveragePercentile = 99, CoverageNormalization = method
        };
        // q-cutoff 1 is strict (q < 1): windows whose BH q is exactly 1 are not reported, in R and here.
        var expected = LoadRows($"methylkit_coverage_dmr_{name}_expected.tsv").Where(r => D(r[4]) < 1 - 1e-9).ToList();

        var actual = FindDMRs(Sample(0), Sample(1), options).Where(r => r.QValue < 1 - 1e-9).ToList();

        Assert.That(actual, Has.Count.EqualTo(expected.Count));
        Assert.That(actual.Count, Is.GreaterThan(30));
        Assert.Multiple(() =>
        {
            for (int i = 0; i < actual.Count; i++)
            {
                var (a, e) = (actual[i], expected[i]);
                Assert.That((a.Start, a.End, a.CpGCount), Is.EqualTo((I(e[0]), I(e[1]), I(e[2]))), $"window {i}");
                Assert.That(a.PValue, Is.EqualTo(D(e[3])).Within(1e-9).Percent, $"p {i}");
                Assert.That(a.QValue, Is.EqualTo(D(e[4])).Within(1e-11), $"q {i}");
                Assert.That(a.MeanDifference, Is.EqualTo(D(e[5])).Within(1e-12), $"meth.diff {i}");
            }
        });

        // the pre-processing changes the result (default off = previous behaviour)
        var plain = FindDMRs(Sample(0), Sample(1), options with { MinCoverage = null, HighCoveragePercentile = null, CoverageNormalization = CoverageNormalization.None }).ToList();
        Assert.That(plain.Select(r => r.MeanDifference), Is.Not.EqualTo(actual.Select(r => r.MeanDifference)));
    }

    [Test]
    public void DmrOptions_CoverageDefaultsAreOff_AndInvalidValuesThrow()
    {
        var o = new DmrOptions();
        Assert.That((o.MinCoverage, o.LowCoveragePercentile, o.HighCoverage, o.HighCoveragePercentile, o.CoverageNormalization),
            Is.EqualTo(((double?)null, (double?)null, (double?)null, (double?)null, CoverageNormalization.None)));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindDMRs(Sample(0), Sample(1), new DmrOptions { HighCoveragePercentile = 101 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindDMRs(Sample(0), Sample(1), new DmrOptions { LowCoveragePercentile = -0.1 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindDMRs(Sample(0), Sample(1), new DmrOptions { MinCoverage = double.NaN }));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindDMRs(Sample(0), Sample(1), new DmrOptions { CoverageNormalization = (CoverageNormalization)7 }));
    }
}
