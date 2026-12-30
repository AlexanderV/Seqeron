// Test Unit: EPIGEN-DMR-001 — methylKit percMethylation / getCorrelation / clusterSamples / PCASamples / diffMethPerChr (audit R6-A6).
// TestSpec: tests/TestSpecs/EPIGEN-DMR-001.md
// Oracle (TestData/Epigenetics/methylkit_qc_oracle.tsv): the Bioconductor package methylKit 1.28.0 run in R 4.3.3
// (tools/review/oracles/B15/methylkit_qc/methylkit_qc_oracle.R) on 6 samples x 559 united sites (chr1, chr2, chr10, chrX, chrM; NA rows from
// unite(min.per.group = 2)); expected values are full-precision output of the package functions (hclust merge / height / order, prcomp,
// cor, calculateDiffMeth -> diffMethPerChr). The signs of principal components are arbitrary and are normalised before comparing.

using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Annotation.EpigeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
[Category("EPIGEN-DMR-001")]
public class EpigeneticsAnalyzer_MethylationQc_Tests
{
    private static readonly Lazy<List<string[]>> Rows = new(() =>
    {
        using var stream = typeof(EpigeneticsAnalyzer_MethylationQc_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.methylkit_qc_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            if (line.Length > 0) rows.Add(line.Split('\t'));
        return rows;
    });

    private static double D(string s) => s == "NA" ? double.NaN : double.Parse(s, CultureInfo.InvariantCulture);
    private static double[] Vec(string s) => s.Split(',').Select(D).ToArray();
    private static IEnumerable<string[]> Section(string kind) => Rows.Value.Where(r => r[0] == kind);

    private static readonly Lazy<MethylBase> Data = new(() =>
    {
        var ids = Rows.Value.First(r => r[0] == "samples")[1].Split(',');
        var sites = Section("site").Select(r =>
        {
            var pairs = r[5].Split(',').Select(p => p.Split('/')).ToArray();
            return new MethylBaseSite(r[1], long.Parse(r[2]), long.Parse(r[3]), r[4][0],
                pairs.Select(p => D(p[0])).ToArray(), pairs.Select(p => D(p[1])).ToArray());
        }).ToList();
        return new MethylBase(ids, sites);
    });

    private static void AssertClose(double expected, double actual, double relative, string what)
    {
        if (double.IsNaN(expected)) { Assert.That(actual, Is.NaN, what); return; }
        Assert.That(actual, Is.EqualTo(expected).Within(Math.Max(1e-12, Math.Abs(expected) * relative)), what);
    }

    [Test]
    public void Fixture_HasNaRowsAndAllChromosomes()
    {
        Assert.That(Data.Value.Sites, Has.Count.EqualTo(559));
        Assert.That(Data.Value.Sites.Count(s => s.NumCs.Any(double.IsNaN)), Is.GreaterThan(50), "unite(min.per.group) leaves NA rows");
        Assert.That(Data.Value.Sites.Select(s => s.Chromosome).Distinct(), Is.EquivalentTo(new[] { "chr1", "chr2", "chr10", "chrX", "chrM" }));
    }

    [Test]
    public void PercentMethylation_EqualsMethylKit_WithRowIds()
    {
        var expected = Section("perc").ToList();
        var result = PercentMethylation(Data.Value, rowIds: true);
        Assert.That(result.Percent, Has.Count.EqualTo(expected.Count));
        for (int i = 0; i < expected.Count; i++)
        {
            Assert.That(result.RowIds![i], Is.EqualTo(expected[i][1]));
            var e = Vec(expected[i][2]);
            for (int j = 0; j < e.Length; j++)
                AssertClose(e[j], result.Percent[i][j], 1e-14, $"row {i} sample {j}");
        }
    }

    [Test]
    public void PercentMethylation_WithoutRowIds_HasNone_AndZeroCoverageIsNaN()
    {
        var b = new MethylBase(["a", "b"], [new MethylBaseSite("chr1", 5, 5, '+', [0, 3], [0, 1])]);
        var r = PercentMethylation(b);
        Assert.That(r.RowIds, Is.Null);
        Assert.That(r.Percent[0][0], Is.NaN);
        Assert.That(r.Percent[0][1], Is.EqualTo(75.0));
    }

    [TestCase("pearson", MethylationCorrelationMethod.Pearson)]
    [TestCase("kendall", MethylationCorrelationMethod.Kendall)]
    [TestCase("spearman", MethylationCorrelationMethod.Spearman)]
    public void GetCorrelation_EqualsMethylKit(string name, MethylationCorrelationMethod method)
    {
        var expected = Section("cor").Where(r => r[1] == name).OrderBy(r => int.Parse(r[2])).Select(r => Vec(r[3])).ToArray();
        var actual = GetCorrelation(Data.Value, method);
        for (int i = 0; i < 6; i++)
            for (int j = 0; j < 6; j++)
                AssertClose(expected[i][j], actual[i][j], 1e-12, $"{name} [{i},{j}]");
    }

    [Test]
    public void GetCorrelation_NoCompleteSite_IsNaN_AndConstantSampleIsNaN()
    {
        var none = new MethylBase(["a", "b"], [new MethylBaseSite("c", 1, 1, '+', [double.NaN, 1], [1, 1])]);
        Assert.That(GetCorrelation(none)[0][1], Is.NaN);
        var constant = new MethylBase(["a", "b"], Enumerable.Range(1, 4).Select(i =>
            new MethylBaseSite("c", i, i, '+', [1, i], [1, 10 - i])).ToList());
        var m = GetCorrelation(constant);
        Assert.That(m[0][0], Is.NaN);
        Assert.That(m[1][1], Is.EqualTo(1.0).Within(1e-15));
    }

    private static readonly string[] DistanceNames = ["correlation", "euclidean", "maximum", "manhattan", "canberra", "binary", "minkowski"];
    private static readonly string[] MethodNames = ["ward", "ward.D2", "single", "complete", "average", "mcquitty", "median", "centroid"];

    private static SampleClusteringDistance ParseDistance(string s) => (SampleClusteringDistance)Array.IndexOf(DistanceNames, s);

    private static RHierarchicalClustering.Linkage ParseLinkage(string s) => s switch
    {
        "ward" => RHierarchicalClustering.Linkage.WardD,
        "ward.D2" => RHierarchicalClustering.Linkage.WardD2,
        "single" => RHierarchicalClustering.Linkage.Single,
        "complete" => RHierarchicalClustering.Linkage.Complete,
        "average" => RHierarchicalClustering.Linkage.Average,
        "mcquitty" => RHierarchicalClustering.Linkage.Mcquitty,
        "median" => RHierarchicalClustering.Linkage.Median,
        _ => RHierarchicalClustering.Linkage.Centroid,
    };

    private static void AssertTree(string[] row, SampleClustering actual)
    {
        var a = row[2].Split(',').Select(int.Parse).ToArray();
        var b = row[3].Split(',').Select(int.Parse).ToArray();
        var h = Vec(row[4]);
        var order = row[5].Split(',').Select(int.Parse).ToArray();
        Assert.That(actual.Tree.Merge.Select(m => m.A), Is.EqualTo(a), row[1] + " merge A");
        Assert.That(actual.Tree.Merge.Select(m => m.B), Is.EqualTo(b), row[1] + " merge B");
        for (int i = 0; i < h.Length; i++) AssertClose(h[i], actual.Tree.Height[i], 1e-12, row[1] + " height " + i);
        Assert.That(actual.Tree.Order, Is.EqualTo(order), row[1] + " order");
    }

    [Test]
    public void ClusterSamples_AllDistancesAndMethods_EqualMethylKit_56Trees()
    {
        int checkedTrees = 0;
        foreach (var row in Section("hclust").Where(r => r[1].EndsWith("|q0.5")))
        {
            var key = row[1].Split('|');
            AssertTree(row, ClusterSamples(Data.Value, ParseDistance(key[0]), ParseLinkage(key[1])));
            checkedTrees++;
        }

        Assert.That(checkedTrees, Is.EqualTo(56));
    }

    [Test]
    public void ClusterSamples_FilterVariants_EqualMethylKit()
    {
        int n = 0;
        foreach (var row in Section("hclust").Where(r => !r[1].EndsWith("|q0.5")))
        {
            var key = row[1].Split('|');
            var f = key[2].Split('_');
            AssertTree(row, ClusterSamples(Data.Value, ParseDistance(key[0]), ParseLinkage(key[1]),
                bool.Parse(f[0]), double.Parse(f[1], CultureInfo.InvariantCulture), bool.Parse(f[2])));
            n++;
        }

        Assert.That(n, Is.EqualTo(18));
    }

    [Test]
    public void ClusterSamples_DistanceVectors_EqualRDist()
    {
        foreach (var row in Section("dist"))
        {
            var expected = Vec(row[2]);
            var actual = ClusterSamples(Data.Value, ParseDistance(row[1]), RHierarchicalClustering.Linkage.Average).Distances;
            Assert.That(actual, Has.Count.EqualTo(expected.Length));
            for (int i = 0; i < expected.Length; i++) AssertClose(expected[i], actual[i], 1e-12, $"{row[1]} d[{i}]");
        }
    }

    [Test]
    public void ClusterSamples_SingleSample_Throws_AndZeroCoverageThrows()
    {
        var one = new MethylBase(["a"], [new MethylBaseSite("c", 1, 1, '+', [1], [1]), new MethylBaseSite("c", 2, 2, '+', [2], [1])]);
        Assert.Throws<ArgumentException>(() => ClusterSamples(one));
        var zero = new MethylBase(["a", "b"], [new MethylBaseSite("c", 1, 1, '+', [0, 1], [0, 1]), new MethylBaseSite("c", 2, 2, '+', [2, 1], [1, 4])]);
        Assert.Throws<ArgumentException>(() => ClusterSamples(zero));
        Assert.Throws<ArgumentNullException>(() => ClusterSamples(null!));
    }

    private static double[] SignFix(double[] v, double[] reference)
    {
        int at = Array.IndexOf(reference.Select(Math.Abs).ToArray(), reference.Select(Math.Abs).Max());
        return Math.Sign(v[at]) == Math.Sign(reference[at]) ? v : v.Select(x => -x).ToArray();
    }

    [Test]
    public void PcaSamples_AllConfigurations_EqualPrcomp()
    {
        var tags = Section("pca").Select(r => r[1]).Distinct().ToList();
        Assert.That(tags, Has.Count.EqualTo(4));
        foreach (var tag in tags)
        {
            var kv = tag.Split(',').Select(p => bool.Parse(p.Split('=')[1])).ToArray();
            var rows = Section("pca").Where(r => r[1] == tag).GroupBy(r => r[2]).ToDictionary(g => g.Key, g => g.First());
            var pca = PcaSamples(Data.Value, scale: kv[0], center: kv[1], transpose: kv[2]);
            var sdev = Vec(rows["sdev"][3]);
            for (int k = 0; k < sdev.Length; k++)
                Assert.That(pca.StandardDeviations[k], Is.EqualTo(sdev[k]).Within(1e-9 + sdev[k] * 1e-9), $"{tag} sdev {k}");
            var imp = rows["importance"];
            var prop = Vec(imp[3]); var cum = Vec(imp[4]);
            for (int k = 0; k < prop.Length; k++)
            {
                Assert.That(pca.ProportionOfVariance[k], Is.EqualTo(prop[k]).Within(1e-9), $"{tag} proportion {k}");
                Assert.That(pca.CumulativeProportion[k], Is.EqualTo(cum[k]).Within(1e-9), $"{tag} cumulative {k}");
            }

            for (int k = 0; k < 3; k++)
            {
                var rot = Vec(rows[$"rot{k + 1}"][3]);
                var mine = SignFix(pca.Rotation.Select(r => r[k]).ToArray(), rot);
                for (int j = 0; j < rot.Length; j++)
                    Assert.That(mine[j], Is.EqualTo(rot[j]).Within(1e-8), $"{tag} rotation {k} variable {j}");
                var x = Vec(rows[$"x{k + 1}"][3]);
                var scores = SignFix(pca.Scores.Select(r => r[k]).ToArray(), x);
                for (int i = 0; i < x.Length; i++)
                    Assert.That(scores[i], Is.EqualTo(x[i]).Within(1e-8), $"{tag} score {k} obs {i}");
            }
        }
    }

    [Test]
    public void PcaSamples_ConstantColumnWithScale_Throws()
    {
        var constant = new MethylBase(["a", "b", "c"], Enumerable.Range(1, 4).Select(i =>
            new MethylBaseSite("c", i, i, '+', [1, 1, 1 + i % 2], [1, 1, 2])).ToList());
        Assert.Throws<ArgumentException>(() => PcaSamples(constant, sdFilter: false, transpose: false));
    }

    private static List<MethylDiffSite> Diff() => Section("diff")
        .Select(r => new MethylDiffSite(r[1], long.Parse(r[2]), long.Parse(r[3]), r[4][0], D(r[5]), D(r[6]), D(r[7]))).ToList();

    [Test]
    public void DiffMethPerChromosome_EqualsMethylKit_FiveCutoffSets()
    {
        var sites = Diff();
        var cfgs = Section("perchr").Select(r => (r[1], r[2], r[3])).Distinct().ToList();
        Assert.That(cfgs, Has.Count.EqualTo(5));
        foreach (var (q, m, keep) in cfgs)
        {
            var rows = Section("perchr").Where(r => (r[1], r[2], r[3]) == (q, m, keep)).ToList();
            var result = DiffMethPerChromosome(sites, D(q), D(m), keep == "1");
            var all = Vec(rows.First(r => r[4] == "all")[5]);
            Assert.That(result.NumberHyper, Is.EqualTo((int)all[0]), $"{q}/{m} all hyper");
            AssertClose(all[1], result.PercentHyper, 1e-13, "all %hyper");
            Assert.That(result.NumberHypo, Is.EqualTo((int)all[2]));
            AssertClose(all[3], result.PercentHypo, 1e-13, "all %hypo");
            var perChr = rows.Where(r => r[4] != "all").ToList();
            Assert.That(result.PerChromosome.Select(c => c.Chromosome), Is.EqualTo(perChr.Select(r => r[4])), $"{q}/{m} order");
            for (int i = 0; i < perChr.Count; i++)
            {
                var e = Vec(perChr[i][5]);
                var a = result.PerChromosome[i];
                Assert.That(a.NumberHyper, Is.EqualTo((int)e[0]));
                AssertClose(e[1], a.PercentHyper, 1e-13, "%hyper");
                Assert.That(a.NumberHypo, Is.EqualTo((int)e[2]));
                AssertClose(e[3], a.PercentHypo, 1e-13, "%hypo");
            }
        }
    }

    [Test]
    public void DiffMethPerChromosome_BoundariesNaAndEmptyChromosomes()
    {
        var sites = new List<MethylDiffSite>
        {
            new("chr2", 1, 1, '+', 0.1, 0.001, 25.0),   // meth.diff >= cutoff is inclusive, q strict
            new("chr2", 2, 2, '+', 0.1, 0.01, 30.0),    // q == cutoff: not selected
            new("chr2", 3, 3, '+', 0.1, 0.001, -25.0),  // <= -cutoff: hypo
            new("chr2", 4, 4, '+', 0.1, double.NaN, 90.0), // NA q: neither
            new("chr1", 5, 5, '+', 0.1, 0.5, 90.0),     // no hyper / hypo on chr1
        };
        var r = DiffMethPerChromosome(sites);
        Assert.That(r.PerChromosome.Select(c => c.Chromosome), Is.EqualTo(new[] { "chr2" }));
        Assert.That((r.PerChromosome[0].NumberHyper, r.PerChromosome[0].NumberHypo), Is.EqualTo((1, 1)));
        Assert.That(r.PerChromosome[0].PercentHyper, Is.EqualTo(25.0));
        Assert.That(r.PercentHyper, Is.EqualTo(20.0), "global percentage is relative to all rows");
        var kept = DiffMethPerChromosome(sites, keepEmptyChromosomes: true);
        Assert.That(kept.PerChromosome.Select(c => c.Chromosome), Is.EqualTo(new[] { "chr1", "chr2" }));
        Assert.That(kept.PerChromosome[0].NumberHyper, Is.EqualTo(0));
        Assert.Throws<ArgumentNullException>(() => DiffMethPerChromosome(null!));
    }
}
