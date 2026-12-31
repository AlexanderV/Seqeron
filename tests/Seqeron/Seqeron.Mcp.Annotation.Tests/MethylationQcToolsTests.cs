using System.Globalization;
using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// MCP tools around methylKit calculateDiffMeth (R6-A6): <c>percent_methylation</c>, <c>methylation_correlation</c>, <c>diff_meth_per_chromosome</c>,
/// <c>cluster_methylation_samples</c>, <c>pca_methylation_samples</c>, <c>methylation_segmentation</c>, <c>methylation_segments_bed</c>. Expected values are
/// rows of the methylKit 1.28.0 oracles <c>methylkit_qc_oracle.tsv</c> / <c>methseg_oracle.tsv</c> (R 4.3.3), not wrapper output.
/// </summary>
[TestFixture]
public class MethylationQcToolsTests
{
    private static List<string[]> Rows(string resource)
    {
        using var reader = new StreamReader(typeof(MethylationQcToolsTests).Assembly.GetManifestResourceStream(resource)!);
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            if (line.Length > 0) rows.Add(line.Split('\t'));
        return rows;
    }

    private static readonly Lazy<List<string[]>> Qc = new(() => Rows("methylkit_qc_oracle.tsv"));
    private static readonly Lazy<List<string[]>> Seg = new(() => Rows("methseg_oracle.tsv"));

    private static double D(string s) => s == "NA" || s == "NaN" ? double.NaN : double.Parse(s, CultureInfo.InvariantCulture);

    private static (string[] Ids, List<MethylSiteInput> Sites) Data()
    {
        var ids = Qc.Value.First(r => r[0] == "samples")[1].Split(',');
        var sites = Qc.Value.Where(r => r[0] == "site").Select(r =>
        {
            var pairs = r[5].Split(',').Select(p => p.Split('/')).ToArray();
            return new MethylSiteInput(r[1], long.Parse(r[2]), long.Parse(r[3]), pairs.Select(p => D(p[0])).ToArray(), pairs.Select(p => D(p[1])).ToArray(), r[4]);
        }).ToList();
        return (ids, sites);
    }

    [Test]
    public void PercentMethylation_EqualsMethylKit()
    {
        var (ids, sites) = Data();
        var result = AnnotationTools.PercentMethylation(ids, sites, rowIds: true);
        var expected = Qc.Value.Where(r => r[0] == "perc").ToList();
        Assert.That(result.Percent, Has.Count.EqualTo(expected.Count));
        Assert.That(result.RowIds, Is.EqualTo(expected.Select(r => r[1])));
        for (int i = 0; i < expected.Count; i++)
        {
            var e = expected[i][2].Split(',').Select(D).ToArray();
            for (int j = 0; j < e.Length; j++)
            {
                if (double.IsNaN(e[j])) Assert.That(result.Percent[i][j], Is.Null);
                else Assert.That(result.Percent[i][j], Is.EqualTo(e[j]).Within(1e-12));
            }
        }
    }

    [TestCase("pearson")]
    [TestCase("kendall")]
    [TestCase("spearman")]
    public void MethylationCorrelation_EqualsMethylKit(string method)
    {
        var (ids, sites) = Data();
        var result = AnnotationTools.MethylationCorrelation(ids, sites, method);
        var rows = Qc.Value.Where(r => r[0] == "cor" && r[1] == method).ToList();
        Assert.That(rows, Has.Count.GreaterThan(0));
        foreach (var r in rows)
        {
            int i = int.Parse(r[2], CultureInfo.InvariantCulture) - 1;
            var e = r[3].Split(',').Select(D).ToArray();
            for (int j = 0; j < e.Length; j++) Assert.That(result.Correlation[i][j], Is.EqualTo(e[j]).Within(1e-12), $"{method} [{i},{j}]");
        }
    }

    [Test]
    public void DiffMethPerChromosome_EqualsMethylKit()
    {
        var sites = Qc.Value.Where(r => r[0] == "diff").Select(r => new MethylDiffSiteInput(r[1], long.Parse(r[2]), long.Parse(r[3]), D(r[6]), D(r[7]), D(r[5]), r[4])).ToList();
        var rows = Qc.Value.Where(r => r[0] == "perchr" && r[1] == "0.01" && r[2] == "25" && r[3] == "0").ToList();
        var result = AnnotationTools.DiffMethPerChromosome(sites, 0.01, 25, false);
        var all = rows.First(r => r[4] == "all")[5].Split(',').Select(D).ToArray();
        Assert.That(result.NumberHyper, Is.EqualTo((int)all[0]));
        Assert.That(result.PercentHyper, Is.EqualTo(all[1]).Within(1e-12));
        Assert.That(result.NumberHypo, Is.EqualTo((int)all[2]));
        Assert.That(result.PerChromosome.Select(c => c.Chromosome), Is.EqualTo(rows.Where(r => r[4] != "all").Select(r => r[4])));
    }

    [Test]
    public void ClusterMethylationSamples_EqualsHclust()
    {
        var (ids, sites) = Data();
        var row = Qc.Value.First(r => r[0] == "hclust" && r[1] == "correlation|ward|q0.5");
        var result = AnnotationTools.ClusterMethylationSamples(ids, sites);
        Assert.That(result.Merge.Select(m => m[0]), Is.EqualTo(row[2].Split(',').Select(int.Parse)));
        Assert.That(result.Merge.Select(m => m[1]), Is.EqualTo(row[3].Split(',').Select(int.Parse)));
        Assert.That(result.Height, Is.EqualTo(row[4].Split(',').Select(D)).Within(1e-12));
        Assert.That(result.Order, Is.EqualTo(row[5].Split(',').Select(int.Parse)));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ClusterMethylationSamples(ids, sites, dist: "nope"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.ClusterMethylationSamples(ids, sites, method: "nope"));
    }

    [Test]
    public void PcaMethylationSamples_HasPrcompStandardDeviations()
    {
        var (ids, sites) = Data();
        var rows = Qc.Value.Where(r => r[0] == "pca" && r[1] == "scale=TRUE,center=TRUE,transpose=TRUE").ToList();
        var sdev = rows.First(r => r[2] == "sdev")[3].Split(',').Select(D).ToArray();
        var result = AnnotationTools.PcaMethylationSamples(ids, sites);
        Assert.That(result.StandardDeviations.Take(sdev.Length - 1), Is.EqualTo(sdev.Take(sdev.Length - 1)).Within(1e-9));
        Assert.That(result.ProportionOfVariance.Sum(), Is.EqualTo(1.0).Within(1e-9));
    }

    [Test]
    public void MethylationSegmentation_EqualsMethSeg_AndBed()
    {
        var sites = Seg.Value.Where(r => r[0] == "A_raw_default" && r[1] == "site").Select(r => new MethylScoreSiteInput(r[2], long.Parse(r[3]), long.Parse(r[4]), D(r[5]))).ToList();
        var expected = Seg.Value.Where(r => r[0] == "A_raw_default" && r[1] == "seg").ToList();
        var result = AnnotationTools.MethylationSegmentation(sites);
        Assert.That(result, Has.Count.EqualTo(expected.Count));
        for (int i = 0; i < expected.Count; i++)
        {
            Assert.That((result[i].Chromosome, result[i].Start, result[i].End, result[i].NumMark, result[i].StartRow, result[i].EndRow, result[i].SegGroup),
                Is.EqualTo((expected[i][2], long.Parse(expected[i][3]), long.Parse(expected[i][4]), int.Parse(expected[i][6]), int.Parse(expected[i][8]), int.Parse(expected[i][9]), expected[i][10])));
            Assert.That(result[i].SegMean, Is.EqualTo(D(expected[i][7])).Within(1e-9));
        }

        using var reader = new StreamReader(typeof(MethylationQcToolsTests).Assembly.GetManifestResourceStream("methseg_A.bed")!);
        Assert.That(AnnotationTools.MethylationSegmentsBed(result).Bed, Is.EqualTo(reader.ReadToEnd()));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationSegmentation([new MethylScoreSiteInput("chr1", 1, 1, 5)]));
    }
}
