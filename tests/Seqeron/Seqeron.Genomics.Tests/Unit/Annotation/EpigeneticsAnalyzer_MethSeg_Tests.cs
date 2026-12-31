// Test Unit: EPIGEN-DMR-001 — methylKit methSeg / methSeg2bed (fastseg segmentation + mclust grouping), audit R6-A6.3.
// TestSpec: tests/TestSpecs/EPIGEN-DMR-001.md
// Oracle (TestData/Epigenetics/methseg_oracle.tsv, methseg_*.bed): the real methylKit 1.28.0 with fastseg 1.48.0, mclust 6.1.4 and rtracklayer
// in R 4.3.3 (tools/review/oracles/B15/methylkit_qc/methseg_oracle.R) on 4 chromosomes x 260-700 CpGs (raw, with two coverage-0 sites) and
// 2 chromosomes of a methylDiff object, eight option sets. Segments are compared exactly (coordinates, rows, group) and by value (mean).

using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Annotation.EpigeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
[Category("EPIGEN-DMR-001")]
public class EpigeneticsAnalyzer_MethSeg_Tests
{
    private static readonly Lazy<List<string[]>> Rows = new(() =>
    {
        using var reader = new StreamReader(typeof(EpigeneticsAnalyzer_MethSeg_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.methseg_oracle.tsv")!);
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            if (line.Length > 0) rows.Add(line.Split('\t'));
        return rows;
    });

    private static string Resource(string name)
    {
        using var reader = new StreamReader(typeof(EpigeneticsAnalyzer_MethSeg_Tests).Assembly.GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.Epigenetics.{name}")!);
        return reader.ReadToEnd();
    }

    private static double D(string s) => s == "NaN" ? double.NaN : double.Parse(s, CultureInfo.InvariantCulture);

    private static List<MethSegSite> Sites(string tag) => Rows.Value.Where(r => r[0] == tag && r[1] == "site")
        .Select(r => new MethSegSite(r[2], long.Parse(r[3], CultureInfo.InvariantCulture), long.Parse(r[4], CultureInfo.InvariantCulture), D(r[5]))).ToList();

    private static List<MethylSegment> Expected(string tag) => Rows.Value.Where(r => r[0] == tag && r[1] == "seg")
        .Select(r => new MethylSegment(r[2], long.Parse(r[3]), long.Parse(r[4]), r[5], int.Parse(r[6]), D(r[7]), int.Parse(r[8]), int.Parse(r[9]), r[10])).ToList();

    private static void AssertSegments(IReadOnlyList<MethylSegment> actual, List<MethylSegment> expected, string tag)
    {
        Assert.That(actual, Has.Count.EqualTo(expected.Count), tag + " segment count");
        for (int i = 0; i < expected.Count; i++)
        {
            var (a, e) = (actual[i], expected[i]);
            Assert.That((a.Chromosome, a.Start, a.End, a.Id, a.NumMark, a.StartRow, a.EndRow, a.SegGroup),
                Is.EqualTo((e.Chromosome, e.Start, e.End, e.Id, e.NumMark, e.StartRow, e.EndRow, e.SegGroup)), $"{tag} segment {i}");
            Assert.That(a.SegMean, Is.EqualTo(e.SegMean).Within(1e-9 * Math.Max(1, Math.Abs(e.SegMean))), $"{tag} segment {i} mean");
        }
    }

    public static IEnumerable<TestCaseData> Cases()
    {
        yield return new TestCaseData("A_raw_default", new MethSegOptions()).SetName("raw defaults");
        yield return new TestCaseData("B_raw_join", new MethSegOptions(JoinNeighbours: true)).SetName("raw join.neighbours");
        yield return new TestCaseData("D_raw_type2", new MethSegOptions(Type: 2)).SetName("raw fastseg type 2 (segmentCyberT)");
        yield return new TestCaseData("E_raw_alpha_minseg", new MethSegOptions(Alpha: 12, MinSeg: 6, Delta: 3, CyberWeight: 4)).SetName("raw alpha 12, minSeg 6, delta 3, cyberWeight 4");
        yield return new TestCaseData("F_raw_G13_E", new MethSegOptions(MclustGroups: [1, 2, 3], MclustModels: ["E"])).SetName("raw Mclust G 1:3 model E");
        yield return new TestCaseData("G_raw_nomerge", new MethSegOptions(SegMedianT: [0, 0], JoinNeighbours: true)).SetName("raw no merging of segments + join");
        yield return new TestCaseData("H_raw_eps_segT", new MethSegOptions(Eps: 2.5, SegMedianT: [40], MaxInt: 25, MclustGroups: [2, 3, 4, 5, 6])).SetName("raw eps 2.5, segMedianT 40, maxInt 25, G 2:6");
    }

    [TestCaseSource(nameof(Cases))]
    public void RawSites_EqualMethylKitMethSeg(string tag, MethSegOptions options)
    {
        var sites = Sites(tag);
        Assert.That(sites, Has.Count.EqualTo(1680));
        AssertSegments(MethSeg(sites, "meth", options), Expected(tag), tag);
    }

    [Test]
    public void MethylDiff_EqualsMethylKitMethSeg()
    {
        var sites = Sites("C_diff_default");
        var diff = sites.Select(s => new MethylDiffSite(s.Chromosome, s.Start, s.End, '+', 0.5, 0.5, s.Score)).ToList();
        AssertSegments(MethSegDiff(diff), Expected("C_diff_default"), "diff");
    }

    [Test]
    public void MethylRaw_ScoreIsHundredTimesNumCsOverCoverage()
    {
        var sites = new[]
        {
            ("chr1", 10L, 12.0, 38.0), ("chr1", 20L, 11.0, 39.0), ("chr1", 30L, 13.0, 37.0), ("chr1", 40L, 10.0, 40.0), ("chr1", 50L, 12.0, 38.0), ("chr1", 60L, 11.0, 39.0),
            ("chr1", 70L, 12.0, 38.0), ("chr1", 80L, 11.0, 39.0), ("chr1", 90L, 13.0, 37.0), ("chr1", 100L, 10.0, 40.0), ("chr1", 110L, 12.0, 38.0), ("chr1", 120L, 11.0, 39.0),
        };
        var data = new MethylBase(["S"], sites.Select(s => new MethylBaseSite(s.Item1, s.Item2, s.Item2, '+', [s.Item3], [s.Item4])).ToList());
        var raw = MethSegRaw(data);
        var viaScores = MethSeg(sites.Select(s => new MethSegSite(s.Item1, s.Item2, s.Item2, 100.0 * s.Item3 / (s.Item3 + s.Item4))).ToList());
        Assert.That(raw, Is.EqualTo(viaScores));
        Assert.Throws<ArgumentOutOfRangeException>(() => MethSegRaw(data, 1));
    }

    [Test]
    public void Bed_EqualsRtracklayerExport()
    {
        var segments = MethSeg(Sites("A_raw_default"));
        Assert.That(MethSegToBed(segments), Is.EqualTo(Resource("methseg_A.bed")));
        Assert.That(MethSegToBed(segments, trackLine: null), Is.EqualTo(Resource("methseg_A_notrack.bed")));
        Assert.That(MethSegToBed(segments, colorRamp: false), Is.EqualTo(Resource("methseg_A_nocolor.bed")));
    }

    [Test]
    public void Preconditions_AreThoseOfMethSeg()
    {
        Assert.Throws<ArgumentException>(() => MethSeg([new MethSegSite("chr1", 1, 1, 5)]));
        Assert.Throws<ArgumentException>(() => MethSeg([new MethSegSite("chr1", 1, 1, 5), new MethSegSite("chr2", 1, 1, 5)]), "no chromosome with two ranges");
        var many = Enumerable.Range(1, 12000).Select(i => new MethSegSite("chr1", i, i, i % 7 < 3 ? 10 : 80 + (i % 5))).ToList();
        Assert.Throws<ArgumentException>(() => MethSeg(many, options: new MethSegOptions(Alpha: 3000, MinSeg: 2)), "more than 2000 segments need a mixture subset");
        Assert.Throws<ArgumentException>(() => MethSegToBed([]));
    }

    [Test]
    public void SingleSegment_GetsGroupOne()
    {
        var flat = Enumerable.Range(1, 30).Select(i => new MethSegSite("chr1", i * 10, i * 10, 50.0 + (i % 2) * 0.001)).ToList();
        var result = MethSeg(flat, options: new MethSegOptions(Alpha: 1));
        Assert.That(result, Has.Count.EqualTo(1));
        Assert.That(result[0].SegGroup, Is.EqualTo("1"));
    }

    [Test]
    public void FastSegmentation_RejectsBadArguments()
    {
        Assert.Throws<ArgumentException>(() => FastSegmentation.SegmentGeneral([1, 2, 3], type: 3));
        Assert.Throws<ArgumentException>(() => FastSegmentation.SegmentGeneral([1.0], type: 1));
        Assert.Throws<ArgumentException>(() => FastSegmentation.SegmentGeneral(new double[40], alpha: -0.1));
        Assert.Throws<ArgumentException>(() => UnivariateMclust.Mclust([1.0]));
        Assert.Throws<ArgumentException>(() => UnivariateMclust.Mclust([1.0, 2.0, 3.0], modelNames: ["VVV"]));
    }
}
