// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R2-A3.5) — `macs3 bdgcmp` (all methods) and `macs3 refinepeak`.
// Oracles: TestData/Epigenetics/macs3_bdgcmp_oracle.jsonl.gz and macs3_refinepeak_oracle.jsonl.gz (generators macs3_bdgcmp_simulate.py,
// macs3_refinepeak_simulate.py) — macs3 3.1.0 (PyPI) output files compared row by row (coordinates exact, scores to the 5 decimals MACS3 prints).
// Sources: MACS3 3.1.0 Commands/bdgcmp_cmd.py, Signal/BedGraph.py (make_ScoreTrackII_for_macs), Signal/ScoreTrack.py (compute_*),
// Commands/refinepeak_cmd.py (find_summit), Signal/FixWidthTrack.py (compute_region_tags_from_peaks).

using System.Globalization;
using System.IO.Compression;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BedGraphComparison = EpigeneticsAnalyzer.BedGraphComparison;

[TestFixture]
public class EpigeneticsAnalyzer_BedGraphTools_Tests
{
    private static List<JsonElement> Cases(string resource)
    {
        using var stream = typeof(EpigeneticsAnalyzer_BedGraphTools_Tests).Assembly
            .GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.Epigenetics.{resource}")!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        var list = new List<JsonElement>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            list.Add(JsonDocument.Parse(line).RootElement.Clone());
        return list;
    }

    private static readonly Dictionary<string, BedGraphComparison> Methods = new()
    {
        ["ppois"] = BedGraphComparison.PoissonPValue,
        ["qpois"] = BedGraphComparison.PoissonQValue,
        ["subtract"] = BedGraphComparison.Subtract,
        ["logFE"] = BedGraphComparison.LogFoldEnrichment,
        ["FE"] = BedGraphComparison.FoldEnrichment,
        ["logLR"] = BedGraphComparison.LogLikelihoodRatio,
        ["slogLR"] = BedGraphComparison.SymmetricLogLikelihoodRatio,
        ["max"] = BedGraphComparison.Max,
    };

    [Test]
    public void BdgCmp_AllMethods_MatchMacs3_OutputFiles()
    {
        int compared = 0;
        foreach (var c in Cases("macs3_bdgcmp_oracle.jsonl.gz"))
        {
            string name = c.GetProperty("name").GetString()!;
            var treatment = EpigeneticsAnalyzer.ParseBedGraph(c.GetProperty("treatment").GetString()!);
            var control = EpigeneticsAnalyzer.ParseBedGraph(c.GetProperty("control").GetString()!);
            double pseudo = c.GetProperty("pseudocount").GetDouble(), scale = c.GetProperty("scale").GetDouble();
            foreach (var output in c.GetProperty("outputs").EnumerateObject())
            {
                var expected = EpigeneticsAnalyzer.ParseBedGraph(output.Value.GetString()!);
                var actual = EpigeneticsAnalyzer.CompareBedGraphs(treatment, control, Methods[output.Name], pseudo, scale);
                string where = $"{name}/{output.Name}";
                Assert.That(actual, Has.Count.EqualTo(expected.Count), where);
                for (int i = 0; i < expected.Count; i++)
                {
                    Assert.That(actual[i].Chromosome, Is.EqualTo(expected[i].Chromosome), $"{where} row {i}");
                    Assert.That(actual[i].Start, Is.EqualTo(expected[i].Start), $"{where} row {i}");
                    Assert.That(actual[i].End, Is.EqualTo(expected[i].End), $"{where} row {i}");
                    Assert.That(actual[i].Value, Is.EqualTo(expected[i].Value).Within(2e-5 + 2e-7 * Math.Abs(expected[i].Value)), $"{where} row {i}");
                }
                compared++;
            }
        }
        Assert.That(compared, Is.GreaterThanOrEqualTo(40));
    }

    [Test]
    public void BdgCmp_HandComputedValues()
    {
        // t = 4, c = 1, pseudocount 1: FE = 5/2, logFE = log10 2.5, subtract = 3, max = 4,
        // logLR = (5 (ln 5 - ln 2) + 2 - 5) log10 e, ppois = -log10 P(X > 5 | lambda 2) with k = int(4 + 1) = 5.
        var t = new[] { new EpigeneticsAnalyzer.BedGraphRecord("c", 0, 10, 4f) };
        var c = new[] { new EpigeneticsAnalyzer.BedGraphRecord("c", 0, 10, 1f) };
        float Run(BedGraphComparison m) => EpigeneticsAnalyzer.CompareBedGraphs(t, c, m, 1.0).Single().Value;
        Assert.That(Run(BedGraphComparison.FoldEnrichment), Is.EqualTo(2.5f));
        Assert.That(Run(BedGraphComparison.LogFoldEnrichment), Is.EqualTo((float)Math.Log10(2.5)).Within(1e-6));
        Assert.That(Run(BedGraphComparison.Subtract), Is.EqualTo(3f));
        Assert.That(Run(BedGraphComparison.Max), Is.EqualTo(4f));
        Assert.That(Run(BedGraphComparison.LogLikelihoodRatio), Is.EqualTo((5 * (Math.Log(5) - Math.Log(2)) + 2 - 5) * Math.Log10(Math.E)).Within(1e-5));
        // MACS3 poisson_cdf(k, lambda, lower=False) is P(X > k): P(X > 5 | 2) = 1 - e^-2 (1 + 2 + 2 + 4/3 + 2/3 + 4/15) = 0.0165636
        double tail = 1 - Math.Exp(-2) * (1 + 2 + 2 + 4.0 / 3 + 2.0 / 3 + 4.0 / 15);
        Assert.That(Run(BedGraphComparison.PoissonPValue), Is.EqualTo(-Math.Log10(tail)).Within(1e-5));
    }

    [Test]
    public void BdgCmp_Errors()
    {
        var t = new[] { new EpigeneticsAnalyzer.BedGraphRecord("a", 0, 10, 4f) };
        var c = new[] { new EpigeneticsAnalyzer.BedGraphRecord("b", 0, 10, 1f) };
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CompareBedGraphs(t, c, BedGraphComparison.Subtract));
        var zero = new[] { new EpigeneticsAnalyzer.BedGraphRecord("a", 0, 10, 0f) };
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CompareBedGraphs(t, zero, BedGraphComparison.PoissonPValue));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.CompareBedGraphs(t, t, BedGraphComparison.Subtract, 0, 0));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseBedGraph("chr1\t5\t9"));
        Assert.That(EpigeneticsAnalyzer.ParseBedGraph("track name=x\n#c\nbrowser z\nchr1\t0\t5\t1.5\n"), Has.Count.EqualTo(1));
    }

    [Test]
    public void RefinePeak_MatchesMacs3_OutputFiles()
    {
        foreach (var c in Cases("macs3_refinepeak_oracle.jsonl.gz"))
        {
            string name = c.GetProperty("name").GetString()!;
            var reads = EpigeneticsAnalyzer.ParseBedReads(c.GetProperty("reads").GetString()!).Reads;
            var peaks = EpigeneticsAnalyzer.ParsePeakRegions(c.GetProperty("peaks").GetString()!);
            var expected = c.GetProperty("output").GetString()!.Split('\n', StringSplitOptions.RemoveEmptyEntries)
                .Select(l => l.Split('\t')).ToList();
            var actual = EpigeneticsAnalyzer.RefinePeakSummits(reads, peaks, c.GetProperty("window").GetInt32(), c.GetProperty("cutoff").GetDouble());
            Assert.That(actual, Has.Count.EqualTo(expected.Count), name);
            for (int i = 0; i < expected.Count; i++)
            {
                Assert.That(actual[i].Chromosome, Is.EqualTo(expected[i][0]), $"{name} {i}");
                Assert.That(actual[i].Position, Is.EqualTo(int.Parse(expected[i][1], CultureInfo.InvariantCulture)), $"{name} {i}");
                Assert.That(actual[i].Name, Is.EqualTo(expected[i][3]), $"{name} {i}");
                Assert.That(actual[i].Score, Is.EqualTo(double.Parse(expected[i][4], CultureInfo.InvariantCulture)).Within(0.0051), $"{name} {i}");
            }
        }
    }

    [Test]
    public void RefinePeak_Errors()
    {
        var reads = new[] { new EpigeneticsAnalyzer.ReadInterval("chr1", 10, 46) };
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.RefinePeakSummits(reads, [new("chr2", 0, 100, "p")]));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.RefinePeakSummits(reads, [new("chr1", 100, 0, "p")]));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParsePeakRegions("chr1\t1\t2"));
    }
}
