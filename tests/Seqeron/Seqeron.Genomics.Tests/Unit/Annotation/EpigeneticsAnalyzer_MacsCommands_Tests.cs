// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R3-A3) — the sibling sub-commands of `macs3 callpeak`:
// filterdup, randsample, predictd, pileup, bdgopt, cmbreps, bdgdiff.
// Oracle: TestData/Epigenetics/macs3_commands_oracle.jsonl.gz (generator macs3_commands_simulate.py) — the files each MACS3 3.1.0 command (PyPI) wrote on
// simulated inputs. The p2q cases are the MACS3 3.0.2 output (3.1.0 `BedGraph.p2q` never increments the rank, see the generator header and F127-F133 of B15.md).
// Sources: MACS3 3.1.0 Commands/{filterdup,randsample,predictd,pileup_v2,bdgopt,cmbreps,bdgdiff}_cmd.py, Signal/{FixWidthTrack,PairedEndTrack,PeakModel,PileupV2,BedGraph,
// ScoreTrack,Prob}.py, IO/PeakIO.py.

using System.Globalization;
using System.IO.Compression;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class EpigeneticsAnalyzer_MacsCommands_Tests
{
    private sealed record Case(string Id, string Command, string Args, Dictionary<string, string> Input, Dictionary<string, string> Output);

    private static readonly Lazy<List<Case>> Cases = new(Load);

    private static List<Case> Load()
    {
        using var stream = typeof(EpigeneticsAnalyzer_MacsCommands_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.macs3_commands_oracle.jsonl.gz")!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        var files = new Dictionary<string, string>();
        var cases = new List<Case>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            using var doc = JsonDocument.Parse(line);
            var root = doc.RootElement;
            if (root.TryGetProperty("file", out var file))
            {
                files[file.GetString()!] = root.GetProperty("text").GetString()!;
                continue;
            }
            cases.Add(new Case(
                root.GetProperty("id").GetString()!,
                root.GetProperty("cmd").GetString()!,
                root.GetProperty("args").GetString()!,
                root.GetProperty("in").EnumerateObject().ToDictionary(p => p.Name, p => files[p.Value.GetString()!]),
                root.GetProperty("out").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!)));
        }
        return cases;
    }

    private static IEnumerable<Case> Of(string prefix) => Cases.Value.Where(c => c.Id.StartsWith(prefix, StringComparison.Ordinal));

    private static string Tokens(Case c, string flag) => c.Args.Split(' ')[Array.IndexOf(c.Args.Split(' '), flag) + 1];

    private static bool Flag(Case c, string flag) => c.Args.Split(' ').Contains(flag);

    private static EpigeneticsAnalyzer.ParsedReads Parse(Case c, string text) =>
        c.Args.Contains("BEDPE", StringComparison.Ordinal) ? EpigeneticsAnalyzer.ParseBedpeFragments(text) : EpigeneticsAnalyzer.ParseBedReads(text);

    private static EpigeneticsAnalyzer.DuplicateFilterOptions FilterOptions(Case c)
    {
        string keep = Flag(c, "--keep-dup") ? Tokens(c, "--keep-dup") : "auto";
        return new EpigeneticsAnalyzer.DuplicateFilterOptions
        {
            AutoKeepDuplicates = keep == "auto",
            KeepDuplicates = keep is "auto" or "all" ? null : int.Parse(keep, CultureInfo.InvariantCulture),
            EffectiveGenomeSize = Flag(c, "-g") ? double.Parse(Tokens(c, "-g"), CultureInfo.InvariantCulture) : 2_913_022_398,
            PValue = Flag(c, "-p") ? double.Parse(Tokens(c, "-p"), CultureInfo.InvariantCulture) : 1e-5,
            TagSize = Flag(c, "-s") ? int.Parse(Tokens(c, "-s"), CultureInfo.InvariantCulture) : null,
        };
    }

    // ---------------------------------------------------------------- filterdup

    [Test]
    public void FilterDup_MatchesMacs3_EveryKeepDupMode_SingleAndPairedEnd()
    {
        var cases = Of("filterdup_").ToList();
        Assert.That(cases, Has.Count.EqualTo(20));
        foreach (var c in cases)
        {
            var parsed = Parse(c, c.Input["in"]);
            var result = EpigeneticsAnalyzer.FilterDuplicateReads(parsed, FilterOptions(c));
            Assert.That(EpigeneticsAnalyzer.FormatReadsAsBed(result.Reads), Is.EqualTo(c.Output["out"]), c.Id);
            if (c.Output.TryGetValue("tagsize", out var tagSize) && !Flag(c, "-s"))
                Assert.That(parsed.TagSize, Is.EqualTo(int.Parse(tagSize, CultureInfo.InvariantCulture)), c.Id);
            if (c.Output.TryGetValue("max", out var max))
            {
                // MACS3 3.1.0 filterdup ignores -p (cal_max_dup_tags(gsize, t0) without the p-value): the oracle `out` is `--keep-dup <scipy binom.ppf(1 - p)>`,
                // `macs3_ignores_p_out` is what the program itself wrote; the library honours -p and equals MACS3 at the default p.
                Assert.That(result.MaxDuplicates, Is.EqualTo(long.Parse(max, CultureInfo.InvariantCulture)), c.Id);
                var atDefault = EpigeneticsAnalyzer.FilterDuplicateReads(parsed, FilterOptions(c) with { PValue = 1e-5 });
                Assert.That(EpigeneticsAnalyzer.FormatReadsAsBed(atDefault.Reads), Is.EqualTo(c.Output["macs3_ignores_p_out"]), c.Id);
            }
        }
    }

    [Test]
    public void FilterDup_AutoModeUsesTheBinomialMaximum_AndReportsCounts()
    {
        var c = Cases.Value.Single(x => x.Id == "filterdup_se_auto_g5000");
        var parsed = EpigeneticsAnalyzer.ParseBedReads(c.Input["in"]);
        var result = EpigeneticsAnalyzer.FilterDuplicateReads(parsed, FilterOptions(c));
        Assert.That(result.MaxDuplicates, Is.GreaterThan(1));
        Assert.That(result.TotalBefore, Is.EqualTo(parsed.Reads.Count));
        Assert.That(result.TotalAfter, Is.EqualTo(result.Reads.Reads.Count).And.LessThan(result.TotalBefore));
        var all = EpigeneticsAnalyzer.FilterDuplicateReads(parsed, new EpigeneticsAnalyzer.DuplicateFilterOptions { AutoKeepDuplicates = false });
        Assert.That(all.MaxDuplicates, Is.Null);
        Assert.That(all.TotalAfter, Is.EqualTo(all.TotalBefore));
    }

    [Test]
    public void FilterDup_InvalidOptions_Throw()
    {
        var reads = EpigeneticsAnalyzer.ParseBedReads("chr1\t10\t46\t.\t.\t+\n");
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterDuplicateReads(reads, new() { AutoKeepDuplicates = false, KeepDuplicates = -1 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterDuplicateReads(reads, new() { PValue = 0 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FilterDuplicateReads(reads, new() { EffectiveGenomeSize = 0 }));
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.FilterDuplicateReads(null!));
    }

    // ---------------------------------------------------------------- randsample

    [Test]
    public void RandomSample_MatchesMacs3_SeededRuns_SingleAndPairedEnd()
    {
        var cases = Of("randsample_").ToList();
        Assert.That(cases, Has.Count.EqualTo(11));
        foreach (var c in cases)
        {
            var parsed = Parse(c, c.Input["in"]);
            double? percentage = Flag(c, "-p") ? double.Parse(Tokens(c, "-p"), CultureInfo.InvariantCulture) : null;
            long? number = Flag(c, "-n") ? long.Parse(Tokens(c, "-n"), CultureInfo.InvariantCulture) : null;
            var sample = EpigeneticsAnalyzer.RandomSampleReads(parsed, percentage, number, int.Parse(Tokens(c, "--seed"), CultureInfo.InvariantCulture));
            Assert.That(EpigeneticsAnalyzer.FormatReadsAsBed(sample), Is.EqualTo(c.Output["out"]), c.Id);
        }
    }

    [Test]
    public void RandomSample_ArgumentErrors()
    {
        var reads = EpigeneticsAnalyzer.ParseBedReads("chr1\t10\t46\t.\t.\t+\nchr1\t20\t56\t.\t.\t-\n");
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.RandomSampleReads(reads));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.RandomSampleReads(reads, 50, 1));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.RandomSampleReads(reads, 101));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.RandomSampleReads(reads, 0));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.RandomSampleReads(reads, null, 3));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.RandomSampleReads(reads, null, 0));
        Assert.That(EpigeneticsAnalyzer.RandomSampleReads(reads, 100, null, 1).Reads, Has.Count.EqualTo(2));
    }

    // ---------------------------------------------------------------- predictd

    [Test]
    public void PredictFragmentSize_MatchesMacs3_DAlternativesAndPairs()
    {
        var cases = Of("predictd_se_").Where(c => c.Output.ContainsKey("d")).ToList();
        Assert.That(cases, Has.Count.EqualTo(7));
        foreach (var c in cases)
        {
            var parsed = EpigeneticsAnalyzer.ParseBedReads(c.Input["in"]);
            var tokens = c.Args.Split(' ');
            var mfold = Flag(c, "-m") ? new[] { int.Parse(tokens[Array.IndexOf(tokens, "-m") + 1], CultureInfo.InvariantCulture), int.Parse(tokens[Array.IndexOf(tokens, "-m") + 2], CultureInfo.InvariantCulture) } : new[] { 5, 50 };
            var prediction = EpigeneticsAnalyzer.PredictFragmentSize(
                parsed,
                double.Parse(Tokens(c, "-g"), CultureInfo.InvariantCulture),
                Flag(c, "--bw") ? int.Parse(Tokens(c, "--bw"), CultureInfo.InvariantCulture) : 300,
                Flag(c, "--d-min") ? int.Parse(Tokens(c, "--d-min"), CultureInfo.InvariantCulture) : 20,
                mfold[0], mfold[1],
                Flag(c, "-s") ? int.Parse(Tokens(c, "-s"), CultureInfo.InvariantCulture) : null);
            Assert.That(prediction.FragmentSize.ToString(CultureInfo.InvariantCulture), Is.EqualTo(c.Output["d"]), c.Id);
            Assert.That(string.Join(',', prediction.AlternativeSizes), Is.EqualTo(c.Output["alternatives"]), c.Id);
            Assert.That(prediction.TagSize.ToString(CultureInfo.InvariantCulture), Is.EqualTo(c.Output["tagsize"]), c.Id);
            Assert.That(prediction.TotalTags, Is.EqualTo(parsed.Reads.Count), c.Id);
        }
    }

    [Test]
    public void PredictFragmentSize_NoCandidateAboveDMin_And_TooFewPairs_Throw()
    {
        var noCandidate = Cases.Value.Single(x => x.Id == "predictd_se_dmin200");
        Assert.That(noCandidate.Output.ContainsKey("d"), Is.False);
        Assert.Throws<InvalidOperationException>(() => EpigeneticsAnalyzer.PredictFragmentSize(
            EpigeneticsAnalyzer.ParseBedReads(noCandidate.Input["in"]), 1_500_000, minFragmentSize: 200));

        var few = Cases.Value.Single(x => x.Id == "predictd_se_notenough");
        Assert.That(few.Output["failed"], Is.EqualTo("notenoughpairs"));
        Assert.Throws<InvalidOperationException>(() => EpigeneticsAnalyzer.PredictFragmentSize(EpigeneticsAnalyzer.ParseBedReads(few.Input["in"])));
    }

    [Test]
    public void PredictFragmentSize_PairedEnd_IsTheMeanFragmentLength()
    {
        var c = Cases.Value.Single(x => x.Id == "predictd_pe");
        var prediction = EpigeneticsAnalyzer.PredictFragmentSize(EpigeneticsAnalyzer.ParseBedpeFragments(c.Input["in"]));
        Assert.That(prediction.FragmentSize.ToString(CultureInfo.InvariantCulture), Is.EqualTo(c.Output["average"]));
        Assert.That(prediction.AlternativeSizes, Is.Empty);
    }

    // ---------------------------------------------------------------- pileup

    [Test]
    public void Pileup_MatchesMacs3_Rows_SingleAndPairedEnd()
    {
        var cases = Of("pileup_").ToList();
        Assert.That(cases, Has.Count.EqualTo(8));
        foreach (var c in cases)
        {
            var parsed = Parse(c, c.Input["in"]);
            var rows = EpigeneticsAnalyzer.PileupReads(
                parsed,
                Flag(c, "--extsize") ? int.Parse(Tokens(c, "--extsize"), CultureInfo.InvariantCulture) : 200,
                Flag(c, "-B"));
            Assert.That(EpigeneticsAnalyzer.FormatBedGraph(rows), Is.EqualTo(c.Output["out"]), c.Id);
        }
    }

    [Test]
    public void Pileup_HandWorkedExample_ClipsAtZeroAndMergesEqualNeighbours()
    {
        // + read 5' end 3, − read 5' end 8, extension 5: [3, 8) and [3, 8) -> 2 over [3, 8); the chromosome starts with a 0 segment [0, 3).
        var reads = EpigeneticsAnalyzer.ParseBedReads("chr1\t3\t13\t.\t.\t+\nchr1\t0\t8\t.\t.\t-\n");
        var rows = EpigeneticsAnalyzer.PileupReads(reads, 5);
        Assert.That(EpigeneticsAnalyzer.FormatBedGraph(rows), Is.EqualTo("chr1\t0\t3\t0.00000\nchr1\t3\t8\t2.00000\n"));
        // -B extension 4 around the 5' ends 3 (+) and 8 (−): [0, 7) clipped from [-1, 7) and [4, 12): rows 0-4 value 1, 4-7 value 2, 7-12 value 1.
        var both = EpigeneticsAnalyzer.PileupReads(reads, 4, bothDirections: true);
        Assert.That(EpigeneticsAnalyzer.FormatBedGraph(both), Is.EqualTo("chr1\t0\t4\t1.00000\nchr1\t4\t7\t2.00000\nchr1\t7\t12\t1.00000\n"));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.PileupReads(reads, 0));
    }

    // ---------------------------------------------------------------- bdgopt

    [Test]
    public void BdgOpt_MultiplyAddMaxMin_MatchMacs3()
    {
        var cases = Of("bdgopt_").Where(c => !c.Id.StartsWith("bdgopt_p2q", StringComparison.Ordinal)).ToList();
        Assert.That(cases, Has.Count.EqualTo(27));
        foreach (var c in cases)
        {
            var tokens = c.Args.Split(' ');
            var operation = tokens[1] switch
            {
                "multiply" => EpigeneticsAnalyzer.BedGraphOperation.Multiply,
                "add" => EpigeneticsAnalyzer.BedGraphOperation.Add,
                "max" => EpigeneticsAnalyzer.BedGraphOperation.Max,
                "min" => EpigeneticsAnalyzer.BedGraphOperation.Min,
                _ => throw new InvalidOperationException(c.Id),
            };
            var rows = EpigeneticsAnalyzer.OperateBedGraph(EpigeneticsAnalyzer.ParseBedGraph(c.Input["in"]), operation, double.Parse(tokens[3], CultureInfo.InvariantCulture));
            Assert.That(EpigeneticsAnalyzer.FormatBedGraph(rows), Is.EqualTo(c.Output["out"]), c.Id);
        }
    }

    [Test]
    public void BdgOpt_P2Q_MatchesMacs302_BenjaminiHochbergRank()
    {
        var cases = Of("bdgopt_p2q").ToList();
        Assert.That(cases, Has.Count.EqualTo(3));
        foreach (var c in cases)
        {
            var rows = EpigeneticsAnalyzer.OperateBedGraph(EpigeneticsAnalyzer.ParseBedGraph(c.Input["in"]), EpigeneticsAnalyzer.BedGraphOperation.PValueToQValue);
            Assert.That(EpigeneticsAnalyzer.FormatBedGraph(rows), Is.EqualTo(c.Output["out"]), c.Id);
            // MACS3 3.1.0 keeps the rank at 1 (q = p - log10(N)): not what the library returns
            Assert.That(c.Output["macs3_3_1_0_out"], Is.Not.EqualTo(c.Output["out"]), c.Id);
        }
    }

    [Test]
    public void BdgOpt_P2Q_HandWorkedExample()
    {
        // lengths: score 3 -> 10 bp, score 2 -> 30 bp, score 1 -> 60 bp; N = 100. q = p + log10(rank) - log10(N), rank = 1, 11, 41.
        // 3 + 0 - 2 = 1; 2 + log10(11) - 2 = 1.04139 -> capped at the previous 1; 1 + log10(41) - 2 = 0.61278.
        var rows = EpigeneticsAnalyzer.OperateBedGraph(
            EpigeneticsAnalyzer.ParseBedGraph("chr1\t0\t10\t3\nchr1\t10\t40\t2\nchr1\t40\t100\t1\n"), EpigeneticsAnalyzer.BedGraphOperation.PValueToQValue);
        Assert.That(rows.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (0, 40), (40, 100) }));
        Assert.That(rows[0].Value, Is.EqualTo(1f).Within(1e-6));
        Assert.That(rows[1].Value, Is.EqualTo((float)(1 + Math.Log10(41) - 2)).Within(1e-6));
    }

    [Test]
    public void BdgOpt_EmptyTrack_Throws() =>
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.OperateBedGraph(Array.Empty<EpigeneticsAnalyzer.BedGraphRecord>(), EpigeneticsAnalyzer.BedGraphOperation.Add, 1));

    // ---------------------------------------------------------------- cmbreps

    [Test]
    public void CmbReps_FisherMaxMean_MatchMacs3()
    {
        var cases = Of("cmbreps_").ToList();
        Assert.That(cases, Has.Count.EqualTo(11));
        foreach (var c in cases)
        {
            var method = c.Args.Split(' ')[1] switch
            {
                "fisher" => EpigeneticsAnalyzer.BedGraphCombination.Fisher,
                "max" => EpigeneticsAnalyzer.BedGraphCombination.Max,
                "mean" => EpigeneticsAnalyzer.BedGraphCombination.Mean,
                _ => throw new InvalidOperationException(c.Id),
            };
            var tracks = c.Input.OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => (IEnumerable<EpigeneticsAnalyzer.BedGraphRecord>)EpigeneticsAnalyzer.ParseBedGraph(kv.Value)).ToList();
            var rows = EpigeneticsAnalyzer.CombineBedGraphReplicates(tracks, method);
            Assert.That(EpigeneticsAnalyzer.FormatBedGraph(rows), Is.EqualTo(c.Output["out"]), c.Id);
        }
    }

    [Test]
    public void CmbReps_Fisher_HandWorkedExample_TwoPValuesOfOne()
    {
        // -log10 p = 1 and 1 -> chi-square(4) statistic 2 * 2 * ln(10) = 9.21034; P(chi2_4 > x) = e^{-x/2} (1 + x/2) = 0.1 * (1 + 2 ln 10) = 0.5605, i.e. -log10 = 0.2514.
        var a = EpigeneticsAnalyzer.ParseBedGraph("chr1\t0\t10\t1\n");
        var rows = EpigeneticsAnalyzer.CombineBedGraphReplicates(new IEnumerable<EpigeneticsAnalyzer.BedGraphRecord>[] { a, a }, EpigeneticsAnalyzer.BedGraphCombination.Fisher);
        double p = Math.Exp(-Math.Log(10) * 2) * (1 + 2 * Math.Log(10)); // x/2 = 2 ln 10
        Assert.That(rows, Has.Count.EqualTo(1));
        Assert.That(rows[0].Value, Is.EqualTo((float)-Math.Log10(p)).Within(1e-6));
    }

    [Test]
    public void CmbReps_ArgumentErrors()
    {
        var a = EpigeneticsAnalyzer.ParseBedGraph("chr1\t0\t10\t1\n");
        var b = EpigeneticsAnalyzer.ParseBedGraph("chr2\t0\t10\t1\n");
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CombineBedGraphReplicates(new IEnumerable<EpigeneticsAnalyzer.BedGraphRecord>[] { a }, EpigeneticsAnalyzer.BedGraphCombination.Max));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CombineBedGraphReplicates(new IEnumerable<EpigeneticsAnalyzer.BedGraphRecord>[] { a, b }, EpigeneticsAnalyzer.BedGraphCombination.Max));
    }

    // ---------------------------------------------------------------- bdgdiff

    [Test]
    public void BdgDiff_MatchesMacs3_ThreeCategories()
    {
        var cases = Of("bdgdiff_").ToList();
        Assert.That(cases, Has.Count.EqualTo(12));
        int regions = 0;
        var mismatches = new List<string>();
        foreach (var c in cases)
        {
            var peaks = EpigeneticsAnalyzer.CallDifferentialPeaks(
                EpigeneticsAnalyzer.ParseBedGraph(c.Input["t1"]), EpigeneticsAnalyzer.ParseBedGraph(c.Input["c1"]),
                EpigeneticsAnalyzer.ParseBedGraph(c.Input["t2"]), EpigeneticsAnalyzer.ParseBedGraph(c.Input["c2"]),
                Flag(c, "-C") ? double.Parse(Tokens(c, "-C"), CultureInfo.InvariantCulture) : 3,
                Flag(c, "-l") ? int.Parse(Tokens(c, "-l"), CultureInfo.InvariantCulture) : 200,
                Flag(c, "-g") ? int.Parse(Tokens(c, "-g"), CultureInfo.InvariantCulture) : 100,
                Flag(c, "--d1") ? double.Parse(Tokens(c, "--d1"), CultureInfo.InvariantCulture) : 1,
                Flag(c, "--d2") ? double.Parse(Tokens(c, "--d2"), CultureInfo.InvariantCulture) : 1);
            foreach (var (name, list, prefix) in new[] { ("cond1", peaks.Condition1, "diff_cond1_"), ("cond2", peaks.Condition2, "diff_cond2_"), ("common", peaks.Common, "diff_common_") })
            {
                string actual = EpigeneticsAnalyzer.FormatDifferentialPeaks(list, prefix);
                if (actual != c.Output[name])
                    mismatches.Add($"{c.Id} {name}\n{actual}\n--- expected\n{c.Output[name]}");
            }
            regions += peaks.Condition1.Count + peaks.Condition2.Count + peaks.Common.Count;
        }
        Assert.That(mismatches, Is.Empty);
        Assert.That(regions, Is.GreaterThan(80));
    }

    [Test]
    public void BdgDiff_MaxGapNotBelowMinLength_And_NoCommonChromosome_Throw()
    {
        var a = EpigeneticsAnalyzer.ParseBedGraph("chr1\t0\t10\t1\n");
        var b = EpigeneticsAnalyzer.ParseBedGraph("chr2\t0\t10\t1\n");
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallDifferentialPeaks(a, a, a, a, 3, 100, 100));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallDifferentialPeaks(a, a, a, b));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallDifferentialPeaks(a, a, a, a, depth1: 0));
    }
}
