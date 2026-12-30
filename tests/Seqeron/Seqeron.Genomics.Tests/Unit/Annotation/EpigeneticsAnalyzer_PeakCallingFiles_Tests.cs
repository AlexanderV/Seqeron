// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R5-A5) — the text files of `macs3 callpeak` (PeakCallingResult.OutputFiles and the
// Format* members of EpigeneticsAnalyzer.PeakCalling.Files.cs).
// Oracle: TestData/Epigenetics/macs3_callpeak_files_oracle.jsonl.gz (generator macs3_callpeak_files_simulate.py) = every file macs3 3.1.0 writes
// (`callpeak -B`, _peaks.xls, narrowPeak / summits.bed or broadPeak / gappedPeak, _model.r, _cutoff_analysis.txt, and the two bedGraph tracks for 12 cases)
// for the 80 simulated runs of the callpeak / modes / scaling oracles (reads taken from those files) plus 7 --trackline variants and 3 runs of the model
// cases under OPENBLAS_CORETYPE=Haswell (the last digits of the cross-correlation depend on the BLAS kernel of the CPU), compared byte for byte.
// Sources: MACS3 3.1.0 callpeak_cmd.py, IO/PeakIO.py, IO/OutputWriter.py (model2r_script), Signal/CallPeakUnit.py, Utilities/OptValidator.py.

using System.Globalization;
using System.IO.Compression;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using PeakCallingOptions = EpigeneticsAnalyzer.PeakCallingOptions;
using PeakCallingResult = EpigeneticsAnalyzer.PeakCallingResult;
using PeakCallingRunInfo = EpigeneticsAnalyzer.PeakCallingRunInfo;
using ReadInterval = EpigeneticsAnalyzer.ReadInterval;

[TestFixture]
public class EpigeneticsAnalyzer_PeakCallingFiles_Tests
{
    private static double D(string s) => double.Parse(s, CultureInfo.InvariantCulture);
    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static Stream Resource(string name) =>
        typeof(EpigeneticsAnalyzer_PeakCallingFiles_Tests).Assembly.GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.Epigenetics.{name}")!;

    // name -> (args, paired, treatment, control) of the three read oracles.
    private static readonly Lazy<Dictionary<string, (string Args, bool Paired, string Treatment, string Control)>> ReadRows = new(() =>
    {
        var rows = new Dictionary<string, (string, bool, string, string)>();
        foreach (var file in new[] { "macs3_callpeak_oracle.tsv.gz", "macs3_callpeak_modes_oracle.tsv.gz", "macs3_callpeak_scaling_oracle.tsv.gz" })
        {
            using var reader = new StreamReader(new GZipStream(Resource(file), CompressionMode.Decompress));
            for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            {
                if (line.StartsWith('#'))
                    continue;
                var f = line.Split('\t');
                rows[f[0]] = (f[1], f[2] == "1", f[3], f[4]);
            }
        }
        return rows;
    });

    private sealed record Case(string Name, string Source, string Argv, string? ControlFile, string TrackDate, Dictionary<string, string> Files);

    private static readonly Lazy<List<Case>> Cases = new(() =>
    {
        var list = new List<Case>();
        using var reader = new StreamReader(new GZipStream(Resource("macs3_callpeak_files_oracle.jsonl.gz"), CompressionMode.Decompress));
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            list.Add(new Case(
                r.GetProperty("name").GetString()!, r.GetProperty("source").GetString()!, r.GetProperty("argv").GetString()!,
                r.GetProperty("controlFile").GetString(), r.GetProperty("trackDate").GetString()!,
                r.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!)));
        }
        return list;
    });

    private static List<ReadInterval>? Reads(string field) =>
        field == "-" ? null : field.Split(';').Select(r => r.Split(',')).Select(f => new ReadInterval(f[0], I(f[1]), I(f[2]), f[3] == "1")).ToList();

    // The callpeak options of the oracle command line (-B = IncludeTrack).
    private static PeakCallingOptions Options(string args, bool paired)
    {
        var o = new PeakCallingOptions { PairedEnd = paired, IncludeTrack = true };
        var tokens = new Queue<string>(args.Split(' ', StringSplitOptions.RemoveEmptyEntries));
        while (tokens.TryDequeue(out var token))
        {
            switch (token)
            {
                case "-g": o = o with { EffectiveGenomeSize = D(tokens.Dequeue()) }; break;
                case "--nomodel": o = o with { NoModel = true }; break;
                case "--extsize": o = o with { ExtensionSize = I(tokens.Dequeue()) }; break;
                case "--shift": o = o with { Shift = I(tokens.Dequeue()) }; break;
                case "--fix-bimodal": o = o with { FixBimodal = true }; break;
                case "--nolambda": o = o with { NoLambda = true }; break;
                case "-p": o = o with { PValueCutoff = D(tokens.Dequeue()) }; break;
                case "-q": o = o with { QValueCutoff = D(tokens.Dequeue()) }; break;
                case "-s": o = o with { TagSize = I(tokens.Dequeue()) }; break;
                case "--keep-dup":
                    string k = tokens.Dequeue();
                    o = k == "all" ? o with { KeepDuplicates = null } : o with { AutoKeepDuplicates = k == "auto" };
                    break;
                case "--slocal": o = o with { SmallLocal = I(tokens.Dequeue()) }; break;
                case "--llocal": o = o with { LargeLocal = I(tokens.Dequeue()) }; break;
                case "--min-length": o = o with { MinLength = I(tokens.Dequeue()) }; break;
                case "--max-gap": o = o with { MaxGap = I(tokens.Dequeue()) }; break;
                case "--fe-cutoff": o = o with { FoldEnrichmentCutoff = D(tokens.Dequeue()) }; break;
                case "--scale-to": o = o with { ScaleToLarge = tokens.Dequeue() == "large" }; break;
                case "-m": o = o with { ModelFoldLower = I(tokens.Dequeue()), ModelFoldUpper = I(tokens.Dequeue()) }; break;
                case "--bw": o = o with { BandWidth = I(tokens.Dequeue()) }; break;
                case "--call-summits": o = o with { CallSummits = true }; break;
                case "--broad": o = o with { Broad = true }; break;
                case "--broad-cutoff": o = o with { BroadCutoff = D(tokens.Dequeue()) }; break;
                case "--cutoff-analysis": o = o with { CutoffAnalysis = true }; break;
                case "--down-sample": o = o with { DownSample = true }; break;
                case "--seed": o = o with { Seed = I(tokens.Dequeue()) }; break;
                case "--ratio": o = o with { ScalingRatio = D(tokens.Dequeue()) }; break;
                case "--SPMR": o = o with { Spmr = true }; break;
                default: throw new InvalidOperationException(token);
            }
        }
        return o;
    }

    private static (PeakCallingResult Result, PeakCallingRunInfo Run, bool TrackLine, DateOnly Date) Run(Case c)
    {
        var (args, paired, treatment, control) = ReadRows.Value[c.Name.Split('+')[0]];
        var options = Options(args, paired);
        if (c.Name.EndsWith("+haswell", StringComparison.Ordinal))
            options = options with { ModelDotKernel = EpigeneticsAnalyzer.NumpyDotKernel.Avx2 };
        var result = EpigeneticsAnalyzer.CallPeaks(Reads(treatment)!, Reads(control), options);
        var run = new PeakCallingRunInfo(c.Argv, ["o/t.bed"], c.ControlFile is null ? null : [c.ControlFile]);
        var date = DateTime.ParseExact(c.TrackDate, "MM/dd/yy", CultureInfo.InvariantCulture);
        return (result, run, c.Name.EndsWith("+trackline", StringComparison.Ordinal), DateOnly.FromDateTime(date));
    }

    private static string FirstDifference(string expected, string actual)
    {
        int n = 0;
        while (n < expected.Length && n < actual.Length && expected[n] == actual[n])
            n++;
        string Around(string s) => s.Substring(Math.Max(0, n - 40), Math.Min(s.Length - Math.Max(0, n - 40), 120)).Replace("\n", "\\n").Replace("\t", "\\t");
        return $"first difference at {n}: expected «{Around(expected)}» actual «{Around(actual)}»";
    }

    [Test]
    public void OutputFiles_AreByteEqualToMacs3_AllRuns()
    {
        var cases = Cases.Value;
        Assert.That(cases, Has.Count.EqualTo(90));
        Assert.That(cases.Count(c => c.Name.EndsWith("+trackline", StringComparison.Ordinal)), Is.EqualTo(7));
        Assert.That(cases.Count(c => c.Name.EndsWith("+haswell", StringComparison.Ordinal)), Is.EqualTo(3));

        int files = 0, bytes = 0;
        foreach (var c in cases)
        {
            var (result, run, trackLine, date) = Run(c);
            var actual = result.OutputFiles("x", run, trackLine, date).ToDictionary(f => f.FileName, f => f.Text);

            // everything MACS3 wrote is reproduced; the only extra files are the bedGraph tracks that the oracle does not store (to stay small)
            Assert.That(c.Files.Keys.Except(actual.Keys), Is.Empty, $"{c.Name}: files MACS3 wrote and the library did not");
            if (!c.Name.EndsWith("+haswell", StringComparison.Ordinal))
                Assert.That(actual.Keys.Except(c.Files.Keys).Where(k => !k.EndsWith(".bdg", StringComparison.Ordinal)), Is.Empty, $"{c.Name}: files the library wrote and MACS3 did not");
            foreach (var (fileName, expected) in c.Files)
            {
                if (actual[fileName] != expected)
                    Assert.Fail($"{c.Name}: {fileName}: {FirstDifference(expected, actual[fileName])}");
                files++;
                bytes += expected.Length;
            }
        }

        Assert.That(files, Is.EqualTo(307));
        Assert.That(bytes, Is.EqualTo(3_811_515));
    }

    [Test]
    public void OutputFiles_Oracle_CoversEveryFileKindAndOption()
    {
        var all = Cases.Value;
        var kinds = all.SelectMany(c => c.Files.Keys).Distinct().Order().ToList();
        Assert.That(kinds, Is.EqualTo(new[]
        {
            "x_control_lambda.bdg", "x_cutoff_analysis.txt", "x_model.r", "x_peaks.broadPeak", "x_peaks.gappedPeak", "x_peaks.narrowPeak",
            "x_peaks.xls", "x_summits.bed", "x_treat_pileup.bdg",
        }));
        Assert.That(all.Count(c => c.Files.ContainsKey("x_model.r")), Is.EqualTo(6));
        Assert.That(all.Count(c => c.Files.ContainsKey("x_treat_pileup.bdg")), Is.GreaterThanOrEqualTo(12));
        string all_xls = string.Concat(all.Select(c => c.Files["x_peaks.xls"]));
        foreach (var line in new[]
        {
            "# pvalue cutoff = ", "# qvalue cutoff for narrow/strong regions = ", "# Random seed has been set as: ", "# Using a custom scaling factor: ",
            "# Additional cutoff on fold-enrichment is: ", "# Searching for subpeak summits is on", "# MACS will save fragment pileup signal per million reads",
            "# Sequencing ends will be shifted towards 5' by ", "# Sequencing ends will be shifted towards 3' by ", "# local lambda is disabled!",
            "# fragment size is determined as ", "# control file = None", "# The maximum gap between significant sites = ",
            "# The minimum length of peaks = ", "# Smaller dataset will be scaled towards larger dataset.", "# alternative fragment length(s) may be ",
        })
            Assert.That(all_xls, Does.Contain(line), line);
    }

    [Test]
    public void FormatNarrowPeak_Row_IsMacs3Layout()
    {
        // One lone pile (see CallPeaks_PValueScore_IsPoissonUpperTail): the row is name, int(10 x q), '.', fold, -log10 p, -log10 q, summit offset.
        var reads = Enumerable.Range(0, 3).Select(_ => new ReadInterval("chr1", 1000, 1036)).ToList();
        var result = EpigeneticsAnalyzer.CallPeaks(reads, null,
            new PeakCallingOptions { NoModel = true, NoLambda = true, KeepDuplicates = null, ExtensionSize = 100, EffectiveGenomeSize = 3000 });
        var p = result.Peaks.Single();
        string expected = string.Join('\t', "chr1", 1000, 1100, "run_peak_1", (long)(10.0 * p.QValueScore), ".",
            Pg(p.FoldEnrichment), Pg(p.PValueScore), Pg(p.QValueScore), p.Summit - p.Start) + "\n";
        Assert.That(EpigeneticsAnalyzer.FormatNarrowPeak(result, "run"), Is.EqualTo(expected));
        Assert.That(EpigeneticsAnalyzer.FormatSummitsBed(result, "run"), Is.EqualTo($"chr1\t{p.Summit}\t{p.Summit + 1}\trun_peak_1\t{Pg(p.QValueScore)}\n"));
        Assert.That(EpigeneticsAnalyzer.FormatNarrowPeak(result, "run", trackLine: true),
            Does.StartWith("track type=narrowPeak name=\"run\" description=\"run\" nextItemButton=on\nchr1\t1000\t1100\t"));
        Assert.That(EpigeneticsAnalyzer.FormatSummitsBed(result, "run", true, new DateOnly(2026, 3, 9)),
            Does.StartWith("track name=\"run (summits)\" description=\"Summits for run (Made with MACS v3, 03/09/26)\" visibility=1\nchr1\t"));
    }

    private static string Pg(float v) => Seqeron.Genomics.Infrastructure.PerlNumberFormat.General(v, 6);

    // R5-A5 duplication fix: FormatDifferentialPeaks wrote "%.6g" with .NET "G6", which rounds an exact tie away from zero (1234.125 -> 1234.13);
    // printf / Python '%.6g' % 1234.125 = '1234.12' (exact value, ties to even), the macs3 bdgdiff text.
    [Test]
    public void FormatDifferentialPeaks_Score_IsPrintfG6_OnExactTies()
    {
        var peaks = new[]
        {
            new EpigeneticsAnalyzer.DifferentialPeak("chr1", 10, 20, 1234.125f),
            new EpigeneticsAnalyzer.DifferentialPeak("chr1", 30, 40, 0.00001f),
            new EpigeneticsAnalyzer.DifferentialPeak("chr2", 5, 15, 1000000f),
        };
        string text = EpigeneticsAnalyzer.FormatDifferentialPeaks(peaks, "diff_cond1_");
        var scores = text.TrimEnd('\n').Split('\n').Select(l => l.Split('\t')[4]).ToArray();
        Assert.That(scores[0], Is.EqualTo("1234.12"));
        Assert.That(scores[1], Is.EqualTo(PerlNumberFormat.General(0.00001f, 6)));   // float32 1e-5 widened: 9.99999974737875e-06 -> 1e-05
        Assert.That(scores[1], Is.EqualTo("1e-05"));
        Assert.That(scores[2], Is.EqualTo("1e+06"));
    }

    [Test]
    public void Formatters_RejectTheWrongMode_AndMissingInputs()
    {
        var reads = Enumerable.Range(0, 3).Select(_ => new ReadInterval("chr1", 1000, 1036)).ToList();
        var narrow = EpigeneticsAnalyzer.CallPeaks(reads, null, new PeakCallingOptions { NoModel = true, NoLambda = true, KeepDuplicates = null, ExtensionSize = 100, EffectiveGenomeSize = 3000 });
        Assert.Throws<InvalidOperationException>(() => EpigeneticsAnalyzer.FormatBroadPeak(narrow, "x"));
        Assert.Throws<InvalidOperationException>(() => EpigeneticsAnalyzer.FormatGappedPeak(narrow, "x"));
        Assert.Throws<InvalidOperationException>(() => EpigeneticsAnalyzer.FormatTreatmentPileup(narrow, "x"), "no -B track");
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FormatNarrowPeak(narrow, ""));
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.FormatNarrowPeak(null!, "x"));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FormatPeaksXlsHeader(narrow, "x", new PeakCallingRunInfo("callpeak", ["t.bed"], ["c.bed"])), "control file without a control library");

        var broad = EpigeneticsAnalyzer.CallPeaks(reads, null, new PeakCallingOptions { NoModel = true, NoLambda = true, KeepDuplicates = null, ExtensionSize = 100, EffectiveGenomeSize = 3000, Broad = true });
        Assert.Throws<InvalidOperationException>(() => EpigeneticsAnalyzer.FormatNarrowPeak(broad, "x"));
        Assert.Throws<InvalidOperationException>(() => EpigeneticsAnalyzer.FormatSummitsBed(broad, "x"));

        // the model script needs a model: --nomodel results have none and write no _model.r
        Assert.That(narrow.Model, Is.Null);
        Assert.That(narrow.OutputFiles("x", new PeakCallingRunInfo("callpeak", ["t.bed"])).Select(f => f.FileName),
            Is.EqualTo(new[] { "x_peaks.xls", "x_peaks.narrowPeak", "x_summits.bed" }));
    }
}
