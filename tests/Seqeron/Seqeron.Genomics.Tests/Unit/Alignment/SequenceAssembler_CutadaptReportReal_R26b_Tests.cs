// ASSEMBLY-TRIM-001 (B10 R26b, F2451-F2453): the statistics report (full, minimal, --json), --rename, -x/-y, --poly-a and --revcomp of SequenceAssembler.RunCutadaptPipeline
// against the REAL cutadapt 4.4 (apt cutadapt 4.4-1build2, python3 -I -m cutadapt), run with the 4.4 compatibility options (Cutadapt44Scoring, Cutadapt44Index,
// Cutadapt44PolyA). Oracle: tools/review/oracles/B10/cutadapt44_report_oracle.py; frozen corpus TestData/Assembly/cutadapt44_report_real_oracle.jsonl.gz (600 runs).
// The 5.2 behaviours that 4.4 does not have (poly-A histogram, minimum tail 3 and poly-T heads on read 2, --revcomp for pairs, {comment} alone) are locked with
// values derived from the cutadapt 5.2 sources. Evidence: docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md (R26b addendum); TestSpec: tests/TestSpecs/ASSEMBLY-TRIM-001.md

using System.Globalization;
using System.Text.Json;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_CutadaptReportReal_R26b_Tests
{
    private static SequenceAssembler.CutadaptPipelineOptions OptionsOf(JsonElement row, bool cutadapt44)
    {
        var tokens = row.GetProperty("args").EnumerateArray().Select(e => e.GetString()!).ToArray();
        bool paired = row.GetProperty("paired").GetBoolean();
        var rest = new List<string>();
        var apply = new List<Func<SequenceAssembler.CutadaptPipelineOptions, SequenceAssembler.CutadaptPipelineOptions>>();
        int position = 0;
        while (position < tokens.Length)
        {
            string opt = tokens[position++];
            string V() => tokens[position++];
            switch (opt)
            {
                case "-o": { var v = V(); apply.Add(o => o with { Output = v }); break; }
                case "-p": { var v = V(); apply.Add(o => o with { PairedOutput = v }); break; }
                case "-x": { var v = V(); apply.Add(o => o with { Prefix = v }); break; }
                case "-y": { var v = V(); apply.Add(o => o with { Suffix = v }); break; }
                case "--rename": { var v = V(); apply.Add(o => o with { Rename = v }); break; }
                case "--poly-a": apply.Add(o => o with { PolyA = true }); break;
                case "--revcomp": apply.Add(o => o with { ReverseComplement = true }); break;
                case "--untrimmed-output": { var v = V(); apply.Add(o => o with { UntrimmedOutput = v }); break; }
                case "--untrimmed-paired-output": { var v = V(); apply.Add(o => o with { UntrimmedPairedOutput = v }); break; }
                case "--info-file": V(); apply.Add(o => o with { WriteInfo = true }); break;
                case "--report": V(); break;
                case "--gc-content": { var v = double.Parse(V(), CultureInfo.InvariantCulture); apply.Add(o => o with { GcContent = v / 100.0 }); break; }
                default:
                    rest.Add(opt);
                    if (opt is "-a" or "-g" or "-b" or "-A" or "-G" or "-B" or "-e" or "-O" or "--times" or "--action" or "-u" or "-U" or "-q" or "-Q" or "--nextseq-trim" or "-l" or "-m" or "-M" or "--max-n" or "--max-ee" or "--pair-filter")
                        rest.Add(V());
                    break;
            }
        }

        var options = SequenceAssembler_CutadaptPairedReal_R19d_Tests.OptionsOf(rest.ToArray(), paired);
        foreach (var f in apply) options = f(options);
        // cutadapt44 = false: the port's default (5.2) index; the oracle's aligner is 4.4 in both corpora
        return options with { Cutadapt44Scoring = true, Cutadapt44Index = cutadapt44, Cutadapt44PolyA = cutadapt44 };
    }

    private static List<SequenceAssembler.SequencingRead> Reads(JsonElement rows)
        => rows.EnumerateArray().Select(r => new SequenceAssembler.SequencingRead(r[0].GetString()!, r[1].GetString()!, r[2].GetString())).ToList();

    private static string Show(IEnumerable<SequenceAssembler.SequencingRead> reads)
        => string.Join("\n", reads.Select(r => $"{r.Name}\t{r.Sequence}\t{r.Quality}"));

    private static string FirstDifference(string real, string port)
    {
        var a = real.Split('\n');
        var b = port.Split('\n');
        int at = Enumerable.Range(0, Math.Max(a.Length, b.Length)).First(j => j >= a.Length || j >= b.Length || a[j] != b[j]);
        return $"line {at} of {a.Length}/{b.Length}:\nreal: {a.ElementAtOrDefault(at)}\nport: {b.ElementAtOrDefault(at)}";
    }

    private static string? JsonDifference(JsonElement real, JsonElement port, string path)
    {
        if (real.ValueKind == JsonValueKind.Object)
        {
            foreach (var p in real.EnumerateObject())
            {
                if (!port.TryGetProperty(p.Name, out var other)) return $"{path}.{p.Name} missing";
                if (JsonDifference(p.Value, other, $"{path}.{p.Name}") is { } d) return d;
            }

            return null;
        }

        if (real.ValueKind == JsonValueKind.Array)
        {
            if (port.ValueKind != JsonValueKind.Array || port.GetArrayLength() != real.GetArrayLength()) return $"{path}: {real.GetRawText()} / {port.GetRawText()}";
            for (int i = 0; i < real.GetArrayLength(); i++)
                if (JsonDifference(real[i], port[i], $"{path}[{i}]") is { } d) return d;
            return null;
        }

        bool same = real.ValueKind == JsonValueKind.Number
            ? port.ValueKind == JsonValueKind.Number && Math.Abs(real.GetDouble() - port.GetDouble()) < 1e-12
            : real.ValueKind == port.ValueKind && real.ToString() == port.ToString();
        return same ? null : $"{path}: real {real.GetRawText()}, port {port.GetRawText()}";
    }

    private static string? Difference(JsonElement row, bool cutadapt44 = true)
    {
        var r1 = Reads(row.GetProperty("r1"));
        var r2 = row.GetProperty("paired").GetBoolean() ? Reads(row.GetProperty("r2")) : null;
        if (row.TryGetProperty("error", out var error))
        {
            try { SequenceAssembler.RunCutadaptPipeline(r1, r2, OptionsOf(row, cutadapt44)); }
            catch (ArgumentException) { return null; }
            return "no exception; cutadapt: " + error.GetString();
        }

        var result = SequenceAssembler.RunCutadaptPipeline(r1, r2, OptionsOf(row, cutadapt44));
        foreach (var file in row.GetProperty("out").EnumerateObject())
        {
            if (!result.Files.TryGetValue(file.Name, out var records)) return "missing file " + file.Name;
            if (Show(records) != Show(Reads(file.Value))) return $"file {file.Name} " + FirstDifference(Show(Reads(file.Value)), Show(records));
        }

        if (row.TryGetProperty("info", out var info) && info.GetString() != result.InfoText)
            return "info " + FirstDifference(info.GetString()!, result.InfoText ?? "");
        if (row.TryGetProperty("minimal", out var minimal) && minimal.GetString() != result.Statistics.MinimalReport())
            return "minimal " + FirstDifference(minimal.GetString()!, result.Statistics.MinimalReport());
        if (row.TryGetProperty("report", out var report))
        {
            // cutadapt 4.4 has no poly-A histogram (added in 5.0)
            string full = Regex.Replace(result.Statistics.FullReport(), @"=== (R1 poly-A|R2 poly-A|Poly-A) trimmed ===\n\nlength\tcount(\n\d+\t\d+)*\n*", "").Trim();
            if (report.GetString() != full) return "report " + FirstDifference(report.GetString()!, full);
        }

        if (row.TryGetProperty("json", out var json))
        {
            using var port = JsonDocument.Parse(result.Statistics.ToJson());
            if (JsonDifference(json, port.RootElement, "json") is { } d) return d;
        }

        return null;
    }

    private static void AssertCorpus(string corpus, int count, bool cutadapt44)
    {
        var failures = new List<string>();
        var rows = OracleData.ReadRows(corpus);
        foreach (var row in rows)
        {
            string? diff;
            try { diff = Difference(row, cutadapt44); }
            catch (Exception ex) { diff = ex.ToString(); }
            if (diff is not null)
                failures.Add($"row {row.GetProperty("id").GetInt32()} [{string.Join(' ', row.GetProperty("args").EnumerateArray().Select(e => e.GetString()))}] {diff}");
        }

        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(count));
            Assert.That(failures, Is.Empty, $"{failures.Count} rows differ:\n" + string.Join("\n\n", failures.Take(6)));
        });
    }

    [Test]
    public void RunCutadaptPipeline_ReportRenamePolyA_EqualRealCutadapt()
        => AssertCorpus("cutadapt44_report_real_oracle.jsonl", 600, cutadapt44: true);

    // tools/review/oracles/B10/cutadapt52_index_oracle.py: cutadapt 4.4 with the 5.2 index rules patched in (index from two anchored adapters, k <= 3,
    // ambiguous affixes removed)
    [Test]
    public void RunCutadaptPipeline_DefaultIndex_EqualsCutadapt52IndexRules()
        => AssertCorpus("cutadapt52_index_oracle.jsonl", 400, cutadapt44: false);

    private static SequenceAssembler.SequencingRead Read(string name, string sequence, string? quality = null)
        => new(name, sequence, quality ?? new string('I', sequence.Length));

    private static SequenceAssembler.IAdapterSpec[] Front(string sequence)
        => [new SequenceAssembler.AdapterSpec(sequence, SequenceAssembler.AdapterType.AnchoredFront, Name: "f")];

    // cutadapt 5.2 qualtrim.pyx poly_a_trim_index (tails below 3 kept, revcomp = poly-T head), modifiers.py PolyATrimmer (R2 head), report.py poly_a_report
    [Test]
    public void PolyA_AsCutadapt52_KeepsShortTails_TrimsPolyTHeadsOfRead2_AndReportsHistograms()
    {
        var reads1 = new[] { Read("a", "GGGGAA"), Read("b", "GGGGAAAA") };
        var reads2 = new[] { Read("a", "TTTTGGGG"), Read("b", "GGGGAAAA") };
        var result = SequenceAssembler.RunCutadaptPipeline(reads1, reads2, new SequenceAssembler.CutadaptPipelineOptions { PolyA = true });
        var legacy = SequenceAssembler.RunCutadaptPipeline(reads1, reads2, new SequenceAssembler.CutadaptPipelineOptions { PolyA = true, Cutadapt44PolyA = true });

        Assert.Multiple(() =>
        {
            Assert.That(result.Reads.Select(r => r.Read1.Sequence), Is.EqualTo(new[] { "GGGGAA", "GGGG" }));
            Assert.That(result.Reads.Select(r => r.Read2!.Value.Sequence), Is.EqualTo(new[] { "GGGG", "GGGGAAAA" }));
            Assert.That(legacy.Reads.Select(r => r.Read1.Sequence), Is.EqualTo(new[] { "GGGG", "GGGG" }));
            Assert.That(legacy.Reads.Select(r => r.Read2!.Value.Sequence), Is.EqualTo(new[] { "TTTTGGGG", "GGGG" }));
            Assert.That(result.Statistics.FullReport(), Does.Contain("Poly-A-trimmed:                        8 bp (26.7%)\n  Read 1:             4 bp\n  Read 2:             4 bp\n"));
            Assert.That(result.Statistics.FullReport(), Does.EndWith("=== R1 poly-A trimmed ===\n\nlength\tcount\n0\t1\n4\t1\n\n\n=== R2 poly-A trimmed ===\n\nlength\tcount\n0\t1\n4\t1"));
            Assert.That(result.Statistics.ToJson(), Does.Contain("\"poly_a_trimmed_read1\": ["));
        });
    }

    // cutadapt 5.2 modifiers.py ReverseComplementer / PairedReverseComplementer (4.4 refuses --revcomp for pairs), steps.py InfoFileWriter rc column
    [Test]
    public void ReverseComplement_SingleAndPaired_KeepsTheBetterOrientation()
    {
        var single = SequenceAssembler.RunCutadaptPipeline([Read("a", "CCCCTACGT", "ABCDEFGHI"), Read("b", "ACGTAGGGG")], null,
            new SequenceAssembler.CutadaptPipelineOptions { Adapters1 = Front("ACGTA"), ReverseComplement = true, WriteInfo = true });
        var paired = SequenceAssembler.RunCutadaptPipeline([Read("p 1", "TTTTTTTT")], [Read("p 2", "ACGTAGGGG")],
            new SequenceAssembler.CutadaptPipelineOptions { Adapters1 = Front("ACGTA"), ReverseComplement = true });

        Assert.Multiple(() =>
        {
            Assert.That(single.Reads[0].Read1, Is.EqualTo(Read("a rc", "GGGG", "DCBA")));
            Assert.That(single.Reads[1].Read1.Name, Is.EqualTo("b"));
            Assert.That(single.InfoText, Is.EqualTo("a rc\t0\t0\t5\t\tACGTA\tGGGG\tf\t\tIHGFE\tDCBA\t1\nb\t0\t0\t5\t\tACGTA\tGGGG\tf\t\tIIIII\tIIII\t0\n"));
            Assert.That(single.Statistics.ReverseComplemented, Is.EqualTo(1));
            Assert.That(single.Statistics.FullReport(), Does.Contain("Reverse-complemented:                        1 (50.0%)"));
            Assert.That(single.Statistics.FullReport(), Does.Contain("Trimmed: 2 times; Reverse-complemented: 1 times"));
            // the pair is swapped: read 1 becomes the trimmed read 2 and vice versa
            Assert.That(paired.Reads[0].Read1, Is.EqualTo(Read("p 2 rc", "GGGG")));
            Assert.That(paired.Reads[0].Read2, Is.EqualTo(Read("p 1 rc", "TTTTTTTT")));
            Assert.That(paired.Statistics.WithAdapter1, Is.EqualTo(1));
        });
    }

    // cutadapt 5.2 (PR 858): {comment} alone; dnaio record_names_match; NEndTrimmer ^N+ / N+$ is case-sensitive
    [Test]
    public void Rename_PairNames_AndTrimN_FollowTheSources()
    {
        var renamed = SequenceAssembler.RunCutadaptPipeline([Read("id  the comment", "NNACnn")], null,
            new SequenceAssembler.CutadaptPipelineOptions { Rename = "{comment}|{cut_prefix}", Cut1 = [1], TrimN = true });
        var numbered = SequenceAssembler.RunCutadaptPipeline([Read("x.1", "ACGT")], [Read("x.2", "ACGT")]);

        Assert.Multiple(() =>
        {
            Assert.That(renamed.Reads[0].Read1.Name, Is.EqualTo("the comment|N"));
            Assert.That(renamed.Reads[0].Read1.Sequence, Is.EqualTo("ACnn"));
            Assert.That(numbered.Reads, Has.Count.EqualTo(1));
            Assert.Throws<ArgumentException>(() => SequenceAssembler.RunCutadaptPipeline([Read("x", "ACGT")], [Read("y", "ACGT")]));
            Assert.Throws<ArgumentException>(() => SequenceAssembler.RunCutadaptPipeline([Read("x", "ACGT")], null,
                new SequenceAssembler.CutadaptPipelineOptions { Rename = "{rn}" }));
        });
    }

    // cutadapt 5.2 adapters.py AdapterIndex: from two anchored adapters on; an affix with equal matches to two adapters is removed
    [Test]
    public void DefaultIndex_AppliesToTrimAdaptersAndFindAdapterMatch()
    {
        SequenceAssembler.IAdapterSpec[] adapters =
        [
            new SequenceAssembler.AdapterSpec("CCCCCC", SequenceAssembler.AdapterType.AnchoredFront),
            new SequenceAssembler.AdapterSpec("CCCCCA", SequenceAssembler.AdapterType.AnchoredFront),
        ];

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.TrimAdapters(["CCCCCGTTTT"], adapters, 0.2, indels: false)[0].Sequence, Is.EqualTo("CCCCCGTTTT"));
            Assert.That(SequenceAssembler.FindAdapterMatch("CCCCCGTTTT", adapters, 0.2, indels: false), Is.Null);
            Assert.That(SequenceAssembler.TrimAdapters(["CCCCCGTTTT"], adapters, 0.2, indels: false, adapterIndex: false)[0].Sequence, Is.EqualTo("TTTT"));
            // cutadapt 4.4 does not index two adapters
            Assert.That(SequenceAssembler.TrimAdapters(["CCCCCGTTTT"], adapters, 0.2, indels: false, cutadapt44Index: true)[0].Sequence, Is.EqualTo("TTTT"));
        });
    }
}
