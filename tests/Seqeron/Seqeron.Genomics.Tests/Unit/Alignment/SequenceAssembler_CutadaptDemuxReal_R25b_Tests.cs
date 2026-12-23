// ASSEMBLY-TRIM-001 (B10 R25b, F2340-F2343): demultiplexing ({name}, {name1}/{name2}), --pair-adapters, the side outputs, --info-file/--rest-file/--wildcard-file and
// cutadapt's anchored-adapter index in SequenceAssembler.RunCutadaptPipeline against the REAL cutadapt 4.4 (apt cutadapt 4.4-1build2, python3 -I -m cutadapt).
// Oracle: tools/review/oracles/B10/cutadapt44_demux_oracle.py; frozen corpus TestData/Assembly/cutadapt44_demux_real_oracle.jsonl.gz (330 runs, 30 of them refused by cutadapt).

using System.Text.Json;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_CutadaptDemuxReal_R25b_Tests
{
    private static SequenceAssembler.CutadaptPipelineOptions OptionsOf(JsonElement row)
    {
        var tokens = row.GetProperty("args").EnumerateArray().Select(e => e.GetString()!).ToArray();
        var files = row.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);
        bool paired = row.GetProperty("paired").GetBoolean();
        var ad1 = new List<SequenceAssembler.IAdapterSpec>();
        var ad2 = new List<SequenceAssembler.IAdapterSpec>();
        var rest = new List<string>();
        var apply = new List<Func<SequenceAssembler.CutadaptPipelineOptions, SequenceAssembler.CutadaptPipelineOptions>>();
        int position = 0;
        while (position < tokens.Length)
        {
            string opt = tokens[position++];
            string V() => tokens[position++];
            void Add(List<SequenceAssembler.IAdapterSpec> list, SequenceAssembler.AdapterOption kind)
                => list.AddRange(SequenceAssembler.ParseAdapters(V(), kind, path => files[path]));
            switch (opt)
            {
                case "-a": Add(ad1, SequenceAssembler.AdapterOption.Back); break;
                case "-g": Add(ad1, SequenceAssembler.AdapterOption.Front); break;
                case "-A": Add(ad2, SequenceAssembler.AdapterOption.Back); break;
                case "-G": Add(ad2, SequenceAssembler.AdapterOption.Front); break;
                case "-o": { var v = V(); apply.Add(o => o with { Output = v }); break; }
                case "-p": { var v = V(); apply.Add(o => o with { PairedOutput = v }); break; }
                case "--untrimmed-output": { var v = V(); apply.Add(o => o with { UntrimmedOutput = v }); break; }
                case "--untrimmed-paired-output": { var v = V(); apply.Add(o => o with { UntrimmedPairedOutput = v }); break; }
                case "--too-short-output": { var v = V(); apply.Add(o => o with { TooShortOutput = v }); break; }
                case "--too-short-paired-output": { var v = V(); apply.Add(o => o with { TooShortPairedOutput = v }); break; }
                case "--too-long-output": { var v = V(); apply.Add(o => o with { TooLongOutput = v }); break; }
                case "--too-long-paired-output": { var v = V(); apply.Add(o => o with { TooLongPairedOutput = v }); break; }
                case "--info-file": V(); apply.Add(o => o with { WriteInfo = true }); break;
                case "--rest-file": V(); apply.Add(o => o with { WriteRest = true }); break;
                case "--wildcard-file": V(); apply.Add(o => o with { WriteWildcards = true }); break;
                case "--no-index": apply.Add(o => o with { AdapterIndex = false }); break;
                default:
                    rest.Add(opt);
                    if (opt is "-e" or "-O" or "--times" or "--action" or "-u" or "-U" or "-q" or "-Q" or "-m" or "-M" or "--max-n" or "--pair-filter")
                        rest.Add(V());
                    break;
            }
        }

        var options = SequenceAssembler_CutadaptPairedReal_R19d_Tests.OptionsOf(rest.ToArray(), paired) with { Adapters1 = ad1, Adapters2 = ad2 };
        foreach (var f in apply) options = f(options);
        // the oracle is cutadapt 4.4, whose aligner scores leading adapter deletions 0
        return options with { Cutadapt44Scoring = true, Cutadapt44Index = true };
    }

    private static List<SequenceAssembler.SequencingRead> Reads(JsonElement rows)
        => rows.EnumerateArray().Select(r => new SequenceAssembler.SequencingRead(r[0].GetString()!, r[1].GetString()!, r[2].GetString())).ToList();

    private static string Show(IEnumerable<SequenceAssembler.SequencingRead> reads)
        => string.Join("\n", reads.Select(r => $"{r.Name}\t{r.Sequence}\t{r.Quality}"));

    private static string? Difference(JsonElement row)
    {
        var r1 = Reads(row.GetProperty("r1"));
        var r2 = row.GetProperty("paired").GetBoolean() ? Reads(row.GetProperty("r2")) : null;
        if (row.TryGetProperty("error", out var error))
        {
            try { SequenceAssembler.RunCutadaptPipeline(r1, r2, OptionsOf(row)); }
            catch (ArgumentException) { return null; }
            return "no exception; cutadapt: " + error.GetString();
        }

        var result = SequenceAssembler.RunCutadaptPipeline(r1, r2, OptionsOf(row));
        var files = row.GetProperty("out").EnumerateObject().ToDictionary(p => p.Name, p => Show(Reads(p.Value)));
        if (!files.Keys.ToHashSet().SetEquals(result.Files.Keys))
            return $"files {string.Join(",", files.Keys)} / {string.Join(",", result.Files.Keys)}";
        foreach (var (name, expected) in files)
            if (Show(result.Files[name]) != expected)
                return $"file {name}:\nreal:\n{expected}\nport:\n{Show(result.Files[name])}";
        foreach (var (key, actual) in new[] { ("info", result.InfoText), ("rest", result.RestText), ("wild", result.WildcardText) })
            if (row.TryGetProperty(key, out var text) && text.GetString() != actual)
            {
                var real = text.GetString()!.Split('\n');
                var port = (actual ?? "").Split('\n');
                int at = Enumerable.Range(0, Math.Max(real.Length, port.Length)).First(j => j >= real.Length || j >= port.Length || real[j] != port[j]);
                return $"{key} line {at} of {real.Length}/{port.Length}:\nreal: {real.ElementAtOrDefault(at)}\nport: {port.ElementAtOrDefault(at)}";
            }
        if (row.TryGetProperty("counts", out var counts))
        {
            var c = result.Counts;
            var port = new Dictionary<string, int>
            {
                ["input"] = c.Input, ["output"] = c.Output, ["with1"] = c.WithAdapter1, ["with2"] = c.WithAdapter2, ["too_short"] = c.TooShort, ["too_long"] = c.TooLong,
                ["too_many_n"] = c.TooManyN, ["too_many_expected_errors"] = c.TooManyExpectedErrors, ["discard_trimmed"] = c.DiscardedTrimmed, ["discard_untrimmed"] = c.DiscardedUntrimmed,
                ["casava_filtered"] = 0,
            };
            foreach (var p in counts.EnumerateObject())
                if (port.GetValueOrDefault(p.Name) != p.Value.GetInt32())
                    return $"count {p.Name}: real {p.Value.GetInt32()}, port {port.GetValueOrDefault(p.Name)}";
        }

        return null;
    }

    [Test]
    public void RunCutadaptPipeline_DemultiplexAndSideOutputs_EqualRealCutadapt()
    {
        var failures = new List<string>();
        var rows = OracleData.ReadRows("cutadapt44_demux_real_oracle.jsonl");
        foreach (var row in rows)
        {
            string? diff;
            try { diff = Difference(row); }
            catch (Exception ex) { diff = ex.ToString(); }
            if (diff is not null)
                failures.Add($"row {row.GetProperty("id").GetInt32()} [{string.Join(' ', row.GetProperty("args").EnumerateArray().Select(e => e.GetString()))}] {diff}");
        }

        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(330));
            Assert.That(failures, Is.Empty, $"{failures.Count} rows differ:\n" + string.Join("\n\n", failures.Take(4)));
        });
    }

    [Test]
    public void AdapterIndex_IsOnByDefault_AndCutadapt44IndexKeepsTheFirstAdapter()
    {
        // AAAAAC is in the neighbourhood of b0 = AAAAAA (5 matches) and of b1 = AAAAAC (6 matches). cutadapt 5.2 (default): the entry with more matches, b1.
        // cutadapt 4.4 (> 5 anchored adapters): the first adapter whose neighbourhood holds the affix, b0, is never replaced.
        var adapters = new[] { "AAAAAA", "AAAAAC", "GGGGGG", "TTTTTT", "CCCCCC", "GTGTGT" }
            .Select((s, i) => (SequenceAssembler.IAdapterSpec)new SequenceAssembler.AdapterSpec(s, SequenceAssembler.AdapterType.AnchoredFront, Name: "b" + i)).ToList();
        var read = new[] { new SequenceAssembler.SequencingRead("r", "AAAAACGTGTAC") };
        var options = new SequenceAssembler.CutadaptPipelineOptions { Adapters1 = adapters, ErrorRate = 0.2, Indels = false, Output = "{name}.fq" };

        var standard = SequenceAssembler.RunCutadaptPipeline(read, null, options);
        var legacy = SequenceAssembler.RunCutadaptPipeline(read, null, options with { Cutadapt44Index = true });
        var noIndex = SequenceAssembler.RunCutadaptPipeline(read, null, options with { AdapterIndex = false });

        Assert.Multiple(() =>
        {
            Assert.That(standard.Files["b1.fq"], Has.Count.EqualTo(1));
            Assert.That(legacy.Files["b0.fq"], Has.Count.EqualTo(1));
            Assert.That(noIndex.Files["b1.fq"], Has.Count.EqualTo(1));
            Assert.That(standard.Files.Keys.Count(), Is.EqualTo(7));
        });
    }

    [Test]
    public void Cutadapt44Scoring_DoesNotPenaliseLeadingAdapterDeletions()
    {
        // real 4.4: ^GGAT on GATTGCT scores 3 with 1 error (5.x: 1), so it beats ^GATG (score 2, 1 mismatch)
        var adapters = new SequenceAssembler.IAdapterSpec[]
        {
            new SequenceAssembler.AdapterSpec("GATG", SequenceAssembler.AdapterType.AnchoredFront),
            new SequenceAssembler.AdapterSpec("GGAT", SequenceAssembler.AdapterType.AnchoredFront),
        };
        var read = new[] { new SequenceAssembler.SequencingRead("r", "GATTGCTATGG") };
        // two anchored adapters: cutadapt 4.4 does not index them
        var options = new SequenceAssembler.CutadaptPipelineOptions { Adapters1 = adapters, ErrorRate = 0.3, AdapterIndex = false };

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.RunCutadaptPipeline(read, null, options).Reads[0].Read1.Sequence, Is.EqualTo("GCTATGG"));
            Assert.That(SequenceAssembler.RunCutadaptPipeline(read, null, options with { Cutadapt44Scoring = true }).Reads[0].Read1.Sequence, Is.EqualTo("TGCTATGG"));
        });
    }

    [Test]
    public void AdapterNames_NumberUnnamedAdaptersAcrossBothReads()
    {
        var a1 = new SequenceAssembler.IAdapterSpec[] { new SequenceAssembler.AdapterSpec("ACGT"), new SequenceAssembler.AdapterSpec("GGGG", Name: "x"), new SequenceAssembler.AdapterSpec("TTTT") };
        var a2 = new SequenceAssembler.IAdapterSpec[] { new SequenceAssembler.AdapterSpec("CCCC") };

        var (names1, names2) = SequenceAssembler.CutadaptAdapterNames(a1, a2);

        Assert.Multiple(() =>
        {
            Assert.That(names1, Is.EqualTo(new[] { "1", "x", "2" }));
            Assert.That(names2, Is.EqualTo(new[] { "3" }));
        });
    }
}
