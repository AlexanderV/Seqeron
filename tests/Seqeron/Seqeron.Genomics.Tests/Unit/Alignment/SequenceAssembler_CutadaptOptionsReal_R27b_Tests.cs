// ASSEMBLY-TRIM-001 (B10 R27b, F2550-F2557): --length-tag, --strip-suffix, -z/--zero-cap, --discard-casava, -L, --info-file-paired and --max-aer of
// SequenceAssembler.RunCutadaptPipeline. Real cutadapt 4.4 runs (-L, --info-file-paired and --max-aer, which 4.4 lacks, against equivalent 4.4 runs).
// Oracle: tools/review/oracles/B10/cutadapt_r27b_oracle.py; frozen corpus TestData/Assembly/cutadapt_r27b_real_oracle.jsonl.gz (600 rows).
// Exact values come from the cutadapt 5.2 sources (modifiers.py, predicates.py, steps.py, cli.py, expected_errors.h).
// Evidence: docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md (R27b addendum); TestSpec: tests/TestSpecs/ASSEMBLY-TRIM-001.md

using System.Globalization;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_CutadaptOptionsReal_R27b_Tests
{
    private static SequenceAssembler.CutadaptPipelineOptions OptionsOf(JsonElement row)
    {
        var tokens = row.GetProperty("args").EnumerateArray().Select(e => e.GetString()!).ToArray();
        var rest = new List<string>();
        var suffixes = new List<string>();
        var apply = new List<Func<SequenceAssembler.CutadaptPipelineOptions, SequenceAssembler.CutadaptPipelineOptions>>();
        int i = 0;
        while (i < tokens.Length)
        {
            string opt = tokens[i++];
            string V() => tokens[i++];
            switch (opt)
            {
                case "--length-tag": { var v = V(); apply.Add(x => x with { LengthTag = v }); break; }
                case "--strip-suffix": suffixes.Add(V()); break;
                case "-z" or "--zero-cap": apply.Add(x => x with { ZeroCap = true }); break;
                case "--discard-casava": apply.Add(x => x with { DiscardCasava = true }); break;
                case "-L": { var v = int.Parse(V(), CultureInfo.InvariantCulture); apply.Add(x => x with { Length2 = v }); break; }
                case "--max-aer": { var v = double.Parse(V(), CultureInfo.InvariantCulture); apply.Add(x => x with { MaxAverageErrorRate = v }); break; }
                case "-x": { var v = V(); apply.Add(x => x with { Prefix = v }); break; }
                case "-y": { var v = V(); apply.Add(x => x with { Suffix = v }); break; }
                default: rest.Add(opt); break;
            }
        }

        var o = SequenceAssembler_CutadaptPairedReal_R19d_Tests.OptionsOf(rest.ToArray(), row.GetProperty("paired").GetBoolean());
        foreach (var f in apply) o = f(o);
        bool info = row.TryGetProperty("info", out _);
        return o with { StripSuffixes = suffixes, WriteInfo = info, WriteInfoPaired = row.TryGetProperty("info2", out _), Cutadapt44Scoring = true, Cutadapt44Index = true };
    }

    private static List<SequenceAssembler.SequencingRead> Reads(JsonElement rows)
        => rows.EnumerateArray().Select(r => new SequenceAssembler.SequencingRead(r[0].GetString()!, r[1].GetString()!, r[2].GetString())).ToList();

    private static string Show(IEnumerable<SequenceAssembler.SequencingRead> reads)
        => string.Join("\n", reads.Select(r => $"{r.Name}\t{r.Sequence}\t{r.Quality}"));

    private static string? Difference(JsonElement row)
    {
        bool paired = row.GetProperty("paired").GetBoolean();
        var result = SequenceAssembler.RunCutadaptPipeline(Reads(row.GetProperty("r1")), paired ? Reads(row.GetProperty("r2")) : null, OptionsOf(row));
        if (Show(result.Reads.Select(p => p.Read1)) != Show(Reads(row.GetProperty("out1"))))
            return $"read 1:\n{Show(Reads(row.GetProperty("out1")))}\n--- port\n{Show(result.Reads.Select(p => p.Read1))}";
        if (paired && Show(result.Reads.Select(p => p.Read2!.Value)) != Show(Reads(row.GetProperty("out2"))))
            return $"read 2:\n{Show(Reads(row.GetProperty("out2")))}\n--- port\n{Show(result.Reads.Select(p => p.Read2!.Value))}";
        if (row.TryGetProperty("info", out var info) && info.GetString() != result.InfoText)
            return $"info:\n{info.GetString()}\n--- port\n{result.InfoText}";
        if (row.TryGetProperty("info2", out var info2) && info2.GetString() != result.PairedInfoText)
            return $"info2:\n{info2.GetString()}\n--- port\n{result.PairedInfoText}";
        if (row.TryGetProperty("dropped", out var dropped) && dropped.GetInt32() != result.Counts.TooHighAverageErrorRate)
            return $"max-aer count {dropped.GetInt32()} / {result.Counts.TooHighAverageErrorRate}";
        if (row.TryGetProperty("counts", out var counts))
        {
            using var port = JsonDocument.Parse(result.Statistics.ToJson());
            var read = port.RootElement.GetProperty("read_counts");
            foreach (var p in counts.GetProperty("filtered").EnumerateObject())
                if (p.Value.GetRawText() != read.GetProperty("filtered").GetProperty(p.Name).GetRawText())
                    return $"filtered.{p.Name}: {p.Value.GetRawText()} / {read.GetProperty("filtered").GetProperty(p.Name).GetRawText()}";
            if (counts.GetProperty("output").GetInt32() != result.Counts.Output) return "output count";
        }

        return null;
    }

    [TestCase("direct", 300)]
    [TestCase("len2", 100)]
    [TestCase("info2", 100)]
    [TestCase("aer", 100)]
    public void RunCutadaptPipeline_NewOptions_EqualRealCutadapt(string kind, int count)
    {
        var rows = OracleData.ReadRows("cutadapt_r27b_real_oracle.jsonl.gz").Where(r => r.GetProperty("kind").GetString() == kind).ToList();
        var failures = new List<string>();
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
            Assert.That(rows, Has.Count.EqualTo(count));
            Assert.That(failures, Is.Empty, $"{failures.Count} rows differ:\n" + string.Join("\n\n", failures.Take(6)));
        });
    }

    private static SequenceAssembler.SequencingRead R(string name, string sequence, string? quality = null) => new(name, sequence, quality);

    private static SequenceAssembler.CutadaptPipelineResult Run(SequenceAssembler.CutadaptPipelineOptions o, params SequenceAssembler.SequencingRead[] reads)
        => SequenceAssembler.RunCutadaptPipeline(reads, null, o);

    [Test]
    public void LengthTag_StripSuffix_CasavaFilter_FollowModifiersAndPredicates()
    {
        var o = new SequenceAssembler.CutadaptPipelineOptions { LengthTag = "length=", StripSuffixes = new[] { "_suf", "/1" }, Length = 4 };
        var res = Run(o, R("a length=8/1_suf", "ACGTACGT"), R("b xlength=8", "ACGTACGT"));
        // suffixes are removed once each, in command-line order; \b keeps "xlength=" unchanged
        Assert.That(res.Reads.Select(p => p.Read1.Name), Is.EqualTo(new[] { "a length=4", "b xlength=8" }));

        // modifiers.py SuffixRemover: name[:-len("")] is the empty string
        Assert.That(Run(new() { StripSuffixes = new[] { "" } }, R("abc", "A")).Reads[0].Read1.Name, Is.Empty);

        var casava = Run(new() { DiscardCasava = true }, R("a 1:Y:0:AC", "A"), R("b 1:N:0", "A"), R("c  1:Y:0", "A"), R("d x:Y", "A"), R("e\t1:Y:0", "A"));
        Assert.Multiple(() =>
        {
            Assert.That(casava.Reads.Select(p => p.Read1.Name), Is.EqualTo(new[] { "b 1:N:0", "c  1:Y:0", "d x:Y", "e\t1:Y:0" }));
            Assert.That(casava.Counts.CasavaFiltered, Is.EqualTo(1));
            Assert.That(casava.Statistics.FullReport(), Does.Contain("Reads failed CASAVA filter:"));
        });
    }

    [Test]
    public void ZeroCapAndQualityTrimming_AcceptNegativeQualities()
    {
        // --quality-base 64: ';' is -5. qualtrim.pyx sums cutoff - (c - base) from the 3' end: 10-(-5)=15, so the two ';' are trimmed, 'h' (40) stops it
        var o = new SequenceAssembler.CutadaptPipelineOptions { QualityBase = 64, QualityCutoff1 = (0, 10) };
        Assert.That(Run(o, R("a", "ACGT", "hh;;")).Reads[0].Read1.Sequence, Is.EqualTo("AC"));
        var capped = Run(new() { QualityBase = 64, ZeroCap = true }, R("a", "ACGT", "h;?@"));
        Assert.That(capped.Reads[0].Read1.Quality, Is.EqualTo("h@@@"));
        Assert.Throws<ArgumentException>(() => Run(new() { ZeroCap = true }, R("a", "ACGT")));
    }

    [Test]
    public void MaxAverageErrorRate_UsesFourAccumulatorSum_AndIsNotListedInTheReport()
    {
        // ten Q10 values: expected_errors.h adds (0.4) + 0.2 + 0.2 + 0.2 = 1.0, a left-to-right sum gives 0.9999999999999999
        var ten = R("a", "ACGTACGTAC", "++++++++++");
        Assert.That(Run(new() { MaxExpectedErrors = 0.9999999999999999 }, ten).Counts.TooManyExpectedErrors, Is.EqualTo(1));

        var o = new SequenceAssembler.CutadaptPipelineOptions { MaxAverageErrorRate = 0.05 };
        var res = Run(o, ten, R("b", "AC", "II"), R("c", "", ""), R("d", "AC", "+I"));
        using var json = JsonDocument.Parse(res.Statistics.ToJson());
        Assert.Multiple(() =>
        {
            Assert.That(res.Reads.Select(p => p.Read1.Name), Is.EqualTo(new[] { "b", "c" }));   // empty reads are kept
            Assert.That(res.Counts.TooHighAverageErrorRate, Is.EqualTo(2));                      // d: (0.1 + 0.0001) / 2 = 0.05005
            Assert.That(res.Statistics.Filtered["too_high_average_error_rate"], Is.EqualTo(2));
            // report.py FILTERS (5.2) has no key for this filter
            Assert.That(json.RootElement.GetProperty("read_counts").GetProperty("filtered").TryGetProperty("too_high_average_error_rate", out _), Is.False);
            Assert.That(res.Statistics.FullReport(), Does.Not.Contain("error rate"));
            Assert.That(Run(o, R("e", "ACGT")).Reads, Has.Count.EqualTo(1));                    // FASTA: the option is ignored
        });
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new() { MaxAverageErrorRate = 1.0 }, ten));
        Assert.Throws<ArgumentOutOfRangeException>(() => Run(new() { MaxAverageErrorRate = 0.0 }, ten));
    }

    [Test]
    public void Length2AndPairedInfo_NeedPairs_AndSideOutputsNeedTheirFilter()
    {
        var r = new[] { R("a", "ACGTACGT") };
        var res = SequenceAssembler.RunCutadaptPipeline(r, r, new() { Length = 6, Length2 = -2 });
        Assert.Multiple(() =>
        {
            Assert.That(res.Reads[0].Read1.Sequence, Is.EqualTo("ACGTAC"));
            Assert.That(res.Reads[0].Read2!.Value.Sequence, Is.EqualTo("GT"));
            // cli.py: --info-file-paired without --info-file writes nothing
            Assert.That(SequenceAssembler.RunCutadaptPipeline(r, r, new() { WriteInfoPaired = true }).PairedInfoText, Is.Null);
        });
        Assert.Throws<ArgumentException>(() => Run(new() { Length2 = 3 }, r));
        Assert.Throws<ArgumentException>(() => Run(new() { WriteInfoPaired = true }, r));
        Assert.Throws<ArgumentException>(() => Run(new() { TooShortOutput = "s.fq" }, r));
        Assert.Throws<ArgumentException>(() => Run(new() { TooLongOutput = "l.fq" }, r));
    }
}
