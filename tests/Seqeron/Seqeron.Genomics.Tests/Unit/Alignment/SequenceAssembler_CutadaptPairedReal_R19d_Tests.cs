// ASSEMBLY-TRIM-001 (B10 R19d, F1365, F1700-F1729): SequenceAssembler.RunCutadaptPipeline (paired-end -A/-G/-B, --pair-filter, --pair-adapters, --interleaved, -M, --max-n,
// --discard-trimmed/--discard-untrimmed and the combined pipeline in cutadapt order) against the REAL cutadapt 4.4 (apt cutadapt 4.4-1build2, python3 -I -m cutadapt).
// Oracle: tools/review/oracles/B10/cutadapt44_paired_oracle.py; frozen corpus TestData/Assembly/cutadapt44_paired_real.jsonl.gz (201 runs, >= 500 read pairs per feature):
// output records and the --json read counts. Evidence: docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md (R19d addendum); TestSpec: tests/TestSpecs/ASSEMBLY-TRIM-001.md

using System.Globalization;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_CutadaptPairedReal_R19d_Tests
{
    /// <summary>Translates the cutadapt command-line tokens of the oracle into pipeline options (the subset the oracle uses).</summary>
    internal static SequenceAssembler.CutadaptPipelineOptions OptionsOf(string[] tokens, bool paired = true)
    {
        var a = new List<string>();
        foreach (var t in tokens)
        {
            int eq = t.StartsWith("--", StringComparison.Ordinal) ? t.IndexOf('=') : -1;
            if (eq > 0) { a.Add(t[..eq]); a.Add(t[(eq + 1)..]); } else a.Add(t);
        }

        var o = new SequenceAssembler.CutadaptPipelineOptions();
        var ad1 = new List<SequenceAssembler.IAdapterSpec>();
        var ad2 = new List<SequenceAssembler.IAdapterSpec>();
        var cut1 = new List<int>();
        var cut2 = new List<int>();
        (int?, int?) Lengths(string v)
        {
            var parts = v.Split(':');
            int? P(string s) => s.Length == 0 ? null : int.Parse(s, CultureInfo.InvariantCulture);
            return parts.Length == 1 ? (P(parts[0]), paired ? P(parts[0]) : null) : (P(parts[0]), P(parts[1]));
        }

        (int, int) Cutoffs(string v)
        {
            var p = v.Split(',');
            return p.Length == 1 ? (0, int.Parse(p[0], CultureInfo.InvariantCulture)) : (int.Parse(p[0], CultureInfo.InvariantCulture), int.Parse(p[1], CultureInfo.InvariantCulture));
        }

        int pos = 0;
        while (pos < a.Count)
        {
            string opt = a[pos++];
            string V() => a[pos++];
            switch (opt)
            {
                case "-a": ad1.AddRange(SequenceAssembler.ParseAdapters(V(), SequenceAssembler.AdapterOption.Back)); break;
                case "-g": ad1.AddRange(SequenceAssembler.ParseAdapters(V(), SequenceAssembler.AdapterOption.Front)); break;
                case "-b": ad1.AddRange(SequenceAssembler.ParseAdapters(V(), SequenceAssembler.AdapterOption.Anywhere)); break;
                case "-A": ad2.AddRange(SequenceAssembler.ParseAdapters(V(), SequenceAssembler.AdapterOption.Back)); break;
                case "-G": ad2.AddRange(SequenceAssembler.ParseAdapters(V(), SequenceAssembler.AdapterOption.Front)); break;
                case "-B": ad2.AddRange(SequenceAssembler.ParseAdapters(V(), SequenceAssembler.AdapterOption.Anywhere)); break;
                case "-e": o = o with { ErrorRate = double.Parse(V(), CultureInfo.InvariantCulture) }; break;
                case "-O": o = o with { MinOverlap = int.Parse(V(), CultureInfo.InvariantCulture) }; break;
                case "--times": o = o with { Times = int.Parse(V(), CultureInfo.InvariantCulture) }; break;
                case "--no-indels": o = o with { Indels = false }; break;
                case "-N": o = o with { AdapterWildcards = false }; break;
                case "--match-read-wildcards": o = o with { ReadWildcards = true }; break;
                case "--action":
                    o = o with
                    {
                        Action = V() switch
                        {
                            "trim" => SequenceAssembler.AdapterAction.Trim, "none" => SequenceAssembler.AdapterAction.None, "retain" => SequenceAssembler.AdapterAction.Retain,
                            "mask" => SequenceAssembler.AdapterAction.Mask, "lowercase" => SequenceAssembler.AdapterAction.Lowercase, _ => throw new InvalidOperationException(),
                        },
                    };
                    break;
                case "-u": cut1.Add(int.Parse(V(), CultureInfo.InvariantCulture)); break;
                case "-U": cut2.Add(int.Parse(V(), CultureInfo.InvariantCulture)); break;
                case "-q": o = o with { QualityCutoff1 = Cutoffs(V()) }; break;
                case "-Q": o = o with { QualityCutoff2 = Cutoffs(V()) }; break;
                case "--nextseq-trim": o = o with { NextSeqTrim = int.Parse(V(), CultureInfo.InvariantCulture) }; break;
                case "--quality-base": o = o with { QualityBase = int.Parse(V(), CultureInfo.InvariantCulture) }; break;
                case "-l": o = o with { Length = int.Parse(V(), CultureInfo.InvariantCulture) }; break;
                case "--trim-n": o = o with { TrimN = true }; break;
                case "-m": { var (x, y) = Lengths(V()); o = o with { MinLength1 = x, MinLength2 = y }; break; }
                case "-M": { var (x, y) = Lengths(V()); o = o with { MaxLength1 = x, MaxLength2 = y }; break; }
                case "--max-n": o = o with { MaxN = double.Parse(V(), CultureInfo.InvariantCulture) }; break;
                case "--max-ee": o = o with { MaxExpectedErrors = double.Parse(V(), CultureInfo.InvariantCulture) }; break;
                case "--discard-trimmed": o = o with { DiscardTrimmed = true }; break;
                case "--discard-untrimmed": o = o with { DiscardUntrimmed = true }; break;
                case "--pair-adapters": o = o with { PairAdapters = true }; break;
                case "--pair-filter":
                    o = o with { PairFilter = V() switch { "any" => SequenceAssembler.CutadaptPairFilter.Any, "both" => SequenceAssembler.CutadaptPairFilter.Both, _ => SequenceAssembler.CutadaptPairFilter.First } };
                    break;
                default: throw new InvalidOperationException("option " + opt);
            }
        }

        return o with { Adapters1 = ad1, Adapters2 = ad2, Cut1 = cut1, Cut2 = cut2 };
    }

    private static List<SequenceAssembler.SequencingRead> Reads(JsonElement e)
        => e.EnumerateArray().Select(r => new SequenceAssembler.SequencingRead(r[0].GetString()!, r[1].GetString()!, r[2].GetString()!)).ToList();

    [Test]
    public void RunCutadaptPipeline_EqualsRealCutadapt44_OnAllFeatures()
    {
        var rows = OracleData.ReadRows("cutadapt44_paired_real.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(200));
        var pairsByFeature = new Dictionary<string, int>();
        var mismatches = new List<string>();
        foreach (var row in rows)
        {
            string feature = row.GetProperty("feature").GetString()!;
            var args = row.GetProperty("args").EnumerateArray().Select(x => x.GetString()!).ToArray();
            var r1 = Reads(row.GetProperty("reads1"));
            var r2 = Reads(row.GetProperty("reads2"));
            pairsByFeature[feature] = pairsByFeature.GetValueOrDefault(feature) + r1.Count;
            string tag = $"{feature} {string.Join(' ', args)}";
            IReadOnlyList<SequenceAssembler.SequencingRead> in1 = r1, in2 = r2;
            if (row.GetProperty("interleaved").GetBoolean())
                (in1, in2) = SequenceAssembler.DeinterleaveReads(SequenceAssembler.InterleaveReads(r1, r2)); // the --interleaved input path
            var res = SequenceAssembler.RunCutadaptPipeline(in1, in2, OptionsOf(args));
            var want1 = Reads(row.GetProperty("out1"));
            var want2 = Reads(row.GetProperty("out2"));
            if (res.Reads.Count != want1.Count) { mismatches.Add($"{tag}: {res.Reads.Count} pairs vs {want1.Count}"); continue; }
            for (int i = 0; i < want1.Count; i++)
            {
                if (res.Reads[i].Read1 != want1[i] || res.Reads[i].Read2 != want2[i])
                    mismatches.Add($"{tag} pair {i}: {res.Reads[i].Read1} / {res.Reads[i].Read2} vs {want1[i]} / {want2[i]}");
            }

            var c = row.GetProperty("counts");
            var got = res.Counts;
            void Check(string name, int mine, string key)
            {
                int real = c.GetProperty(key).GetInt32();
                if (mine != real) mismatches.Add($"{tag}: {name} {mine} vs {real}");
            }

            Check("input", got.Input, "input"); Check("output", got.Output, "output"); Check("with1", got.WithAdapter1, "with1"); Check("with2", got.WithAdapter2, "with2");
            Check("too_short", got.TooShort, "too_short"); Check("too_long", got.TooLong, "too_long"); Check("too_many_n", got.TooManyN, "too_many_n");
            Check("too_many_ee", got.TooManyExpectedErrors, "too_many_expected_errors"); Check("discard_trimmed", got.DiscardedTrimmed, "discard_trimmed");
            Check("discard_untrimmed", got.DiscardedUntrimmed, "discard_untrimmed");
        }

        TestContext.Out.WriteLine(string.Join(", ", pairsByFeature.Select(kv => $"{kv.Key}={kv.Value}")) + $"; mismatches {mismatches.Count}\n" + string.Join("\n", mismatches.Take(40)));
        foreach (var f in new[] { "A", "G", "B", "pair_filter", "pair_adapters", "interleaved", "M", "max_n", "discard", "pipeline" })
            Assert.That(pairsByFeature[f], Is.GreaterThanOrEqualTo(200), f);
        Assert.That(mismatches, Is.Empty);
    }

    [Test]
    public void Interleaving_RoundTrips_AndRejectsUnpairedReads()
    {
        var a = new[] { new SequenceAssembler.SequencingRead("x/1 c", "ACGT", "IIII"), new SequenceAssembler.SequencingRead("y/1", "GG", "II") };
        var b = new[] { new SequenceAssembler.SequencingRead("x/2 d", "TTTT", "IIII"), new SequenceAssembler.SequencingRead("y/2", "CC", "II") };
        var (r1, r2) = SequenceAssembler.DeinterleaveReads(SequenceAssembler.InterleaveReads(a, b));
        Assert.That(r1, Is.EqualTo(a));
        Assert.That(r2, Is.EqualTo(b));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.DeinterleaveReads(new[] { a[0] }));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.DeinterleaveReads(new[] { a[0], b[1] }));
    }

    /// <summary>cutadapt's argument checks: --pair-adapters needs pairs, equal adapter counts, no --times, and read 2 options need paired input.</summary>
    [Test]
    public void Options_AreValidatedLikeCutadapt()
    {
        var one = new[] { new SequenceAssembler.SequencingRead("r/1", "ACGTACGT", "IIIIIIII") };
        var two = new[] { new SequenceAssembler.SequencingRead("r/2", "ACGTACGT", "IIIIIIII") };
        Assert.Throws<ArgumentException>(() => SequenceAssembler.RunCutadaptPipeline(one, null, OptionsOf(new[] { "-a", "ACGTAC", "--pair-adapters" }, paired: false)));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.RunCutadaptPipeline(one, two, OptionsOf(new[] { "-a", "ACGTAC", "-a", "GGGGGG", "-A", "TTTTTT", "--pair-adapters" })));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.RunCutadaptPipeline(one, two, OptionsOf(new[] { "-a", "ACGTAC", "-A", "TTTTTT", "--pair-adapters", "--times", "2" })));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.RunCutadaptPipeline(one, null, OptionsOf(new[] { "-A", "TTTTTT" })));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.RunCutadaptPipeline(one, two.Concat(two).ToList()));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.RunCutadaptPipeline(one, two, OptionsOf(new[] { "-u", "2", "-u", "3" })));
        // single-end input behaves as TrimAdapters + filters
        var single = SequenceAssembler.RunCutadaptPipeline(one, null, OptionsOf(new[] { "-a", "GTACGT", "-m", "2" }, paired: false));
        Assert.That(single.Reads[0].Read1.Sequence, Is.EqualTo("AC"));
        Assert.That(single.Reads[0].Read2, Is.Null);
    }
}
