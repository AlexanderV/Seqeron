// ASSEMBLY-TRIM-001 R17-WP6 (A23-7) - real cutadapt 4.4 (distro package, `python3.12 -I -m cutadapt`) parity.
// Corpora: TestData/Assembly/cutadapt44_real_adapters.jsonl.gz, cutadapt44_real_quality.jsonl.gz written by
//          tools/review/oracles/B10/cutadapt44_real_oracle.py (options, reads, real output FASTQ and --info-file rows).
// Evidence: docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md (R17-WP6 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-TRIM-001.md

using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Cutadapt44Real_Tests
{
    private static AdapterOption OptionOf(string flag) => flag switch { "-a" => AdapterOption.Back, "-g" => AdapterOption.Front, _ => AdapterOption.Anywhere };

    private static AdapterAction ActionOf(string s) => s switch
    {
        "trim" => AdapterAction.Trim, "retain" => AdapterAction.Retain, "mask" => AdapterAction.Mask,
        "lowercase" => AdapterAction.Lowercase, _ => AdapterAction.None,
    };

    [Test]
    public void TrimAdapters_MatchesRealCutadapt44_On400GeneratedOptionSets()
    {
        var rows = OracleData.ReadRows("cutadapt44_real_adapters.jsonl");
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(400));
        var failures = new List<string>();
        int reads = 0, matched = 0, rc = 0;
        foreach (var c in rows)
        {
            var o = c.GetProperty("options");
            var specs = c.GetProperty("specs").EnumerateArray()
                .SelectMany(s => ParseAdapters(s.GetProperty("text").GetString()!, OptionOf(s.GetProperty("flag").GetString()!))).ToList();
            bool linked = specs.Any(s => s is LinkedAdapterSpec);
            var input = c.GetProperty("reads").EnumerateArray().Select(r => r.GetProperty("seq").GetString()!).ToList();
            var got = TrimAdapters(input, specs, o.GetProperty("errorRate").GetDouble(), o.GetProperty("minOverlap").GetInt32(), o.GetProperty("times").GetInt32(),
                o.GetProperty("indels").GetBoolean(), o.GetProperty("adapterWildcards").GetBoolean(), o.GetProperty("readWildcards").GetBoolean(),
                ActionOf(o.GetProperty("action").GetString()!), o.GetProperty("revcomp").GetBoolean());
            var want = c.GetProperty("expected").EnumerateArray().ToList();
            for (int i = 0; i < want.Count; i++)
            {
                reads++;
                string ctx = $"{string.Join(' ', c.GetProperty("args").EnumerateArray().Select(a => a.GetString()))} | read {input[i]}";
                string wantSeq = want[i].GetProperty("seq").GetString()!;
                if (got[i].Sequence != wantSeq || got[i].ReverseComplemented != want[i].GetProperty("rc").GetBoolean())
                {
                    failures.Add($"{ctx}: got {got[i].Sequence} (rc {got[i].ReverseComplemented}), cutadapt {wantSeq}");
                    continue;
                }

                if (want[i].GetProperty("rc").GetBoolean()) rc++;
                if (linked) continue;
                var info = want[i].GetProperty("info").EnumerateArray().Where(r => r[0].GetString() != "-1").ToList();
                if (info.Count > 0) matched++;
                if (info.Count != got[i].Matches.Count)
                {
                    failures.Add($"{ctx}: {got[i].Matches.Count} rounds, cutadapt {info.Count}");
                    continue;
                }

                for (int r = 0; r < info.Count; r++)
                {
                    var m = got[i].Matches[r];
                    if (m.Errors.ToString() != info[r][0].GetString() || m.ReadStart.ToString() != info[r][1].GetString()
                        || m.ReadStop.ToString() != info[r][2].GetString() || (m.AdapterIndex + 1).ToString() != info[r][3].GetString())
                        failures.Add($"{ctx}: round {r} got e{m.Errors} {m.ReadStart}-{m.ReadStop} a{m.AdapterIndex + 1}, cutadapt {info[r][0]} {info[r][1]}-{info[r][2]} a{info[r][3]}");
                }
            }
        }

        Assert.That(matched, Is.GreaterThan(500));
        Assert.That(failures, Is.Empty, $"{failures.Count} of {reads} reads differ from cutadapt 4.4:\n{string.Join('\n', failures.Take(15))}");
    }

    [Test]
    public void TrimReads_MatchesRealCutadapt44_QualityNextSeqPolyAMinLength()
    {
        var rows = OracleData.ReadRows("cutadapt44_real_quality.jsonl");
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(150));
        var failures = new List<string>();
        int reads = 0, shortTails = 0;
        foreach (var c in rows)
        {
            var o = c.GetProperty("options");
            var input = c.GetProperty("reads").EnumerateArray().Select(r => (r.GetProperty("seq").GetString()!, r.GetProperty("qual").GetString()!)).ToList();
            var opts = new ReadTrimOptions
            {
                CutoffFront = o.GetProperty("qFront").GetInt32(), CutoffBack = o.GetProperty("qBack").GetInt32(), MinLength = o.GetProperty("minLength").GetInt32(),
                PhredOffset = o.GetProperty("base").GetInt32(),
                NextSeqCutoff = o.GetProperty("nextseq").ValueKind == JsonValueKind.Null ? null : o.GetProperty("nextseq").GetInt32(),
                TrimPolyATail = o.GetProperty("polyA").GetBoolean(),
            };
            // MinLength 0 gives one trimmed read per input; the -m filter is then applied (and checked) per read, so a read that 4.4 drops
            // only because of its extra short poly-A tail difference is attributed to that difference
            var all = TrimReads(input, opts with { MinLength = 0 });
            var kept = TrimReads(input, opts);
            string ctx = string.Join(' ', c.GetProperty("args").EnumerateArray().Select(a => a.GetString()));
            int minLength = opts.MinLength;
            Assert.That(kept.Count, Is.EqualTo(all.Count(r => r.Sequence.Length >= minLength)), $"{ctx}: -m filter");
            var want = c.GetProperty("expected").EnumerateArray().ToList();
            reads += input.Count;
            for (int i = 0; i < want.Count; i++)
            {
                string wantSeq = want[i].GetProperty("seq").GetString() ?? "", wantQual = want[i].GetProperty("qual").GetString() ?? "";
                bool wantKept = want[i].GetProperty("kept").GetBoolean();
                var mine = all[i];
                bool same = wantKept ? mine.Sequence == wantSeq && mine.Quality == wantQual && mine.Sequence.Length >= minLength : mine.Sequence.Length < minLength;
                if (same)
                    continue;
                // documented 4.4 -> 5.2 difference (CHANGES v4.5: "A poly-A tail is only removed if it is at least three nucleotides long"):
                // 4.4 also removes a 1- or 2-base tail "A"/"AA" (and then may apply -m to the shorter read); the port is the 5.2 behaviour.
                bool polyA = o.GetProperty("polyA").GetBoolean();
                bool delta;
                if (wantKept)
                {
                    int extra = mine.Sequence.Length - wantSeq.Length;
                    delta = polyA && extra is 1 or 2 && mine.Sequence.StartsWith(wantSeq, StringComparison.Ordinal)
                        && mine.Sequence[wantSeq.Length..].All(ch => ch == 'A') && mine.Quality.StartsWith(wantQual, StringComparison.Ordinal);
                }
                else
                    delta = polyA && mine.Sequence.EndsWith('A') && mine.Sequence.Length >= minLength && mine.Sequence.Length - 2 < minLength;

                if (delta)
                {
                    shortTails++;
                    continue;
                }

                failures.Add($"{ctx}: {want[i].GetProperty("name").GetString()} got {mine.Sequence}, cutadapt {(wantKept ? wantSeq : "(dropped)")}");
            }
        }

        Assert.That(shortTails, Is.GreaterThan(0), "the corpus must contain 4.4 short poly-A tail cases");

        Assert.That(failures, Is.Empty, $"{failures.Count} differences over {reads} reads:\n{string.Join('\n', failures.Take(15))}");
    }
}
