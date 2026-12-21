// ASSEMBLY-SCAFFOLD-001 R19f (F1745-F1746) — ABySS 2.3.7 abyss-fixmate real-binary parity.
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R19f); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Oracle: tools/review/oracles/B10/abyss_fixmate_real_oracle.py (apt abyss 2.3.7; TestData/Assembly/abyss_fixmate_real_oracle.jsonl.gz).

using System.Text.Json;
using System.Text.RegularExpressions;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_AbyssFixMateReal_Tests
{
    private static List<string> Lines(string? text) => (text ?? "").Split('\n', StringSplitOptions.RemoveEmptyEntries).ToList();

    private static AbyssFixMateOptions ToOptions(JsonElement args)
    {
        var a = args.EnumerateArray().Select(x => x.GetString()!).ToList();
        int l = a.IndexOf("-l");
        return new AbyssFixMateOptions(l >= 0 ? int.Parse(a[l + 1]) : 1, a.Contains("--qname"), a.Contains("--all"), true, true);
    }

    [Test]
    public void AbyssFixMate_MatchesRealAbyssFixmate_AllRuns()
    {
        var rows = OracleData.ReadRows("abyss_fixmate_real_oracle.jsonl").Where(r => r.TryGetProperty("sam", out _)).ToList();
        int runs = 0, pairsOnDifferent = 0, histEntries = 0, errors = 0;
        var bad = new List<string>();
        foreach (var row in rows)
        {
            var sam = row.GetProperty("sam").EnumerateArray().Select(x => x.GetString()!).ToList();
            foreach (var run in row.GetProperty("runs").EnumerateArray())
            {
                var o = ToOptions(run.GetProperty("args"));
                var got = AbyssFixMate(sam, o);
                runs++;
                string tag = $"case {row.GetProperty("case")} {run.GetProperty("args")}";
                var expOut = Lines(run.GetProperty("stdout").GetString());
                string stderr = run.GetProperty("stderr").GetString()!;
                var m = Regex.Match(run.GetProperty("stderr").GetString()!, @"Total\s+(\d+)");
                bool failed = run.GetProperty("rc").GetInt32() != 0;
                if (failed != (got.Error is not null)) { bad.Add($"{tag}: exit status {run.GetProperty("rc")} vs error '{got.Error}'"); continue; }
                if (failed) errors++;
                // with --all the mateless alignments follow in hash order: compare the pairs in order and the mateless ones as a set
                bool same = o.PrintAll
                    ? got.Output.Take(expOut.Count - got.Stats.Mateless).SequenceEqual(expOut.Take(expOut.Count - got.Stats.Mateless))
                        && got.Output.Skip(expOut.Count - got.Stats.Mateless).OrderBy(x => x, StringComparer.Ordinal).SequenceEqual(expOut.Skip(expOut.Count - got.Stats.Mateless).OrderBy(x => x, StringComparer.Ordinal))
                        && got.Output.Count == expOut.Count
                    : got.Output.SequenceEqual(expOut);
                if (!same) bad.Add($"{tag}: stdout differs\n  exp {string.Join(" | ", expOut.Take(6))}\n  got {string.Join(" | ", got.Output.Take(6))}");
                if (!failed || run.GetProperty("hist").ValueKind != JsonValueKind.Null)
                {
                    if (FormatAbyssFixMateHistogram(got.Histogram) != (run.GetProperty("hist").GetString() ?? ""))
                        bad.Add($"{tag}: histogram differs");
                    if (!Lines(run.GetProperty("same").GetString()).SequenceEqual(got.Same)) bad.Add($"{tag}: -s file differs");
                    if (!Lines(run.GetProperty("cov").GetString()).SequenceEqual(got.Coverage)) bad.Add($"{tag}: -c file differs");
                }

                int Stat(string name) { var mm = Regex.Match(stderr, name + @"\s+(\d+)"); return mm.Success ? int.Parse(mm.Groups[1].Value) : 0; }
                var s = got.Stats;
                if (Stat("Mateless") != s.Mateless || Stat("Unaligned") != s.Unaligned || Stat("Singleton") != s.Singleton || Stat("FR") != s.FR
                    || Stat("RF") != s.RF || Stat("FF") != s.FF || Stat("Different") != s.Different || int.Parse(m.Groups[1].Value) != s.Total)
                    bad.Add($"{tag}: counters differ: {s}\n  {stderr}");
                pairsOnDifferent += s.Different;
                histEntries += got.Histogram.Sum(h => h.Value);
            }
        }

        Assert.That(bad, Is.Empty, $"{bad.Count}/{runs} differ:\n" + string.Join("\n", bad.Take(6)));
        Assert.That(runs, Is.GreaterThanOrEqualTo(200));
        Assert.That(pairsOnDifferent, Is.GreaterThan(100));
        Assert.That(histEntries, Is.GreaterThan(500));
        Assert.That(errors, Is.GreaterThan(0));
    }

    [Test]
    public void AbyssFixMate_SoftClippedForwardReverse_PairGivesTheExtrapolatedFragmentSize()
    {
        // q1: forward 50M at 100, reverse 3S47M at 400 on the same contig; real abyss-fixmate: isize 347 (the reverse read's query start is extrapolated 3 bases left).
        var r = AbyssFixMate(new[]
        {
            "@SQ\tSN:c1\tLN:1000", "q1/1\t0\tc1\t100\t30\t50M\t*\t0\t0\tAC\tII", "q1/2\t16\tc1\t400\t40\t3S47M\t*\t0\t0\tAC\tII",
        }, new AbyssFixMateOptions(CollectSame: true));
        Assert.That(FormatAbyssFixMateHistogram(r.Histogram), Is.EqualTo("347\t1\n"));
        Assert.That(r.Same, Is.EqualTo(new[] { "@SQ\tSN:c1\tLN:1000", "*\t99\tc1\t100\t30\t50M\t=\t400\t347\t*\t*", "*\t147\tc1\t400\t40\t3S47M\t=\t100\t-347\t*\t*" }));
        Assert.That(r.Output, Is.EqualTo(new[] { "@SQ\tSN:c1\tLN:1000" }));
        Assert.That(r.Error, Is.Null);
    }

    [Test]
    public void AbyssFixMate_DuplicateReadId_AndAllMateless_AreErrors()
    {
        Assert.Throws<InvalidOperationException>(() => AbyssFixMate(new[] { "q/1\t0\tc\t1\t1\t5M\t*\t0\t0", "q/1\t0\tc\t9\t1\t5M\t*\t0\t0" }));
        Assert.That(AbyssFixMate(new[] { "a/1\t0\tc\t1\t1\t5M\t*\t0\t0", "b/2\t16\tc\t9\t1\t5M\t*\t0\t0" }).Error, Does.Contain("mateless"));
        Assert.Throws<FormatException>(() => AbyssFixMate(new[] { "a/1\t0\tc\t1\t1\t5Q\t*\t0\t0" }));
    }
}
