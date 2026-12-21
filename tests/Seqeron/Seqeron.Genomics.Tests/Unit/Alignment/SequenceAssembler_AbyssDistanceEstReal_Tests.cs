// ASSEMBLY-SCAFFOLD-001 R16-WP7 (A23-4) — ABySS 2.3.7 DistanceEst, real-binary parity.
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R16-WP7); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Oracle: tools/review/oracles/B10/abyss_distanceest_real_oracle.py (apt abyss 2.3.7 DistanceEst + abyss-fixmate; bwa 0.7.17 / bowtie2 2.5.2 alignments;
// TestData/Assembly/abyss_distanceest_real_oracle.jsonl.gz). Source: bcgsc/abyss 2.3.7 DistanceEst/DistanceEst.cpp, MLE.cpp, Common/PMF.h, Histogram.h, SAM.h.

using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_AbyssDistanceEstReal_Tests
{
    private static List<JsonElement> Rows() => OracleData.ReadRows("abyss_distanceest_real_oracle.jsonl");

    private static (IReadOnlyList<int> Lengths, List<KeyValuePair<int, int>> Hist, List<AbyssAlignedRead> Reads) Load(JsonElement row)
    {
        var lengths = row.GetProperty("lengths").EnumerateArray().Select(x => x.GetInt32()).ToList();
        var hist = row.GetProperty("histogram").EnumerateArray()
            .Select(h => new KeyValuePair<int, int>(h[0].GetInt32(), h[1].GetInt32())).ToList();
        var reads = row.GetProperty("reads").EnumerateArray().Select(r =>
            new AbyssAlignedRead(r[0].GetInt32(), r[1].GetInt32(), r[2].GetInt32(), r[3].GetInt32(), r[4].GetString()!, r[5].GetInt32(), r[6].GetInt32())).ToList();
        return (lengths, hist, reads);
    }

    private static AbyssDistanceOptions Options(JsonElement o)
    {
        var opt = new AbyssDistanceOptions { Kmer = o.GetProperty("k").GetInt32(), SeedLength = o.GetProperty("s").GetInt32(), MinPairs = o.GetProperty("n").GetInt32() };
        if (o.TryGetProperty("l", out var l)) opt = opt with { MinAlign = l.GetInt32() };
        if (o.TryGetProperty("q", out var q)) opt = opt with { MinMapQuality = q.GetInt32() };
        if (o.TryGetProperty("method", out var m))
            opt = opt with { Method = m.GetString() == "mean" ? AbyssDistanceMethod.Mean : AbyssDistanceMethod.Median };
        if (o.TryGetProperty("orient", out var r)) opt = opt with { ReverseForward = r.GetString() == "rf" };
        if (o.TryGetProperty("mind", out var mi)) opt = opt with { MinDistance = mi.GetInt32(), MaxDistance = o.GetProperty("maxd").GetInt32() };
        return opt;
    }

    [Test]
    public void EstimateAbyssDistances_MatchesRealDistanceEst_Stdout_AllRuns()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(10));
        int runs = 0, nonEmpty = 0;
        var mismatches = new List<string>();
        foreach (var row in rows)
        {
            var (lengths, hist, reads) = Load(row);
            var names = Enumerable.Range(0, lengths.Count).Select(i => i.ToString()).ToList();
            foreach (var run in row.GetProperty("runs").EnumerateArray())
            {
                var opts = Options(run.GetProperty("options"));
                string expected = run.GetProperty("stdout").GetString()!;
                var got = FormatAbyssDistances(EstimateAbyssDistances(lengths, hist, reads, opts), names);
                if (got != expected) mismatches.Add($"case {row.GetProperty("case")} {run.GetProperty("options")}\n  exp {expected.Replace("\n", "|")}\n  got {got.Replace("\n", "|")}");
                runs++;
                if (expected.Length > 0) nonEmpty++;
            }
        }
        Assert.That(mismatches, Is.Empty, string.Join("\n", mismatches));
        Assert.That(runs, Is.GreaterThanOrEqualTo(80));
        Assert.That(nonEmpty, Is.GreaterThanOrEqualTo(70));
    }

    private static string Rc(string s)
    {
        const string from = "ACGTRYMKBDHVNWS", to = "TGCAYRKMVHDBNWS";
        return new string(s.Reverse().Select(c => to[from.IndexOf(c)]).ToArray());
    }

    private static string Canonical(string s) { string r = Rc(s); return string.CompareOrdinal(s, r) <= 0 ? s : r; }

    /// <summary>
    /// The abyss-pe tail DistanceEst → abyss-scaffold → MergeContigs against the port DistanceEst → links → Scaffold on the cases in which the
    /// layout is a plain chain: <c>.dist</c> edges become links (neighbour strand flipped by the seed strand; one link per mirror pair), the
    /// path gap is <c>max(d, --min-gap)</c> (abyss-scaffold's clamp) and the port's merge reproduces the merged scaffolds bit for bit.
    /// </summary>
    [Test]
    public void DistanceEstToScaffold_ChainLayouts_MatchRealAbyssScaffoldAndMergeContigs()
    {
        int checkedScaffolds = 0, variants = 0;
        foreach (var row in Rows())
        {
            var (lengths, hist, reads) = Load(row);
            var contigs = row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();
            var pipe = row.GetProperty("pipeline");
            int k = pipe.GetProperty("k").GetInt32();
            var opts = new AbyssDistanceOptions { Kmer = k, SeedLength = pipe.GetProperty("s").GetInt32(), MinPairs = pipe.GetProperty("n").GetInt32() };
            var records = EstimateAbyssDistances(lengths, hist, reads, opts);
            foreach (var real in row.GetProperty("scaffolds").EnumerateArray())
            {
                if (real.GetProperty("merged").ValueKind == JsonValueKind.Null) continue;
                int minGap = real.GetProperty("min_gap").GetInt32();
                var links = new List<ScaffoldLink>();
                var seen = new HashSet<(int, int)>();
                foreach (var r in records)
                    for (int s0 = 0; s0 < 2; s0++)
                        foreach (var e in s0 == 0 ? r.ForwardStrand : r.ReverseStrand)
                        {
                            int a = r.Contig * 2 + s0, b = e.Contig * 2 + ((e.Reverse ? 1 : 0) ^ s0);
                            // canonical representative of the mirror pair (u -> v) == (v^1 -> u^1)
                            int ma = b ^ 1, mb = a ^ 1;
                            var key = ((long)a << 20) + b <= ((long)ma << 20) + mb ? (a, b) : (ma, mb);
                            if (!seen.Add(key)) continue;
                            links.Add(new ScaffoldLink(key.Item1 / 2, key.Item2 / 2, Math.Max(e.Distance, minGap), (key.Item1 & 1) == 1, (key.Item2 & 1) == 1, e.Pairs, 0));
                        }
                // abyss-scaffold names the path in its own direction, the mask of an overlap sits at the second contig of the path: the layout (order,
                // orientation, gaps, merged overlaps) is compared case-insensitively and strand-independently, the masks are locked by the MergeContigs test.
                var got = Scaffold(contigs, links, unknownGapLength: 1, abyssKmer: k).Select(x => Canonical(x.ToUpperInvariant())).OrderBy(x => x, StringComparer.Ordinal).ToList();
                var exp = real.GetProperty("merged").EnumerateArray().Select(m => Canonical(m[1].GetString()!.ToUpperInvariant())).OrderBy(x => x, StringComparer.Ordinal).ToList();
                if (!got.SequenceEqual(exp))
                {
                    int idx = 0;
                    while (idx < got.Count && idx < exp.Count && got[idx] == exp[idx]) idx++;
                    string g = idx < got.Count ? got[idx] : "", e = idx < exp.Count ? exp[idx] : "";
                    int at = 0;
                    while (at < g.Length && at < e.Length && g[at] == e[at]) at++;
                    int from = Math.Max(0, at - 30);
                    Assert.Fail($"case {row.GetProperty("case")} min-gap {minGap}: {real.GetProperty("path").GetString()} scaffolds {got.Count}/{exp.Count} lengths {g.Length}/{e.Length} first difference at {at}: got ...{g.Substring(from, Math.Min(80, g.Length - from))} exp ...{e.Substring(from, Math.Min(80, e.Length - from))}");
                }
                variants++;
                checkedScaffolds += exp.Count;
            }
        }
        Assert.That(variants, Is.GreaterThanOrEqualTo(10));
        Assert.That(checkedScaffolds, Is.GreaterThanOrEqualTo(20));
    }

    [Test]
    public void EstimateAbyssDistances_AlignmentOrderDoesNotMatter()
    {
        var row = Rows()[2];
        var (lengths, hist, reads) = Load(row);
        var opts = Options(row.GetProperty("runs")[0].GetProperty("options"));
        var shuffled = reads.OrderBy(r => (r.Position * 31 + r.InsertSize) % 977).ToList();
        Assert.That(FormatAbyssDistances(EstimateAbyssDistances(lengths, hist, shuffled, opts), lengths.Select((_, i) => i.ToString()).ToList()),
            Is.EqualTo(row.GetProperty("runs")[0].GetProperty("stdout").GetString()));
    }

    [Test]
    public void EstimateAbyssDistances_InvalidArguments_Throw()
    {
        var o = new AbyssDistanceOptions { Kmer = 21, SeedLength = 42, MinPairs = 1 };
        var reads = new List<AbyssAlignedRead>();
        var hist = new List<KeyValuePair<int, int>> { new(300, 5), new(301, 5) };
        Assert.Throws<ArgumentNullException>(() => EstimateAbyssDistances(null!, hist, reads, o));
        Assert.Throws<ArgumentException>(() => EstimateAbyssDistances(new[] { 100, 100 }, new List<KeyValuePair<int, int>>(), reads, o));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateAbyssDistances(new[] { 100, 100 }, hist, reads, o with { MinPairs = 0 }));
        Assert.Throws<ArgumentException>(() => EstimateAbyssDistances(new[] { 100, 100 }, hist, reads, o with { MinDistance = 400, MaxDistance = 300 }));
        Assert.That(EstimateAbyssDistances(new[] { 1000 }, hist, reads, o), Is.Empty, "a single contig has no spanning pairs");
    }

    [Test]
    public void ParseAbyssHistogram_ReadsSizeCountLines()
    {
        var h = ParseAbyssHistogram("289\t1\n293\t4\n");
        Assert.That(h, Is.EqualTo(new[] { new KeyValuePair<int, int>(289, 1), new KeyValuePair<int, int>(293, 4) }));
        Assert.Throws<FormatException>(() => ParseAbyssHistogram("289\n"));
    }
}
