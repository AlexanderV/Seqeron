// ASSEMBLY-SCAFFOLD-001 R19f (F1780-F1788) — SSPACE-Basic 2.1.1 real-binary parity beyond single-library chains: contig extension (-x 1; -m -o -r -t -g), several libraries,
// bowtie -v mismatches (-g), repeat contigs on a branching graph (-k -a), reads mapped to the edges of long contigs only, the .summaryfile.txt read-pair statistics.
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R19f); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Oracle: tools/review/oracles/B10/sspace_features_real_oracle.py (apt sspace 2.1.1+dfsg-7 with apt bowtie 1.3.1; TestData/Assembly/sspace_{ext,gap,multi,repeat,edge}_real_oracle.jsonl.gz).

using System.Globalization;
using System.Text.Json;
using System.Text.RegularExpressions;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SspaceFeatures_Tests
{
    private static string Rc(string s)
    {
        const string from = "ACGTNacgtn", to = "TGCANtgcan";
        return new string(s.Reverse().Select(c => to[from.IndexOf(c)]).ToArray());
    }

    private static string Canonical(string s) { string r = Rc(s); return string.CompareOrdinal(s, r) <= 0 ? s : r; }

    private sealed record Lib(string Name, List<(string, string)> Pairs, double Insert, double Error, LibraryOrientation Orientation);

    private sealed record Case(string Genome, List<string> Contigs, List<Lib> Libs, JsonElement Row);

    private static Case Load(JsonElement row)
    {
        string g = row.GetProperty("genome").GetString()!;
        var contigs = row.GetProperty("contigs").EnumerateArray()
            .Select(c => { string s = g[c[0].GetInt32()..c[1].GetInt32()]; return c[2].GetInt32() == 1 ? Rc(s) : s; }).ToList();
        var libs = new List<Lib>();
        foreach (var l in row.GetProperty("libs").EnumerateArray())
        {
            int rl = l.GetProperty("readLength").GetInt32();
            var orientation = Enum.Parse<LibraryOrientation>(l.GetProperty("orientation").GetString()!);
            var pairs = new List<char[][]>();
            foreach (var p in l.GetProperty("pairs").EnumerateArray())
            {
                string frag = g.Substring(p[0].GetInt32(), p[1].GetInt32());
                string a, b;
                if (orientation == LibraryOrientation.RF) { a = Rc(frag[..rl]); b = frag[^rl..]; }
                else { a = frag[..rl]; b = Rc(frag)[..rl]; }
                pairs.Add(p[2].GetInt32() == 1 ? new[] { b.ToCharArray(), a.ToCharArray() } : new[] { a.ToCharArray(), b.ToCharArray() });
            }

            foreach (var e in l.GetProperty("edits").EnumerateArray())
                pairs[e[0].GetInt32()][e[1].GetInt32()][e[2].GetInt32()] = e[3].GetString()![0];
            libs.Add(new Lib(l.GetProperty("name").GetString()!, pairs.Select(p => (new string(p[0]), new string(p[1]))).ToList(),
                l.GetProperty("insert").GetDouble(), l.GetProperty("error").GetDouble(), orientation));
        }

        return new Case(g, contigs, libs, row);
    }

    private static List<(string, string)> Fasta(JsonElement e) => e.EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();

    private static double Num(JsonElement o, string name, double fallback) => o.TryGetProperty(name, out var v) ? v.GetDouble() : fallback;

    private static SspaceOptions ToOptions(JsonElement o) => new(
        Extend: o.GetProperty("x").GetInt32() == 1,
        Extension: new SspaceExtensionOptions((int)Num(o, "m", 32), (int)Num(o, "o", 20), Num(o, "r", 0.9), (int)Num(o, "t", 0), (int)Num(o, "g", 0)),
        MaxMismatches: (int)Num(o, "g", 0), MinContigLength: (int)Num(o, "z", 0), MinLinks: (int)Num(o, "k", 5), MaxLinkRatio: Num(o, "a", 0.7), MinContigOverlap: (int)Num(o, "n", 15));

    private static List<SspaceLibrary> ToLibraries(Case c) => c.Libs.Select(l => new SspaceLibrary(l.Name, l.Pairs, l.Insert, l.Error, l.Orientation)).ToList();

    private sealed record Stats(int Found, int Aligned, int Used, int OkTig, int IzTig, int IllTig, int OkPairs, int BadPairs, int N, double Mean, double Median);

    private static List<Stats> ParseStats(string summary)
    {
        var res = new List<Stats>();
        int aligned = 0, found = 0, used = 0;
        var lines = summary.Split('\n');
        for (int i = 0; i < lines.Length; i++)
        {
            string l = lines[i];
            var m = Regex.Match(l, @"Number of single reads found on contigs = (\d+)");
            if (m.Success) aligned = int.Parse(m.Groups[1].Value);
            m = Regex.Match(l, @"pairs used for pairing contigs / total pairs = (\d+) / (\d+)");
            if (m.Success) { used = int.Parse(m.Groups[1].Value); found = int.Parse(m.Groups[2].Value); }
            if (l.StartsWith("READ PAIRS STATS:", StringComparison.Ordinal))
            {
                int Take(int k, string pattern) => int.Parse(Regex.Match(lines[i + k], pattern).Groups[1].Value, CultureInfo.InvariantCulture);
                double TakeD(int k, string pattern) => double.Parse(Regex.Match(lines[i + k], pattern).Groups[1].Value, CultureInfo.InvariantCulture);
                int okTig = Take(2, @": (\d+)\s*$"), iz = Take(3, @": (\d+)\s*$"), ill = Take(4, @": (\d+)\s*$");
                int okP = Take(6, @": (\d+)\s*$"), bad = Take(7, @": (\d+)\s*$");
                int n = Take(12, @"based on (\d+) pairs");
                res.Add(new Stats(found, aligned, used, okTig, iz, ill, okP, bad, n, TakeD(13, @"= ([\d.]+)"), TakeD(14, @"= ([\d.]+)")));
            }
        }

        return res;
    }

    private static string Describe(JsonElement row, JsonElement o) => $"case {row.GetProperty("case")} {o}";

    // ---- contig extension --------------------------------------------------------------------------------------------------------------------------------------

    [Test]
    public void ExtendContigsSspace_MatchesRealExtendedContigs()
    {
        int runs = 0, extendedTotal = 0;
        var bad = new List<string>();
        foreach (string corpus in new[] { "sspace_ext_real_oracle.jsonl", "sspace_gap_real_oracle.jsonl" })
            foreach (var row in OracleData.ReadRows(corpus))
            {
                var c = Load(row);
                var names = c.Contigs.Select((_, i) => $"contig{i}").ToList();
                foreach (var run in row.GetProperty("runs").EnumerateArray())
                {
                    var o = run.GetProperty("options");
                    if (o.GetProperty("x").GetInt32() != 1) continue;
                    var opt = ToOptions(o);
                    var got = ExtendContigsSspace(c.Contigs, new[] { (IReadOnlyList<(string, string)>)c.Libs[0].Pairs }, opt.Extension, null, names);
                    var exp = Fasta(run.GetProperty("extended"));
                    runs++;
                    extendedTotal += got.ContigsExtended;
                    var gotList = got.Contigs.Select(x => (x.Header, x.Sequence)).ToList();
                    if (!gotList.SequenceEqual(exp)) bad.Add($"{Describe(row, o)}: got {string.Join(',', gotList.Select(x => x.Sequence.Length))} exp {string.Join(',', exp.Select(x => x.Item2.Length))}");
                    string summary = run.GetProperty("summary").GetString()!;
                    Assert.That(int.Parse(Regex.Match(summary, @"unmapped reads used for contig extension = (\d+)").Groups[1].Value), Is.EqualTo(got.UnmappedReads), Describe(row, o));
                    Assert.That(int.Parse(Regex.Match(summary, @"Number of contigs extended = (\d+)").Groups[1].Value), Is.EqualTo(got.ContigsExtended), Describe(row, o));
                }
            }

        Assert.That(bad, Is.Empty, $"{bad.Count}/{runs} differ:\n" + string.Join("\n", bad.Take(8)));
        Assert.That(runs, Is.GreaterThanOrEqualTo(150));
        Assert.That(extendedTotal, Is.GreaterThan(100));
    }

    // ---- whole pipeline ----------------------------------------------------------------------------------------------------------------------------------------

    private static (int Runs, List<string> Bad) RunPipeline(string corpus, Func<JsonElement, bool>? skip = null)
    {
        int runs = 0;
        var bad = new List<string>();
        foreach (var row in OracleData.ReadRows(corpus))
        {
            var c = Load(row);
            var libs = ToLibraries(c);
            foreach (var run in row.GetProperty("runs").EnumerateArray())
            {
                var o = run.GetProperty("options");
                if (skip is not null && skip(o)) continue;
                var res = RunSspace(c.Contigs.Select(x => x).ToList(), libs, ToOptions(o));
                var gotSc = res.Scaffolds.Select(Canonical).OrderBy(x => x, StringComparer.Ordinal).ToList();
                var expSc = Fasta(run.GetProperty("scaffolds")).Select(x => Canonical(x.Item2)).OrderBy(x => x, StringComparer.Ordinal).ToList();
                runs++;
                if (!gotSc.SequenceEqual(expSc))
                {
                    bad.Add($"{Describe(row, o)}: scaffolds got {gotSc.Count} [{string.Join(',', gotSc.Select(x => x.Length))}] exp {expSc.Count} [{string.Join(',', expSc.Select(x => x.Length))}]");
                    continue;
                }

                var expStats = ParseStats(run.GetProperty("summary").GetString()!);
                if (expStats.Count != res.Libraries.Count) { bad.Add($"{Describe(row, o)}: {res.Libraries.Count} libraries, summary has {expStats.Count}"); continue; }
                for (int i = 0; i < expStats.Count; i++)
                {
                    var s = res.Libraries[i].Statistics;
                    var got = new Stats(res.Libraries[i].PairsFound, res.Libraries[i].ReadsAligned, s.PairsUsed, s.SatisfiedWithinContigs, s.UnsatisfiedDistanceWithinContigs,
                        s.IllogicalWithinContigs, s.SatisfiedAcrossContigs, s.UnsatisfiedAcrossContigs, s.InsertSizePairs, s.MeanInsertSize, s.MedianInsertSize);
                    if (got != expStats[i]) bad.Add($"{Describe(row, o)} lib {i}: stats got {got}\n  exp {expStats[i]}");
                }
            }
        }

        return (runs, bad);
    }

    [Test]
    public void RunSspace_Extension_MatchesRealFinalScaffolds_AndStatistics()
    {
        var (runs, bad) = RunPipeline("sspace_ext_real_oracle.jsonl");
        Assert.That(bad, Is.Empty, $"{bad.Count}/{runs} differ:\n" + string.Join("\n", bad.Take(8)));
        Assert.That(runs, Is.GreaterThanOrEqualTo(80));
    }

    [Test]
    public void RunSspace_BowtieMismatches_MatchesRealFinalScaffolds_AndStatistics()
    {
        var (runs, bad) = RunPipeline("sspace_gap_real_oracle.jsonl");
        Assert.That(bad, Is.Empty, $"{bad.Count}/{runs} differ:\n" + string.Join("\n", bad.Take(8)));
        Assert.That(runs, Is.GreaterThanOrEqualTo(80));
    }

    [Test]
    public void RunSspace_SeveralLibraries_MatchesRealFinalScaffolds_AndStatistics()
    {
        var (runs, bad) = RunPipeline("sspace_multi_real_oracle.jsonl");
        Assert.That(bad, Is.Empty, $"{bad.Count}/{runs} differ:\n" + string.Join("\n", bad.Take(8)));
        Assert.That(runs, Is.GreaterThanOrEqualTo(80));
    }

    [Test]
    public void RunSspace_RepeatContigOnBranchingGraph_MatchesRealFinalScaffolds_AndStatistics()
    {
        var (runs, bad) = RunPipeline("sspace_repeat_real_oracle.jsonl");
        Assert.That(bad, Is.Empty, $"{bad.Count}/{runs} differ:\n" + string.Join("\n", bad.Take(8)));
        Assert.That(runs, Is.GreaterThanOrEqualTo(80));
    }

    [Test]
    public void RunSspace_LongContigsMappedAtTheirEdgesOnly_MatchesRealFinalScaffolds_AndStatistics()
    {
        var (runs, bad) = RunPipeline("sspace_edge_real_oracle.jsonl");
        Assert.That(bad, Is.Empty, $"{bad.Count}/{runs} differ:\n" + string.Join("\n", bad.Take(8)));
        Assert.That(runs, Is.GreaterThanOrEqualTo(80));
    }
}
