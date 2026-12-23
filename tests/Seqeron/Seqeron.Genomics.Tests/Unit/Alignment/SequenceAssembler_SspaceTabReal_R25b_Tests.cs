// ASSEMBLY-SCAFFOLD-001 (B10 R25b, F2350-F2353): SSPACE TAB libraries (several, mixed with read libraries), the .final.evidence text, the -p dot graph and -T
// against the REAL sspace 2.1.1 (apt sspace 2.1.1+dfsg-7, bowtie 1.3.1).
// Oracle: tools/review/oracles/B10/sspace_tab_real_oracle.py; frozen corpus TestData/Assembly/sspace_tab_real_oracle.jsonl.gz (150 runs).

using System.Text.Json;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SspaceTabReal_R25b_Tests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    private static List<SspaceLibrary> Libraries(JsonElement row)
    {
        string genome = row.GetProperty("genome").GetString()!;
        var libs = new List<SspaceLibrary>();
        foreach (var l in row.GetProperty("libs").EnumerateArray())
        {
            var pairs = new List<(string, string)>();
            IReadOnlyList<SspaceTabRecord>? tab = null;
            if (l.TryGetProperty("tab", out var text))
                tab = SequenceAssembler.ParseSspaceTabFile(text.GetString()!);
            else
                foreach (var p in l.GetProperty("pairs").EnumerateArray())
                {
                    string frag = genome.Substring(p[0].GetInt32(), p[1].GetInt32());
                    int rl = Math.Min(l.GetProperty("readLength").GetInt32(), frag.Length);
                    string x = frag[..rl], y = Rc(frag)[..rl];
                    pairs.Add(p[2].GetInt32() == 1 ? (y, x) : (x, y));
                }

            libs.Add(new SspaceLibrary(l.GetProperty("name").GetString()!, pairs, l.GetProperty("insert").GetDouble(), l.GetProperty("error").GetDouble(),
                Enum.Parse<SequenceAssembler.LibraryOrientation>(l.GetProperty("orientation").GetString()!)) { TabRecords = tab });
        }

        return libs;
    }

    private static string? Difference(JsonElement row, JsonElement run)
    {
        var records = row.GetProperty("contigs").EnumerateArray().Select(c => (Name: c[0].GetString()!.Split(' ')[0], Sequence: c[1].GetString()!)).ToList();
        var o = run.GetProperty("options");
        int Int(string name, int fallback) => o.TryGetProperty(name, out var v) ? v.GetInt32() : fallback;
        var options = new SspaceOptions(
            Extend: Int("x", 0) == 1,
            Extension: Int("x", 0) == 1 ? new SspaceExtensionOptions(Int("m", 32), Int("o", 20), o.GetProperty("r").GetDouble(), Int("t", 0)) : null,
            MinLinks: Int("k", 5), MaxLinkRatio: o.GetProperty("a").GetDouble(), MinContigOverlap: Int("n", 15))
        { ContigNames = records.Select(r => r.Name).ToList() };

        var result = SequenceAssembler.RunSspace(records.Select(r => r.Sequence).ToList(), Libraries(row), options);

        var expected = run.GetProperty("scaffolds").EnumerateArray().Select(s => s[1].GetString()!).ToList();
        if (!expected.SequenceEqual(result.Scaffolds, StringComparer.Ordinal))
            return $"scaffolds {string.Join(",", expected.Select(s => s.Length))} / {string.Join(",", result.Scaffolds.Select(s => s.Length))}\nreal evidence:\n{run.GetProperty("evidence").GetString()}\nport:\n{result.Evidence}";
        if (run.GetProperty("evidence").GetString() != result.Evidence)
            return $"evidence:\nreal:\n{run.GetProperty("evidence").GetString()}\nport:\n{result.Evidence}";
        if (run.GetProperty("dot").ValueKind == JsonValueKind.String && run.GetProperty("dot").GetString() != SequenceAssembler.SspaceDotGraph(result))
            return $"dot:\nreal:\n{run.GetProperty("dot").GetString()}\nport:\n{SequenceAssembler.SspaceDotGraph(result)}";
        var stats = run.GetProperty("stats").EnumerateArray().ToList();
        if (stats.Count != result.Libraries.Count)
            return "library count";
        for (int i = 0; i < stats.Count; i++)
        {
            var s = result.Libraries[i].Statistics;
            var port = new[] { s.PairsUsed, s.SatisfiedWithinContigs, s.UnsatisfiedDistanceWithinContigs, s.IllogicalWithinContigs, s.SatisfiedAcrossContigs, s.UnsatisfiedAcrossContigs, s.InsertSizePairs, (int)s.MeanInsertSize, (int)s.MedianInsertSize };
            var real = new[] { "pairs", "okContig", "izIssues", "illogical", "okPairs", "problemPairs", "insertPairs", "mean", "median" }.Select(k => stats[i].GetProperty(k).GetInt32()).ToArray();
            if (!port.SequenceEqual(real))
                return $"statistics of library {i}: real {string.Join(" ", real)}, port {string.Join(" ", port)}";
        }

        return null;
    }

    [Test]
    public void RunSspace_TabLibraries_EqualRealSspace()
    {
        var failures = new List<string>();
        int runs = 0;
        foreach (var row in OracleData.ReadRows("sspace_tab_real_oracle.jsonl"))
        {
            int i = 0;
            foreach (var run in row.GetProperty("runs").EnumerateArray())
            {
                runs++;
                string? diff;
                try { diff = Difference(row, run); }
                catch (Exception ex) { diff = ex.ToString(); }
                if (diff is not null)
                    failures.Add($"case {row.GetProperty("case").GetInt32()} run {i} {run.GetProperty("options").GetRawText()}: {diff}");
                i++;
            }
        }

        Assert.Multiple(() =>
        {
            Assert.That(runs, Is.EqualTo(150));
            Assert.That(failures, Is.Empty, $"{failures.Count} runs differ:\n" + string.Join("\n\n", failures.Take(3)));
        });
    }

    [Test]
    public void ParseSspaceTabFile_ReadsSixTabColumns_AndRejectsShortLines()
    {
        var records = SequenceAssembler.ParseSspaceTabFile("c1\t10\t60\tc2\t900\t850\n");

        Assert.Multiple(() =>
        {
            Assert.That(records, Is.EqualTo(new[] { new SspaceTabRecord("c1", 10, 60, "c2", 900, 850) }));
            Assert.That(() => SequenceAssembler.ParseSspaceTabFile("c1\t10\t60\n"), NUnit.Framework.Throws.TypeOf<FormatException>());
        });
    }

    [Test]
    public void RunSspace_TabLibrary_RefusesZFilterAndUnknownContig()
    {
        var contigs = new[] { new string('A', 100), new string('C', 100) };
        var lib = new SspaceLibrary("lib", Array.Empty<(string, string)>(), 300, 0.25) { TabRecords = new[] { new SspaceTabRecord("contig0", 1, 50, "missing", 50, 1) } };

        Assert.Multiple(() =>
        {
            Assert.That(() => SequenceAssembler.RunSspace(contigs, new[] { lib }), NUnit.Framework.Throws.TypeOf<ArgumentException>().With.Message.Contains("missing"));
            Assert.That(() => SequenceAssembler.RunSspace(contigs, new[] { lib }, new SspaceOptions(MinContigLength: 10)), NUnit.Framework.Throws.TypeOf<ArgumentException>());
        });
    }
}
