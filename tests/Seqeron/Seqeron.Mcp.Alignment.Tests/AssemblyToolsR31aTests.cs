using System.IO.Compression;
using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R31a (F2740-F2741): <c>abyss_pe</c> with <c>db</c> and <c>aligner=bowtie</c>; expected values are the SQLite rows and files of the real apt abyss 2.3.7 runs.</summary>
[TestFixture]
public class AssemblyToolsR31aTests
{
    private static List<JsonElement> Rows()
    {
        using var raw = Assembly.GetExecutingAssembly().GetManifestResourceStream("abyss_bowtie_db_real_oracle.jsonl.gz")!;
        using var lines = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var rows = new List<JsonElement>();
        while (lines.ReadLine() is { } line) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static string[] Strings(JsonElement e, string name) => e.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToArray();

    /// <summary>The smallest successful run of one library with no unpaired reads whose parameters the call below passes on.</summary>
    private static JsonElement Row(string mode) => Rows().Where(r => r.GetProperty("kind").GetString() == "pe" && r.GetProperty("mode").GetString() == mode
            && r.GetProperty("exit").GetInt32() == 0 && r.GetProperty("se").GetArrayLength() == 0 && r.GetProperty("libs").GetArrayLength() == 1
            && (!r.GetProperty("libs")[0].TryGetProperty("unchaste", out var u) || u.GetArrayLength() == 0)
            && r.GetProperty("params").EnumerateObject().All(p => p.Name is "k" or "s" or "n" or "S" or "N" or "l" or "graph" or "aligner" or "q"))
        .MinBy(r => r.GetRawText().Length);

    private static AbyssPeResultDto Run(JsonElement row, bool db)
    {
        var p = row.GetProperty("params");
        var library = row.GetProperty("libs")[0];
        int Number(string name, int fallback) => p.TryGetProperty(name, out var v) ? v.GetInt32() : fallback;
        string Text(string name, string fallback) => p.TryGetProperty(name, out var v) ? v.ToString() : fallback;
        return AlignmentTools.AbyssPe(Strings(library, "r1"), Strings(library, "r2"), Number("k", 0), s: Number("s", 1000), n: Number("n", 10), l: Number("l", 40),
            scaffoldS: Text("S", "100-5000"), scaffoldN: Text("N", "15-20"), graph: Text("graph", "dot"), aligner: Text("aligner", "map"), trimQuality: Number("q", 3),
            quality1: library.TryGetProperty("q1", out _) ? Strings(library, "q1") : null, quality2: library.TryGetProperty("q2", out _) ? Strings(library, "q2") : null,
            name: "x", db: db);
    }

    [Test]
    public void AbyssPe_Db_ReturnsTheRowsOfTheRealDatabase()
    {
        var row = Row("default");
        var result = Run(row, db: true);
        var want = row.GetProperty("db");
        Assert.Multiple(() =>
        {
            Assert.That(result.Database!.Select(r => r.Table).Distinct(), Is.EquivalentTo(want.EnumerateObject().Select(t => t.Name)));
            foreach (var table in want.EnumerateObject())
            {
                var got = result.Database!.Where(r => r.Table == table.Name).Select(r => r.Counters).ToList();
                Assert.That(got, Is.EqualTo(table.Value.EnumerateArray().Select(x => x.EnumerateObject().ToDictionary(c => c.Name, c => c.Value.GetInt32()))), table.Name);
            }
        });
        Assert.That(Run(row, db: false).Database, Is.Null);
    }

    [Test]
    public void AbyssPe_AlignerBowtie_ReturnsTheSequencesOfTheRealPipeline()
    {
        var row = Row("bowtie");
        var result = Run(row, db: false);
        var files = row.GetProperty("files");
        Assert.Multiple(() =>
        {
            Assert.That(result.Unitigs, Is.EqualTo(files.GetProperty("x-3.fa").GetString()));
            Assert.That(result.Contigs, Is.EqualTo(files.GetProperty("x-6.fa").GetString()));
            Assert.That(result.Scaffolds, Is.EqualTo(files.GetProperty("x-8.fa").GetString()));
            Assert.That(result.Stats, Is.EqualTo(files.GetProperty("x-stats.tab").GetString()));
        });
        Assert.Throws<InvalidOperationException>(() => Run(row, db: true), "db= with aligner=bowtie fails, as the real pipeline does");
    }
}
