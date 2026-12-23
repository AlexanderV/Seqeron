// ASSEMBLY-SCAFFOLD-001 R25a: ABySS 2.3.7 AdjList, MergeContigs, abyss-map, Overlap, SimpleGraph, the graph formats and the composed abyss-pe pipeline against the real binaries.

using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
[Category("ASSEMBLY-SCAFFOLD-001")]
public class SequenceAssembler_AbyssPeReal_Tests
{
    private static readonly Lazy<List<JsonElement>> Tools = new(() => OracleData.ReadRows("abyss_tools_r25a_real_oracle.jsonl"));
    private static readonly Lazy<List<JsonElement>> Pipelines = new(() => OracleData.ReadRows("abyss_pe_real_oracle.jsonl"));

    private static string? Text(JsonElement r, string name) => r.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.String ? v.GetString() : null;

    private static int? Number(JsonElement r, string name) => r.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.Number ? v.GetInt32() : null;

    private static bool Flag(JsonElement r, string name) => r.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.True;

    private static AbyssGraphFormat Format(string? name, AbyssGraphFormat fallback = AbyssGraphFormat.Adj) => name switch
    {
        null => fallback,
        "adj" => AbyssGraphFormat.Adj,
        "dot" => AbyssGraphFormat.Dot,
        "dot-meancov" => AbyssGraphFormat.DotMeanCov,
        "gfa1" => AbyssGraphFormat.Gfa1,
        "gfa2" => AbyssGraphFormat.Gfa2,
        "asqg" => AbyssGraphFormat.Asqg,
        "sam" => AbyssGraphFormat.Sam,
        _ => throw new ArgumentException(name),
    };

    private static string Paths(IEnumerable<(string Id, string Path)> paths) => string.Concat(paths.Select(p => p.Id + "\t" + p.Path + "\n"));

    /// <summary>Runs every row of one tool: equal outputs, and an exception exactly where the binary aborts.</summary>
    private static void CheckTool(string kind, int minimum, Func<JsonElement, IEnumerable<(string What, string Got, string? Want)>> run)
    {
        var rows = Tools.Value.Where(r => r.GetProperty("kind").GetString() == kind).ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(minimum));
        var failures = new List<string>();
        foreach (var r in rows)
        {
            bool aborted = r.GetProperty("exit").GetInt32() != 0;
            try
            {
                var outputs = run(r).ToList();
                if (aborted) failures.Add("no exception: " + Text(r, "cmd"));
                else failures.AddRange(outputs.Where(o => o.Got != o.Want).Select(o => o.What + " differs: " + Text(r, "cmd")));
            }
            catch (Exception e) when (e is ArgumentException or InvalidOperationException)
            {
                if (!aborted) failures.Add(e.Message + ": " + Text(r, "cmd"));
            }
        }

        Assert.That(failures, Is.Empty);
    }

    [Test]
    public void AbyssAdjList_MatchesRealAdjList() => CheckTool("adjlist", 200, r =>
        [("graph", AbyssAdjList(Text(r, "fasta")!, new AbyssAdjListOptions(Number(r, "k")!.Value, Number(r, "m") ?? 50, Flag(r, "ss"), Format(Text(r, "format")), Text(r, "cmd")!)), Text(r, "out"))]);

    [Test]
    public void ConvertAbyssGraph_MatchesRealAbyssTodot_AllInputAndOutputFormats() => CheckTool("todot", 200, r =>
        [("graph", ConvertAbyssGraph(Text(r, "graph")!, Number(r, "k")!.Value, Format(Text(r, "format")), "abyss-todot", Text(r, "cmd")!), Text(r, "out"))]);

    [Test]
    public void AbyssMergeContigs_MatchesRealMergeContigs() => CheckTool("mergecontigs", 200, r =>
    {
        var res = AbyssMergeContigs(Text(r, "fasta")!, Text(r, "graph"), Text(r, "paths")!,
            new AbyssMergeContigsOptions(Number(r, "k")!.Value, Flag(r, "merged"), Flag(r, "writeGraph"), Format(Text(r, "format"), AbyssGraphFormat.Dot), Text(r, "cmd")!));
        var outputs = new List<(string, string, string?)> { ("fasta", res.Fasta, Text(r, "out")) };
        if (Flag(r, "writeGraph")) outputs.Add(("graph", res.Graph, Text(r, "outGraph")));
        return outputs;
    });

    [Test]
    public void AbyssMap_MatchesRealAbyssMap() => CheckTool("map", 150, r =>
    {
        var reads = r.GetProperty("reads").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();
        var sam = AbyssMap(reads, Text(r, "target")!, new AbyssMapOptions(Number(r, "l") ?? 1, Flag(r, "ss"), Text(r, "cmd")!));
        return [("sam", string.Concat(sam.Select(x => x + "\n")), Text(r, "out"))];
    });

    [Test]
    public void AbyssOverlap_MatchesRealOverlap() => CheckTool("overlap", 200, r =>
    {
        var res = AbyssOverlap(Text(r, "fasta")!, Text(r, "graph")!, Text(r, "estimates")!,
            new AbyssOverlapOptions(Number(r, "k")!.Value, Number(r, "m") ?? 5, !Flag(r, "noScaffold"), !Flag(r, "noMask"), Flag(r, "ss"), Format(Text(r, "format")), Text(r, "cmd")!));
        return [("fasta", res.Fasta, Text(r, "out")), ("graph", res.Graph, Text(r, "outGraph")), ("stdout", res.Stdout, Text(r, "stdout"))];
    });

    [Test]
    public void AbyssSimpleGraph_MatchesRealSimpleGraph() => CheckTool("simplegraph", 200, r =>
    {
        var res = AbyssSimpleGraph(Text(r, "graph")!, Text(r, "estimates")!,
            new AbyssSimpleGraphOptions(Number(r, "k")!.Value, Number(r, "n") ?? 0, Number(r, "s") ?? 0, Number(r, "d") ?? 6, !Flag(r, "noScaffold"), Flag(r, "extend")));
        return [("paths", Paths(res.Paths), Text(r, "out")), ("stdout", res.Stdout, Text(r, "stdout"))];
    });

    [Test]
    public void AbyssScaffold_GfaAsqgSamFastaAndDotGraphInputs_MatchRealAbyssScaffold() => CheckTool("scaffold", 150, r =>
    {
        var res = AbyssScaffold([Text(r, "graph")!, Text(r, "estimates")!],
            new AbyssScaffoldOptions(Number(r, "k")!.Value, MinPairs: Number(r, "n")!.Value, SeedLength: Number(r, "s")!.Value, WriteGraph: true));
        return [("paths", Paths(res.Paths), Text(r, "out")), ("graph", res.GraphDot, Text(r, "outGraph"))];
    });

    private static AbyssPeOptions Options(JsonElement p)
    {
        var assembly = new AbyssAssemblyOptions(Number(p, "e"), Number(p, "E"), Number(p, "t"), Number(p, "c"), Number(p, "kc") ?? 0);
        var o = new AbyssPeOptions(Number(p, "k")!.Value)
        {
            Name = "x",
            Library = "pe1",
            Graph = Format(Text(p, "graph"), AbyssGraphFormat.Dot),
            A = Number(p, "a"),
            B = Number(p, "b"),
            M = Number(p, "m"),
            GenomeSize = Number(p, "G") ?? 0,
            StrandSpecific = Number(p, "ss") == 1,
            Assembly = assembly,
        };
        if (Number(p, "s") is { } s) o = o with { S = s };
        if (Number(p, "n") is { } n) o = o with { N = n };
        if (Number(p, "l") is { } l) o = o with { L = l };
        if (Number(p, "d") is { } d) o = o with { D = d };
        if (p.TryGetProperty("p", out var identity)) o = o with { P = identity.GetDouble() };
        if (Text(p, "S") is { } seed) o = o with { ScaffoldS = seed };
        if (Text(p, "N") is { } pairs) o = o with { ScaffoldN = pairs };
        return o;
    }

    [Test]
    public void AbyssPe_EveryOutputFileEqualsRealAbyssPe()
    {
        var rows = Pipelines.Value;
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(60));
        Assert.That(rows.Count(r => r.GetProperty("exit").GetInt32() == 0), Is.GreaterThanOrEqualTo(60));
        var failures = new List<string>();
        foreach (var r in rows)
        {
            int id = r.GetProperty("seed").GetInt32();
            bool aborted = r.GetProperty("exit").GetInt32() != 0;
            var p1 = r.GetProperty("p1").EnumerateArray().Select(x => x.GetString()!).ToList();
            var p2 = r.GetProperty("p2").EnumerateArray().Select(x => x.GetString()!).ToList();
            var single = r.TryGetProperty("se", out var se) ? se.EnumerateArray().Select(x => x.GetString()!).ToList() : null;
            try
            {
                var result = AbyssPe(p1.Zip(p2).ToList(), Options(r.GetProperty("params")), single);
                if (aborted)
                {
                    failures.Add($"{id}: abyss-pe failed, no exception");
                    continue;
                }

                foreach (var file in r.GetProperty("files").EnumerateObject().Where(f => !f.Name.EndsWith(".md", StringComparison.Ordinal)))
                    if (!result.Files.TryGetValue(file.Name, out var got) || got != file.Value.GetString())
                        failures.Add($"{id}: {file.Name}");
            }
            catch (Exception e) when (e is ArgumentException or InvalidOperationException)
            {
                if (!aborted) failures.Add($"{id}: {e.Message}");
            }
        }

        Assert.That(failures, Is.Empty);
    }

    [Test]
    public void AssembleAbyss_BinaryContigOrder_IsTheAbyssOutputOrder()
    {
        var row = Pipelines.Value.First(r => r.GetProperty("exit").GetInt32() == 0 && !r.GetProperty("params").TryGetProperty("ss", out _)
                                             && !r.GetProperty("params").TryGetProperty("b", out _) && (!r.TryGetProperty("se", out var unpaired) || unpaired.GetArrayLength() == 0)
                                             && !new[] { "e", "E", "t", "c", "kc" }.Any(k => r.GetProperty("params").TryGetProperty(k, out _)));
        var reads = row.GetProperty("p1").EnumerateArray().Concat(row.GetProperty("p2").EnumerateArray()).Select(x => x.GetString()!).ToList();
        int k = row.GetProperty("params").GetProperty("k").GetInt32();
        var binary = AssembleAbyss(reads, k, new AbyssAssemblyOptions(BinaryContigOrder: true));
        var sorted = AssembleAbyss(reads, k);
        string fasta = string.Concat(binary.Contigs.Select((c, i) => $">{i} {c.Sequence.Length} {c.KmerCoverage}\n{c.Sequence}\n"));
        Assert.That(fasta, Is.EqualTo(row.GetProperty("files").GetProperty("x-1.fa").GetString()));
        Assert.That(sorted.Contigs, Is.EqualTo(binary.Contigs.OrderBy(c => c.Sequence, StringComparer.Ordinal).ToList()), "default order: by sequence");
    }

    [Test]
    public void AbyssPe_Arguments_AreValidated()
    {
        var pair = new List<(string, string)> { (new string('A', 60), new string('C', 60)) };
        Assert.That(() => AbyssPe([], new AbyssPeOptions(25)), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => AbyssPe(pair, new AbyssPeOptions(4)), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(() => AbyssPe(pair, new AbyssPeOptions(25) { Graph = AbyssGraphFormat.Asqg }), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => AbyssPe(pair, new AbyssPeOptions(25) { ScaffoldS = "x" }), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => ConvertAbyssGraph("x", 25, (AbyssGraphFormat)99), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => AbyssAdjList(">0\nACGT\n", new AbyssAdjListOptions(25)), NUnit.Framework.Throws.ArgumentException, "contig not longer than k-1");
    }
}
