using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>ASSEMBLY-COMPLETE-001 F2275: <c>assess_busco_proteins_completeness</c> against real <c>busco -m proteins</c> 5.5.0 full_table rows (oracle busco_proteins_real_oracle.py).</summary>
[TestFixture]
public class BuscoProteinsToolTests
{
    private static List<JsonElement> Rows(string name)
    {
        using var s = typeof(BuscoProteinsToolTests).Assembly.GetManifestResourceStream(name)!;
        using var reader = new StreamReader(new GZipStream(s, CompressionMode.Decompress));
        var rows = new List<JsonElement>();
        while (reader.ReadLine() is { } line)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static (List<NamedSequence> Profiles, string Scores, string Lengths) Lineage()
    {
        var rows = Rows("busco_proteins_real_profiles.jsonl.gz");
        return (rows.Select(r => new NamedSequence(r.GetProperty("id").GetString()!, r.GetProperty("hmm").GetString()!)).ToList(),
            string.Concat(rows.Select(r => $"{r.GetProperty("id").GetString()} {r.GetProperty("score").GetString()}\n")),
            string.Concat(rows.Select(r => $"{r.GetProperty("id").GetString()} {string.Join(' ', r.GetProperty("length").EnumerateArray().Select(x => x.GetString()))}\n")));
    }

    [Test]
    public void AssessBuscoProteinsCompleteness_Busco5_EqualsRealBuscoFullTable()
    {
        var (profiles, scores, lengths) = Lineage();
        var run = Rows("busco_proteins_real_oracle.jsonl.gz")[0];
        var proteins = run.GetProperty("proteins").EnumerateArray().Select(p => new NamedSequence(p[0].GetString()!, p[1].GetString()!)).ToList();

        var got = ChromosomeTools.AssessBuscoProteinsCompleteness(proteins, profiles, scores, lengths, release: "busco5");

        var table = run.GetProperty("full_table").EnumerateArray().GroupBy(r => r.GetProperty("busco").GetString()!).ToList();
        Assert.That(got.Calls, Has.Count.EqualTo(table.Count));
        var byId = got.Calls.ToDictionary(c => c.ProfileId);
        foreach (var g in table)
        {
            string status = g.First().GetProperty("status").GetString()!;
            string expected = status switch { "Complete" => "Single", "Duplicated" => "Duplicated", "Fragmented" => "Fragmented", _ => "Missing" };
            var call = byId[g.Key];
            Assert.That(call.Class, Is.EqualTo(expected), g.Key);
            if (expected == "Missing")
            {
                Assert.That(call.BestScore, Is.Null, g.Key);
                continue;
            }

            Assert.That(call.GeneIds, Is.EquivalentTo(g.Select(r => r.GetProperty("sequence").GetString())), g.Key);
            Assert.That(call.BestScore!.Value, Is.EqualTo(g.Max(r => r.GetProperty("score").GetDouble())).Within(1e-9), g.Key);
        }

        Assert.That(got.Summary.TotalGenes, Is.EqualTo(table.Count));
        Assert.That(got.Calls.Select(c => c.Class).Distinct().Count(), Is.GreaterThanOrEqualTo(3));
    }

    [Test]
    public void AssessBuscoProteinsCompleteness_InvalidArguments_Throw()
    {
        var (profiles, scores, lengths) = Lineage();
        var p = new List<NamedSequence> { new("a", "MKV") };
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoProteinsCompleteness(null!, profiles, scores, lengths));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoProteinsCompleteness(p, null!, scores, lengths));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoProteinsCompleteness(p, profiles, null!, lengths));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoProteinsCompleteness(p, profiles, scores, null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoProteinsCompleteness(p, profiles, scores, lengths, release: "busco4"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssessBuscoProteinsCompleteness(p, profiles, "x 1", lengths));
    }
}
