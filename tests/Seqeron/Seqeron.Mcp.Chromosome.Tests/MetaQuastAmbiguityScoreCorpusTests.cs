using System.IO.Compression;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;
using SourceGa = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// B10 P41: <c>evaluate_assembly_metaquast</c> with <c>ambiguityScore</c> against the independent port of QUAST / metaQUAST
/// (tools/review/oracles/B10/metaquast_ambiguity_score_oracle.py 41 400).
/// </summary>
[TestFixture]
public class MetaQuastAmbiguityScoreCorpusTests
{
    [Test]
    public void AmbiguityScore_EqualsTheOraclePort()
    {
        var dir = new DirectoryInfo(TestContext.CurrentContext.TestDirectory);
        while (dir is not null && !File.Exists(Path.Combine(dir.FullName, "Seqeron.Mcp.Chromosome.Tests.csproj"))) dir = dir.Parent;
        using var reader = new StreamReader(new GZipStream(
            File.OpenRead(Path.Combine(dir!.FullName, "TestData", "metaquast_ambiguity_score_p41.jsonl.gz")), CompressionMode.Decompress));

        int cases = 0;
        var failures = new List<string>();
        while (reader.ReadLine() is { } line)
        {
            using var doc = JsonDocument.Parse(line);
            var c = doc.RootElement;
            var op = c.GetProperty("opts");
            var expected = c.GetProperty("expected");
            var result = ChromosomeTools.EvaluateAssemblyMetaQuast(
                c.GetProperty("refs").EnumerateObject().Select(r => new MetaReference(r.Name,
                    r.Value.EnumerateObject().Select(s => new NamedSequence(s.Name, new string('A', s.Value.GetInt32()))).ToList())).ToList(),
                c.GetProperty("contigs").EnumerateArray().Select(e =>
                {
                    var sequence = new string('A', e[1].GetInt32()).ToCharArray();
                    foreach (var run in e[2].EnumerateArray()) Array.Fill(sequence, 'N', run[0].GetInt32(), run[1].GetInt32());
                    return new NamedSequence(e[0].GetString()!, new string(sequence));
                }).ToList(),
                c.GetProperty("aligns").EnumerateArray().Select(a => new SourceGa.ReferenceAlignment(
                    a.GetProperty("ref").GetString()!, a.GetProperty("contig").GetString()!, a.GetProperty("s1").GetInt32(),
                    a.GetProperty("e1").GetInt32(), a.GetProperty("s2").GetInt32(), a.GetProperty("e2").GetInt32(), a.GetProperty("idy").GetDouble())).ToList(),
                uniqueMapping: c.GetProperty("unique").GetBoolean(),
                minAlignment: op.GetProperty("min_alignment").GetInt32(),
                extensiveMisassemblySize: op.GetProperty("ext").GetInt32(),
                localMisassemblySize: op.GetProperty("local").GetInt32(),
                scaffoldGapMaxSize: op.GetProperty("scaffold").GetInt32(),
                unalignedPartSize: op.GetProperty("unaligned_part").GetInt32(),
                circularReference: op.GetProperty("cyclic").GetBoolean(),
                strictNA: op.GetProperty("strict_na").GetBoolean(),
                fragmented: op.GetProperty("fragmented").GetBoolean(),
                ambiguityScore: c.GetProperty("score").GetDouble());

            var got = new List<string> { Row(result.Combined) };
            var want = new List<string> { Row(expected.GetProperty("combined")) };
            foreach (var r in result.PerReference)
                got.Add($"{r.Name}:{string.Join(",", r.ContigIds)}:{(r.Report is null ? "-" : Row(r.Report))}");
            foreach (var p in expected.GetProperty("per_reference").EnumerateArray())
                want.Add($"{p.GetProperty("name").GetString()}:{string.Join(",", p.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()))}:"
                    + (p.GetProperty("report").ValueKind == JsonValueKind.Null ? "-" : Row(p.GetProperty("report"))));
            if (!got.SequenceEqual(want))
                failures.Add($"case {cases}: {string.Join(" | ", got)} != {string.Join(" | ", want)}");
            cases++;
        }

        Assert.That(cases, Is.EqualTo(400));
        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(5)));
    }

    private static string Row(SourceGa.ReferenceMisassemblyReport r)
        => string.Create(System.Globalization.CultureInfo.InvariantCulture, $"{r.AmbiguousContigs}/{r.AmbiguousExtraBases}/{string.Join(",", r.AlignedBlockLengths)}/{r.GenomeFraction:F6}/{r.DuplicationRatio:F6}");

    private static string Row(JsonElement e)
        => string.Create(System.Globalization.CultureInfo.InvariantCulture, $"{e.GetProperty("amb").GetInt32()}/{e.GetProperty("amb_extra").GetInt64()}/{string.Join(",", e.GetProperty("aligned_lengths").EnumerateArray().Select(x => x.GetInt32()))}/{e.GetProperty("genome_fraction").GetDouble():F6}/{e.GetProperty("duplication_ratio").GetDouble():F6}");
}
