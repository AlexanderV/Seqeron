// ASSEMBLY-DBG-001 R9-WP1 (F760-F769) - Velvet 1.2.10 Pebble on the explicit node graph (shortReadPairs.c, scaffold.c): per-node read-start arrays, the connection splay
// trees and lists built once per round, the incremental scaffold (recenterNode, recenterLocalScaffold, absorbExtensionInScaffold), adjustShortReads, gap markers,
// renumberNodes, dubious reads, -cov_cutoff / -exp_cov auto, the run2.c order of stages, exportLongNodeSequences.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R9-WP1 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Oracle: tools/review/oracles/B10/velvet_pebble_oracle.py + pebble_ext_oracle.py `faithful` (independent Python transcription of the C text), embedded as
//         TestData/Assembly/velvet_pebble_oracle.jsonl (240 cases, seed 20261301; the earlier sequence-model result is stored beside the faithful one).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetPebble_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("velvet_pebble_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static double? Num(JsonElement e) => e.ValueKind == JsonValueKind.Null ? null : e.GetDouble();

    private static List<PebbleLibrary> Libraries(JsonElement row) =>
        row.GetProperty("libs").EnumerateArray().Select(l => new PebbleLibrary(
            l.GetProperty("pairs").EnumerateArray().Select(p => (p[0].GetInt32(), p[1].GetInt32())).ToList(),
            Num(l.GetProperty("ins")), Num(l.GetProperty("sd")),
            l.TryGetProperty("mate", out var m) && m.GetBoolean(),
            l.TryGetProperty("orient", out var o) && o.GetString() == "SS" ? ReadPairOrientation.SameStrand : ReadPairOrientation.ForwardReverse)).ToList();

    private static List<string> Reads(JsonElement row) => row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();

    private static List<string> Lines(JsonElement e) => e.EnumerateArray().Select(v => v.GetString()!).ToList();

    private static IReadOnlyList<string> RunFaithful(JsonElement row) =>
        ResolveRepeatsWithLibraries(Reads(row), Libraries(row), row.GetProperty("k").GetInt32(), Num(row.GetProperty("expCov")),
            row.GetProperty("minPair").GetInt32(), row.GetProperty("frac").GetDouble(), 0, row.GetProperty("single").GetBoolean(), row.GetProperty("jumps").GetBoolean(),
            row.GetProperty("clean").GetBoolean(), row.GetProperty("cutoff").GetDouble(), row.GetProperty("local").GetBoolean(), velvetGraph: true,
            autoCoverageCutoff: row.GetProperty("auto").GetBoolean());

    private static IReadOnlyList<string> RunEarlier(JsonElement row) =>
        ResolveRepeatsWithLibraries(Reads(row), Libraries(row), row.GetProperty("k").GetInt32(), Num(row.GetProperty("expCov")),
            row.GetProperty("minPair").GetInt32(), row.GetProperty("frac").GetDouble(), 0, row.GetProperty("single").GetBoolean(), row.GetProperty("jumps").GetBoolean(),
            false, 0, row.GetProperty("local").GetBoolean(), velvetGraph: false);

    [Test]
    public void FaithfulPebble_ContigsMatchTheCTranscription_AllCases()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(200));
        int withGap = 0, cleaned = 0, withCutoff = 0, auto = 0, estimated = 0;
        for (int i = 0; i < rows.Count; i++)
        {
            var got = RunFaithful(rows[i]);
            var want = Lines(rows[i].GetProperty("exp"));
            Assert.That(got, Is.EqualTo(want), $"row {i}");
            if (want.Any(c => c.Contains('N'))) withGap++;
            if (rows[i].GetProperty("clean").GetBoolean()) cleaned++;
            if (rows[i].GetProperty("cutoff").GetDouble() > 0) withCutoff++;
            if (rows[i].GetProperty("auto").GetBoolean()) auto++;
            if (rows[i].GetProperty("libs").EnumerateArray().Any(l => l.GetProperty("ins").ValueKind == JsonValueKind.Null)) estimated++;
        }

        Assert.That(withGap, Is.GreaterThanOrEqualTo(20));
        Assert.That(cleaned, Is.GreaterThanOrEqualTo(50));
        Assert.That(withCutoff, Is.GreaterThanOrEqualTo(50));
        Assert.That(auto, Is.GreaterThanOrEqualTo(10));
        Assert.That(estimated, Is.GreaterThanOrEqualTo(20));
    }

    [Test]
    public void EarlierSequenceModel_StaysAvailable_AndMatchesItsOracle_OnTheSameCases()
    {
        var rows = Rows().Where(r => r.GetProperty("old").ValueKind != JsonValueKind.Null).ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(100));
        for (int i = 0; i < rows.Count; i++)
            Assert.That(RunEarlier(rows[i]), Is.EqualTo(Lines(rows[i].GetProperty("old"))), $"row {i}");
    }

    [Test]
    public void FaithfulAndEarlierModel_DifferOnManyCases_WhichIsWhyTheOracleComparisonExists()
    {
        var rows = Rows().Where(r => r.GetProperty("old").ValueKind != JsonValueKind.Null).ToList();
        int differ = rows.Count(r => !Lines(r.GetProperty("exp")).SequenceEqual(Lines(r.GetProperty("old"))));
        Assert.That(differ, Is.GreaterThanOrEqualTo(50), "the faithful node-graph model must change the contigs of a large share of the cases");
        Assert.That(differ, Is.LessThan(rows.Count), "and agree on others");
    }
}
